"""Quality entry points for local development and CI."""

from __future__ import annotations

import shutil
import subprocess
import sys
import tarfile
from collections.abc import Sequence
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]


class QualityFailure(RuntimeError):
    pass


def _run(
    command: Sequence[str],
    *,
    allow_partial: bool = False,
    capture: bool = False,
    cwd: Path = ROOT,
) -> int:
    print("+ " + " ".join(command))
    result = subprocess.run(
        list(command), cwd=cwd, check=False, capture_output=capture or allow_partial, text=True
    )
    accepted = result.returncode == 0 or (
        allow_partial and result.returncode == 1 and not result.stderr
    )
    if allow_partial or (capture and not accepted):
        print(result.stdout, end="")
        print(result.stderr, end="", file=sys.stderr)
    if not accepted:
        raise QualityFailure(
            f"command failed with exit code {result.returncode}: {' '.join(command)}"
        )
    return result.returncode


def quality_smoke() -> None:
    """Exercise ordinary local IO during development, without a fixture count oracle."""
    from reactgen import export

    with TemporaryDirectory(prefix="reactgen-smoke-") as workspace:
        directory = Path(workspace)
        case = directory / "case.yaml"
        case.write_text(
            "gases: [Ar]\nsupplies: [e]\n"
            "screening: {families: [electron], processes: [elastic], layers: []}\n"
            "limits: {max_atoms: 1, max_depth: 1}\n",
            encoding="utf-8",
        )
        result = directory / "result"
        csv = directory / "csv"
        network = directory / "network"
        command = [sys.executable, "-m", "reactgen.cli"]
        _run([*command, "analyze", "--input", str(case), "--out", str(result)], capture=True)
        canonical = result / "result.yaml"
        original = canonical.read_bytes()
        _run([*command, "needs", str(result), "--data-missing"], capture=True)
        for kind, destination in (("csv", csv), ("network", network)):
            _run(
                [*command, "view", str(result), "--kind", kind, "--out", str(destination)],
                capture=True,
            )
        payload = export.read(result, verify_views=True)
        if export.stale_views(payload, csv):
            raise QualityFailure("regenerated CSV views differ from the saved canonical result")
        if canonical.read_bytes() != original:
            raise QualityFailure("saved-result inspection or display changed the canonical result")
        config = directory / "config.yaml"
        config.write_text(
            "case: case.yaml\nrequirements: {}\noutput: {directory: run}\n", encoding="utf-8"
        )
        _run([*command, "run", "--config", str(config)], capture=True)
        configured = export.read(directory / "run/result", verify_views=True)
        if {key: value for key, value in configured.items() if key != "delivery"} != payload:
            raise QualityFailure("config execution and direct analysis differ for the same case")
        _run([*command, "needs", str(directory / "run"), "--format", "text"], capture=True)
        network_file = network / "network.html"
        if not network_file.is_file() or network_file.stat().st_size == 0:
            raise QualityFailure("network view did not produce a nonempty HTML file")
        _quantity_query_smoke(case)
        _required_quantity_smoke(directory, command)
    print("Smoke passed: candidate and required-quantity delivery, saved inspection, CSV and HTML.")


def _quantity_query_smoke(case: Path) -> None:
    """Inspect the same source-free elastic endpoint through the ordinary Python API."""
    from reactgen.case import Case
    from reactgen.data_requests import DataRequest
    from reactgen.evidence import EvidenceCatalog
    from reactgen.pipeline import analyze

    result = analyze(Case.load(case), EvidenceCatalog())
    reaction = next(iter(result.candidates.reactions.values()))
    quantity = result.query(DataRequest(reaction.id, "state_energy_difference_eV"))
    saved = quantity.document()
    if (saved["status"], saved["value"], saved["unit"]) != ("available", 0, "eV"):
        raise QualityFailure("the public quantity query lost the elastic identity limit")


def _required_quantity_smoke(directory: Path, command: list[str]) -> None:
    """Check the product path with a local coefficient and optional propositions Off."""
    from acquire.snapshot import write
    from reactgen import delivery, export, yamlio
    from reactgen.case import RequestedReaction

    reaction = RequestedReaction("e + Ar -> e + Ar", "elastic")
    source = write(
        directory / "coefficient",
        "rate_coefficient",
        {"provider": "local_smoke"},
        [
            {
                "reaction": reaction.equation,
                "type": reaction.process,
                "kind": "rate_coefficient",
                "channel_scope": "product_resolved",
                "observable": "reaction_rate",
                "form": "constant",
                "parameters": {"value": 1e-15},
                "unit": "m3/s",
                "reaction_order": 2,
                "independent_variable": "gas_temperature",
                "validity": {
                    "quantity": "gas_temperature",
                    "minimum": 200,
                    "maximum": 1000,
                    "unit": "K",
                },
                "status": "reviewed",
                "tier": "reviewed",
                "review_scope": ["rate_coefficient"],
            }
        ],
    )
    config = directory / "required.yaml"
    config.write_text(
        yamlio.dump(
            {
                "case": {
                    "gases": ["Ar"],
                    "supplies": ["e"],
                    "conditions": {"gas_temperature_K": 300},
                    "screening": {"families": ["electron"], "processes": ["elastic"], "layers": []},
                    "limits": {"max_atoms": 1, "max_depth": 1},
                    "reactions": [reaction.document()],
                },
                "evidence": [str(source)],
                "requirements": {"reactions": ["rate_coefficient"]},
                "output": {"directory": "required-result"},
            }
        ),
        encoding="utf-8",
    )
    _run([*command, "run", "--config", str(config)], capture=True)
    run_output = directory / "required-result"
    saved = export.read(run_output, verify_views=True)
    decision = saved["delivery"]
    values = [saved["quantity_results"][key] for key in decision["required_keys"]]
    handoff = directory / "required-delivery"
    _run([*command, "export", str(run_output), "--out", str(handoff)], capture=True)
    selected = delivery.read_delivery(handoff)
    if (
        decision["reaction_ids"] != [reaction.candidate.id]
        or [row["id"] for row in selected["reactions"]] != decision["reaction_ids"]
    ):
        raise QualityFailure("required-quantity delivery does not match the saved reaction set")
    if len(values) != 1 or (values[0]["status"], values[0]["value"], values[0]["unit"]) != (
        "available",
        1e-15,
        "m3/s",
    ):
        raise QualityFailure("saved coefficient does not satisfy the requested quantity")
    (handed_off,) = selected["quantities"].values()
    if (handed_off["value"], handed_off["unit"]) != (values[0]["value"], values[0]["unit"]):
        raise QualityFailure("the handed-off coefficient differs from the saved quantity")
    _run(
        [
            *command,
            "records",
            str(directory / "required-result"),
            "--target",
            reaction.candidate.id,
            "--quantity",
            "rate_coefficient",
            "--format",
            "text",
        ],
        capture=True,
    )


def quality_pr() -> None:
    _run([sys.executable, "-m", "ruff", "format", "--check", "."])
    _run([sys.executable, "-m", "ruff", "check", "."])
    _run([sys.executable, "-m", "mypy"])
    _run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider"])
    # Invoke the package's console entry point with the active Python. This
    # avoids depending on a generated launcher beside that interpreter.
    _run(
        [
            sys.executable,
            "-c",
            "from importlinter.cli import lint_imports_command; lint_imports_command()",
            "--config",
            ".importlinter",
            "--no-cache",
        ]
    )


def quality_distribution() -> None:
    """Use the code distribution and its standalone example outside the checkout."""
    if not hasattr(tarfile, "data_filter"):
        raise QualityFailure("distribution checks require an updated Python with tar data filters")
    with TemporaryDirectory(prefix="reactgen-distribution-") as workspace:
        directory = Path(workspace)
        archives = directory / "dist"
        _run([sys.executable, "-m", "build", "--outdir", str(archives)], capture=True)
        wheels = list(archives.glob("*.whl"))
        sources = list(archives.glob("*.tar.gz"))
        if len(wheels) != 1 or len(sources) != 1:
            raise QualityFailure("build must produce one wheel and one source distribution")
        for artifact in (*sources, *wheels):
            print(f"Built {artifact.name}: SHA-256 {sha256(artifact.read_bytes()).hexdigest()}")
        with tarfile.open(sources[0]) as archive:
            archive.extractall(directory / "source", filter="data")
        source = next((directory / "source").iterdir())
        for name in ("registry", "tests", "external_data"):
            if (source / name).exists():
                raise QualityFailure(f"code distribution contains checkout data: {name}")
        environment = directory / "environment"
        _run([sys.executable, "-m", "venv", str(environment)], capture=True)
        scripts = environment / ("Scripts" if sys.platform == "win32" else "bin")
        python = scripts / ("python.exe" if sys.platform == "win32" else "python")
        _run([str(python), "-m", "pip", "install", str(wheels[0])], capture=True)
        _run([str(python), "-m", "pip", "check"], capture=True)
        outside = directory / "usage"
        outside.mkdir()
        for name in ("rgen", "acquire", "rgen-compute"):
            executable = scripts / (name + ".exe" if sys.platform == "win32" else name)
            _run([str(executable), "--help"], capture=True, cwd=outside)
        _run(
            [str(python), "-I", "-m", "acquire.cli", "sources"],
            capture=True,
            cwd=outside,
        )
        command = [str(python), "-I", "-m", "reactgen.cli"]
        result = outside / "run"
        _run(
            [
                *command,
                "run",
                "--config",
                str(source / "cases/elastic/config.yaml"),
                "--out",
                str(result),
            ],
            capture=True,
            cwd=outside,
        )
        _run([*command, "needs", str(result), "--format", "text"], capture=True, cwd=outside)
        _run([*command, "view", str(result), "--kind", "network"], capture=True, cwd=outside)
        handoff = outside / "handoff"
        _run([*command, "export", str(result), "--out", str(handoff)], capture=True, cwd=outside)
        _run(
            [
                str(python),
                "-I",
                "-c",
                "import sys; from importlib.util import find_spec; "
                "from pathlib import Path; from reactgen import export; "
                "from reactgen.delivery import read_delivery; "
                "d=export.read(Path(sys.argv[1]), verify_views=True); "
                "delivery = d['delivery']; "
                "handed_off = read_delivery(Path(sys.argv[2])); "
                "assert find_spec('rdkit') is None; "
                "assert d['metadata']['generation']['complete']; "
                "assert delivery['reaction_ids']; "
                "assert all(delivery['completion'].values()); "
                "assert set(handed_off['quantities']) == set(delivery['required_keys']); "
                "assert [(q['value'], q['unit']) for key in delivery['required_keys'] "
                "for q in [d['quantity_results'][key]]] == [(0, 'eV')]",
                str(result),
                str(handoff),
            ],
            capture=True,
            cwd=outside,
        )
    print("Distribution passed: code sdist, base-only wheel, source catalog and model handoff.")


def quality_nightly() -> None:
    from reactgen import export

    quality_pr()
    destination = ROOT / "build" / "nightly"
    if destination.exists():
        shutil.rmtree(destination)
    destination.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".reactgen-nightly-", dir=destination) as workspace:
        for case in sorted((ROOT / "cases").glob("*/case.yaml")):
            stage = Path(workspace) / case.parent.name
            status = _run(
                [
                    sys.executable,
                    "-m",
                    "reactgen.cli",
                    "analyze",
                    "--input",
                    str(case),
                    "--evidence",
                    str(ROOT / "registry"),
                    "--out",
                    str(stage),
                ],
                allow_partial=True,
            )
            try:
                result = export.read(stage, verify_views=True)
            except (OSError, ValueError) as error:
                raise QualityFailure(
                    f"invalid nightly output for {case.parent.name}: {error}"
                ) from error
            expected = 0 if result["metadata"]["generation"]["complete"] else 1
            if status != expected:
                raise QualityFailure(
                    f"nightly exit status contradicts generation for {case.parent.name}"
                )
            out = destination / case.parent.name
            out.mkdir(exist_ok=True)
            for name in ("result.yaml", *result["helper_views"]):
                path = out / name
                path.parent.mkdir(parents=True, exist_ok=True)
                (stage / name).replace(path)


COMMANDS = {
    "quality-smoke": quality_smoke,
    "quality-pr": quality_pr,
    "quality-nightly": quality_nightly,
    "quality-distribution": quality_distribution,
}


def main(argv: Sequence[str] | None = None) -> int:
    arguments = list(sys.argv[1:] if argv is None else argv)
    if len(arguments) != 1 or arguments[0] not in COMMANDS:
        print("usage: python tools/quality.py " + "|".join(COMMANDS), file=sys.stderr)
        return 2
    try:
        COMMANDS[arguments[0]]()
    except QualityFailure as error:
        print(f"QUALITY FAILURE: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
