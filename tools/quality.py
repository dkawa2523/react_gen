"""Quality entry points for local development and CI."""

from __future__ import annotations

import subprocess
import sys
from collections.abc import Sequence
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]


class QualityFailure(RuntimeError):
    pass


def _run(command: Sequence[str], *, allow_partial: bool = False, capture: bool = False) -> int:
    print("+ " + " ".join(command))
    result = subprocess.run(
        list(command), cwd=ROOT, check=False, capture_output=capture or allow_partial, text=True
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
        case.write_text("gases: [Ar]\n", encoding="utf-8")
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
        network_file = network / "network.html"
        if not network_file.is_file() or network_file.stat().st_size == 0:
            raise QualityFailure("network view did not produce a nonempty HTML file")
        _required_quantity_smoke(directory, command)
    print("Smoke passed: candidate and required-quantity delivery, saved inspection, CSV and HTML.")


def _required_quantity_smoke(directory: Path, command: list[str]) -> None:
    """Check the product path with a local coefficient and optional propositions Off."""
    from acquire.snapshot import write
    from reactgen import export, yamlio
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
                "evidence_tier": "reviewed",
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
    saved = export.read(directory / "required-result/result", verify_views=True)
    delivery = saved["delivery"]
    values = [saved["quantity_results"][key] for key in delivery["required_keys"]]
    selected = yamlio.load((directory / "required-result/selected/reactions.yaml").read_bytes())
    if (
        delivery["reaction_ids"] != [reaction.candidate.id]
        or selected["reaction_ids"] != delivery["reaction_ids"]
    ):
        raise QualityFailure("required-quantity delivery does not match the saved reaction set")
    if len(values) != 1 or (values[0]["status"], values[0]["value"], values[0]["unit"]) != (
        "available",
        1e-15,
        "m3/s",
    ):
        raise QualityFailure("saved coefficient does not satisfy the requested quantity")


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


def quality_nightly() -> None:
    from reactgen import export

    quality_pr()
    destination = ROOT / "build" / "nightly"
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
