"""The real worker boundary contains failure, deadline and partial-output lifecycles."""

import json
import os
import platform
import sys
import textwrap
from pathlib import Path
from time import monotonic

import pytest

from reactgen import yamlio
from reactgen.evidence import EvidenceCatalog
from reactgen_compute import operations


def _job():
    atom = {"atoms": ["F"], "geometry": [[0, 0, 0]], "units": "bohr"}
    return {
        "model": {"method": "hf", "basis": "test"},
        "states": {
            state: atom | {"multiplicity": spin, "electronic_state": "declared ground term"}
            for state, spin in (("F", 2), ("F+", 3), ("F-", 1))
        },
        "quantities": [
            {"quantity": quantity, "state": "F", "related_state": related}
            for quantity, related in (
                ("ionization_energy_eV", "F+"),
                ("electron_affinity_eV", "F-"),
            )
        ],
    }


def _child_code(monkeypatch, source):
    command = operations._worker_command
    code = (
        textwrap.dedent(source)
        + "\nfrom reactgen_compute.worker import main\nraise SystemExit(main())\n"
    )

    def configured(*args):
        original = command(*args)
        return [sys.executable, "-c", code, *original[3:]]

    monkeypatch.setattr(operations, "_worker_command", configured)


_PARTIAL_BACKEND = """
from pathlib import Path
from types import SimpleNamespace
from reactgen_compute import endpoints
from reactgen_compute.psi4 import BackendError, StationaryPoint
class Backend:
    engine = SimpleNamespace(__version__='isolated-test')
    def __init__(self, *args, **kwargs): pass
    def options(self, geometry): return {}
    def minimum(self, geometry, log):
        Path('timer.dat').write_text('engine working-directory diagnostics')
        log.write_text('native partial output; cwd=' + str(Path.cwd()), encoding='utf-8')
        if geometry.charge == -1:
            raise BackendError('anion did not converge')
        spin = (geometry.multiplicity - 1) / 2
        return StationaryPoint(
            -100 + .5 * geometry.charge, (), ((0.,0.,0.),), (19.,), spin*(spin+1)
        )
endpoints.Psi4 = Backend
"""


def test_real_worker_preserves_partial_science_and_parent_process_state(tmp_path, monkeypatch):
    _child_code(monkeypatch, _PARTIAL_BACKEND)
    monkeypatch.chdir(tmp_path)
    result = operations.run(
        "endpoints", _job(), tmp_path / "out", {"threads": 2, "memory": "2 GiB", "timeout_s": 10}
    )
    assert Path.cwd() == tmp_path
    assert not list(tmp_path.rglob("timer.dat"))
    assert {item.request.quantity: item.status for item in result.attempts} == {
        "ionization_energy_eV": "produced",
        "electron_affinity_eV": "failed",
    }
    execution = json.loads(result.artifacts["execution.json"].read_bytes())
    assert result.status == "failed"
    assert execution["status"] == "calculation_failed"
    assert execution["pid"] != os.getpid()
    assert execution["returncode"] == 1
    assert execution["resources"] == {"threads": 2, "memory": "2 GiB", "timeout_s": 10}
    assert execution["timeout_source"] == "explicit"
    assert execution["requested_python"] == str(Path(sys.executable).resolve())
    assert execution["runtime"] == {
        "executable": str(Path(sys.executable).resolve()),
        "version": platform.python_version(),
        "implementation": platform.python_implementation(),
        "platform": platform.platform(),
    }
    assert "Endpoint quantities: 1/2" in result.artifacts["execution.stdout.log"].read_text()
    assert yamlio.load(result.artifacts["input"].read_bytes()) == _job()
    (record,) = EvidenceCatalog.load_paths((result.artifacts["snapshot"],)).state_records
    assert record.status == "imported"
    assert not record.reviewed_for("state_existence")


@pytest.mark.parametrize(("state", "expected"), [("F", 0), ("F-", 1)])
def test_archive_only_cli_reports_the_endpoint_outcome_without_a_quantity_claim(
    tmp_path, monkeypatch, capsys, state, expected
):
    from reactgen_compute.cli import main

    _child_code(monkeypatch, _PARTIAL_BACKEND)
    job = _job()
    job.update(quantities=[], archive_states=[state])
    path = tmp_path / "archive.yaml"
    path.write_text(yamlio.dump(job), encoding="utf-8")
    out = tmp_path / "archive"
    assert main(["endpoints", str(path), "--out", str(out)]) == expected
    captured = capsys.readouterr()
    execution = json.loads((out / "execution.json").read_bytes())
    assert execution["status"] == ("completed" if expected == 0 else "calculation_failed")
    assert execution["returncode"] == expected
    report = json.loads((out / "report.json").read_bytes())
    assert report["states"][f"{state}@ground"]["status"] == (
        "computed" if expected == 0 else "unavailable"
    )
    assert not (out / "snapshot.yaml").exists()
    assert bool(captured.err) == bool(expected)


def test_timeout_reaps_tree_and_retains_partial_originals_without_adopting_snapshot(
    tmp_path, monkeypatch
):
    _child_code(
        monkeypatch,
        """
        import json, subprocess, sys, time
        from reactgen_compute import operations
        def hang(operation, input_path, out, options):
            child = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(60)'])
            (out/'descendant.pid').write_text(str(child.pid))
            (out/'native.out').write_text('original native output before the timeout')
            (out/'report.json').write_text('{"unfinished": true}')
            (out/'snapshot.yaml').write_text('unfinished scientific declaration')
            print('engine started', flush=True)
            time.sleep(60)
        operations._execute = hang
    """,
    )
    started = monotonic()
    result = operations.run("endpoints", _job(), tmp_path / "timed", {"timeout_s": 1.5})
    assert monotonic() - started < 10
    assert {item.status for item in result.attempts} == {"failed"}
    assert "snapshot" not in result.artifacts
    assert "partial_snapshot" in result.artifacts
    assert "partial_report" in result.artifacts
    assert (
        result.artifacts["partial:native.out"].read_text()
        == "original native output before the timeout"
    )
    execution = json.loads(result.artifacts["execution.json"].read_bytes())
    assert execution["status"] == "timed_out"
    assert execution["returncode"] is not None
    assert execution["runtime"]["executable"] == str(Path(sys.executable).resolve())
    descendant = int((tmp_path / "timed/descendant.pid").read_text())
    assert not _running(descendant)
    with pytest.raises(ValueError, match="new or empty"):
        operations.run("endpoints", _job(), tmp_path / "timed")


def _running(pid):
    if sys.platform == "win32":
        import ctypes
        from ctypes import wintypes

        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
        kernel.OpenProcess.restype = wintypes.HANDLE
        kernel.WaitForSingleObject.argtypes = (wintypes.HANDLE, wintypes.DWORD)
        kernel.CloseHandle.argtypes = (wintypes.HANDLE,)
        handle = kernel.OpenProcess(0x00100000, False, pid)
        if not handle:
            return False
        try:
            return kernel.WaitForSingleObject(handle, 0) == 258
        finally:
            kernel.CloseHandle(handle)
    else:
        status = Path(f"/proc/{pid}/stat")
        if not status.exists():
            return False
        return status.read_text().split()[2] != "Z"


def test_abnormal_exit_after_scientific_publication_keeps_files_out_of_automatic_use(
    tmp_path, monkeypatch
):
    _child_code(
        monkeypatch,
        _PARTIAL_BACKEND + "\nimport atexit, os\natexit.register(lambda: os._exit(7))\n",
    )
    result = operations.run("endpoints", _job(), tmp_path / "crash", {"timeout_s": 10})
    execution = json.loads(result.artifacts["execution.json"].read_bytes())
    assert execution["status"] == "abnormal_exit"
    assert execution["returncode"] == 7
    assert execution["runtime"]["version"] == platform.python_version()
    assert {item.status for item in result.attempts} == {"failed"}
    assert "snapshot" not in result.artifacts
    assert EvidenceCatalog.load_paths((result.artifacts["partial_snapshot"],)).state_records


@pytest.mark.parametrize(
    ("exception", "status", "expected"),
    [
        ("CalculationInputError", "invalid_input", ValueError),
        ("ValueError", "worker_error", operations.CalculationProcessError),
        ("RuntimeError", "worker_error", operations.CalculationProcessError),
    ],
)
def test_worker_input_error_and_implementation_error_remain_distinct(
    tmp_path, monkeypatch, exception, status, expected
):
    _child_code(
        monkeypatch,
        f"""
        from reactgen_compute import operations
        from reactgen_compute.errors import CalculationInputError
        def fail(*args): raise {exception}('intentional boundary failure')
        operations._execute = fail
    """,
    )
    out = tmp_path / "error"
    with pytest.raises(expected, match="intentional boundary failure"):
        operations.run("endpoints", _job(), out, {"timeout_s": 10})
    assert json.loads((out / "execution.json").read_bytes())["status"] == status
    assert yamlio.load((out / "job.yaml").read_bytes()) == _job()


def test_backend_value_error_is_an_implementation_error_not_missing_science(tmp_path, monkeypatch):
    _child_code(
        monkeypatch,
        _PARTIAL_BACKEND
        + """
def broken_minimum(self, geometry, log):
    raise ValueError('unexpected adapter numeric conversion')
Backend.minimum = broken_minimum
""",
    )
    out = tmp_path / "broken-backend"
    with pytest.raises(
        operations.CalculationProcessError, match="unexpected adapter numeric conversion"
    ):
        operations.run("endpoints", _job(), out, {"timeout_s": 10})
    assert json.loads((out / "execution.json").read_bytes())["status"] == "worker_error"
    assert not (out / "snapshot.yaml").exists()


def test_producer_input_rejection_is_reported_as_invalid_input_before_engine_start(tmp_path):
    job = _job()
    job["states"]["F"]["multiplicity"] = 0
    out = tmp_path / "invalid-declaration"
    with pytest.raises(ValueError, match="multiplicity"):
        operations.run("endpoints", job, out, {"timeout_s": 10})
    assert json.loads((out / "execution.json").read_bytes())["status"] == "invalid_input"
    assert not (out / "snapshot.yaml").exists()


@pytest.mark.parametrize("known_native_failure", [True, False])
def test_worker_retains_native_dependency_cause_and_rejects_unknown_import_failure(
    tmp_path, monkeypatch, known_native_failure
):
    reason = (
        "DLL load failed: application control policy rejected graph.dll"
        if known_native_failure
        else "unexpected internal import mismatch"
    )
    _child_code(
        monkeypatch,
        f"""
        from reactgen import rdkit_support
        def unavailable(name): raise ImportError({reason!r})
        rdkit_support.import_module = unavailable
        """,
    )
    molecule = {"atoms": ["F", "F"], "geometry": [[0, 0, 0], [1.4, 0, 0]], "units": "angstrom"}
    job = {
        "model": {"method": "hf", "basis": "test"},
        "states": {
            "F2": molecule | {"multiplicity": 1, "electronic_state": "declared singlet"},
            "F2+": molecule | {"multiplicity": 2, "electronic_state": "declared doublet"},
        },
        "quantities": [{"quantity": "ionization_energy_eV", "state": "F2", "related_state": "F2+"}],
    }
    out = tmp_path / "dependency"
    if known_native_failure:
        result = operations.run("endpoints", job, out, {"timeout_s": 10})
        assert {item.status for item in result.attempts} == {"failed"}
        assert all(reason in item.reason for item in result.attempts)
    else:
        with pytest.raises(operations.CalculationProcessError, match=reason):
            operations.run("endpoints", job, out, {"timeout_s": 10})
    execution = json.loads((out / "execution.json").read_bytes())
    assert execution["status"] == ("backend_error" if known_native_failure else "worker_error")
    assert reason in execution["reason"]
    assert execution["runtime"]["executable"] == str(Path(sys.executable).resolve())
    assert not (out / "snapshot.yaml").exists()


def test_malformed_worker_protocol_is_a_terminal_error(tmp_path, monkeypatch):
    _child_code(
        monkeypatch,
        """
        from reactgen_compute import operations, worker
        operations._execute = lambda *args: None
        def corrupt(directory, files):
            (directory/'worker.json').write_text('[]')
        worker.publish_new_files = corrupt
    """,
    )
    out = tmp_path / "protocol"
    with pytest.raises(operations.CalculationProcessError, match="valid terminal result"):
        operations.run("endpoints", _job(), out, {"timeout_s": 10})
    assert json.loads((out / "execution.json").read_bytes())["status"] == "invalid_protocol"


def test_a_completed_worker_cannot_omit_its_runtime_provenance(tmp_path, monkeypatch):
    _child_code(
        monkeypatch,
        _PARTIAL_BACKEND
        + """
from reactgen_compute import worker
publish = worker.publish_new_files
def omit_runtime(directory, files):
    if 'runtime.json' not in files:
        publish(directory, files)
worker.publish_new_files = omit_runtime
""",
    )
    out = tmp_path / "missing-runtime"
    with pytest.raises(operations.CalculationProcessError, match="without runtime information"):
        operations.run("endpoints", _job(), out, {"timeout_s": 10})
    execution = json.loads((out / "execution.json").read_bytes())
    assert execution["status"] == "invalid_protocol"
    assert "runtime" not in execution


@pytest.mark.parametrize("timeout", [0, -1, float("inf"), float("nan"), True, "10"])
def test_engine_timeout_requires_a_positive_finite_limit(tmp_path, timeout):
    with pytest.raises(ValueError, match="positive finite"):
        operations.run("endpoints", _job(), tmp_path / "invalid", {"timeout_s": timeout})
