"""Run explicit scientific jobs and report the outcome of each requested quantity."""

from __future__ import annotations

import json
import os
import platform
import signal
import subprocess
import sys
from collections.abc import Callable
from contextlib import suppress
from datetime import UTC, datetime
from math import isfinite
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic, sleep
from typing import ClassVar

from reactgen import yamlio
from reactgen.data_requests import DataAttempt, DataRequest, DataResult
from reactgen.output import require_empty_output
from reactgen.thermo import ThermalModelUnavailable
from reactgen_compute import electronic, endpoints, levels, path, thermal
from reactgen_compute.archive import publish_new_files
from reactgen_compute.errors import CalculationFailed, CalculationModelUnavailable
from reactgen_compute.psi4 import BackendError

PRODUCERS = {
    "endpoints": endpoints,
    "electronic": electronic,
    "barrier": path,
    "thermal": thermal,
    "levels": levels,
}
OPERATIONS = frozenset(PRODUCERS)
ENGINE_OPERATIONS = frozenset(name for name, producer in PRODUCERS.items() if producer.USES_ENGINE)
DEFAULT_TIMEOUT_S = 86400.0


class CalculationProcessError(RuntimeError):
    """A worker/protocol error prevented a reliable calculation outcome."""


def run(
    operation: str,
    job: dict,
    out: Path,
    resources: dict | None = None,
    *,
    requests: tuple[DataRequest, ...] | None = None,
    outputs: tuple[str, ...] | None = None,
) -> DataResult:
    """Execute a declared job, independent of existing source values.

    Parent artifact paths must already be bound to absolute paths. Fresh output
    directories keep a failed invocation from exposing an earlier snapshot.
    Produced values remain unreviewed scientific records.
    """
    if not isinstance(job, dict):
        raise ValueError("calculation job must be a mapping")
    for field in PRODUCERS[operation].FILE_FIELDS if operation in PRODUCERS else ():
        parent = job.get(field)
        if isinstance(parent, str) and not Path(parent).is_absolute():
            raise ValueError(f"API {field} must be an absolute parent artifact path")
    raw = yamlio.dump(job, sort_keys=False, allow_unicode=True).encode()
    output = Path(out).resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".reactgen-job-", dir=output.parent) as directory:
        input_path = Path(directory) / "input.yaml"
        input_path.write_bytes(raw)
        return _run(operation, job, input_path, raw, output, resources, requests, outputs)


def run_file(operation: str, job: Path, out: Path, resources: dict | None = None) -> DataResult:
    """Use the same operation while preserving a CLI input's exact bytes and base path."""
    input_path = Path(job).resolve()
    raw = input_path.read_bytes()
    document = yamlio.load(raw)
    if not isinstance(document, dict):
        raise ValueError("calculation job must be a mapping")
    return _run(operation, document, input_path, raw, Path(out).resolve(), resources)


def _run(
    operation: str,
    job: dict,
    input_path: Path,
    raw: bytes,
    out: Path,
    resources: dict | None,
    requests: tuple[DataRequest, ...] | None = None,
    outputs: tuple[str, ...] | None = None,
) -> DataResult:
    if operation not in OPERATIONS:
        raise ValueError(f"unsupported calculation operation: {operation}")
    options = validated_resources(operation, resources)
    if requests is None:
        requests, declared_outputs = PRODUCERS[operation].declared_requests(job)
        outputs = declared_outputs
    elif outputs is None or len(requests) != len(outputs):
        raise ValueError("each calculation request needs its declared output slot")
    requests, outputs = _unique_outputs(requests, outputs or ())
    require_empty_output(out)
    out.mkdir(parents=True, exist_ok=True)
    if operation in ENGINE_OPERATIONS:
        return _run_engine(operation, input_path, raw, out, options, requests, outputs, resources)
    terminal = "completed"
    try:
        _execute(operation, input_path, out, options)
    except (ThermalModelUnavailable, CalculationModelUnavailable) as error:
        attempts = _attempts(requests, outputs, operation, "not_supported", str(error))
    except (BackendError, CalculationFailed) as error:
        terminal = "failed"
        attempts = _attempts(requests, outputs, operation, "failed", str(error))
    else:
        attempts = PRODUCERS[operation].outcomes(out, requests, outputs)
    original = out / PRODUCERS[operation].INPUT_FILE
    if not original.is_file():
        publish_new_files(out, {PRODUCERS[operation].INPUT_FILE: raw})
    return DataResult(_artifacts(operation, out, original), attempts, terminal)


def _artifacts(
    operation: str, out: Path, original: Path, *, completed: bool = True
) -> dict[str, Path]:
    artifacts = {"input": original}
    if (report := out / PRODUCERS[operation].REPORT_FILE).is_file():
        artifacts["report" if completed else "partial_report"] = report
    if (snapshot := out / "snapshot.yaml").is_file():
        artifacts["snapshot" if completed else "partial_snapshot"] = snapshot
    for name in ("execution.json", "execution.stdout.log", "execution.stderr.log"):
        if (file := out / name).is_file():
            artifacts[name] = file
    if not completed:
        artifacts.update(
            (f"partial:{file.relative_to(out).as_posix()}", file)
            for file in sorted(out.rglob("*"))
            if file.is_file() and file not in artifacts.values()
        )
    return artifacts


def validated_resources(operation: str, resources: dict | None) -> dict:
    options = yamlio.mapping(
        {} if resources is None else resources,
        "calculation resources",
        {"threads", "memory", "timeout_s"},
    )
    if operation not in ENGINE_OPERATIONS:
        if options:
            raise ValueError(f"{operation} does not use engine resources")
        return {}
    threads, memory = options.get("threads", 1), options.get("memory", "1 GiB")
    if type(threads) is not int or threads <= 0:
        raise ValueError("threads must be a positive integer")
    if not isinstance(memory, str) or not memory.strip():
        raise ValueError("memory must be a nonempty engine resource specification")
    timeout = options.get("timeout_s", DEFAULT_TIMEOUT_S)
    if (
        isinstance(timeout, bool)
        or not isinstance(timeout, int | float)
        or not isfinite(timeout)
        or timeout <= 0
    ):
        raise ValueError("timeout_s must be a positive finite number")
    return {"threads": threads, "memory": memory, "timeout_s": float(timeout)}


def _unique_outputs(
    requests: tuple[DataRequest, ...], outputs: tuple[str, ...]
) -> tuple[tuple[DataRequest, ...], tuple[str, ...]]:
    declared: dict[str, DataRequest] = {}
    for request, output in zip(requests, outputs, strict=True):
        declared.setdefault(output, request)
    return tuple(declared.values()), tuple(declared)


def _attempts(
    requests: tuple[DataRequest, ...],
    outputs: tuple[str, ...],
    operation: str,
    status: str,
    reason: str,
) -> tuple[DataAttempt, ...]:
    return tuple(
        DataAttempt(request, status, reason, f"compute.{operation}", output=output)
        for request, output in zip(requests, outputs, strict=True)
    )


def _run_engine(
    operation: str,
    input_path: Path,
    raw: bytes,
    out: Path,
    options: dict,
    requests: tuple[DataRequest, ...],
    outputs: tuple[str, ...],
    resources: dict | None,
) -> DataResult:
    started = monotonic()
    execution: dict = {
        "operation": operation,
        "status": "starting",
        "started_at": datetime.now(UTC).isoformat(),
        "resources": options,
        "timeout_source": "explicit" if resources and "timeout_s" in resources else "default",
        "input_source": str(input_path),
        "requested_python": str(Path(sys.executable).resolve()),
    }
    completed = False
    with TemporaryDirectory(prefix=".reactgen-worker-", dir=out.parent) as directory:
        control = Path(directory)
        captured = control / "input" / input_path.name
        captured.parent.mkdir()
        captured.write_bytes(raw)
        try:
            _wait_worker(operation, captured, out, control, options, execution)
            attempts, completed = _engine_outcomes(
                operation, out, control, requests, outputs, execution
            )
        finally:
            execution["elapsed_s"] = monotonic() - started
            runtime_error = _capture_worker_runtime(control, execution)
            original = out / PRODUCERS[operation].INPUT_FILE
            changed_original = False
            if not original.is_file():
                publish_new_files(out, {PRODUCERS[operation].INPUT_FILE: raw})
            elif original.read_bytes() != raw:
                changed_original = True
                execution.update(
                    status="invalid_input_original",
                    reason="worker input original differs from captured bytes",
                )
            files = {
                "execution.json": (json.dumps(execution, indent=2, allow_nan=False) + "\n").encode()
            }
            if changed_original:
                files["execution.input.yaml"] = raw
            files.update(
                (name, (control / name).read_bytes())
                for name in ("execution.stdout.log", "execution.stderr.log")
                if (control / name).is_file()
            )
            publish_new_files(out, files)
            if changed_original:
                raise CalculationProcessError(execution["reason"])
            if runtime_error is not None:
                raise CalculationProcessError(runtime_error)
    return DataResult(
        _artifacts(operation, out, original, completed=completed),
        attempts,
        "completed" if execution["status"] == "completed" else "failed",
    )


def runtime_information() -> dict[str, str]:
    """Describe the interpreter that is executing this code, not installed extras."""
    return {
        "executable": str(Path(sys.executable).resolve()),
        "version": platform.python_version(),
        "implementation": platform.python_implementation(),
        "platform": platform.platform(),
    }


def _capture_worker_runtime(control: Path, execution: dict) -> str | None:
    """Retain startup provenance even after a deadline or native process crash."""
    path = control / "runtime.json"
    if not path.is_file():
        # A terminal protocol result proves that the worker reached the entry
        # after startup provenance was required to have been published.
        if execution["status"] in {
            "completed",
            "calculation_failed",
            "backend_error",
            "invalid_input",
            "worker_error",
        }:
            reason = "worker returned a terminal result without runtime information"
            execution.update(status="invalid_protocol", reason=reason)
            return reason
        return None  # A failed startup, native crash or deadline may precede entry.
    try:
        runtime = json.loads(path.read_bytes())
        if (
            not isinstance(runtime, dict)
            or set(runtime) != {"executable", "version", "implementation", "platform"}
            or any(not isinstance(value, str) or not value.strip() for value in runtime.values())
        ):
            raise ValueError("invalid worker runtime fields")
    except (OSError, ValueError) as error:
        reason = f"worker did not return valid runtime information: {error}"
        execution.update(status="invalid_protocol", reason=reason)
        return reason
    execution["runtime"] = runtime
    return None


def _worker_command(operation: str, job: Path, out: Path, result: Path, options: dict) -> list[str]:
    return [
        sys.executable,
        "-m",
        "reactgen_compute.worker",
        operation,
        str(job),
        str(out),
        str(result),
        "--threads",
        str(options["threads"]),
        "--memory",
        options["memory"],
    ]


def _wait_worker(
    operation: str, job: Path, out: Path, control: Path, options: dict, execution: dict
) -> None:
    deadline = monotonic() + options["timeout_s"]
    command = _worker_command(operation, job, out, control / "worker.json", options)
    process = None

    def no_cleanup() -> None:
        return None

    cleanup: Callable[[], None] = no_cleanup
    if sys.platform == "win32":
        creation_flags = subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW
    else:
        creation_flags = 0
    with (
        (control / "execution.stdout.log").open("wb") as stdout,
        (control / "execution.stderr.log").open("wb") as stderr,
    ):
        try:
            process = subprocess.Popen(  # noqa: S603 - fixed Python worker; shell is never used.
                command,
                cwd=out,
                stdin=subprocess.PIPE,
                stdout=stdout,
                stderr=stderr,
                start_new_session=sys.platform != "win32",
                creationflags=creation_flags,
            )
            execution.update(pid=process.pid, status="running")
            cleanup = _process_cleanup(process)
            if process.stdin is None:
                raise CalculationProcessError("worker startup pipe was not created")
            try:
                process.stdin.write(b"1")
                process.stdin.close()
            except BrokenPipeError:
                pass  # A failed Python startup is classified from its exit code and stderr.
            try:
                process.wait(timeout=max(0.0, deadline - monotonic()))
            except subprocess.TimeoutExpired:
                execution.update(
                    status="timed_out",
                    reason=f"engine job exceeded timeout_s={options['timeout_s']:g}",
                )
        except (OSError, CalculationProcessError) as error:
            execution.update(status="start_failed", reason=str(error))
            raise
        except KeyboardInterrupt:
            execution.update(status="cancelled", reason="calculation interrupted by the caller")
            raise
        finally:
            if process is not None:
                _reap_worker(process, cleanup, execution)


def _reap_worker(process: subprocess.Popen, cleanup: Callable[[], None], execution: dict) -> None:
    try:
        try:
            cleanup()
        finally:
            if process.poll() is None:
                process.kill()
            process.wait(timeout=5)
    except (OSError, subprocess.TimeoutExpired) as error:
        execution.update(status="reap_failed", reason=f"worker cleanup failed: {error}")
        raise CalculationProcessError(execution["reason"]) from error
    finally:
        execution["returncode"] = process.poll()


def _engine_outcomes(
    operation: str,
    out: Path,
    control: Path,
    requests: tuple[DataRequest, ...],
    outputs: tuple[str, ...],
    execution: dict,
) -> tuple[tuple[DataAttempt, ...], bool]:
    if execution["status"] == "timed_out":
        return _attempts(requests, outputs, operation, "failed", execution["reason"]), False
    result = control / "worker.json"
    if not result.is_file() and execution["returncode"] != 0:
        return _abnormal_exit(operation, requests, outputs, execution)
    status = _worker_status(result, execution)
    expected_codes = {
        "completed": 0,
        "calculation_failed": 1,
        "backend_error": 1,
        "invalid_input": 2,
        "worker_error": 3,
    }
    if execution["returncode"] != expected_codes[status["status"]]:
        return _abnormal_exit(operation, requests, outputs, execution)
    execution.update(
        status=status["status"], **({"reason": status["reason"]} if status.get("reason") else {})
    )
    if status["status"] == "invalid_input":
        raise ValueError(status["reason"])
    if status["status"] == "worker_error":
        raise CalculationProcessError(status["reason"])
    if status["status"] == "backend_error":
        return _attempts(requests, outputs, operation, "failed", status["reason"]), False
    try:
        return PRODUCERS[operation].outcomes(out, requests, outputs), True
    except (OSError, ValueError, KeyError, TypeError) as error:
        execution.update(status="invalid_report", reason=f"{type(error).__name__}: {error}")
        raise CalculationProcessError("worker did not produce a valid scientific report") from error


def _abnormal_exit(
    operation: str, requests: tuple[DataRequest, ...], outputs: tuple[str, ...], execution: dict
) -> tuple[tuple[DataAttempt, ...], bool]:
    execution.update(
        status="abnormal_exit",
        reason=f"engine worker exited abnormally (returncode={execution['returncode']})",
    )
    return _attempts(requests, outputs, operation, "failed", execution["reason"]), False


def _worker_status(path: Path, execution: dict) -> dict:
    try:
        status = json.loads(path.read_bytes())
        if (
            not isinstance(status, dict)
            or not isinstance(status.get("status"), str)
            or status.get("status")
            not in {
                "completed",
                "calculation_failed",
                "backend_error",
                "invalid_input",
                "worker_error",
            }
            or (status["status"] != "completed" and not isinstance(status.get("reason"), str))
        ):
            raise ValueError("invalid worker result fields")
    except (OSError, ValueError) as error:
        execution.update(status="invalid_protocol", reason=str(error))
        raise CalculationProcessError("worker did not return a valid terminal result") from error
    return status


def _process_cleanup(process: subprocess.Popen) -> Callable[[], None]:
    if sys.platform == "win32":
        return _windows_job(process.pid)
    else:

        def kill_group() -> None:
            with suppress(ProcessLookupError):
                os.killpg(process.pid, signal.SIGKILL)

        return kill_group


if sys.platform == "win32":

    def _windows_job(pid: int) -> Callable[[], None]:
        """Own the worker tree; the startup pipe prevents engine work before assignment.

        KILL_ON_JOB_CLOSE also recovers descendants after a native worker crash.
        https://learn.microsoft.com/windows/win32/procthread/job-objects
        """
        import ctypes
        from ctypes import wintypes

        class BasicLimits(ctypes.Structure):
            _fields_: ClassVar = [
                ("process_time", ctypes.c_longlong),
                ("job_time", ctypes.c_longlong),
                ("flags", wintypes.DWORD),
                ("minimum_set", ctypes.c_size_t),
                ("maximum_set", ctypes.c_size_t),
                ("active", wintypes.DWORD),
                ("affinity", ctypes.c_size_t),
                ("priority", wintypes.DWORD),
                ("scheduling", wintypes.DWORD),
            ]

        class IoCounters(ctypes.Structure):
            _fields_: ClassVar = [
                (name, ctypes.c_ulonglong)
                for name in ("reads", "writes", "other", "read_bytes", "write_bytes", "other_bytes")
            ]

        class ExtendedLimits(ctypes.Structure):
            _fields_: ClassVar = [
                ("basic", BasicLimits),
                ("io", IoCounters),
                ("process_memory", ctypes.c_size_t),
                ("job_memory", ctypes.c_size_t),
                ("peak_process_memory", ctypes.c_size_t),
                ("peak_job_memory", ctypes.c_size_t),
            ]

        class Accounting(ctypes.Structure):
            _fields_: ClassVar = [
                (name, ctypes.c_longlong)
                for name in ("user_time", "kernel_time", "period_user_time", "period_kernel_time")
            ] + [
                (name, wintypes.DWORD) for name in ("page_faults", "total", "active", "terminated")
            ]

        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel.CreateJobObjectW.argtypes = (ctypes.c_void_p, wintypes.LPCWSTR)
        kernel.CreateJobObjectW.restype = wintypes.HANDLE
        kernel.SetInformationJobObject.argtypes = (
            wintypes.HANDLE,
            ctypes.c_int,
            ctypes.c_void_p,
            wintypes.DWORD,
        )
        kernel.SetInformationJobObject.restype = wintypes.BOOL
        kernel.AssignProcessToJobObject.argtypes = (wintypes.HANDLE, wintypes.HANDLE)
        kernel.AssignProcessToJobObject.restype = wintypes.BOOL
        kernel.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
        kernel.OpenProcess.restype = wintypes.HANDLE
        kernel.CloseHandle.argtypes = (wintypes.HANDLE,)
        kernel.CloseHandle.restype = wintypes.BOOL
        kernel.TerminateJobObject.argtypes = (wintypes.HANDLE, wintypes.UINT)
        kernel.TerminateJobObject.restype = wintypes.BOOL
        kernel.QueryInformationJobObject.argtypes = (
            wintypes.HANDLE,
            ctypes.c_int,
            ctypes.c_void_p,
            wintypes.DWORD,
            ctypes.c_void_p,
        )
        kernel.QueryInformationJobObject.restype = wintypes.BOOL
        handle = kernel.CreateJobObjectW(None, None)
        if not handle:
            raise ctypes.WinError(ctypes.get_last_error())
        try:
            limits = ExtendedLimits()
            limits.basic.flags = 0x2000  # JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
            if not kernel.SetInformationJobObject(
                handle, 9, ctypes.byref(limits), ctypes.sizeof(limits)
            ):
                raise ctypes.WinError(ctypes.get_last_error())
            child = kernel.OpenProcess(0x0101, False, pid)  # SET_QUOTA | TERMINATE
            if not child:
                raise ctypes.WinError(ctypes.get_last_error())
            try:
                if not kernel.AssignProcessToJobObject(handle, child):
                    raise ctypes.WinError(ctypes.get_last_error())
            finally:
                kernel.CloseHandle(child)
        except BaseException:
            kernel.CloseHandle(handle)
            raise

        def close() -> None:
            _finish_windows_job(kernel, handle, Accounting)

        return close

    def _finish_windows_job(kernel, handle, accounting_type) -> None:
        import ctypes

        # Closing a kill-on-close job starts asynchronous termination. Wait for
        # the entire tree so descendants cannot retain inherited log handles.
        try:
            if not kernel.TerminateJobObject(handle, 1):
                raise ctypes.WinError(ctypes.get_last_error())
            deadline = monotonic() + 5
            while True:
                accounting = accounting_type()
                if not kernel.QueryInformationJobObject(
                    handle, 1, ctypes.byref(accounting), ctypes.sizeof(accounting), None
                ):
                    raise ctypes.WinError(ctypes.get_last_error())
                if accounting.active == 0:
                    break
                if monotonic() >= deadline:
                    raise OSError("worker descendants did not terminate within cleanup deadline")
                sleep(0.01)
        finally:
            if not kernel.CloseHandle(handle):
                raise ctypes.WinError(ctypes.get_last_error())


def _execute(operation: str, input_path: Path, out: Path, options: dict) -> bool:
    """Run a producer without interpreting its scientific input or report."""
    producer = PRODUCERS[operation]
    resources = {key: options[key] for key in ("threads", "memory")} if producer.USES_ENGINE else {}
    outcome = producer.run_job(input_path, out, **resources)
    if producer.USES_ENGINE:
        if type(outcome) is not int or outcome not in {0, 1}:
            raise CalculationProcessError("engine producer must return its success or failure code")
        return outcome == 0
    return True
