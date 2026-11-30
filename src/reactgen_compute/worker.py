"""One isolated engine job; the parent owns its deadline and terminal outcome."""

from __future__ import annotations

import argparse
import json
import sys
import traceback
from pathlib import Path

from reactgen_compute import operations
from reactgen_compute.archive import publish_new_files
from reactgen_compute.errors import CalculationInputError
from reactgen_compute.psi4 import BackendError


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("operation", choices=sorted(operations.ENGINE_OPERATIONS))
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("result", type=Path)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--memory", required=True)
    args = parser.parse_args(argv)
    # In particular, do not load an engine before Windows job membership is set.
    if sys.stdin.buffer.read(1) != b"1":
        return 4
    # Publish before loading optional native engines so failures retain the
    # actual interpreter and platform, including timeout/crash without a result.
    publish_new_files(
        args.result.parent,
        {"runtime.json": (json.dumps(operations.runtime_information()) + "\n").encode("utf-8")},
    )
    result = {"status": "completed"}
    code = 0
    try:
        completed = operations._execute(
            args.operation,
            args.input,
            args.output,
            {"threads": args.threads, "memory": args.memory},
        )
        if not completed:
            result = {
                "status": "calculation_failed",
                "reason": "requested calculations did not all complete; see scientific report",
            }
            code = 1
    except BackendError as error:
        result = {"status": "backend_error", "reason": str(error)}
        code = 1
    except CalculationInputError as error:
        result = {"status": "invalid_input", "reason": str(error)}
        code = 2
    except Exception as error:
        # Retain an implementation error as an error, never as missing science.
        traceback.print_exc()
        result = {"status": "worker_error", "reason": f"{type(error).__name__}: {error}"}
        code = 3
    publish_new_files(
        args.result.parent,
        {args.result.name: (json.dumps(result, allow_nan=False) + "\n").encode("utf-8")},
    )
    return code


if __name__ == "__main__":
    raise SystemExit(main())
