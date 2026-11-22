"""Explicit CLI for calculating or postprocessing gas-state energies."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import yaml

from reactgen import yamlio
from reactgen.data_requests import DataResult
from reactgen_compute import operations, prepare
from reactgen_compute.archive import publish_new_files
from reactgen_compute.psi4 import BackendError
from reactgen_compute.resolver import resolve


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="rgen-compute")
    commands = parser.add_subparsers(dest="command", required=True)
    preparation = commands.add_parser(
        "prepare", help="prepare an endpoint job for physical requests"
    )
    preparation.add_argument(
        "requests", type=Path, help="physical requests and reaction identities"
    )
    preparation.add_argument("--using", type=Path, required=True, help="model and physical states")
    preparation.add_argument("--out", type=Path, required=True, help="path to the new endpoint job")
    for name, producer in operations.PRODUCERS.items():
        if name == "prepare":
            continue
        command = commands.add_parser(name, help=producer.DESCRIPTION)
        command.add_argument("job", type=Path)
        command.add_argument("--out", type=Path, required=True)
        if name in operations.ENGINE_OPERATIONS:
            command.add_argument("--threads", type=int, default=1)
            command.add_argument("--memory", default="1 GiB")
            command.add_argument(
                "--timeout-s",
                type=float,
                help="per-job wall-clock limit in seconds "
                f"(default: {operations.DEFAULT_TIMEOUT_S:g})",
            )
    args = parser.parse_args(argv)
    try:
        if args.command == "prepare":
            return _prepare(args)
        resources = (
            {"threads": args.threads, "memory": args.memory}
            | ({"timeout_s": args.timeout_s} if args.timeout_s is not None else {})
            if args.command in operations.ENGINE_OPERATIONS
            else None
        )
        result = operations.run_file(args.command, args.job, args.out, resources)
        if args.command in {"levels", "thermal"} and "report" in result.artifacts:
            print(result.artifacts["report"])
        return _status(result)
    except (
        operations.CalculationProcessError,
        BackendError,
        OSError,
        ValueError,
        yaml.YAMLError,
    ) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


def _prepare(args: argparse.Namespace) -> int:
    output = args.out.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    requests, candidates = prepare.read_requests(yamlio.load(args.requests.read_bytes()))
    inputs = yamlio.load(args.using.read_bytes())
    with TemporaryDirectory(prefix=".reactgen-prepare-", dir=output.parent) as directory:
        result = resolve(
            "prepare", requests, inputs, Path(directory) / "result", candidates=candidates
        )
        if "job" in result.artifacts:
            publish_new_files(output.parent, {output.name: result.artifacts["job"].read_bytes()})
        else:
            return _status(result)
    print(output)
    return _status(result)


def _status(result: DataResult) -> int:
    pending = [item for item in result.attempts if item.status != "produced"]
    for reason in dict.fromkeys(item.reason for item in pending if item.reason):
        print(f"unavailable: {reason}", file=sys.stderr)
    return int(bool(pending))


if __name__ == "__main__":
    raise SystemExit(main())
