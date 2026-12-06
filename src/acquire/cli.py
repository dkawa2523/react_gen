"""Import source data into snapshots for analysis or review.

    python -m acquire.cli chemkin thermo.dat --out work/thermo
    python -m acquire.cli pubchem result.yaml --out external_data/identity

Use snapshots in data.initial for analysis. To match them against saved
candidates, run rgen ingest SNAPSHOT --result RESULT --out REVIEW.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import yaml

from acquire.sources import DEFAULT_CATALOG, lookup_sources, source_catalog


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="acquire", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    thermo_file = commands.add_parser("chemkin", help="convert a CHEMKIN NASA7 thermo file")
    thermo_file.add_argument("file", type=Path)
    thermo_file.add_argument("--out", type=Path, required=True)
    thermo_file.add_argument(
        "--standard-pressure-pa",
        dest="standard_pressure_Pa",
        type=float,
        help="source standard pressure",
    )
    thermo_file.add_argument("--citation", default="CHEMKIN thermodynamic data, cite the source")

    grab = commands.add_parser("fetch", help="download the file a catalog source names")
    grab.add_argument("source", help="source ID from the acquisition catalog")
    grab.add_argument("--catalog", type=Path, default=DEFAULT_CATALOG)
    grab.add_argument("--out", type=Path, required=True)

    sources = commands.add_parser(
        "sources", help="show local source capabilities and access routes"
    )
    sources.add_argument("--catalog", type=Path, default=DEFAULT_CATALOG)
    sources.add_argument(
        "--for",
        dest="lookup",
        nargs=2,
        metavar=("STATE", "QUANTITY"),
        help="list run adapters for this state and quantity using default lookup inputs",
    )

    table = commands.add_parser("atoms", help="read atomic IE and EA from `mendeleev`")
    table.add_argument("species", nargs="+", help="element symbols")
    table.add_argument("--out", type=Path, required=True)

    levels = commands.add_parser("asd", help="read atomic excitation levels from NIST ASD")
    levels.add_argument("species", nargs="+", help="element symbols or atomic cations")
    levels.add_argument("--out", type=Path, required=True)
    level_scope = levels.add_mutually_exclusive_group()
    level_scope.add_argument(
        "--resolved-below",
        type=float,
        metavar="EV",
        help="also import resolved absolute levels up to this energy for each spectrum",
    )
    level_scope.add_argument(
        "--assign",
        nargs=2,
        action="append",
        metavar=("STATE", "LEVEL_ID"),
        help="stage an ASD Level ID for an exact atomic electronic state without nominating it",
    )

    spectrum = commands.add_parser("exomol", help="import selected local ExoMol diatomic levels")
    spectrum.add_argument("definition", type=Path, help="official .def.json file")
    spectrum.add_argument("states", type=Path, help="matching .states or .states.bz2 file")
    spectrum.add_argument("--ground", required=True, help="explicit isotopic gas ground state")
    spectrum.add_argument("--ground-row", required=True, type=int, help="reference level ID")
    spectrum.add_argument("--rows", required=True, type=int, nargs="+", help="selected excited IDs")
    spectrum.add_argument("--out", type=Path, required=True)

    bulk = commands.add_parser(
        "chemicals", help="read transport and thermodynamic properties from `chemicals`"
    )
    bulk.add_argument("species", type=Path, help="YAML list of species names")
    bulk.add_argument("--out", type=Path, required=True)

    polar = commands.add_parser(
        "cccbdb", help="read experimental polarizability from the NIST CCCBDB list page"
    )
    polar.add_argument("species", type=Path, help="YAML list of species names")
    polar.add_argument("--out", type=Path, required=True)
    polar.add_argument("--page", type=Path, help="a saved copy of the page, instead of fetching")

    book = commands.add_parser("webbook", help="read Hf and IE/EA from one identified NIST page")
    book.add_argument("species", type=Path, help="species list with explicit CAS/WebBook query IDs")
    book.add_argument("--out", type=Path, required=True)
    book.add_argument("--page", type=Path, help="saved HTML for a single requested species")

    fit = commands.add_parser(
        "nasa", help="import NASA7 thermodynamic polynomials from an explicit YAML source"
    )
    fit.add_argument(
        "species",
        type=Path,
        help="YAML list of target IDs or declarations with id, or a current result.yaml",
    )
    fit.add_argument("--file", type=Path, required=True, help="local NASA YAML original")
    fit.add_argument(
        "--source-phase",
        choices=("gas", "liquid", "solid"),
        help="phase of source fits if undeclared",
    )
    fit.add_argument(
        "--standard-pressure-pa",
        dest="standard_pressure_Pa",
        type=float,
        help="source standard pressure if undeclared",
    )
    fit.add_argument("--citation", default="NASA thermodynamic YAML; cite the compilation")
    fit.add_argument("--out", type=Path, required=True)

    identity = commands.add_parser("pubchem", help="fetch species identity from PubChem")
    identity.add_argument("species", type=Path, help="YAML species list or a current result.yaml")
    identity.add_argument("--out", type=Path, required=True)

    args = parser.parse_args(argv)
    try:
        if args.command == "sources":
            catalog = source_catalog(args.catalog)
            if args.lookup:
                catalog = lookup_sources(catalog, *args.lookup)
            print(yaml.safe_dump(catalog, sort_keys=False, allow_unicode=True).rstrip())
            return 0
        if args.command == "fetch":
            from acquire.download import fetch_file

            receipt = fetch_file(args.source, args.catalog, args.out)
            print(args.out / "acquisition.yaml")
            if "file" in receipt:
                print(args.out / receipt["file"])
                return 0
            print(f"{receipt['status']}: {receipt['reason']}", file=sys.stderr)
            return 1
        from acquire import operation

        inputs = {
            name: value
            for name, value in vars(args).items()
            if name not in {"command", "out"} and value is not None
        }
        result = operation.run(args.command, inputs, args.out)
        for attempt in result.attempts:
            print(
                f"  {attempt.status}: {attempt.request.target} / {attempt.request.quantity}"
                + (f": {attempt.reason}" if attempt.reason else "")
            )
        for name, path in result.artifacts.items():
            print(f"  {name:12} {path}")
        return (
            0
            if any(attempt.status == "produced" for attempt in result.attempts)
            and not any(attempt.status == "failed" for attempt in result.attempts)
            else 1
        )
    except (OSError, TypeError, ValueError, yaml.YAMLError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
