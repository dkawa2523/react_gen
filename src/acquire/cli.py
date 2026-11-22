"""Convert acquired data into snapshots `rgen ingest` can read.

    python -m acquire.cli lxcat export.txt --out work/ar
    python -m acquire.cli umist rate22.rates --out work/umist
    python -m acquire.cli pubchem result.yaml --out external_data/identity

The output of either is fed to `rgen ingest --result result`, which matches it
onto canonical candidates and queues whatever is ambiguous.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import yaml

from acquire import download, operation
from acquire.sources import source_catalog
from reactgen import yamlio


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="acquire", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    convert = commands.add_parser("lxcat", help="convert an LXCat export into a snapshot")
    convert.add_argument("file", type=Path)
    convert.add_argument("--out", type=Path, required=True)
    convert.add_argument("--citation", default="LXCat export, cite the contributing database")
    convert.set_defaults(run="lxcat")

    thermo_file = commands.add_parser("chemkin", help="convert a CHEMKIN NASA7 thermo file")
    thermo_file.add_argument("file", type=Path)
    thermo_file.add_argument("--out", type=Path, required=True)
    thermo_file.add_argument("--citation", default="CHEMKIN thermodynamic data, cite the source")
    thermo_file.set_defaults(run="chemkin")

    grab = commands.add_parser("fetch", help="download the file a catalog source names")
    grab.add_argument("source", help="source id in external_data/source_catalog.yaml")
    grab.add_argument("--catalog", type=Path, default=Path("external_data/source_catalog.yaml"))
    grab.add_argument("--out", type=Path, required=True)
    grab.set_defaults(run="fetch")

    sources = commands.add_parser(
        "sources", help="show local source capabilities and access routes"
    )
    sources.add_argument("--catalog", type=Path, default=Path("external_data/source_catalog.yaml"))
    sources.set_defaults(run="sources")

    rates = commands.add_parser("umist", help="convert a UMIST RATE release into a snapshot")
    rates.add_argument("file", type=Path)
    rates.add_argument("--out", type=Path, required=True)
    rates.add_argument("--citation", default="UMIST RATE release, cite the version")
    rates.add_argument(
        "--format-version",
        choices=("RATE12", "RATE22"),
        help="declare the fit layout when automatic detection is ambiguous",
    )
    rates.set_defaults(run="umist")

    table = commands.add_parser("atoms", help="read atomic IE and EA from `mendeleev`")
    table.add_argument("symbols", nargs="+", help="element symbols")
    table.add_argument("--out", type=Path, required=True)
    table.set_defaults(run="atoms")

    levels = commands.add_parser("asd", help="read atomic excitation levels from NIST ASD")
    levels.add_argument("symbols", nargs="+", help="element symbols or atomic cations")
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
    levels.set_defaults(run="asd")

    spectrum = commands.add_parser("exomol", help="import selected local ExoMol diatomic levels")
    spectrum.add_argument("definition", type=Path, help="official .def.json file")
    spectrum.add_argument("states", type=Path, help="matching .states or .states.bz2 file")
    spectrum.add_argument("--ground", required=True, help="explicit isotopic gas ground state")
    spectrum.add_argument("--ground-row", required=True, type=int, help="reference level ID")
    spectrum.add_argument("--rows", required=True, type=int, nargs="+", help="selected excited IDs")
    spectrum.add_argument("--out", type=Path, required=True)
    spectrum.set_defaults(run="exomol")

    vibrate = commands.add_parser(
        "vibration", help="fit an effective vibrational quantum from heat capacity"
    )
    vibrate.add_argument("species", type=Path, help="YAML list of species names")
    vibrate.add_argument("--out", type=Path, required=True)
    vibrate.set_defaults(run="vibration")

    gas = commands.add_parser("idealgas", help="read ideal-gas enthalpy h(T) from `pyromat`")
    gas.add_argument("species", type=Path, help="YAML list of species")
    gas.add_argument("--out", type=Path, required=True)
    gas.set_defaults(run="ideal_gas")

    bulk = commands.add_parser(
        "molecular", help="read dipole moment and Lennard-Jones size from `chemicals`"
    )
    bulk.add_argument("species", type=Path, help="YAML list of species names")
    bulk.add_argument("--out", type=Path, required=True)
    bulk.set_defaults(run="molecular")

    polar = commands.add_parser(
        "cccbdb", help="read experimental polarizability from the NIST CCCBDB list page"
    )
    polar.add_argument("species", type=Path, help="YAML list of species names")
    polar.add_argument("--out", type=Path, required=True)
    polar.add_argument("--page", type=Path, help="a saved copy of the page, instead of fetching")
    polar.set_defaults(run="cccbdb")

    book = commands.add_parser("webbook", help="read Hf and IE/EA from one identified NIST page")
    book.add_argument("species", type=Path, help="species list with explicit CAS/WebBook query IDs")
    book.add_argument("--out", type=Path, required=True)
    book.add_argument("--page", type=Path, help="saved HTML for a single requested species")
    book.set_defaults(run="webbook")

    collision = commands.add_parser("collisiondb", help="convert a CollisionDB downloaded table")
    collision.add_argument("file", type=Path)
    collision.add_argument("--out", type=Path, required=True)
    collision.add_argument(
        "--reaction", help="explicit canonical mapping of the stateful source reaction"
    )
    collision.add_argument(
        "--type", help="canonical process; omitted declarations are queued for review"
    )
    collision.add_argument(
        "--independent-variable", choices=("electron_energy", "collision_energy", "ion_energy")
    )
    collision.add_argument(
        "--observable",
        choices=("reaction", "elastic", "momentum_transfer", "effective_momentum_transfer"),
    )
    collision.add_argument(
        "--channel-scope",
        choices=("product_resolved", "total", "total_process", "unknown"),
        default="unknown",
    )
    collision.set_defaults(run="collisiondb")

    guess = commands.add_parser(
        "additivity",
        help="estimate polarizability for species no compilation holds (marked estimated)",
    )
    guess.add_argument("species", type=Path, help="an analysis result's result.yaml")
    guess.add_argument("--out", type=Path, required=True)
    guess.add_argument("--page", type=Path, help="a saved CCCBDB list page, instead of fetching")
    guess.set_defaults(run="additivity")

    fit = commands.add_parser(
        "nasa", help="read NASA thermodynamic polynomials from `cantera` bundled data"
    )
    fit.add_argument(
        "species",
        type=Path,
        help="an analysis result's result.yaml, or any list with composition and charge",
    )
    fit.add_argument("--out", type=Path, required=True)
    fit.set_defaults(run="nasa")

    heat = commands.add_parser("thermo", help="read formation enthalpy from `chemicals`")
    heat.add_argument("species", type=Path, help="YAML list of species names")
    heat.add_argument("--out", type=Path, required=True)
    heat.set_defaults(run="thermo")

    identity = commands.add_parser("pubchem", help="fetch species identity from PubChem")
    identity.add_argument("species", type=Path, help="YAML list of species names, or a file of ids")
    identity.add_argument("--out", type=Path, required=True)
    identity.set_defaults(run="pubchem")

    args = parser.parse_args(argv)
    try:
        if args.command == "sources":
            print(
                yaml.safe_dump(
                    source_catalog(args.catalog), sort_keys=False, allow_unicode=True
                ).rstrip()
            )
            return 0
        if args.command == "fetch":
            result = download.fetch_file(args.source, args.catalog, args.out)
        else:
            inputs = {
                name: value
                for name, value in vars(args).items()
                if name not in {"command", "run", "out"} and value is not None
            }
            result = operation.run(args.run, inputs, args.out)
        report = yamlio.load(result.artifacts["attempts"].read_text(encoding="utf-8"))
        for message in report.get("messages", ()):
            print(f"  {message}")
        for attempt in result.attempts:
            print(
                f"  {attempt.status}: {attempt.target} / {attempt.quantity}"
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
