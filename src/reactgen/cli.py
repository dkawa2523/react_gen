"""Generate candidate chemistry and manage its local evidence."""

from __future__ import annotations

import argparse
import os
import re
import sys
import tempfile
from hashlib import sha256
from pathlib import Path

import yaml

from reactgen import adopt, derive, export, ingest, needs, yamlio
from reactgen.balance import imbalance
from reactgen.case import Case, RequestedReaction
from reactgen.data_requests import baseline_quantity_index
from reactgen.evidence import EvidenceCatalog
from reactgen.output import require_empty_output
from reactgen.pathway import minimum_support_reactions, pathway_query
from reactgen.pipeline import analyze
from reactgen.presentation import analysis_overview, registered_records, saved_target_id
from reactgen.propositions import saved_reaction_judgments
from reactgen.quantities import REACTION_QUANTITIES
from reactgen.reaction_selection import VERDICTS, scoped_reactions, selected_reactions, view_scope
from reactgen.reaction_tables import (
    judgment_tables,
    reaction_table,
    saved_collision_margins,
    state_judgment_stem,
    state_judgment_tables,
)
from reactgen.registry import Registry
from reactgen.selection import SELECTABLE_QUANTITIES
from reactgen.text_output import needs_text, records_text


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="rgen", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    workflow = commands.add_parser(
        "run", help="execute acquisition, calculation and output from one config"
    )
    workflow.add_argument("--config", type=Path, default=Path("config.yaml"))
    workflow.add_argument(
        "--out", type=Path, help="override config output directory (must be new or empty)"
    )
    workflow.set_defaults(run=_run_config)

    handoff = commands.add_parser(
        "export", help="package the selected model inputs from a saved run"
    )
    handoff.add_argument("run_directory", type=Path, metavar="RUN")
    handoff.add_argument("--out", type=Path, required=True, help="new or empty delivery directory")
    handoff.set_defaults(run=_export_delivery)

    build = commands.add_parser(
        "analyze", help="investigate candidate states, channels and numerical data"
    )
    build.add_argument("gases", nargs="*", help="neutral ground-state formulas")
    build.add_argument(
        "--supply", action="append", default=[], help="explicit gas-state supply, e.g. e or Ar+"
    )
    build.add_argument(
        "--input",
        type=Path,
        help="YAML for gases, conditions, and optional reaction scope and screening layers",
    )
    build.add_argument(
        "--evidence",
        type=Path,
        action="append",
        default=[],
        help="local Registry directory or snapshot/overlay file; repeatable",
    )
    build.add_argument("--out", type=Path, default=Path("result"))
    build.set_defaults(run=_analyze)

    verify = commands.add_parser("check", help="validate curated Registry structure")
    verify.add_argument("--registry", type=Path, required=True)
    verify.set_defaults(run=_check)

    backlog = commands.add_parser(
        "needs", help="summarize conclusions and next work from a saved result"
    )
    backlog.add_argument("result", type=Path)
    backlog.add_argument("--format", choices=("yaml", "text"), default="yaml")
    backlog.add_argument(
        "--detail", action="store_true", help="include every affected target and saved reason"
    )
    backlog.add_argument(
        "--data-missing", action="store_true", help="show unresolved results that need source data"
    )
    backlog.add_argument(
        "--target", help="show work on minimum-depth conditioned paths to this saved state"
    )
    _add_reaction_filters(backlog, needs_scope=True)
    backlog.set_defaults(run=_needs)

    inspect = commands.add_parser("records", help="inspect saved source records and numerical use")
    inspect.add_argument("result", type=Path)
    inspect.add_argument("--format", choices=("yaml", "text"), default="yaml")
    inspect.add_argument(
        "--target", required=True, help="saved state, reaction or calculation reference state ID"
    )
    inspect.add_argument(
        "--quantity",
        choices=sorted(SELECTABLE_QUANTITIES | REACTION_QUANTITIES),
    )
    inspect.add_argument(
        "--detail", action="store_true", help="include complete declarations and evaluation detail"
    )
    inspect.set_defaults(run=_records)

    view = commands.add_parser("view", help="derive optional views from the saved canonical result")
    view.add_argument("result", type=Path)
    view.add_argument(
        "--kind",
        choices=("csv", "energy", "judgment", "reaction", "pathway", "network", "matrix", "dnt"),
        required=True,
    )
    view.add_argument("--out", type=Path, help="override the result directory's standard location")
    view.add_argument(
        "--judgment",
        help="saved judgment for a CSV or verdict graph, e.g. energy or conservation",
    )
    view.add_argument("--verdict", choices=VERDICTS, help="filter CSV rows of --judgment")
    _add_reaction_filters(view)
    view.add_argument("--reaction", help="saved reaction ID for a single reaction diagram")
    view.add_argument("--seed", action="append", default=[])
    view.add_argument("--target", default=None)
    view.add_argument("--via", help="trace the selected saved producer reaction for --target")
    view.add_argument(
        "--checked", action="store_true", help="show paths supported by saved necessary checks"
    )
    view.set_defaults(run=_view)

    absorb = commands.add_parser(
        "ingest",
        help="match a local data snapshot onto canonical candidate identities",
    )
    absorb.add_argument("snapshot", type=Path)
    absorb.add_argument("--result", type=Path, required=True)
    absorb.add_argument(
        "--out", type=Path, required=True, help="new or existing matching case directory"
    )
    absorb.set_defaults(run=_ingest)

    infer = commands.add_parser(
        "derive",
        help="derive nominal masses and resolved-level formation enthalpies in an overlay",
    )
    infer.add_argument("--registry", type=Path, required=True)
    infer.add_argument("--out", type=Path, required=True)
    infer.set_defaults(run=_derive)

    settle = commands.add_parser(
        "adopt",
        help="save overlay or snapshot records in an existing Registry, preserving qualifications",
    )
    settle.add_argument("overlay", type=Path, help="overlay or identified scientific snapshot")
    settle.add_argument("--registry", type=Path, required=True)
    settle.add_argument("--dry-run", action="store_true")
    settle.set_defaults(run=_adopt)

    args = parser.parse_args(argv)
    try:
        return int(args.run(args))
    except (OSError, TypeError, ValueError, yaml.YAMLError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


def _export_delivery(args: argparse.Namespace) -> int:
    from reactgen.delivery import write_delivery

    package = write_delivery(args.run_directory, args.out)
    status = package["source_run"]["status"]
    print(f"{args.out / 'delivery.yaml'} (source run {status})")
    return 0 if status == "complete" else 1


def _run_config(args: argparse.Namespace) -> int:
    from reactgen_workflow.config import Config
    from reactgen_workflow.runner import CalculationProcessError, run

    try:
        result = run(Config.load(args.config, out=args.out))
    except export.PartialOutputError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    except CalculationProcessError as error:
        print(f"calculation process error: {error}", file=sys.stderr)
        return 2
    print(f"Run: {result.report['status']}")
    print(f"Report: {result.directory / 'run.yaml'}")
    print(f"Canonical result: {result.directory / 'result' / 'result.yaml'}")
    print(f'  rgen view "{result.directory}" --kind csv')
    print(f'  rgen needs "{result.directory}" --detail')
    print(f'  rgen export "{result.directory}" --out DIR')
    return 0 if result.complete else 1


def _analyze(args: argparse.Namespace) -> int:
    if bool(args.input) == bool(args.gases):
        raise ValueError("provide gas formulas or --input, exactly one")
    if args.input and args.supply:
        raise ValueError("put supplies in the input file when using --input")
    require_empty_output(args.out)
    case = (
        Case.load(args.input)
        if args.input
        else Case("analysis", tuple(args.gases), supplies=tuple(args.supply))
    )
    catalog = EvidenceCatalog.load_paths(tuple(args.evidence))
    result = analyze(case, catalog)
    try:
        document = export.write(args.out, result)
    except export.PartialOutputError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    except OSError as error:
        print(f"error: cannot save result: {error}", file=sys.stderr)
        return 2
    print("\n".join(analysis_overview(document)))
    if requested := document["input"].get("reactions"):
        print(f"Requested reactions: {len(requested)} (included in the saved assessments)")
        for row in requested[:3]:
            item = RequestedReaction(**row)
            print(f"  {item.candidate.id}  {item.equation} [{item.process}]")
    _print_result_locations(args.out, document)
    return 0 if result.candidates.complete else 1


def _print_result_locations(directory: Path, document: dict) -> None:
    print("Results:")
    for name in export.PUBLIC_FILES:
        print(f"  {directory / name}")
    if export.REACTION_OBSERVABLES_FILE in document["helper_views"]:
        print(f"  {directory / export.REACTION_OBSERVABLES_FILE}")
    if any(name.startswith("judgments/") for name in document["helper_views"]):
        print(f"  {directory / 'judgments'}")
    print("Optional graphs and source inspection:")
    print(f'  rgen view "{directory}" --kind pathway --target STATE_ID')
    if "energy" in document["summary"]["judgments"]["reactions"]:
        print(f'  rgen view "{directory}" --kind judgment --judgment energy')
    quantities = baseline_quantity_index(
        document["quantity_results"], document["input"]["conditions"]
    )
    if any(saved_collision_margins(quantities.get(row["id"], {})) for row in document["reactions"]):
        print(f'  rgen view "{directory}" --kind energy')
    print(f'  rgen needs "{directory}" --detail')


def _needs(args: argparse.Namespace) -> int:
    artifact = export.read_artifact(args.result)
    document, run_report = artifact.payload, artifact.run
    required = _required_verdicts(args.require)
    selection = _reaction_selection_label(args, required)
    scope = needs.diagnostic_scope(document, args.scope)
    rows = _selected_view_reactions(document, args, required, scope) if selection else None
    target_scope = None
    if args.target is not None:
        if scope != "candidates" and rows is None:
            rows = scoped_reactions(document, scope)
        target_scope, rows = _needs_target(document, args.target, rows)
    report = needs.build(
        document,
        detail=args.detail,
        data_missing_only=args.data_missing,
        reactions=rows,
        scope=scope,
        preparation=run_report.get("preparation", []) if run_report is not None else None,
    )
    if selection:
        report["selection_scope"]["conditions"] = selection
    if target_scope is not None:
        report["selection_scope"]["target_pathway"] = target_scope
    if args.format == "text":
        print(needs_text(report))
    else:
        yaml.safe_dump(report, sys.stdout, sort_keys=False, allow_unicode=True)
    return 0


def _needs_target(document: dict, written: str, rows: list[dict] | None) -> tuple[dict, list[dict]]:
    target = saved_target_id(document, written)
    states = document["states"]
    if not any(state["id"] == target for state in states):
        raise ValueError(f"unknown pathway target state: {target}")
    reactions = document["reactions"] if rows is None else rows
    analysis = pathway_query(document, rows)
    support = minimum_support_reactions(reactions, analysis, target)
    return {
        "state": target,
        "reachable": target in analysis["conditioned"]["state_layers"],
        "minimum_support_reactions": len(support),
    }, [row for row in reactions if row["id"] in support]


def _records(args: argparse.Namespace) -> int:
    report = registered_records(
        export.read(args.result), args.target, args.quantity, detail=args.detail
    )
    if args.format == "text":
        print(records_text(report, detail=args.detail))
    else:
        yaml.safe_dump(report, sys.stdout, sort_keys=False, allow_unicode=True)
    return 0


def _view(args: argparse.Namespace) -> int:
    _validate_view_options(args)
    artifact = export.read_artifact(args.result)
    root, document = artifact.path.parent, artifact.payload
    required = _required_verdicts(args.require)
    scope = view_scope(document, args.scope)
    if args.kind == "csv":
        return _csv_view(args, root, required, document, scope)
    selection = _reaction_selection_label(args, required)
    rows = _selected_view_reactions(document, args, required, scope) if selection else None
    if args.kind == "dnt":
        return _dnt_view(document, rows, scope, selection, root, args.out)

    from reactgen.views import plot, view

    destination = args.out or root / "graphs"
    scoped_label = ", ".join(
        filter(None, ("scope=delivered" if scope == "delivered" else "", selection))
    )
    if args.kind in {"energy", "judgment", "reaction"}:
        paths = plot(
            document,
            destination,
            args.kind,
            scoped_reactions(document, scope, rows),
            judgment=args.judgment,
            reaction_id=args.reaction,
            selection=scoped_label,
        )
        for path in paths:
            print(path)
        if not paths:
            print("No saved numerical collision margins in the selected reactions.")
            if "energy" in document["summary"]["judgments"]["reactions"]:
                print(f'  rgen view "{args.result}" --kind csv --judgment energy')
        return 0
    filename = _graph_filename(args, scoped_label)
    if args.kind == "matrix" and scope == "delivered" and args.out is None:
        destination = destination / "delivered"
    path = view(
        document,
        destination,
        args.kind,
        seeds=tuple(args.seed),
        target=args.target,
        checked=args.checked,
        via=args.via,
        filename=filename,
        reactions=rows,
        selection=selection,
        scope=scope,
    )
    if args.kind == "matrix" and path.suffix == ".html":
        print(f"Split matrix: open {path} to view every reaction panel")
    else:
        print(path)
    return 0


def _dnt_view(
    document: dict,
    rows: list[dict] | None,
    scope: str,
    selection: str,
    root: Path,
    out: Path | None,
) -> int:
    base = root / "selection/delivered" if scope == "delivered" else root
    if selection:
        base /= "filtered" if scope == "delivered" else "selection"
    destination = out or base / "dnt"
    (inputs, *tables), pairs = export.write_dnt(
        destination,
        document,
        reactions=rows,
        selection=selection,
        scope=scope,
    )
    print(f"{inputs} ({pairs} ion-neutral pairs)")
    for table in tables:
        print(table)
    return 0


def _validate_view_options(args: argparse.Namespace) -> None:
    if (args.seed or args.target or args.checked or args.via) and args.kind not in {
        "pathway",
        "network",
    }:
        raise ValueError("--seed, --target, --checked and --via apply to pathway/network views")
    if args.judgment and args.kind not in {"csv", "judgment"}:
        raise ValueError("--judgment applies to csv/judgment views")
    if args.judgment and not re.fullmatch(r"[a-z][a-z0-9_-]*", args.judgment):
        raise ValueError("--judgment must be a saved judgment key")
    if args.verdict and (args.kind != "csv" or not args.judgment):
        raise ValueError("--verdict requires --kind csv and --judgment")
    if (
        args.family
        or args.process
        or args.require
        or args.require_available
        or args.level_resolution
    ) and args.kind not in {
        "csv",
        "energy",
        "judgment",
        "pathway",
        "network",
        "dnt",
    }:
        raise ValueError(
            "reaction selection applies to csv/energy/judgment/pathway/network/dnt views"
        )
    if (args.kind == "reaction") != bool(args.reaction):
        raise ValueError("--kind reaction requires --reaction, which applies only to that view")
    if args.kind == "judgment" and not args.judgment:
        raise ValueError("--kind judgment requires --judgment")


def _add_reaction_filters(parser: argparse.ArgumentParser, *, needs_scope: bool = False) -> None:
    parser.add_argument(
        "--scope",
        choices=("requested", "delivered", "candidates")
        if needs_scope
        else ("delivered", "candidates"),
        help=(
            "saved reaction set (default: requested on run results, otherwise candidates)"
            if needs_scope
            else "saved reaction set (default: delivered on run results, otherwise candidates)"
        ),
    )
    parser.add_argument("--family", help="retain reactions in this exact collision family")
    parser.add_argument(
        "--process", help="retain a declared process or verified level-transition class"
    )
    parser.add_argument(
        "--require",
        action="append",
        default=[],
        metavar="PROPOSITION=VERDICT",
        help="retain reactions matching every named scientific proposition in the saved result",
    )
    parser.add_argument(
        "--require-available",
        action="append",
        default=[],
        metavar="QUANTITY",
        help="retain reactions with an available quantity at the saved Case conditions",
    )
    parser.add_argument(
        "--level-resolution",
        choices=("group", "resolved"),
        help="choose a representation when a saved group channel overlaps resolved members",
    )


def _selected_view_reactions(
    document: dict,
    args: argparse.Namespace,
    required: dict[str, str],
    scope: str,
) -> list[dict]:
    return selected_reactions(
        document,
        scope=scope,
        family=args.family,
        process=args.process,
        verdicts=required,
        available=args.require_available,
        level_resolution=args.level_resolution,
    )


def _required_verdicts(expressions: list[str]) -> dict[str, str]:
    verdicts: dict[str, str] = {}
    for expression in expressions:
        name, _, verdict = expression.partition("=")
        if not name or verdict not in VERDICTS:
            raise ValueError(f"invalid --require {expression!r}; expected PROPOSITION=VERDICT")
        if name in verdicts and verdicts[name] != verdict:
            raise ValueError(f"conflicting --require verdicts for {name}")
        verdicts[name] = verdict
    return verdicts


def _csv_view(
    args: argparse.Namespace, root: Path, required: dict[str, str], document: dict, scope: str
) -> int:
    reaction_filter = bool(_reaction_selection_label(args, required))
    if scope == "candidates" and not args.judgment and not reaction_filter:
        export.rebuild_views(document, args.out or root)
        print(args.out or root)
        return 0
    if args.judgment:
        tables = _selected_judgment_tables(document, args, required, reaction_filter, scope)
    else:
        tables = {
            "reactions": reaction_table(
                document, reactions=_selected_view_reactions(document, args, required, scope)
            )
        }
    filtered = bool(reaction_filter or args.verdict)
    directory = (
        "selection/delivered"
        if scope == "delivered"
        else ("selection" if filtered else "judgments")
    )
    destination = args.out or root / directory
    suffix = (".delivered" if scope == "delivered" else "") + (".filtered" if filtered else "")
    files = {f"{name}{suffix}.csv": content for name, content in tables.items()}
    export.write_tables(destination, files)
    for name in files:
        print(destination / name)
    return 0


def _selected_judgment_tables(
    document: dict,
    args: argparse.Namespace,
    required: dict[str, str],
    reaction_filter: bool,
    scope: str,
) -> dict[str, str]:
    rows = _selected_view_reactions(document, args, required, scope)
    if args.verdict:
        # --judgment selects a presentation group; --require names a scientific
        # proposition. Filtering one group must not turn its name into a claim.
        rows = [
            row
            for row in rows
            if row["assessments"].get(args.judgment, {}).get("verdict") == args.verdict
        ]
    tables = judgment_tables(
        document,
        judgment=args.judgment,
        reactions=rows,
    )
    include_states = scope == "candidates" and not reaction_filter
    if include_states:
        tables.update(
            {
                state_judgment_stem(key): content
                for key, content in state_judgment_tables(
                    document, judgment=args.judgment, verdict=args.verdict
                ).items()
            }
        )
    if not tables:
        available = saved_reaction_judgments(document)
        if include_states:
            available.update(document["summary"]["judgments"]["states"])
        raise ValueError(
            f"judgment {args.judgment!r} is not saved; available judgments: "
            f"{', '.join(sorted(available)) or 'none'}"
        )
    return tables


def _reaction_selection_label(args: argparse.Namespace, required: dict[str, str]) -> str:
    return ", ".join(
        ([f"family={args.family}"] if args.family else [])
        + ([f"process={args.process}"] if args.process else [])
        + [f"{name}={verdict}" for name, verdict in sorted(required.items())]
        + [f"{name} available" for name in sorted(set(args.require_available))]
        + ([f"level_resolution={args.level_resolution}"] if args.level_resolution else [])
    )


def _graph_filename(args: argparse.Namespace, selection: str) -> str | None:
    if args.kind == "matrix" or (not selection and (args.kind == "network" or args.out)):
        return None
    if not (args.target or args.seed or args.checked or args.via or selection):
        return None
    name = re.sub(r"[^A-Za-z0-9_-]+", "-", args.target or "default").strip("-")[:48]
    query = (args.target, tuple(sorted(set(args.seed))), args.checked, args.via)
    digest = sha256(repr((*query, selection) if selection else query).encode()).hexdigest()[:10]
    extension = "html" if args.kind == "network" else "png"
    return f"{args.kind}-{name or 'state'}-{digest}.{extension}"


def _ingest(args: argparse.Namespace) -> int:
    report = ingest.ingest(args.snapshot, args.result, args.out)
    print(
        f"  matched     {report.accepted} -> {args.out / ingest.OVERLAY_NAME}"
        " (matching does not approve evidence)"
    )
    print(
        f"  review      {len(report.review)} in this import; {report.pending_total} pending total"
        f" -> {args.out / ingest.REVIEW_NAME}"
    )
    for item in report.review[:10]:
        print(f"    {item['reason']:18} {item['wrote']}")
    return 0


def _check(args: argparse.Namespace) -> int:
    registry = Registry.load(args.registry)
    issues = []
    for reaction in (reaction for channels in registry.channels.values() for reaction in channels):
        if reason := imbalance(reaction, registry.species):
            issues.append((reaction.id, reason))
    for reaction_id, reason in issues:
        print(f"  fail  {reaction_id}  {reason}")
    print(
        f"{len(registry.species)} species, "
        f"{sum(len(group) for group in registry.channels.values())} reactions, "
        f"{len(issues)} structural failures"
    )
    return 1 if issues else 0


def _derive(args: argparse.Namespace) -> int:
    registry = Registry.load(args.registry)
    filled = derive.overlay(registry)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    content = yamlio.dump(filled, sort_keys=True, allow_unicode=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=args.out.parent,
            prefix=f".{args.out.name}.",
            suffix=".tmp",
            delete=False,
        ) as stream:
            temporary = Path(stream.name)
            stream.write(content)
        EvidenceCatalog.load_paths((temporary,))
        os.replace(temporary, args.out)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    values = sum(
        len(record["properties"])
        for records in filled["state_records"].values()
        for record in records
    )
    print(f"  derived     {values} property values across {len(filled['state_records'])} states")
    print(f"  overlay     {args.out}")
    print(
        "  scope       mass and resolved-level formation enthalpy; "
        "missing prerequisites remain unresolved"
    )
    return 0


def _adopt(args: argparse.Namespace) -> int:
    report = adopt.adopt(args.overlay, args.registry, args.dry_run)
    for species_id, names in sorted(report.written.items()):
        print(f"  {species_id:14} {' '.join(names)}")
    print(f"  wrote       {report.values} entries across {len(report.written)} subjects")
    if report.held:
        print(f"  kept        {report.held} existing entries")
    if report.unplaced:
        print(f"  no Registry record for {' '.join(report.unplaced)}")
    if args.dry_run:
        print("  dry run: nothing written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
