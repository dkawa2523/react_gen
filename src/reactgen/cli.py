"""Generate candidate chemistry and manage its local evidence."""

from __future__ import annotations

import argparse
import os
import re
import sys
import tempfile
from pathlib import Path

import yaml

from reactgen import adopt, derive, export, ingest, needs, yamlio
from reactgen.balance import imbalance
from reactgen.case import Case, RequestedReaction
from reactgen.evidence import EvidenceCatalog
from reactgen.output import require_empty_output
from reactgen.pathway import minimum_support_reactions, pathway_query
from reactgen.pipeline import analyze
from reactgen.presentation import analysis_overview, registered_records, saved_target_id
from reactgen.propositions import reaction_judgments, saved_reaction_judgments
from reactgen.reaction_selection import (
    VERDICTS,
    delivery_selection,
    reaction_scope_fields,
    scoped_reactions,
    selection_family,
    view_scope,
)
from reactgen.reaction_tables import (
    judgment_tables,
    reaction_table,
    state_judgment_stem,
    state_judgment_tables,
)
from reactgen.registry import Registry
from reactgen.selection import REACTION_QUANTITIES, SELECTABLE_QUANTITIES
from reactgen.text_output import needs_text, records_text
from reactgen.view_request import KINDS, filter_label, filter_reactions, view_request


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
        help="analysis configuration (case, exploration, assessments and initial evidence)",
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

    verify = commands.add_parser("check", help="check a run configuration or a curated Registry")
    subject = verify.add_mutually_exclusive_group(required=True)
    subject.add_argument("--registry", type=Path, help="check Registry structure")
    subject.add_argument("--config", type=Path, help="show effective run settings before execution")
    verify.add_argument(
        "--show-assessments",
        action="store_true",
        help="list the reaction verdicts available for delivery and their associated quantities",
    )
    verify.add_argument(
        "--show-sources",
        action="store_true",
        help="inspect scientific provider names in the configured initial evidence",
    )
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
        "--target", help="show work on minimum-depth paths to this state within the selection"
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

    view = commands.add_parser(
        "view", allow_abbrev=False, help="derive optional views from the saved canonical result"
    )
    view.add_argument("result", type=Path)
    view.add_argument(
        "--kind",
        choices=("csv", "families", "dnt", *KINDS),
        required=True,
    )
    view.add_argument("--out", type=Path, help="override the result directory's standard location")
    view.add_argument(
        "--judgment",
        help="saved judgment for a CSV, e.g. energy or conservation",
    )
    view.add_argument("--verdict", choices=VERDICTS, help="filter CSV rows of --judgment")
    _add_reaction_filters(view)
    view.add_argument("--format", choices=("svg", "png"), help="standalone figure format")
    view.add_argument("--start-state", help="track this supplied or supported state")
    view.add_argument("--via-state", help="require a conversion through this intermediate state")
    view.add_argument("--seed", action="append", default=[])
    view.add_argument("--target", default=None)
    view.add_argument(
        "--terminal-reaction", help="trace the selected saved producer reaction for --target"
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

    config = Config.load(args.config, out=args.out)
    try:
        result = run(config)
    except export.PartialOutputError as error:
        print(f"error: {error}", file=sys.stderr)
        if (config.output / "run.yaml").is_file():
            print(f'  rgen export "{config.output}" --out DIR')
        return 1
    except CalculationProcessError as error:
        print(f"calculation process error: {error}", file=sys.stderr)
        return 2
    print(f"Run: {result.report['status']}")
    print(f"Delivered reactions: {result.directory / 'delivered' / 'reactions.csv'}")
    print(f"Candidate selection and reasons: {result.directory / 'selection.csv'}")
    print(f"All candidate tables: {result.directory / 'candidates'}")
    for figure in result.report.get("figures", ()):
        if figure.get("kind") == "report" and figure.get("path"):
            print(f"Figures: {result.directory / figure['path']}")
    if not result.complete:
        print(f'  rgen needs "{result.directory}" --format text')
    print(f'  rgen export "{result.directory}" --out DIR')
    return 0 if result.complete else 1


def _analyze(args: argparse.Namespace) -> int:
    if bool(args.input) == bool(args.gases):
        raise ValueError("provide gas formulas or --input, exactly one")
    if args.input and args.supply:
        raise ValueError("put supplies in the input file when using --input")
    require_empty_output(args.out)
    paths = tuple(args.evidence)
    if args.input:
        from reactgen_workflow.config import load_analysis_inputs

        case, evidence = load_analysis_inputs(args.input)
        paths = tuple(dict.fromkeys((*evidence, *paths)))
    else:
        case = Case("analysis", tuple(args.gases), supplies=tuple(args.supply))
    catalog = EvidenceCatalog.load_paths(paths)
    result = analyze(case, catalog)
    try:
        document = export.write(args.out, result)
    except export.PartialOutputError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    except OSError as error:
        print(f"error: cannot save result: {error}", file=sys.stderr)
        return 2
    try:
        export.write_family_tables(args.out / "families", document)
    except OSError as error:
        print(f"result.yaml saved; collision-family tables incomplete: {error}", file=sys.stderr)
        return 1
    print("\n".join(analysis_overview(document)))
    if requested := document["input"].get("reactions"):
        print(f"Requested reactions: {len(requested)} (included in the saved assessments)")
        for row in requested[:3]:
            item = RequestedReaction(**row)
            print(f"  {item.candidate.id}  {item.equation} [{item.process}]")
    _print_result_locations(args.out)
    return 0 if result.candidates.complete else 1


def _print_result_locations(directory: Path) -> None:
    print("Results:")
    for name in export.PUBLIC_FILES:
        print(f"  {directory / name}")
    if (directory / export.REACTION_OBSERVABLES_FILE).is_file():
        print(f"  {directory / export.REACTION_OBSERVABLES_FILE}")
    if (directory / "judgments").is_dir():
        print(f"  {directory / 'judgments'}")
    print(f'  rgen view "{directory}" --kind report')
    print(f'  rgen needs "{directory}" --detail')


def _needs(args: argparse.Namespace) -> int:
    artifact = export.read_artifact(args.result)
    document, run_report = artifact.payload, artifact.run
    required = _required_verdicts(args.require)
    filters = _reaction_filters(args, required)
    filters.update(reaction_scope_fields(filters, "reaction filter"))
    selection = filter_label(filters)
    scope = needs.diagnostic_scope(document, args.scope)
    rows = filter_reactions(document, filters, scope) if selection else None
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
        run=run_report,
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
        "reachable": target in analysis["candidate"]["state_layers"],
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
    run_root = None
    if artifact.run is not None:
        run_root = args.result if args.result.is_dir() else args.result.parent
    if args.kind == "families":
        destination = args.out or (run_root or root) / "families"
        export.write_family_tables(destination, document)
        print(destination / "summary.csv")
        return 0
    if args.kind in KINDS:
        return _figure_view(args, run_root or root, document, artifact.sha256, required)
    if args.kind == "dnt":
        filters = _reaction_filters(args, required)
        options = filters | ({"scope": args.scope} if args.scope is not None else {})
        request = view_request(
            "dnt", options, document["input"], has_delivery="delivery" in document
        )
        (inputs, *tables), pairs = export.publish_dnt(
            document, request, root, run_root, out=args.out
        )
        print(f"{inputs} ({pairs} ion-neutral pairs)")
        for table in tables:
            print(table)
        return 0
    scope = view_scope(args.scope, has_delivery="delivery" in document)
    if scope == "delivered":
        root = (run_root or root) / "delivered"
    return _csv_view(args, root, required, document, scope, run_root)


def _figure_view(
    args: argparse.Namespace, root: Path, document: dict, source: str, required: dict
) -> int:
    from reactgen.views import view

    keys = (
        "scope",
        "format",
        "target",
        "start_state",
        "via_state",
        "terminal_reaction",
    )
    options = _reaction_filters(args, required) | {
        k: getattr(args, k) for k in keys if getattr(args, k) is not None
    }
    if args.seed:
        options["seeds"] = args.seed
    result = view(document, root, args.kind, source_hash=source, out=args.out, **options)
    if result.path:
        print(result.path)
    for key, reason in result.omissions.items():
        print(f"{key}: {reason}", file=sys.stderr)
    return 0


def _validate_view_options(args: argparse.Namespace) -> None:
    if args.kind == "families" and args.scope:
        raise ValueError(
            "the families report includes all candidates and any saved delivery decisions"
        )
    endpoints = (args.target, args.via_state, args.start_state, args.terminal_reaction)
    if args.kind not in KINDS and (args.seed or any(s is not None for s in endpoints)):
        raise ValueError("path options require a network, energy-profile or report")
    if args.format and args.kind not in KINDS:
        raise ValueError("--format applies to standalone figures")
    if args.judgment is not None and args.kind != "csv":
        raise ValueError("--judgment applies to csv views")
    if args.judgment is not None and not re.fullmatch(r"[a-z][a-z0-9_-]*", args.judgment):
        raise ValueError("--judgment must be a saved judgment key")
    if args.verdict and not args.judgment:
        raise ValueError("--verdict requires --kind csv and --judgment")
    if args.kind == "families" and any(
        (args.family, args.process, args.require, args.require_available, args.level_resolution)
    ):
        raise ValueError("families includes all collision families")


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


def _reaction_filters(args: argparse.Namespace, required: dict[str, str]) -> dict:
    filters: dict = {
        key: getattr(args, key) for key in ("family", "process") if getattr(args, key) is not None
    }
    if args.require_available:
        filters["require_available"] = args.require_available
    if required:
        filters["require"] = required
    if args.level_resolution is not None:
        filters["level_resolution"] = args.level_resolution
    return filters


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
    args: argparse.Namespace,
    root: Path,
    required: dict[str, str],
    document: dict,
    scope: str,
    run_root: Path | None,
) -> int:
    filters = _reaction_filters(args, required)
    filters.update(reaction_scope_fields(filters, "reaction filter"))
    reaction_filter = bool(filters)
    if not args.judgment and not reaction_filter:
        if scope == "candidates":
            destination = args.out or root
            if destination.resolve() != root.resolve() and any(
                (destination / name).exists() for name in ("result.yaml", "run.yaml")
            ):
                raise ValueError(f"candidate CSV output belongs to another result: {destination}")
            export.write_candidate_tables(destination, document)
            print(destination)
            return 0
        if run_root is not None and args.out is None:
            export.write_selection_tables(run_root, document)
            print(root / "reactions.csv")
            return 0
    if args.judgment:
        tables = _selected_judgment_tables(document, args, filters, scope)
    else:
        tables = {
            "reactions": reaction_table(
                document, reactions=filter_reactions(document, filters, scope)
            )
        }
    filtered = bool(reaction_filter or args.verdict)
    directory = (
        ("filtered" if scope == "delivered" else "selection")
        if filtered
        else ("judgments" if args.judgment else "")
    )
    destination = args.out or root / directory
    suffix = (".delivered" if scope == "delivered" and args.out else "") + (
        ".filtered" if filtered else ""
    )
    if args.family:
        suffix += f".{selection_family(args.family)}"
    files = {f"{name}{suffix}.csv": content for name, content in tables.items()}
    export.write_tables(destination, files)
    for name in files:
        print(destination / name)
    return 0


def _selected_judgment_tables(
    document: dict,
    args: argparse.Namespace,
    filters: dict,
    scope: str,
) -> dict[str, str]:
    rows = filter_reactions(document, filters, scope)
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
    include_states = scope == "candidates" and not filters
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
    if args.config is not None:
        return _check_config(
            args.config, show_assessments=args.show_assessments, show_sources=args.show_sources
        )
    if args.show_assessments or args.show_sources:
        raise ValueError("--show-assessments and --show-sources apply to --config")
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


def _check_config(path: Path, *, show_assessments: bool = False, show_sources: bool = False) -> int:
    from reactgen_workflow.config import Config

    config = Config.load(path)
    settings = config.analysis_settings()
    scope = settings["exploration"]
    scope.setdefault("families", "all applicable")
    scope.setdefault("processes", "all applicable")
    scope["limits"]["expand_unresolved_states"] = config.case.limits.expand_unresolved_states
    requirements = config.requirements
    selection = delivery_selection(config.selection, independent_only=config.case.independent_only)
    summary = {
        "configuration": str(config.path),
        "case": settings["case"],
        "exploration": scope,
        "always_checked": sorted(reaction_judgments(())),
        "assessments": settings["assessments"],
        **({"calculations": shared} if (shared := config.calculations.document()) else {}),
        "data": {
            "initial": [str(path) for path in config.evidence],
            **settings.get("data", {}),
            "operations": config.operation_plan(),
            **({"source_inventory": config.source_inventory()} if show_sources else {}),
            **({"persist": str(config.persist)} if config.persist else {}),
        },
        "delivery": {
            **selection,
            "quantities": {
                "per_state": list(requirements.states),
                "per_reaction": [
                    rule.document() if rule.family or rule.process else rule.quantity
                    for rule in requirements.reactions
                ],
                "targets": {name: requirements.named_target(name) for name in requirements.targets},
            },
        },
        "output": {"directory": str(config.output), "views": list(config.views)},
    }
    if show_assessments:
        from reactgen.propositions import reaction_verdict_options

        summary["reaction_verdict_options"] = {
            layer: [
                {"proposition": name, **({"quantity": quantity} if quantity else {})}
                for name, quantity in options.items()
            ]
            for layer, options in reaction_verdict_options(config.case.document()).items()
        }
    print(
        yamlio.dump(summary, sort_keys=False, allow_unicode=True, default_flow_style=None).rstrip()
    )
    return 0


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
    action = "would write" if args.dry_run else "wrote"
    print(f"  {action:11} {report.values} entries across {len(report.written)} subjects")
    if report.held:
        print(f"  kept        {report.held} existing entries")
    if report.unplaced:
        print(f"  no Registry record for {' '.join(report.unplaced)}")
    if args.dry_run:
        print("  dry run: nothing written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
