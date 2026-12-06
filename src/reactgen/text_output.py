"""Short text projections of the same saved reports used by YAML output."""

from __future__ import annotations

from reactgen.presentation import exploration_status_text
from reactgen.selection import STATE_QUANTITIES


def needs_text(report: dict) -> str:
    summary = report["summary"]
    lines = [exploration_status_text(report["generation"], report["input"]["limits"])]
    lines.extend(_run_lines(report.get("run", {}), detail="details" in report))
    if delivery := report.get("delivery"):
        lines.extend(_delivery_lines(delivery, detail="details" in report))
    lines.append(
        f"Needs: {summary['findings']} findings; {summary['known_prerequisites']} next actions."
    )
    lines.extend(_scope_lines(report["selection_scope"]))
    for task in report["work"]:
        examples = ", ".join(task["target_examples"])
        lines.append(
            f"- {task['responsibility']}: {task['quantity']} "
            f"({task['target_tasks']} targets; {examples})"
        )
    if any(
        task["responsibility"] == "source_information" and task["quantity"] in STATE_QUANTITIES
        for task in report["work"]
    ):
        lines.append("State data sources: acquire sources --for STATE QUANTITY")
    for finding in report["needs"]:
        targets = ", ".join(finding["target_examples"])
        status = finding.get("label", finding["status"])
        lines.append(f"  {finding['judgment']}: {status}: {targets}")
        if finding["reason_examples"]:
            lines.append(f"    {finding['reason_examples'][0]['reason']}")
    for task in report.get("work_details", ()):
        lines.append(f"  {task['target']}: {task['quantity']}")
        lines.extend(f"    {reason}" for reason in task["reasons"])
    preparation = report.get("run", {}).get("preparation", ())
    if preparation:
        lines.append(
            "Run preparation: operation diagnostics (separate from scientific data needs)."
        )
        for provider in preparation:
            context = ", ".join(
                str(provider[key]) for key in ("layer", "route", "when") if key in provider
            )
            lines.append(f"- {provider['id']}: {provider['operation']} ({context})")
            for attempt in provider["attempts"]:
                request = attempt["request"]
                lines.append(f"  {request['target']}: {request['quantity']}: {attempt['status']}")
                lines.extend(
                    f"    {field}: {request[field]}"
                    for field in ("definition", "related_state", "conditions", "reference")
                    if request.get(field)
                )
                lines.append(f"    {attempt['reason']}")
    return "\n".join(lines)


def _run_lines(run: dict, *, detail: bool) -> list[str]:
    if "status" not in run:
        return []
    lines = [f"Run: {run['status']}."]
    if error := run.get("error"):
        lines.append(f"  {error}")
    for row in run.get("operation_activity", ()):
        lines.append(
            f"  {row['id']}: {row['status']} (matching requests={row['matched_requests']}, "
            f"already available={row['already_available']}, jobs={row['jobs']}, "
            f"blocked={row['blocked']})."
        )
    groups: dict[tuple[str, str, str], list[str]] = {}
    for issue in run["operation_issues"]:
        request = issue.get("request", issue)
        label = ", ".join(
            value
            for value in (
                issue.get("layer"),
                issue.get("route"),
                issue.get("operation"),
                request["quantity"],
            )
            if value
        )
        target = issue.get("target_label", request.get("target", ""))
        if partner := request.get("related_state"):
            target += f" → {partner}"
        groups.setdefault((label, issue["status"], issue["reason"]), []).append(target)
    for (label, status, reason), targets in groups.items():
        shown = targets if detail else targets[:1]
        subject = ", ".join(filter(None, shown))
        if len(targets) > len(shown):
            subject += f" (+{len(targets) - len(shown)} other requests)"
        lines.append(f"  {label}{', ' + subject if subject else ''}: {status} ({reason})")
    return lines


def _scope_lines(scope: dict) -> list[str]:
    lines = [
        f"Scope: {scope['reactions']} reactions ({scope['scope']}), "
        f"{scope['states']} states assessed; "
        f"quantities: {scope['quantities']}."
    ]
    if filters := scope.get("conditions"):
        lines.append(f"Reaction filters: {filters}")
    if path := scope.get("target_pathway"):
        status = "reachable" if path["reachable"] else "unreachable"
        lines.append(
            f"{path['state']} is {status} in this scope; "
            f"{path['minimum_support_reactions']} minimum-depth support reactions."
        )
    return lines


def _delivery_lines(delivery: dict, *, detail: bool) -> list[str]:
    completion = delivery["completion"]
    status = "complete" if all(completion.values()) else "incomplete"
    scopes = ", ".join(
        f"{name}={'complete' if complete else 'incomplete'}"
        for name, complete in completion.items()
    )
    lines = [
        f"Delivery: {status}; {scopes}; {delivery['delivered_reactions']} reactions delivered."
    ]
    if scope := delivery.get("reaction_scope"):
        limits = ", ".join(f"{key}={scope[key]}" for key in ("family", "process") if key in scope)
        if scope["candidate_count"] == 0:
            lines.append(f"Reaction scope ({limits}): exploration produced no candidates.")
        else:
            lines.append(
                f"Reaction scope ({limits}): {scope['matched_count']} of "
                f"{scope['candidate_count']} generated candidates matched before selection."
            )
    representation = delivery["representation"]
    requested = representation["requested"] or "not specified"
    lines.append(f"Population representation: {representation['status']} ({requested}).")
    for label, issues in (
        ("Population issue", representation["issues"]),
        ("Selection pending", delivery["selection_pending"]),
        ("Request scope", delivery["scope_issues"]),
        ("Delivery pending", delivery.get("pending", ())),
        ("Excluded from delivery", delivery.get("excluded", ())),
    ):
        grouped: dict[tuple[str, str], list[str]] = {}
        for issue in issues:
            target = issue.get("target") or issue.get("group") or ", ".join(issue.get("groups", ()))
            grouped.setdefault(_delivery_issue(issue), []).append(target)
        for (reason, action), targets in grouped.items():
            if not detail and len(targets) > 1:
                targets = [f"{len(targets)} entries"]
            for target in targets:
                lines.append(f"  {label}: {target + ': ' if target else ''}{reason}")
                if action:
                    lines.append(f"    Next: {action}")
    return lines


def _delivery_issue(issue: dict) -> tuple[str, str]:
    if "judgment" in issue:
        reason = f"{issue['judgment']}={issue['actual']} (required {issue['expected']})"
    else:
        reason = issue["reason"]
    action = issue.get("next_action", "")
    if not action and reason == "selection_target_not_generated":
        action = "check the data.selection target against the input reaction scope."
    elif reason == "unresolved_quantity_target":
        matches = issue["matching_reaction_ids"]
        reason = f"{issue['name']}: {issue['request']['target']} ({issue['request']['quantity']})"
        action = (
            "select one branch by ID, family, process or participant roles: " + ", ".join(matches)
            if matches
            else "no matching candidate; check the equation, role filters and exploration scope."
        )
    elif not action and reason == "no_reactions_matching_quantity_scope":
        fields = ", ".join(
            f"{name}={issue[name]}" for name in ("quantity", "family", "process") if name in issue
        )
        reason += f" ({fields})"
        action = "check delivery.quantities.per_reaction, the selected branches and the supplies."
    elif not action and reason == "no_reactions_in_requested_scope":
        action = "check the reaction scope, output selection and supplied states."
    elif not action and "judgment" in issue:
        action = (
            "run the required screening judgment or resolve its saved prerequisites; "
            "otherwise revise delivery.verdicts."
        )
    return reason, action


def records_text(report: dict, *, detail: bool = False) -> str:
    subject = report["target"]
    if report.get("quantity"):
        subject += f" / {report['quantity']}"
    lines = [f"Records: {subject}"]
    for result in report.get("quantity_results", ()):
        request = result["request"]
        value = _value(result)
        lines.append(f"{request['quantity']}: {result['status']}" + (f"; {value}" if value else ""))
        lines.extend(_method_lines(result, detail))
        lines.extend(
            f"  {field}: {request[field]}"
            for field in ("definition", "related_state", "conditions", "reference")
            if request.get(field)
        )
        if reason := result.get("reason"):
            lines.append(f"  {reason}")
    for claim in report.get("assessment_method_results", ()):
        lines.append(f"{claim['proposition']}: {claim['verdict']} ({claim['message']})")
        for method, verdict in claim.get("method_verdicts", {}).items():
            selected = " (selected)" if method == claim.get("selected_method") else ""
            lines.append(f"  {method}{selected}: {verdict}")
        for row in claim.get("method_comparisons", ()):
            inputs = ", ".join(
                f"{item['request']['target']} {item['request']['quantity']}={item['method']}"
                for item in row["inputs"]
            )
            selected = " (selected)" if row["selected"] else ""
            lines.append(f"  {inputs}{selected}: {row['verdict']}")
    if not report["records"]:
        lines.append("No saved source records for this request.")
    for record in report["records"]:
        lines.extend(_record_lines(record, detail=detail))
    return "\n".join(lines)


def _method_lines(result: dict, detail: bool) -> list[str]:
    methods = result.get("method_results")
    if not methods:
        return []
    policy = result["selection_policy"]
    lines = [f"  judge_by: {policy['judge_by']}"]
    if detail and (selection := policy.get("reference_selection")):
        criteria = ", ".join(
            f"{key}={','.join(value) if isinstance(value, list) else value}"
            for key, value in selection.items()
        )
        lines.append(f"  reference selection: {criteria}")
    for method, outcome in methods.items():
        value = _value(outcome)
        selected = " (selected)" if method == result.get("selected_method") else ""
        lines.append(f"  {method}{selected}: {outcome['status']} {value}".rstrip())
        if operation := outcome.get("operation"):
            lines.append(f"    operation: {operation}")
        if conditions := outcome.get("conditions"):
            lines.append(
                "    " + ", ".join(f"{name}={point}" for name, point in conditions.items())
            )
        if (detail or outcome["status"] != "available") and outcome.get("reason"):
            lines.append(f"    {outcome['reason']}")
        if detail and (refs := outcome.get("selected_record_refs")):
            lines.append("    sources: " + ", ".join(refs))
    return lines


def _record_lines(record: dict, *, detail: bool) -> list[str]:
    identifier = record.get("record_id", record.get("id", "source"))
    qualifiers = [str(record[key]) for key in ("status", "tier", "target_match") if record.get(key)]
    lines = [f"- {identifier}" + (f" [{', '.join(qualifiers)}]" if qualifiers else "")]
    lines.extend(f"  {value}" for value in _record_values(record))
    if source := record.get("provenance"):
        provenance = [
            str(source[key]) for key in ("provider", "collection", "citation") if source.get(key)
        ]
        if provenance:
            lines.append(f"  Source: {'; '.join(provenance)}")
    if detail and record.get("record_ref"):
        lines.append(f"  record_ref: {record['record_ref']}")
    return lines


def _value(value: dict) -> str:
    if basis := value.get("thermal_basis"):
        point = value["conditions"]
        return (
            f"{basis['model']}, {point['temperature_K']:g} K, {point['standard_pressure_Pa']:g} Pa"
        )
    if smiles := value.get("smiles"):
        return f"SMILES {smiles}"
    if term := value.get("electronic_state"):
        fields = [term]
        if (mult := value.get("multiplicity")) is not None:
            fields.append(f"multiplicity {mult}")
        if (momentum := value.get("j")) is not None:
            fields.append(f"J={momentum:g}")
        return ", ".join(fields)
    return (
        f"{value['value']} {value.get('unit', '')}".strip()
        if value.get("value") is not None
        else ""
    )


def _record_values(record: dict) -> list[str]:
    values = []
    if term := record.get("term"):
        j = record.get("j")
        values.append(f"Source term {term}" + (f", J={j}" if j is not None else ""))
    for collection in ("properties", "energy_properties"):
        for quantity, prop in record.get(collection, {}).items():
            value = _value(prop) or "no point value"
            context = prop.get("reaction_conditions") or prop.get("formation_reference")
            fields = {
                key: prop[key]
                for key in (
                    "definition",
                    "qualifier",
                    "related_state",
                    "status",
                    "tier",
                    "uncertainty",
                )
                if prop.get(key) is not None
            }
            conditions = ", ".join(
                f"{key}={item}" for key, item in (fields | (context or {})).items()
            )
            values.append(f"{quantity}: {value}" + (f" ({conditions})" if conditions else ""))
    if values:
        return values
    if "kind" in record:
        value = ""
        if record.get("form") == "constant":
            value = _value(record.get("parameters", {}) | {"unit": record.get("unit", "")})
        values.append(f"{record['kind']}: {value or record.get('form', 'source representation')}")
    return values
