"""Short text projections of the same saved reports used by YAML output."""

from __future__ import annotations

from reactgen.presentation import exploration_status_text


def needs_text(report: dict) -> str:
    summary = report["summary"]
    lines = [exploration_status_text(report["generation"], report["input"]["limits"])]
    if delivery := report.get("delivery"):
        lines.extend(_delivery_lines(delivery))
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
            lines.append(f"- {provider['id']}: {provider['operation']} ({provider['when']})")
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


def _delivery_lines(delivery: dict) -> list[str]:
    completion = delivery["completion"]
    status = "complete" if all(completion.values()) else "incomplete"
    scopes = ", ".join(
        f"{name}={'complete' if complete else 'incomplete'}"
        for name, complete in completion.items()
    )
    lines = [
        f"Delivery: {status}; {scopes}; {delivery['delivered_reactions']} reactions delivered."
    ]
    representation = delivery["representation"]
    requested = representation["requested"] or "not specified"
    lines.append(f"Population representation: {representation['status']} ({requested}).")
    for issue in representation["issues"]:
        lines.extend(_delivery_issue_lines("Population issue", issue))
    for issue in delivery["selection_pending"]:
        lines.extend(_delivery_issue_lines("Selection pending", issue))
    for issue in delivery["scope_issues"]:
        lines.extend(_delivery_issue_lines("Request scope", issue))
    for issue in delivery.get("pending", ()):
        lines.extend(_delivery_issue_lines("Delivery pending", issue))
    for issue in delivery.get("excluded", ()):
        lines.extend(_delivery_issue_lines("Excluded from delivery", issue))
    return lines


def _delivery_issue_lines(label: str, issue: dict) -> list[str]:
    target = issue.get("target") or issue.get("group") or ", ".join(issue.get("groups", ()))
    if "judgment" in issue:
        reason = f"{issue['judgment']}={issue['actual']} (required {issue['expected']})"
    else:
        reason = issue["reason"]
    lines = [f"  {label}: {target + ': ' if target else ''}{reason}"]
    if action := issue.get("next_action"):
        lines.append(f"    Next: {action}")
    elif issue.get("reason") == "selection_target_not_generated":
        lines.append("    Next: check the data_selection target against the input reaction scope.")
    elif issue.get("reason") == "no_reactions_in_requested_scope":
        lines.append("    Next: check the reaction scope, output selection and supplied states.")
    elif "judgment" in issue:
        lines.append(
            "    Next: run the required screening judgment or resolve its saved "
            "prerequisites; otherwise revise output.selection."
        )
    return lines


def records_text(report: dict, *, detail: bool = False) -> str:
    subject = report["target"]
    if report.get("quantity"):
        subject += f" / {report['quantity']}"
    lines = [f"Records: {subject}"]
    for result in report.get("quantity_results", ()):
        request = result["request"]
        value = _value(result)
        lines.append(f"{request['quantity']}: {result['status']}" + (f"; {value}" if value else ""))
        lines.extend(
            f"  {field}: {request[field]}"
            for field in ("definition", "related_state", "conditions", "reference")
            if request.get(field)
        )
        if reason := result.get("reason"):
            lines.append(f"  {reason}")
    if not report["records"]:
        lines.append("No saved source records for this request.")
    for record in report["records"]:
        lines.extend(_record_lines(record, detail=detail))
    return "\n".join(lines)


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
    return (
        f"{value['value']} {value.get('unit', '')}".strip()
        if value.get("value") is not None
        else ""
    )


def _record_values(record: dict) -> list[str]:
    values = []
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
