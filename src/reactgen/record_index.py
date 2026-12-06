"""Resolve scientific references from saved records without displaying or reassessing them."""

from __future__ import annotations

from collections.abc import Iterator

from reactgen.records import calculation_record_reference

ScientificRecordIndex = dict[tuple[str, str], dict[str, dict]]


def _index_record(
    sources: ScientificRecordIndex, target: str, record_id: str, record: dict
) -> None:
    if (
        record.get("properties")
        or record.get("energy_properties")
        or record.get("thermo")
        or record.get("term")
        or record_quantity(record, "state_membership_complete")
    ):
        sources.setdefault((target, record_id), {}).setdefault(
            calculation_record_reference(record), record
        )


def scientific_record_index(document: dict) -> ScientificRecordIndex:
    """Index matched bindings and declared targets without promoting related data."""
    sources: ScientificRecordIndex = {}

    for state in document["states"]:
        evidence = state.get("evidence", {})
        for record in evidence.get("records", ()):
            _index_record(sources, state["id"], record["record_id"], record)
        for record in evidence.get("related_records", ()):
            _index_record(
                sources,
                record["candidate"]["id"],
                record["record_id"],
                record,
            )
    for reaction in document["reactions"]:
        evidence = reaction.get("evidence", {})
        for record in (*evidence.get("records", ()), *evidence.get("observable_records", ())):
            _index_record(sources, record["id"], record["id"], record)
            _index_record(sources, reaction["id"], record["id"], record)
        for record in evidence.get("related_records", ()):
            _index_record(sources, record["id"], record["id"], record)
    for record in document.get("scientific_records", {}).values():
        target = record.get("calculation_target")
        if isinstance(target, str):
            _index_record(sources, target, record["record_id"], record)
        elif (record_id := record.get("id")) is not None:
            _index_record(sources, record_id, record_id, record)
    return sources


def record_quantity(record: dict, quantity: str) -> dict | None:
    if quantity == "state_membership_complete":
        return (
            {"value": record["members"]}
            if record.get("members") and quantity in record.get("review_scope", ())
            else None
        )
    if quantity == "thermochemical_model":
        value = record.get("thermo")
    else:
        value = record.get("properties", {}).get(quantity) or record.get(
            "energy_properties", {}
        ).get(quantity)
    return value if isinstance(value, dict) else None


def source_record_offers(index: ScientificRecordIndex, term: dict) -> dict[str, dict]:
    """Find archived declarations for the specified target, portable ID and quantity."""
    quantity = term.get("quantity", "")
    offered = index.get((term.get("target", ""), term.get("record_id", "")), {})
    return {
        ref: record
        for ref, record in offered.items()
        if record_quantity(record, quantity) is not None
    }


def source_record(index: ScientificRecordIndex, term: dict) -> dict | None:
    """Resolve only the explicitly referenced record and retained source values."""
    offered = source_record_offers(index, term)
    fields = {"source_value": "value", "source_unit": "unit"}
    matched = [
        record
        for ref, record in offered.items()
        if term.get("record_ref") == ref
        and (quantity := record_quantity(record, term["quantity"])) is not None
        and all(term[key] == quantity.get(field) for key, field in fields.items() if key in term)
        and all(
            term[key] == (quantity.get("provenance") or {}).get(key)
            for key in ("provider", "collection")
            if term.get(key) is not None
        )
    ]
    return matched[0] if len(matched) == 1 else None


def saved_source_records(payload: dict) -> list[dict]:
    records = list(payload.get("scientific_records", {}).values())
    for row in (*payload["states"], *payload["reactions"]):
        evidence = row.get("evidence", {})
        for group in ("records", "related_records", "observable_records"):
            records.extend(evidence.get(group, ()))
    return records


def offered_datasets(reaction: dict) -> Iterator[dict]:
    """Yield the source declarations offered to this reaction before any target binding."""
    evidence = reaction["evidence"]
    yield from evidence.get("overlay_datasets", ())
    for record in evidence.get("records", ()):
        yield from record.get("datasets", ())


def reaction_dataset_records(reaction: dict) -> dict[str, list[dict]]:
    by_id: dict[str, list[dict]] = {}
    for item in offered_datasets(reaction):
        if not isinstance(item, dict):
            raise ValueError(f"invalid numerical evidence records: {reaction['id']}")
        if isinstance(identifier := item.get("id"), str):
            if item.get("reaction_target") not in {
                None,
                reaction["id"],
            }:
                declaration = item.get("declared_target", {}).copy()
                if "reaction" in declaration:
                    declaration["reaction"] = reaction["equation"]
                if "reaction_id" in declaration:
                    declaration["reaction_id"] = reaction["id"]
                item = item | {"reaction_target": reaction["id"], "declared_target": declaration}
            by_id.setdefault(identifier, []).append(item)
    return by_id
