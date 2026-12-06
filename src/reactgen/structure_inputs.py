"""Choose source-declared graphs as explicit model inputs, without approving a state."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import replace

from reactgen.balance import declares_nuclides
from reactgen.case import Case
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.evidence import EvidenceCatalog
from reactgen.model import StateCandidate
from reactgen.records import (
    StateRecord,
    calculation_record_reference,
    records_for_selection,
)
from reactgen.registry import molecular_identity_state
from reactgen.selection import DataSelection, QuantitySelection
from reactgen.structure import (
    StructureReference,
    StructureUnavailable,
    bind_structure,
    physical_state_id,
    structure_key,
)


def structure_input(
    request: DataRequest, catalog: EvidenceCatalog, selection: DataSelection
) -> dict:
    """Return one usable graph declaration, not existence or electronic-state support.

    The caller explicitly asks to use evidence as an input structure. Imported
    records remain imported. A formula with competing graphs needs selection;
    an unspecified isotope never acquires a source's labelled nuclides.
    """
    target = parse_state_id(request.target)
    if target is None or target.phase != "gas" or request.related_state or request.definition:
        return _unavailable(
            request,
            "not_supported",
            "identify a gas state without a separate definition or related state",
        )
    policy = selection.for_quantity("structure_identity", target.id)
    offers: dict[str, list[StateRecord]] = {}
    unavailable = []
    invalid = []
    for record in _source_records(target, catalog, policy):
        if record.calculation_asset_error is not None:
            invalid.append(record.calculation_asset_error)
            continue
        try:
            bound = _graph_for_target(target, record)
        except StructureUnavailable as error:
            unavailable.append(str(error))
            continue
        if bound is not None:
            offers.setdefault(physical_state_id(bound.id), []).append(record)
    if policy is not None and policy.mode == "prefer" and offers:
        best = min(_rank(record, policy) for records in offers.values() for record in records)
        offers = {
            graph: [record for record in records if _rank(record, policy) == best]
            for graph, records in offers.items()
        }
        offers = {graph: records for graph, records in offers.items() if records}
    if len(offers) > 1:
        return _unavailable(
            request,
            "identity_unresolved",
            "multiple source structures remain; select a record or specify SMILES",
        ) | {
            "alternative_state_ids": sorted(offers),
            "record_refs": sorted(
                {
                    calculation_record_reference(record)
                    for records in offers.values()
                    for record in records
                }
            ),
        }
    if not offers:
        return _missing_structure(request, unavailable, invalid)
    identifier, records = next(iter(offers.items()))
    state = parse_state_id(identifier)
    if state is None:
        raise ValueError("source structure did not produce a canonical state")
    return request.document() | {
        "status": "available",
        "identified_target": identifier,
        "smiles": (state.structure or "").removeprefix("smiles:"),
        "record_refs": sorted({calculation_record_reference(record) for record in records}),
        "reason": "source graph selected as model input; qualification and existence are unchanged",
    }


def _source_records(
    target: StateCandidate, catalog: EvidenceCatalog, policy: QuantitySelection | None
) -> Iterator[StateRecord]:
    records = catalog.state_records
    if policy is not None and policy.record is not None:
        records = records_for_selection(records, policy.record)
    for record in records:
        original = record.candidate
        if (
            record.status in {"rejected", "conflicting"}
            or original.composition != target.composition
            or original.charge != target.charge
            or original.phase != target.phase
            or original.state != target.state
        ):
            continue
        if policy is not None and (
            not policy.allows(
                record.method, record.provenance.provider, record.provenance.collection
            )
        ):
            continue
        yield record


def _graph_for_target(target: StateCandidate, record: StateRecord) -> StateCandidate | None:
    declared = (
        molecular_identity_state(record.candidate, record.molecular_identity)
        if record.molecular_identity is not None
        else record.candidate
    )
    if declared is None or not (declared.structure or "").startswith("smiles:"):
        return None
    if declares_nuclides(declared) and not declares_nuclides(target):
        return None
    smiles = structure_key(declared)
    if smiles is None:
        return None
    bound = bind_structure(target, smiles)
    if target.structure is not None and structure_key(target) != structure_key(bound):
        return None
    return bound


def _rank(record: StateRecord, policy: QuantitySelection) -> tuple[int, ...]:
    return policy.rank(record.method, record.provenance.provider, record.provenance.collection)


def _missing_structure(request: DataRequest, unavailable: list[str], invalid: list[str]) -> dict:
    if invalid:
        return _unavailable(request, "review_required", "; ".join(sorted(set(invalid))))
    if unavailable:
        return _unavailable(request, "not_supported", "; ".join(sorted(set(unavailable))))
    return _unavailable(
        request,
        "unavailable",
        "no selected source supplies a matching, unlabelled or explicitly matched SMILES graph",
    )


def _unavailable(request: DataRequest, status: str, reason: str) -> dict:
    responsibility = {
        "identity_unresolved": "source_selection",
        "not_supported": "unsupported_inputs",
        "review_required": "source_review",
    }.get(status, "source_information")
    return request.document() | {
        "status": status,
        "reason": reason,
        "record_refs": [],
        "requirements": [
            {
                "responsibility": responsibility,
                "target": request.target,
                "quantity": "structure_identity",
                "reason": reason,
                "related_state": None,
            }
        ],
    }


def resolve_structures(
    case: Case, catalog: EvidenceCatalog, selection: DataSelection
) -> tuple[Case, dict[str, dict]]:
    """Resolve only explicitly requested source inputs; never change the catalog."""
    resolved = {}
    outcomes = {}
    for target, value in case.structures.items():
        if not isinstance(value, StructureReference):
            continue
        result = structure_input(DataRequest(target, "structure_identity"), catalog, selection)
        outcomes[target] = result
        if result["status"] == "available":
            resolved[target] = result["smiles"]
    return (replace(case, structures=case.structures | resolved) if resolved else case), outcomes
