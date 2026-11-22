"""Keep requested physical targets separate from upstream lookup names."""

from __future__ import annotations

import re
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from acquire.results import Acquired, canonical, source_issue
from reactgen import yamlio
from reactgen.chemistry import declared_state_target, parse_state_id, state_id
from reactgen.data_requests import DataRequest
from reactgen.model import StateCandidate
from reactgen.naming import parse_formula
from reactgen.structure import bind_structure


@dataclass(frozen=True)
class GroundRequest:
    """A gas ground-state target and its explicit source lookup spelling."""

    target: StateCandidate
    query: str
    declared: dict


def ground_problem(name: str) -> str | None:
    """A recognized non-ground target cannot use this ground gas adapter."""
    state = parse_state_id(name)
    if state is not None and (state.charge or state.state.kind != "ground" or state.phase != "gas"):
        return "this source provides neutral gas ground-state quantities"
    return None


def requests(items: list) -> tuple[list[GroundRequest], list[tuple[str, str]]]:
    """Validate requested identities, returning explicit unsupported-target reasons.

    Plain formula strings use the existing gas ground-state spelling. Mapping
    fields supply identity only when the spelling does not already assert it.
    A query changes the lookup spelling, never the physical output target.
    """
    supported, excluded = [], []
    for item in items:
        entry = item if isinstance(item, dict) else {"id": item}
        written = entry.get("id")
        if not isinstance(written, str) or not written.strip():
            raise ValueError("acquisition species must have a nonempty text id")
        state = declared_state_target(written, entry, default_phase="gas")
        if state is None:
            excluded.append(
                (written, "physical target is unidentified; provide a formula id and query")
            )
            continue
        if problem := ground_problem(state.id):
            excluded.append((written, problem))
            continue
        query = (
            entry.get("query")
            or entry.get("source_species")
            or state.structure
            or written.partition("@")[0]
        )
        if not isinstance(query, str) or not query.strip():
            raise ValueError("acquisition query must be nonempty text")
        supported.append(GroundRequest(state, query, entry))
    return supported, excluded


def chemical_identity(metadata: object, cas: str) -> dict:
    """Keep the independently returned molecular identity, not the lookup spelling.

    chemicals exposes names, CAS, SMILES and InChI on its metadata record:
    https://chemicals.readthedocs.io/chemicals.identifiers.html .
    These identify a source species; they do not establish uniqueness of a
    requested molecular formula or qualify any of its numerical properties.
    """
    inchi = getattr(metadata, "InChI", None)
    return {
        "molecularFormula": getattr(metadata, "formula", None),
        "name": getattr(metadata, "common_name", None),
        "other_names": [
            getattr(metadata, "iupac_name", None),
            *(getattr(metadata, "synonyms", None) or []),
        ],
        "cas": cas,
        "inChI": "InChI=1S/" + inchi if inchi and not inchi.startswith("InChI=") else inchi,
        "inchikey": getattr(metadata, "InChI_key", None),
        "smiles": getattr(metadata, "smiles", None),
    }


def source_structure(identity: dict, request: GroundRequest | StateCandidate) -> str | None:
    """Match an asserted structure, or retain the independent source structure.

    Formula equality narrows identity. It does not identify molecular
    connectivity or isotope composition. Atoms and non-isotopic diatomics
    need no additional connectivity label. Molecular measurements retain the
    source's InChI, CAS or name when the request has no identified structure.
    """
    target = request.target if isinstance(request, GroundRequest) else request
    composition = identity.get("composition") or parse_formula(identity.get("molecularFormula"))
    if composition != target.composition:
        raise ValueError("source composition differs from the requested target")
    declared = target.structure
    if declared is not None:
        if not _target_structure_matches(target, declared, identity):
            raise ValueError(
                "source structure differs from or does not identify the requested structure"
            )
        # A full graph can keep its matched physical spelling. Names,
        # connectivity and opaque identifiers can hide source nuclides/stereo.
        if declared.startswith(("smiles:", "SMILES=")) and not smiles_omits_source_nuclides(
            identity.get("inChI"), declared[7:]
        ):
            return declared
    inchi = identity.get("inChI")
    smiles = identity.get("smiles")
    # OpenSMILES bracket_atom ::= '[' isotope? symbol ... ']'. Keep a
    # stated isotope even if InChI is unavailable; this does not parse SMILES.
    # https://github.com/opensmiles/OpenSMILES/blob/master/opensmiles.asciidoc
    isotopic = (isinstance(inchi, str) and "/i" in inchi) or (
        isinstance(smiles, str) and re.search(r"\[[0-9]+", smiles) is not None
    )
    if sum(target.composition.values()) <= 2 and not isotopic:
        return None
    native = (
        inchi
        or identity.get("inchikey")
        or identity.get("cas")
        or ("SMILES=" + smiles if isinstance(smiles, str) and smiles else None)
        or identity.get("name")
    )
    if not isinstance(native, str) or not native.strip():
        raise ValueError("molecular source structure is unidentified")
    return native


def smiles_omits_source_nuclides(inchi: str | None, smiles: str | None) -> bool:
    """Preserve a known InChI isotope declaration when its SMILES omits labels.

    This is only an information-loss guard, not equivalence or isotope matching.
    """
    return (
        isinstance(inchi, str)
        and "/i" in inchi
        and (not isinstance(smiles, str) or re.search(r"\[[0-9]+", smiles) is None)
    )


def _structure_matches(declared: str, identity: dict) -> bool:
    """Names are case-insensitive; machine structure identifiers are not."""
    identifiers = [identity.get(key) for key in ("inChI", "inchikey", "smiles", "cas")]
    for key, prefix in (("cas", "CAS="), ("inchikey", "InChIKey="), ("smiles", "SMILES=")):
        if identity.get(key):
            identifiers.append(prefix + identity[key])
    if identity.get("connectivity_smiles"):
        identifiers.append("ConnectivitySMILES=" + identity["connectivity_smiles"])
    if identity.get("smiles"):
        identifiers.append("smiles:" + identity["smiles"])
    if declared.strip() in identifiers:
        return True
    if declared.startswith(
        ("InChI=", "InChIKey=", "SMILES=", "smiles:", "ConnectivitySMILES=", "CAS=")
    ):
        return False
    names = [identity.get("name"), *(identity.get("other_names") or [])]
    return any(
        isinstance(name, str) and declared.strip().casefold() == name.strip().casefold()
        for name in names
    )


def _target_structure_matches(target: StateCandidate, declared: str, identity: dict) -> bool:
    if _structure_matches(declared, identity):
        return True
    if not declared.startswith(("smiles:", "SMILES=")) or not identity.get("smiles"):
        return False
    return (
        bind_structure(target, declared[7:]).structure
        == bind_structure(target, identity["smiles"]).structure
    )


def records_for(
    request: GroundRequest, records: list[dict], *, identity: dict | None = None
) -> list[dict]:
    """Map source properties after identity comparison, preserving source declarations.

    The source identity comes from the adapter's parsed metadata, never from
    the user's query. A formula-only request may yield a structure-specific
    source record; it is not relabelled as a measurement of every isomer.
    """
    matched_structure = source_structure(identity, request) if identity is not None else None
    out = []
    for record in records:
        source = identity if identity is not None else record.get("source_identity")
        if source is None:
            source = {
                "composition": record.get("composition"),
                "molecularFormula": record.get("source_formula"),
                "name": record.get("structure"),
            }
            named = parse_state_id(str(record.get("species", "")))
            if named is not None:
                source["composition"] = source["composition"] or named.composition
                source["name"] = source["name"] or named.structure
        structure = matched_structure if identity is not None else source_structure(source, request)
        if record.get("structure") is not None and not _structure_matches(
            record["structure"], source
        ):
            raise ValueError("source record structure contradicts its independent identity")
        target = state_id(
            request.target.composition,
            request.target.charge,
            request.target.state.kind,
            request.target.state.label,
            resolution=request.target.state.resolution,
            phase=request.target.phase,
            structure=structure,
        )
        mapped = {key: value for key, value in record.items() if key != "source_query"} | {
            "species": target,
            "phase": request.target.phase,
            "structure": structure,
            "composition": dict(request.target.composition),
            "source_identity": deepcopy(source),
        }
        mapped["source_declaration"] = _request_declaration(mapped, record, request)
        out.append(mapped)
    return out


def _request_declaration(mapped: dict, original: dict, request: GroundRequest) -> dict:
    """Retain search/alias context in the existing non-scientific acquisition container."""
    declaration = deepcopy(original.get("source_declaration", mapped))
    if not isinstance(declaration, dict):
        declaration = {"record_declaration": declaration}
    acquisition = declaration.get("acquisition", {})
    if not isinstance(acquisition, dict):
        acquisition = {"source_acquisition": acquisition}
    prior_query = declaration.pop("source_query", original.get("source_query"))
    if prior_query is not None:
        acquisition["source_query"] = deepcopy(prior_query)
    offered = {
        "query": request.query,
        "target": request.target.id,
        "written_target": request.declared["id"],
    }
    if "request" in acquisition and acquisition["request"] != offered:
        raise ValueError("source acquisition request conflicts with the current lookup")
    declaration["acquisition"] = acquisition | {"request": offered}
    return declaration


def listed(document) -> list:
    """The states of an analysis result, or an explicit species list."""

    if isinstance(document, dict):
        document = document.get("states")
    if not isinstance(document, list):
        raise ValueError("species input must be a list or a result with a states list")
    return document


def items(inputs: dict, requests: tuple[DataRequest, ...]) -> list:
    value = inputs.get("species")
    if value is None:
        value = [{"id": r.target} for r in requests if parse_state_id(r.target) is not None]
    if isinstance(value, str | Path):
        value = yamlio.load(Path(value).read_text(encoding="utf-8"))
    items = listed(value)
    queries = inputs.get("queries", {})
    if not isinstance(queries, dict) or any(
        not isinstance(key, str) or not key or not isinstance(value, str) or not value
        for key, value in queries.items()
    ):
        raise ValueError("queries must map target IDs to nonempty source query strings")
    normalized_queries: dict[str, str] = {}
    for key, value in queries.items():
        target = canonical(key)
        if target in normalized_queries and normalized_queries[target] != value:
            raise ValueError(f"conflicting acquisition queries for {target}")
        normalized_queries[target] = value
    result = []
    for item in items:
        entry = item if isinstance(item, dict) else {"id": item}
        query = normalized_queries.get(canonical(entry.get("id", "")))
        result.append(entry | {"query": query} if query is not None else entry)
    return result


def ground_inputs(
    inputs: dict, wanted: tuple[DataRequest, ...], data: Acquired
) -> list[GroundRequest]:
    requested, excluded = requests(items(inputs, wanted))
    data.targets.extend(request.target.id for request in requested)
    for target, reason in excluded:
        data.targets.append(target)
        data.failures[target, None] = (
            "not_supported" if "this source provides" in reason else "identity_unresolved",
            reason,
        )
    if "symbols" in inputs and "species" in inputs:
        raise ValueError("provide atomic symbols or species, not both")
    return requested


def atomic_scope(entry: dict, adapter: str) -> str | None:
    state = declared_state_target(str(entry["id"]), entry, default_phase="gas")
    if state is None or sum(state.composition.values()) != 1 or state.phase != "gas":
        return "this adapter requires an identified gas-phase atom"
    if state.charge < 0 or (adapter == "atoms" and (state.charge or state.state.kind != "ground")):
        return (
            "atomic property lookup supplies neutral ground states; "
            "ASD supplies neutral/cation spectra"
        )
    return None


def atomic_symbols(items: list[dict]) -> list[str]:
    symbols = []
    for entry in items:
        state = declared_state_target(str(entry["id"]), entry, default_phase="gas")
        if state is None or sum(state.composition.values()) != 1:
            raise ValueError("atomic acquisition requires an identified atomic target")
        element = next(iter(state.composition))
        symbol = element + (
            "+" + (str(state.charge) if state.charge > 1 else "") if state.charge else ""
        )
        symbols.append(entry.get("query", symbol))
    return list(dict.fromkeys(symbols))


def ground_lookup(module: Any, requested: list[GroundRequest]) -> dict[str, Any]:
    compositions: dict[str, dict[str, int]] = {}
    for request in requested:
        if (
            request.query in compositions
            and compositions[request.query] != request.target.composition
        ):
            raise ValueError("the same source query is assigned to different compositions")
        compositions[request.query] = request.target.composition
    return {item.species: item for item in module.fetch(list(compositions), compositions)}


def atomic_inputs(
    adapter: str, inputs: dict, requests: tuple[DataRequest, ...]
) -> tuple[list[str], Acquired]:
    supplied = inputs.get("symbols")
    if supplied is not None and (
        not isinstance(supplied, list) or any(not isinstance(s, str) or not s for s in supplied)
    ):
        raise ValueError("atomic symbols must be a list of nonempty strings")
    entries = (
        [{"id": symbol} for symbol in supplied] if supplied is not None else items(inputs, requests)
    )
    data = Acquired(targets=[str(item["id"]) for item in entries])
    applicable = []
    for item in entries:
        if problem := atomic_scope(item, adapter):
            data.failures[str(item["id"]), None] = ("not_supported", problem)
        else:
            applicable.append(item)
    symbols = atomic_symbols(applicable)
    return symbols, data


def acquire_ground(
    inputs: dict,
    wanted: tuple[DataRequest, ...],
    module: Any,
    *,
    citation: str,
    provider: str,
    source_type: str,
) -> Acquired:
    data = Acquired(source={"provider": provider, "source_type": source_type, "citation": citation})
    requested = ground_inputs(inputs, wanted, data)
    by_query = ground_lookup(module, requested)
    for request in requested:
        found = [by_query[request.query]]
        for item in found:
            if item.error:
                data.failures[request.target.id, None] = source_issue(item)
        data.add(records_for(request, module.records(found, citation)), request.target.id)
    return data
