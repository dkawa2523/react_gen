"""Fetch PubChem compound claims, match counts and original property responses.

Formula, molecular weight, identifiers, and graph declarations describe a
compound record. The acquisition boundary matches them to the requested target
before producing any registerable claim.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field, fields
from pathlib import Path
from urllib.parse import quote

from acquire import http, snapshot, targets
from acquire.results import Acquired, http_originals, record_quantities, source_issue
from reactgen import yamlio
from reactgen.chemistry import parse_state_id, state_id
from reactgen.data_requests import DataRequest
from reactgen.model import StateCandidate
from reactgen.naming import parse_formula as parse_formula
from reactgen.structure import StructureUnavailable, bind_structure

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
# Current PUG REST distinguishes SMILES (stereo/isotopes) from connectivity only.
# https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest#section=Compound-Property-Tables
PROPERTIES = "MolecularFormula,MolecularWeight,InChI,InChIKey,SMILES,ConnectivitySMILES"
TIMEOUT_S = 30


@dataclass(frozen=True)
class PropertyResponse:
    url: str
    body: bytes
    document: dict
    transfer: http.Response | None = field(default=None, repr=False, compare=False)


@dataclass
class Identity:
    species: str
    cid: int | None = None
    formula: str | None = None
    mass_amu: float | None = None
    inchikey: str | None = None
    smiles: str | None = None
    synonyms: list[str] = field(default_factory=list)
    matches: int = 0
    error: str | None = None
    inchi: str | None = None
    connectivity_smiles: str | None = None
    response: PropertyResponse | None = field(default=None, repr=False, compare=False)
    attempt_status: str | None = field(default=None, repr=False, compare=False)
    failure_kind: str | None = field(default=None, repr=False, compare=False)
    transfers: tuple[http.Response, ...] = field(default=(), repr=False, compare=False)

    @property
    def resolved(self) -> bool:
        return self.cid is not None

    def declaration(self) -> dict:
        """The extracted source fields; transport bytes are archived separately."""
        return {
            item.name: getattr(self, item.name)
            for item in fields(self)
            if item.name not in {"response", "attempt_status", "failure_kind", "transfers", "error"}
        }

    def alternatives(self) -> list[dict]:
        if self.response is None or self.matches < 2:
            return []
        return _property_records(self.response.document)


class SourceError(ValueError):
    """An acquisition or schema failure with its original HTTP exchanges retained."""

    def __init__(self, reason: str, kind: str):
        super().__init__(reason)
        self.kind = kind


def fetch(species: list[str]) -> list[Identity]:
    """Return one identity per query; the shared HTTP boundary limits every request."""
    return [_one(name) for name in species]


def _one(name: str) -> Identity:
    transfers: list[http.Response] = []
    response = None
    try:
        response = _lookup(name, transfers)
        if response is None:
            return Identity(
                species=name,
                error="no PubChem entry (HTTP 404)",
                attempt_status="not_found",
                failure_kind="not_found",
                transfers=tuple(transfers),
            )
        expected_cid = int(name) if name.isascii() and name.isdecimal() else None
        records = _property_records(response.document, expected_cid)
    except (ValueError, UnicodeError) as problem:
        return Identity(
            species=name,
            error=f"identity request failed: {type(problem).__name__}: {problem}",
            attempt_status="failed",
            failure_kind=problem.kind if isinstance(problem, SourceError) else "schema",
            response=response,
            transfers=tuple(transfers),
        )
    if not records:
        return Identity(
            species=name,
            response=response,
            transfers=tuple(transfers),
            error="no PubChem property entry",
            attempt_status="not_found",
            failure_kind="not_found",
        )
    if len(records) > 1:
        return Identity(
            species=name,
            matches=len(records),
            error=f"ambiguous PubChem identity: {len(records)} matches",
            response=response,
            attempt_status="identity_unresolved",
            transfers=tuple(transfers),
        )
    first = records[0]
    try:
        synonyms = _synonyms(first["CID"], transfers=transfers)
        synonym_error = None
        auxiliary_kind = None
    except (ValueError, UnicodeError) as problem:
        synonyms = []
        synonym_error = f"synonyms request failed: {type(problem).__name__}: {problem}"
        auxiliary_kind = problem.kind if isinstance(problem, SourceError) else "schema"
    return Identity(
        species=name,
        cid=first["CID"],
        formula=first.get("MolecularFormula"),
        mass_amu=_number(first.get("MolecularWeight")),
        inchikey=first.get("InChIKey"),
        # Historical CanonicalSMILES has connectivity scope, never full stereo scope.
        smiles=first.get("SMILES") or first.get("IsomericSMILES"),
        synonyms=synonyms,
        matches=1,
        error=synonym_error,
        failure_kind=auxiliary_kind,
        inchi=first.get("InChI"),
        connectivity_smiles=first.get("ConnectivitySMILES") or first.get("CanonicalSMILES"),
        response=response,
        transfers=tuple(transfers),
    )


def _lookup(name: str, transfers: list[http.Response] | None = None) -> PropertyResponse | None:
    if name.startswith(("smiles:", "SMILES=")):
        smiles = quote(name[7:], safe="")
        return _get(
            f"{BASE}/fastidentity/smiles/property/{PROPERTIES}/JSON?smiles={smiles}", transfers
        )
    encoded = quote(name, safe="")
    if name.isascii() and name.isdecimal():
        return _get(f"{BASE}/cid/{encoded}/property/{PROPERTIES}/JSON", transfers)
    formula_url = f"{BASE}/fastformula/{encoded}/property/{PROPERTIES}/JSON"
    if sum(parse_formula(name).values()) > 1:
        return _get(formula_url, transfers)
    return _get(f"{BASE}/name/{encoded}/property/{PROPERTIES}/JSON", transfers) or _get(
        formula_url, transfers
    )


def _property_records(payload: dict, expected_cid: int | None = None) -> list[dict]:
    table = payload.get("PropertyTable")
    entries = table.get("Properties") if isinstance(table, dict) else None
    if not isinstance(entries, list) or any(not isinstance(item, dict) for item in entries):
        raise SourceError("unsupported PubChem property response", "schema")
    for entry in entries:
        cid = entry.get("CID")
        if type(cid) is not int or cid <= 0:
            raise SourceError("PubChem property row requires a positive integer CID", "schema")
        if expected_cid is not None and cid != expected_cid:
            raise SourceError("PubChem response CID differs from the requested CID", "schema")
        mass = entry.get("MolecularWeight")
        if mass is not None and ((number := _number(mass)) is None or number <= 0):
            raise SourceError("PubChem MolecularWeight must be positive and finite", "schema")
        for name in (
            "MolecularFormula",
            "InChI",
            "InChIKey",
            "SMILES",
            "IsomericSMILES",
            "ConnectivitySMILES",
            "CanonicalSMILES",
        ):
            value = entry.get(name)
            if value is not None and (not isinstance(value, str) or not value.strip()):
                raise SourceError(f"PubChem {name} must be nonempty text", "schema")
    return entries


def _synonyms(
    cid: int, limit: int = 6, *, transfers: list[http.Response] | None = None
) -> list[str]:
    response = _get(f"{BASE}/cid/{cid}/synonyms/JSON", transfers)
    if response is None:
        return []
    table = response.document.get("InformationList")
    entries = table.get("Information") if isinstance(table, dict) else None
    if (
        not isinstance(entries, list)
        or len(entries) > 1
        or any(not isinstance(row, dict) for row in entries)
    ):
        raise SourceError("unsupported PubChem synonyms response", "schema")
    if not entries:
        return []
    if entries[0].get("CID", cid) != cid:
        raise SourceError("PubChem synonyms CID differs from the property record", "schema")
    names = entries[0].get("Synonym", [])
    if not isinstance(names, list) or any(not isinstance(name, str) for name in names):
        raise SourceError("PubChem synonyms must be a list of text", "schema")
    return names[:limit]


def _get(url: str, transfers: list[http.Response] | None = None) -> PropertyResponse | None:
    if not url.startswith(BASE + "/"):
        raise ValueError(f"refusing a request outside the PubChem API: {url}")
    response = http.get(url, timeout_s=TIMEOUT_S)
    if transfers is not None:
        transfers.append(response)
    if response.failure_kind == "not_found":
        return None
    if response.body is None:
        raise SourceError(
            response.error or "PubChem retrieval failed", response.failure_kind or "network"
        )
    try:
        payload = json.loads(response.body)
    except (ValueError, UnicodeError) as error:
        raise SourceError(f"invalid PubChem JSON: {error}", "schema") from error
    if not isinstance(payload, dict):
        raise SourceError("PubChem JSON response must be a mapping", "schema")
    return PropertyResponse(response.url, response.body, payload, response)


def _number(value: object) -> float | None:
    if isinstance(value, bool):
        return None
    try:
        number = float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


# PubChem rounds molecular weight to a few significant figures.
MASS_TOLERANCE = 5e-3


def compare(
    identity: Identity,
    composition: dict[str, int] | None = None,
    registered_mass: float | None = None,
) -> str:
    """Whether the fetched entry is the compound the registry meant.

    Composition is checked before mass, because a name lookup can silently
    return a different compound: PubChem reads ``CO`` as cobalt, whose mass
    would otherwise just look like a disagreement.
    """

    if not identity.resolved:
        return "unresolved"
    if composition and parse_formula(identity.formula) != composition:
        return "wrong_compound"
    if registered_mass is None:
        return "fills_gap"
    if identity.mass_amu is None:
        return "no_mass"
    return (
        "agrees"
        if abs(identity.mass_amu - registered_mass) / registered_mass < MASS_TOLERANCE
        else "differs"
    )


def acquire(inputs: dict, requests: tuple[DataRequest, ...], out: Path) -> Acquired:
    wanted, report = _identity_queries(targets.items(inputs, requests))
    queries = list(dict.fromkeys(query for _, _, query in wanted))
    found = dict(zip(queries, fetch(queries), strict=True))
    data = Acquired(
        source={
            "provider": "pubchem",
            "source_type": "pubchem",
            "citation": inputs.get("citation", "PubChem PUG REST, identity only"),
        }
    )
    pages: list[snapshot.RawInput] = []
    archived_queries: set[str] = set()
    for entry, request, query in wanted:
        identity = found[query]
        summary, records = identity_result(entry, request, identity)
        report.append(summary)
        target = request.target.id if request else str(entry["id"])
        data.targets.append(target)
        data.add(records, target)
        if summary.get("structure_error"):
            for subject in [
                target,
                *(
                    record["species"]
                    for record in records
                    if "structure_identity" in record_quantities(record, data.kind)
                ),
            ]:
                data.failures[subject, "structure_identity"] = (
                    "identity_unresolved",
                    summary["structure_error"],
                )
        if summary["verdict"] in {"wrong_compound", "unresolved"}:
            data.failures[target, None] = source_issue(
                identity,
                summary.get("error") or "physical identity is unresolved",
                default="identity_unresolved",
            )
        elif identity.resolved:
            data.identities.add(target)
        originals, http_attempts = _pubchem_acquisition(identity, records, summary)
        if query not in archived_queries:
            pages.extend(originals)
            if http_attempts:
                data.source.setdefault("acquisition", {}).setdefault("http_attempts", []).extend(
                    http_attempts
                )
        archived_queries.add(query)
    for row in report:
        if row.get("verdict") == "not_applicable":
            data.targets.append(row["species"])
            data.failures[row["species"], None] = ("not_supported", row["error"])
    out.mkdir(parents=True, exist_ok=True)
    path = out / "identity.yaml"
    path.write_text(
        yamlio.dump({"identity": report}, sort_keys=False, allow_unicode=True), encoding="utf-8"
    )
    data.artifacts["identity"] = path
    data.pages = tuple(pages)
    return data


def _pubchem_acquisition(
    identity: Identity, records: list[dict], summary: dict
) -> tuple[tuple[snapshot.RawInput, ...], list[dict]]:
    primary = _pubchem_page(identity.response) if identity.response is not None else None
    originals, attempts = http_originals(identity.transfers, "pubchem", primary)
    if primary is not None:
        summary["acquisition"] = primary[1]
        originals = (primary, *originals)
        for record in records:
            record["source_declaration"]["acquisition"].update(primary[1])
    if attempts:
        summary["http_attempts"] = attempts
        for record in records:
            record["source_declaration"]["acquisition"]["http_attempts"] = attempts
    if identity.error:
        issues = [
            {
                "operation": "synonyms" if identity.resolved else "identity",
                "kind": identity.failure_kind,
                "reason": identity.error,
            }
        ]
        summary["acquisition_issues"] = issues
        for record in records:
            record["source_declaration"]["acquisition"]["issues"] = issues
    return originals, attempts


def _pubchem_page(response: PropertyResponse) -> snapshot.RawInput:
    raw, acquisition = snapshot.raw_input("pubchem-properties.json", response.body)
    acquisition["source_manifest"] = {
        "provider": "pubchem",
        "requested_url": response.url,
        "file": acquisition["input_name"],
        "sha256": acquisition["sha256"],
    }
    return raw, acquisition


def _identity_queries(items: list) -> tuple[list, list[dict]]:
    """Native aliases can be looked up without inventing their physical target."""
    queries: list[tuple[dict, targets.GroundRequest | None, str]] = []
    excluded: list[dict] = []
    for item in items:
        entry = item if isinstance(item, dict) else {"id": item}
        requested, reasons = targets.requests([entry])
        if requested:
            request = requested[0]
            queries.append((entry, request, request.query))
        elif parse_state_id(str(entry["id"])) is None:
            query = entry.get("query") or entry["id"]
            if not isinstance(query, str) or not query.strip():
                raise ValueError("PubChem query must be nonempty text")
            queries.append((entry, None, query))
        else:
            excluded.append(
                {"species": entry["id"], "verdict": "not_applicable", "error": reasons[0][1]}
            )
    return queries, excluded


def identity_result(
    entry: dict, request: targets.GroundRequest | None, identity: Identity
) -> tuple[dict, list[dict]]:
    summary = identity.declaration() | {
        "species": request.target.id if request is not None else entry["id"],
        "source_query": identity.species,
        "error": identity.error,
        "failure_kind": identity.failure_kind,
    }
    if alternatives := identity.alternatives():
        summary["alternatives"] = alternatives
    if request is None:
        return summary | {"verdict": "identity_only" if identity.resolved else "unresolved"}, []
    source_identity = {
        "molecularFormula": identity.formula,
        "inChI": identity.inchi,
        "inchikey": identity.inchikey,
        "smiles": identity.smiles,
        "connectivity_smiles": identity.connectivity_smiles,
        "other_names": identity.synonyms,
        "name": next(iter(identity.synonyms), None),
    }
    verdict = compare(identity, request.target.composition, entry.get("mass_amu"))
    if not identity.resolved:
        return summary | {"verdict": verdict}, []
    try:
        graph = _pubchem_graph(identity, request.target, summary)
        records = _pubchem_records(identity, request, source_identity, graph, verdict)
    except ValueError as error:
        # Auxiliary mass never identifies a mismatched chemical target.
        return summary | {
            "verdict": "wrong_compound" if verdict == "wrong_compound" else "unresolved",
            "error": str(error),
        }, []

    summary["verdict"] = verdict
    if records:
        summary["identified_target"] = graph.id if graph is not None else records[0]["species"]
    return summary, records


def _pubchem_graph(
    identity: Identity, target: StateCandidate, summary: dict
) -> StateCandidate | None:
    if sum(target.composition.values()) <= 1:
        return None
    if not identity.smiles:
        summary["structure_error"] = "source did not return full SMILES"
        return None
    if targets.smiles_omits_source_nuclides(identity.inchi, identity.smiles):
        raise ValueError("source InChI declares nuclides absent from its full SMILES")
    try:
        return bind_structure(target, identity.smiles)
    except StructureUnavailable as error:
        summary["structure_error"] = str(error)
        return None


def _pubchem_records(
    identity: Identity,
    request: targets.GroundRequest,
    source_identity: dict,
    graph: StateCandidate | None,
    verdict: str,
) -> list[dict]:
    source_fields: dict = {
        "status": "imported",
        "source": {
            "citation": f"PubChem PUG REST compound identity, CID {identity.cid}",
        },
        "source_declaration": identity.declaration(),
    }
    records = []
    if verdict in {"fills_gap", "agrees", "differs"} and identity.mass_amu is not None:
        records.append(
            source_fields
            | {
                "property": "mass_amu",
                "value": identity.mass_amu,
                "unit": "amu",
            },
        )
    graph_declaration = identity.smiles is not None and sum(request.target.composition.values()) > 1
    if graph_declaration:
        records.append(
            source_fields
            | {
                "review_scope": ["structure_identity"],
                "candidate_scope": "reference_only",
                "source": source_fields["source"]
                | {
                    "record_id": f"{identity.cid}:structure",
                    "url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{identity.cid}",
                },
                "source_declaration": {
                    "cid": identity.cid,
                    "formula": identity.formula,
                    "smiles": identity.smiles,
                    "inchi": identity.inchi,
                    "inchikey": identity.inchikey,
                },
            }
        )
    staged = targets.records_for(request, records, identity=source_identity)
    if graph is not None:
        # The validated source graph identifies all quantities from this CID.
        # Native identifiers remain in source_identity and the source declaration.
        for record in staged:
            record.update(species=graph.id, structure=graph.structure)
    elif graph_declaration:
        # Keep an unverified graph declaration independently of native-scoped
        # properties. Consumers must validate it before using it as model input.
        target = request.target
        structure = "smiles:" + str(identity.smiles)
        staged[-1].update(
            species=state_id(
                target.composition,
                target.charge,
                target.state.kind,
                target.state.label,
                scope=target.state.scope,
                lifetime_class=target.state.lifetime_class,
                identity_scope=target.identity_scope,
                phase=target.phase,
                structure=structure,
            ),
            structure=structure,
        )
    return staged


INPUT_FIELDS = frozenset(["citation", "queries", "species"])
FILE_FIELDS = frozenset(["species"])
