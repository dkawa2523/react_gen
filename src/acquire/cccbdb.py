"""Read measured neutral-ground polarizabilities from a CCCBDB list page.

Preserve the listed state, identity and reference. A composition match narrows
the lookup but does not resolve competing structures. No calculated per-species
values or excited/ionic substitutions are fetched implicitly.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

from acquire import download, snapshot, targets
from acquire.results import Acquired, http_originals, source_issue
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataRequest
from reactgen.naming import parse_formula

LIST_URL = "https://cccbdb.nist.gov/pollistx.asp"
# formula, name, electronic state, point group, value, reference
COLUMNS = 5
ROW = re.compile(r"<tr[^>]*>(.*?)</tr>", re.S | re.I)
CELL = re.compile(r"<t[dh][^>]*>(.*?)</t[dh]>", re.S | re.I)
TAG = re.compile(r"<.*?>", re.S)
NUMBER = re.compile(r"-?\d+\.?\d*")


@dataclass(frozen=True)
class Listed:
    """One species as CCCBDB states it, in cubic angstrom."""

    formula: str
    name: str
    polarizability_A3: float
    reference: str = ""
    electronic_state: str = ""
    point_group: str = ""


def parse(body: str) -> list[Listed]:
    """The data rows of a CCCBDB list page, ignoring its navigation.

    The page wraps its menu in tables too, so rows are recognised by shape --
    six cells with a bare number in the fifth -- rather than by position. A
    layout change drops rows rather than importing the navigation as chemistry.
    """

    found = []
    for row in ROW.findall(body):
        cells = [TAG.sub("", cell).replace("&nbsp;", " ").strip() for cell in CELL.findall(row)]
        if len(cells) <= COLUMNS or not NUMBER.fullmatch(cells[COLUMNS - 1]):
            continue
        found.append(
            Listed(
                formula=cells[0],
                name=cells[1],
                polarizability_A3=float(cells[COLUMNS - 1]),
                reference=cells[COLUMNS] if len(cells) > COLUMNS else "",
                electronic_state=cells[2],
                point_group=cells[3],
            )
        )
    return found


def composition(formula: str) -> tuple[tuple[str, int], ...] | None:
    """A CCCBDB formula as element counts, or None if it is not one.

    Matching on the written formula misses more than it catches: CCCBDB spells
    thionyl fluoride `F2SO` and this registry spells it `SOF2`, so a string
    comparison reports a species as unlisted while its value sits in the table.
    Atom counts are the same in either spelling.

    Anything with a charge, a phase or a structural marker is refused rather
    than guessed at -- the list is neutral ground states, and a row this cannot
    read is a row to leave alone.
    """

    counts = parse_formula(formula)
    return tuple(sorted(counts.items())) if counts else None


def records(
    found: list[Listed],
    wanted: dict[tuple, str],
    citation: str,
    source_species: dict[tuple, str] | None = None,
) -> list[dict]:
    """Property records for `rgen ingest`, keyed by composition.

    `wanted` maps a composition to the id to record it under, so the caller
    decides what may take a value. Charge and excitation require separate
    measurements. Multiple structures or states require an explicit source
    species name; composition alone does not choose one.
    """

    out = []
    identities: dict[tuple, set[tuple[str, str, str]]] = {}
    for item in found:
        if (key := composition(item.formula)) is not None:
            identities.setdefault(key, set()).add(
                (item.name, item.electronic_state, item.point_group)
            )
    for item in found:
        key = composition(item.formula)
        if key is None:
            continue
        species_id = wanted.get(key)
        if species_id is None:
            continue
        identity = (source_species or {}).get(key)
        if identity and item.name != identity:
            continue
        if not identity and len(identities[key]) > 1:
            continue
        state = parse_state_id(species_id)
        if state is None or state.charge or state.state.kind != "ground" or state.phase != "gas":
            continue
        if tuple(sorted(state.composition.items())) != key:
            raise ValueError("CCCBDB requested composition contradicts its physical target")
        out.append(
            {
                "species": species_id,
                "property": "polarizability_A3",
                "value": item.polarizability_A3,
                "unit": "A3",
                "phase": "gas",
                "source_species": item.name,
                "source_identity": {"molecularFormula": item.formula, "name": item.name},
                "structure": identity or state.structure,
                "electronic_state": item.electronic_state,
                "source": {
                    "citation": f"{citation}; {item.name} listed as {item.formula}"
                    + (f", {item.reference}" if item.reference else "")
                },
            }
        )
    return out


def acquire(inputs: dict, requests: tuple[DataRequest, ...], out: Path) -> Acquired:
    data = Acquired()
    requested = targets.ground_inputs(inputs, requests, data)
    citation = inputs.get("citation", f"NIST CCCBDB experimental polarizability list, {LIST_URL}")
    data.source = {"provider": "nist_cccbdb", "source_type": "cccbdb", "citation": citation}
    found, issue = acquire_page(inputs, data)
    for request in requested:
        if issue:
            data.failures[request.target.id, None] = issue
            continue
        key = tuple(sorted(request.target.composition.items()))
        identity = request.declared.get("query") or request.target.structure
        converted = records(
            found, {key: request.target.id}, citation, {key: identity} if identity else None
        )
        data.add(targets.records_for(request, converted), request.target.id)
    return data


def acquire_page(inputs: dict, data: Acquired) -> tuple[list[Listed], tuple[str, str] | None]:
    """Acquire the shared training/measurement page without discarding its originals."""
    if inputs.get("page"):
        data.raw = snapshot.input_acquisition(Path(inputs["page"]))
        data.pages = snapshot.acquisition_pages(Path(inputs["page"]), data.raw[1])
    else:
        got = download.fetch(LIST_URL, expect="html")
        attempts: list[dict] = []
        if got.body is not None:
            data.raw = snapshot.raw_input("cccbdb.html", got.body)
        if got.response is not None:
            data.pages, attempts = http_originals(
                (got.response,), "nist_cccbdb", (data.raw,) if data.raw else ()
            )
        if data.raw is None:
            data.source["acquisition"] = {"http_attempts": attempts}
            return [], source_issue(got, got.error or "no CCCBDB response body")
        data.raw[1]["source_manifest"] = {
            "provider": "nist_cccbdb",
            "requested_url": LIST_URL,
            "final_url": got.url,
            "file": "cccbdb.html",
            "sha256": data.raw[1]["sha256"],
            "retrieved_at": datetime.now(UTC).isoformat(),
        }
        if attempts:
            data.raw[1]["http_attempts"] = attempts
    return parse(data.raw[0].decode("utf-8", "replace")), None


INPUT_FIELDS = frozenset(["citation", "page", "queries", "species"])
FILE_FIELDS = frozenset(["page", "species"])
