"""Convert selected levels of one neutral ExoMol diatomic spectrum.

The official definition supplies the isotopologue and column meanings. The
caller identifies the physical ground reference and a finite set of row IDs.
The resulting declarations enter the same review path as other excitation data.
"""

from __future__ import annotations

import bz2
import io
import math
import re
from collections import Counter
from dataclasses import dataclass, replace
from fractions import Fraction
from pathlib import Path

from acquire import snapshot
from acquire.results import Acquired
from reactgen import yamlio
from reactgen.chemistry import parse_state_id, state_id
from reactgen.data_requests import DataRequest
from reactgen.model import DiatomicQuantumAssignment, StateCandidate
from reactgen.structure import bind_structure

_ISOTOPE_GROUP = re.compile(r"\(([1-9][0-9]*)([A-Z][a-z]?)\)([1-9][0-9]*)?")
_SMILES_ISOTOPE = re.compile(r"\[([1-9][0-9]*)([A-Z][a-z]?)")
_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
_CORE_COLUMNS = ("ID", "E", "gtot", "J", "v")
_OPEN_SHELL_ASSIGNMENT = ("ElecState", "+/-", "e/f")
_HUND_A = ("hunda:Lambda", "hunda:Sigma", "hunda:Omega")
_HUND_B = ("hundb:Fi", "hundb:N")
_AUXILIARY = {"unc", "tau", "gfactor", "Auxiliary:SourceType", "Auxiliary:Ecal"}
# SourceType codes in the open-shell ExoMol definitions. Preserve the raw
# code even where several origins use the same common method.
_SOURCE_METHOD = {"Ma": "evaluated", "EH": "evaluated", "Ca": "calculated", "IE": "calculated"}


@dataclass(frozen=True)
class Definition:
    isotopes: Counter[tuple[str, str]]
    slug: str
    dataset: str
    release: int
    count: int
    columns: tuple[str, ...]
    electronic_axes: tuple[str, ...]


@dataclass(frozen=True)
class Level:
    id: int
    energy: float
    degeneracy: int
    j: Fraction
    v: int
    parity: str
    raw: str
    electronic: tuple[tuple[str, str], ...] = ()
    uncertainty: float | None = None
    source_type: str | None = None

    @property
    def assignment(self) -> tuple[int, Fraction, str, tuple[tuple[str, str], ...]]:
        return self.v, self.j, self.parity, self.electronic


def records(
    definition_file: Path,
    states_file: Path,
    ground_id: str,
    ground_row: int,
    selected_rows: list[int],
) -> tuple[dict, list[dict]]:
    """Read local official files and preserve selected rows and their reference."""
    requested = set(selected_rows)
    if (
        not requested
        or len(requested) != len(selected_rows)
        or min(requested | {ground_row}) <= 0
        or ground_row in requested
    ):
        raise ValueError("select unique positive excited row IDs separately from the ground row")
    definition_bytes, definition_acquisition = snapshot.input_acquisition(definition_file)
    definition = _definition(yamlio.load(definition_bytes.decode("utf-8")))
    stem = f"{definition.slug}__{definition.dataset}"
    if definition_file.name != stem + ".def.json" or states_file.name not in {
        stem + ".states",
        stem + ".states.bz2",
    }:
        raise ValueError(
            "ExoMol definition and states filenames must match the isotope and dataset"
        )
    ground = _ground(ground_id, definition.isotopes)
    states_bytes, states_acquisition = snapshot.input_acquisition(states_file)
    levels, count = _read_levels(
        states_bytes, states_file.suffix == ".bz2", definition, requested | {ground_row}
    )
    reference = levels[ground_row]
    if reference.energy != 0 or reference.v != 0:
        raise ValueError("the specified ground row must be the unique E=0, v=0 level")
    if definition.electronic_axes:
        if not dict(reference.electronic)["ElecState"].startswith("X"):
            raise ValueError("the open-shell E=0 row must identify the ground electronic term X")
    elif reference.j != 0:
        raise ValueError("the closed-shell ground row must have J=0")
    ground = _reference_ground(ground, reference)
    source = {
        "source_type": "exomol",
        "provider": "exomol",
        "collection": definition.dataset,
        "release": str(definition.release),
        "citation": f"ExoMol {definition.slug} {definition.dataset}",
        "url": (
            f"https://exomol.com/data/molecules/{ground.id.split('@', 1)[0]}/"
            f"{definition.slug}/{definition.dataset}/"
        ),
    }
    # The caller keeps the original files; the snapshot contains only row
    # evidence and identification of the original bytes, without a raw copy.
    for acquisition in (definition_acquisition, states_acquisition):
        acquisition.pop("raw_path")
    declaration = {
        "isotopologue": definition.slug,
        "ground": _level_source(reference) | {"state": ground.id, "requested_state": ground_id},
        "definition_file": definition_acquisition,
        "states_file": states_acquisition
        | {"declared_rows": definition.count, "parsed_rows": count},
    }
    return source, [
        _record(ground, levels[row], reference, declaration) for row in sorted(requested)
    ]


def _mapping(parent: object, field: str) -> dict:
    child = parent.get(field) if isinstance(parent, dict) else None
    if not isinstance(child, dict):
        raise ValueError(f"ExoMol definition needs a {field} mapping")
    return child


def _definition(document: object) -> Definition:
    isotope = _mapping(document, "isotopologue")
    dataset = _mapping(document, "dataset")
    states = _mapping(dataset, "states")
    fields = states.get("states_file_fields")
    if not isinstance(fields, list) or any(
        not isinstance(field, dict) or not isinstance(field.get("name"), str) for field in fields
    ):
        raise ValueError("ExoMol definition needs named states_file_fields")
    names = tuple(field["name"] for field in fields)
    if states.get("hyperfine_resolved_dataset") is not False:
        raise ValueError("ExoMol hyperfine-resolved spectra are unsupported")
    electronic_axes = _electronic_axes(states.get("quantum_case_label"), names)
    slug = _dataset_name(isotope, "iso_slug")
    name = _dataset_name(dataset, "name")
    count, release = states.get("number_of_states"), dataset.get("version")
    if type(count) is not int or count <= 0 or type(release) is not int or release <= 0:
        raise ValueError("ExoMol definition needs a positive states count and dataset version")
    inchi = isotope.get("inchi")
    if (
        not isinstance(inchi, str)
        or not inchi.startswith("InChI=1S/")
        or re.search(r"/[qp][^/]+", inchi)
    ):
        raise ValueError("ExoMol definition must identify a neutral isotopologue")
    return Definition(
        _isotope_formula(isotope.get("iso_formula")),
        slug,
        name,
        release,
        count,
        names,
        electronic_axes,
    )


def _electronic_axes(case: object, names: tuple[str, ...]) -> tuple[str, ...]:
    if case == "dcs" and names in (_CORE_COLUMNS, (*_CORE_COLUMNS, "e/f")):
        return ()
    if case == "dos" and len(set(names)) == len(names):
        # ExoMol declares the coupling scheme in namespaced quantum numbers.
        for scheme in (_HUND_A, _HUND_B):
            axes = (*_OPEN_SHELL_ASSIGNMENT, *scheme)
            required = {*_CORE_COLUMNS, *axes}
            if required <= set(names) <= required | _AUXILIARY:
                return axes
    raise ValueError(
        "supported ExoMol spectra need diatomic ID/E/gtot/J/v and, for open shells, "
        "electronic term, parities and complete Hund case (a) or (b) labels"
    )


def _dataset_name(declaration: dict, key: str) -> str:
    value = declaration.get(key)
    if not isinstance(value, str) or not _NAME.fullmatch(value):
        raise ValueError(f"invalid ExoMol definition {key}")
    return value


def _isotope_formula(formula: object) -> Counter[tuple[str, str]]:
    if not isinstance(formula, str):
        raise ValueError("ExoMol definition needs a diatomic isotope formula")
    groups = list(_ISOTOPE_GROUP.finditer(formula))
    counts: Counter[tuple[str, str]] = Counter()
    for match in groups:
        mass, symbol, number = match.groups()
        counts[mass, symbol] += int(number or 1)
    if "".join(match[0] for match in groups) != formula or sum(counts.values()) != 2:
        raise ValueError("ExoMol definition needs a neutral diatomic isotope formula")
    return counts


def _ground(identifier: str, isotopes: Counter[tuple[str, str]]) -> StateCandidate:
    state = parse_state_id(identifier)
    if (
        state is None
        or state.charge != 0
        or state.phase != "gas"
        or state.state.kind != "ground"
        or state.state.scope not in {"level", "term"}
        or state.structure is None
        or not state.structure.startswith("smiles:")
    ):
        raise ValueError("specify a neutral gas ground state with explicit isotope SMILES")
    bound = bind_structure(state, state.structure.removeprefix("smiles:"))
    structure = bound.structure or ""
    if (
        "." in structure
        or "~" in structure
        or Counter(_SMILES_ISOTOPE.findall(structure)) != isotopes
    ):
        raise ValueError("ground SMILES must be one diatom with the ExoMol isotope inventory")
    return bound


def _reference_ground(ground: StateCandidate, reference: Level) -> StateCandidate:
    """Retain the selected source row's assignment in its ground endpoint.

    A bare ground input leaves these quantum numbers unspecified. An explicit
    assignment is an assertion to check against the row, not permission to
    replace a different electronic, rotational or vibrational reference.
    """
    assignment = _quantum_assignment(reference)
    if (
        ground.state.label
        and DiatomicQuantumAssignment.from_label(ground.state.label) != assignment
    ):
        raise ValueError(
            "the declared ground quantum assignment differs from the ExoMol ground row"
        )
    state = replace(ground.state, label=assignment.label, scope="level")
    return replace(
        ground,
        id=state_id(
            ground.composition,
            ground.charge,
            state.kind,
            state.label,
            scope=state.scope,
            lifetime_class=state.lifetime_class,
            identity_scope=ground.identity_scope,
            phase=ground.phase,
            structure=ground.structure,
        ),
        state=state,
    )


def _read_levels(
    data: bytes, compressed: bool, definition: Definition, selected: set[int]
) -> tuple[dict[int, Level], int]:
    raw = io.BytesIO(data)
    binary = bz2.BZ2File(raw) if compressed else raw
    try:
        with io.TextIOWrapper(binary, encoding="utf-8") as stream:
            return _selected_levels(stream, definition, selected)
    except EOFError as error:
        raise ValueError("truncated ExoMol states file") from error


def _selected_levels(
    stream: io.TextIOWrapper, definition: Definition, selected: set[int]
) -> tuple[dict[int, Level], int]:
    seen: set[int] = set()
    assignments: Counter[tuple] = Counter()
    found = {}
    zero = 0
    for number, raw in enumerate(stream, 1):
        if not raw.strip():
            continue
        level = _level(raw.rstrip(), number, definition)
        if level.id in seen:
            raise ValueError(f"duplicate ExoMol state ID {level.id}")
        seen.add(level.id)
        assignments[level.assignment] += 1
        zero += level.energy == 0
        if level.id in selected:
            found[level.id] = level
    if zero != 1:
        raise ValueError("ExoMol states must have a unique energy zero")
    if missing := selected - found.keys():
        raise ValueError(f"ExoMol states missing requested rows: {sorted(missing)}")
    if any(assignments[level.assignment] != 1 for level in found.values()):
        raise ValueError("selected ExoMol quantum assignment is ambiguous")
    if definition.electronic_axes and len(seen) != definition.count:
        raise ValueError("ExoMol open-shell row count differs from the declared states count")
    return found, len(seen)


def _level(raw: str, number: int, definition: Definition) -> Level:
    cells = raw.split()
    if len(cells) != len(definition.columns):
        raise ValueError(f"ExoMol states line {number} does not match the declared columns")
    cells_by_name = dict(zip(definition.columns, cells, strict=True))
    cell = cells_by_name.__getitem__
    try:
        electronic = _assignment(cells_by_name, definition.electronic_axes)
        j = Fraction(cell("J"))
        uncertainty = float(cell("unc")) if "unc" in cells_by_name else None
        if uncertainty is not None and math.isnan(uncertainty):
            uncertainty = None  # Missing auxiliary uncertainty is not a zero error bar.
        row = Level(
            int(cell("ID")),
            float(cell("E")),
            int(cell("gtot")),
            j,
            int(cell("v")),
            cells_by_name.get("e/f", ""),
            raw,
            electronic,
            uncertainty,
            cells_by_name.get("Auxiliary:SourceType"),
        )
    except (ValueError, ZeroDivisionError) as error:
        raise ValueError(f"invalid numeric value in ExoMol states line {number}") from error
    if (
        min(row.id, row.degeneracy) <= 0
        or not math.isfinite(row.energy)
        or min(row.energy, row.v) < 0
        or row.j < 0
        or j.denominator not in ({1, 2} if electronic else {1})
        or ("e/f" in cells_by_name and row.parity not in {"e", "f"})
        or ("+/-" in cells_by_name and cell("+/-") not in {"+", "-"})
        or (uncertainty is not None and (not math.isfinite(uncertainty) or uncertainty < 0))
    ):
        raise ValueError(f"invalid level in ExoMol states line {number}")
    return row


def _assignment(cells: dict[str, str], axes: tuple[str, ...]) -> tuple[tuple[str, str], ...]:
    # Normalize numeric labels so alternate decimal spellings cannot conceal a
    # duplicate state identity. Preserve the original row separately.
    return tuple(
        (key, str(Fraction(cells[key])) if key.startswith(("hunda:", "hundb:")) else cells[key])
        for key in axes
    )


def _level_source(level: Level) -> dict:
    quantum = dict(level.electronic) | {"v": level.v, "J": str(level.j)}
    if level.parity:
        quantum["e/f"] = level.parity
    source = {"row_id": level.id, "row": level.raw, "quantum_assignment": quantum}
    if level.source_type is not None:
        source["energy_source_type"] = level.source_type
    return source


def _quantum_assignment(level: Level) -> DiatomicQuantumAssignment:
    assignments = dict(level.electronic)
    return DiatomicQuantumAssignment(
        level.v,
        level.j,
        assignments.get("ElecState"),
        level.parity or None,
        assignments.get("+/-"),
        tuple((name, Fraction(value)) for name, value in level.electronic if ":" in name),
    )


def _record(ground: StateCandidate, level: Level, reference: Level, declaration: dict) -> dict:
    assignment = _quantum_assignment(level)
    # This is a level identity, independent of the reference used for a gap.
    # The transition's changing axes are determined from both endpoints later.
    kind = "rovibronic"
    record = {
        "species": state_id(
            ground.composition,
            ground.charge,
            kind,
            assignment.label,
            scope="level",
            structure=ground.structure,
        ),
        "phase": "gas",
        "property": "excitation_energy_eV",
        "value": level.energy,
        "unit": "cm^-1",
        "related_state": ground.id,
        "J": str(level.j),
        "status": "imported",
        "candidate_scope": "nominate",
        "source_declaration": declaration | _level_source(level),
    }
    if level.electronic:
        record.update(
            definition="level_energy_above_ground",
            term=assignment.electronic_term,
            review_scope=["excitation_energy_eV"],
            candidate_scope="reference_only",
        )
        if level.source_type is not None and level.source_type in _SOURCE_METHOD:
            record["method"] = _SOURCE_METHOD[level.source_type]
    if level.uncertainty is not None:
        record["uncertainty"] = {"absolute": level.uncertainty, "unit": "cm^-1"}
    return record


def acquire(inputs: dict, requests: tuple[DataRequest, ...], out: Path) -> Acquired:
    source, converted = records(
        Path(inputs["definition"]),
        Path(inputs["states"]),
        inputs["ground"],
        inputs["ground_row"],
        inputs["rows"],
    )
    if inputs.get("citation") is not None:
        source = source | {"citation": inputs["citation"]}
    return Acquired(source=source, records=converted, targets=[r["species"] for r in converted])


INPUT_FIELDS = frozenset(["citation", "definition", "ground", "ground_row", "rows", "states"])
FILE_FIELDS = frozenset(["definition", "states"])
