"""Calculate 0 K gas-state relations and stage them for quantity-level review."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from hashlib import sha256
from math import fsum
from pathlib import Path
from time import perf_counter
from typing import cast

from reactgen import yamlio
from reactgen.balance import conservation
from reactgen.calculation_inputs import Model
from reactgen.case import RequestedReaction
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataAttempt, DataRequest, normalize_request
from reactgen.energy import charge_pair_requires_name
from reactgen.model import ELECTRON
from reactgen.records import (
    FormationReference,
    Property,
    normalized_property,
    property_has_point_qualifier,
)
from reactgen.stationary_models import SPIN_SQUARED_TOLERANCE, zero_point_eV
from reactgen.thermo import complete_formation_reference, net_stoichiometry
from reactgen.units import energy_eV
from reactgen_compute.archive import (
    archive_input,
    asset_reference,
    calculation_files,
    endpoint_files,
    publish_calculation,
)
from reactgen_compute.errors import CalculationInputError
from reactgen_compute.psi4 import BackendError, Psi4, StationaryPoint
from reactgen_compute.states import (
    StateInput,
    load_states,
    match_geometry,
    nuclear_counts,
    nuclear_identity,
)

REACTION_VALUES = {"delta_e_eV", "dissociation_energy_eV"}
CHARGE_VALUES = {"ionization_energy_eV": 1, "electron_affinity_eV": -1}
FORMATION = "enthalpy_formation_eV"
HARTREE_EV = cast(float, energy_eV(1.0, "Hartree"))


@dataclass(frozen=True)
class Quantity:
    name: str
    coefficients: dict[str, float]
    target: str
    related: str | None = None
    reaction: RequestedReaction | None = None
    atomic_formation: AtomicFormation | None = None


@dataclass(frozen=True)
class AtomicFormation:
    reference: FormationReference
    value_eV: float
    declarations: tuple[dict, ...]


def _canonical_state(value: object) -> str:
    state = parse_state_id(value) if isinstance(value, str) else None
    if state is None or state.id == ELECTRON:
        raise ValueError(f"{value!r} must identify a material state")
    return state.id


def _load_quantity(document: object, inputs: dict[str, StateInput]) -> Quantity:
    if not isinstance(document, dict):
        raise ValueError("each quantities entry must be a mapping")
    name = document.get("quantity")
    if not isinstance(name, str):
        raise ValueError("quantity must be named explicitly")
    if name in REACTION_VALUES:
        result = reaction_quantity(name, document)
    elif name in CHARGE_VALUES:
        result = _charge_quantity(name, document, inputs)
    elif name == FORMATION:
        result = _formation_quantity(document, inputs)
    else:
        raise ValueError(f"unsupported 0 K quantity: {name}")
    if missing := result.coefficients.keys() - inputs.keys():
        raise ValueError("no same-state endpoint geometry for " + ", ".join(sorted(missing)))
    return result


def reaction_quantity(name: str, document: dict) -> Quantity:
    if set(document) - {"quantity", "reaction", "process", "stabilization"}:
        raise ValueError(f"{name} requires a reaction, process and optional stabilization")
    equation, process = document.get("reaction"), document.get("process")
    if not isinstance(equation, str) or not isinstance(process, str):
        raise ValueError(f"{name} requires a reaction and process")
    request = RequestedReaction(equation, process, document.get("stabilization"))
    reaction = request.candidate
    terms = reaction.reactants + reaction.products
    if not reaction.reactants or not reaction.products or any(int(t.n) != t.n for t in terms):
        raise ValueError("0 K endpoint differences require a complete integer gas equation")
    balance = conservation(reaction.reactants, reaction.products, {s.id: s for s in request.states})
    if (
        not balance.elements_conserved
        or not balance.charge_conserved
        or (balance.isotope_conflicts or balance.isotope_unresolved)
    ):
        raise ValueError(
            f"element, charge and declared isotope inventories must balance: {request.equation}"
        )
    if name == "dissociation_energy_eV" and (
        reaction.third_body is not None
        or len(reaction.reactants) != 1
        or reaction.reactants[0].n != 1
        or sum(term.n for term in reaction.products) < 2
        or any(term.species == ELECTRON for term in terms)
    ):
        raise ValueError("D0 requires one parent and multiple material fragments")
    coefficients = net_stoichiometry(reaction)
    coefficients.pop(ELECTRON, None)  # At-rest free electron on the common separated 0 K scale.
    return Quantity(name, coefficients, request.equation, reaction=request)


def _charge_quantity(name: str, document: dict, inputs: dict[str, StateInput]) -> Quantity:
    if set(document) != {"quantity", "state", "related_state"}:
        raise ValueError(f"{name} needs state and related_state")
    initial = _canonical_state(document["state"])
    final = _canonical_state(document["related_state"])
    if initial not in inputs or final not in inputs:
        raise ValueError(f"{name} needs declared geometries for {initial} and {final}")
    start, end = inputs[initial].state, inputs[final].state
    change = CHARGE_VALUES[name]
    if charge_pair_requires_name(start, end, name) is None:
        raise ValueError(f"{name} requires the corresponding intact nuclear system and charge step")
    if any(inputs[initial].geometry.mass_numbers):
        first, _ = nuclear_identity(start, inputs[initial].geometry)
        second, _ = nuclear_identity(end, inputs[final].geometry)
        if first != second:
            raise ValueError(f"{name} requires the same isotope-labelled nuclear connectivity")
    return Quantity(name, {initial: -change, final: change}, initial, related=final)


def _formation_quantity(document: dict, inputs: dict[str, StateInput]) -> Quantity:
    if set(document) != {"quantity", "state", "atomic_references"}:
        raise ValueError(f"{FORMATION} needs state and atomic_references")
    target = _canonical_state(document["state"])
    if (
        target not in inputs
        or inputs[target].state.charge
        or len(inputs[target].geometry.atoms) < 2
    ):
        raise ValueError("0 K atomization requires a neutral molecular target with a geometry")
    source = document["atomic_references"]
    if not isinstance(source, list) or not source:
        raise ValueError("supply reviewed 0 K atomic references")
    counts = nuclear_counts(inputs[target].geometry)
    reference: FormationReference | None = None
    totals = []
    coefficients: dict[str, float] = {target: 1.0}
    for item in source:
        atomic_id, value, ref = _atomic_reference(item, inputs)
        ((nucleus, _),) = nuclear_counts(inputs[atomic_id].geometry).items()
        if (count := counts.pop(nucleus, 0)) == 0:
            raise ValueError(
                "atomic references must uniquely cover the target elements and isotopes"
            )
        if reference is not None and ref != reference:
            raise ValueError(
                "atomic formation references must share the same 0 K standard reference"
            )
        reference = ref
        totals.append(count * value)
        coefficients[atomic_id] = -count
    if counts or reference is None:
        raise ValueError("provide a 0 K formation reference for every target element and isotope")
    atomic = AtomicFormation(reference, fsum(totals), tuple(source))
    return Quantity(FORMATION, coefficients, target, atomic_formation=atomic)


def atomic_reference_property(document: dict) -> Property:
    return normalized_property(
        {key: value for key, value in document.items() if key != "state"}, quantity=FORMATION
    )


def _atomic_reference(
    document: object, inputs: dict[str, StateInput]
) -> tuple[str, float, FormationReference]:
    if not isinstance(document, dict) or "state" not in document:
        raise ValueError(
            "each atomic reference requires a state and its scientific Property declaration"
        )
    target = _canonical_state(document["state"])
    if (
        target not in inputs
        or inputs[target].state.charge
        or len(inputs[target].geometry.atoms) != 1
    ):
        raise ValueError(f"{target}: an atomic reference must match a neutral atom with a geometry")
    prop = atomic_reference_property(document)
    value = None if prop.value is None else energy_eV(prop.value, prop.unit)
    ref = prop.formation_reference
    if (
        value is None
        or ref is None
        or ref.temperature_K != 0
        or not complete_formation_reference(ref, 0, all_gas=True)
        or not prop.reviewed_for(FORMATION)
        or not property_has_point_qualifier(prop)
        or not prop.provenance.provider
        or not (prop.provenance.record_id or prop.provenance.url or prop.provenance.citation)
    ):
        raise ValueError(
            f"{target}: needs a reviewed atomic formation value with 0 K reference and source"
        )
    # This neutral cycle does not consume any electron-convention fields.
    return target, value, FormationReference(ref.temperature_K, ref.basis, ref.standard_pressure_Pa)


def _calculate_state(
    item: StateInput, backend: Psi4, log: Path, output: Path, refinement: Psi4 | None = None
) -> tuple[StationaryPoint | None, StationaryPoint | None, dict]:
    start = perf_counter()
    details: dict = {
        "atoms": item.geometry.atoms,
        "charge": item.geometry.charge,
        "multiplicity": item.geometry.multiplicity,
        "mass_numbers": item.geometry.mass_numbers,
        "electronic_state": item.electronic_state,
        **(
            {"electronic_state_records": item.electronic_state_records}
            if item.electronic_state_records
            else {}
        ),
        "spin_squared_tolerance": SPIN_SQUARED_TOLERANCE,
    }
    if item.geometry_source is not None:
        details["geometry_source"] = item.geometry_source
    baseline = None
    stage = "stationary_point"
    try:
        computed = backend.minimum(item.geometry, log)
        details["spin_squared"] = computed.spin_squared
        stage = "state_identity"
        try:
            match_geometry(item.state, item.geometry, computed.geometry_bohr, units="bohr")
        except ValueError as error:
            raise BackendError(str(error)) from error
        stage = "reference_spin"
        computed.require_reference_spin(item.geometry.multiplicity)
        baseline = computed
        if refinement is not None:
            stage = "electronic_refinement"
            computed = _refine_state(item, computed, refinement, details, log, output)
    except BackendError as error:
        details.update(status="unavailable", reason=str(error), failure_stage=stage)
        result = None
    else:
        result = computed
        details.update(_point_values(result))
    if baseline is not None and refinement is not None:
        details["baseline"] = _point_values(baseline)
    if log.is_file():
        details["output"] = asset_reference(log, output)
    details["wall_time_s"] = perf_counter() - start
    return result, baseline, details


def _point_values(point: StationaryPoint) -> dict:
    electronic = point.energy_hartree * HARTREE_EV
    zpe = zero_point_eV(point.frequencies_cm)
    return {
        "status": "computed",
        "geometry_bohr": point.geometry_bohr,
        "masses_amu": point.masses_amu,
        "energy_hartree": point.energy_hartree,
        "frequencies_cm": point.frequencies_cm,
        "spin_squared": point.spin_squared,
        "electronic_energy_eV": electronic,
        "zpe_eV": zpe,
        "e0_eV": electronic + zpe,
    }


def _refine_state(
    item: StateInput,
    minimum: StationaryPoint,
    backend: Psi4,
    details: dict,
    log: Path,
    output: Path,
) -> StationaryPoint:
    electronic_log = log.with_stem(f"{log.stem}-electronic")
    refinement: dict = {
        "stationary_energy_hartree": minimum.energy_hartree,
        "stationary_spin_squared": minimum.spin_squared,
        "options": backend.options(item.geometry),
    }
    details["electronic_refinement"] = refinement
    try:
        result = backend.refine(item.geometry, minimum, electronic_log)
        refinement["spin_squared"] = result.spin_squared
        result.require_reference_spin(item.geometry.multiplicity)
        return result
    except BackendError as error:
        raise BackendError(f"electronic refinement failed: {error}") from error
    finally:
        if electronic_log.is_file():
            refinement["output"] = asset_reference(electronic_log, output)


def _quantity_result(
    quantity: Quantity, points: dict[str, StationaryPoint]
) -> tuple[dict, float | None]:
    result: dict = {"quantity": quantity.name, "target": quantity.target, "unit": "eV"}
    if quantity.related is not None:
        result["related_state"] = quantity.related
    if missing := sorted(quantity.coefficients.keys() - points.keys()):
        return result | {"status": "unavailable", "missing_endpoints": missing}, None
    # Difference the native energies before conversion and keep ZPE independent.
    electronic = fsum(points[key].energy_hartree * n for key, n in quantity.coefficients.items())
    zpe = fsum(
        zero_point_eV(points[key].frequencies_cm) * n for key, n in quantity.coefficients.items()
    )
    atomic = quantity.atomic_formation
    value = fsum((electronic * HARTREE_EV, zpe, atomic.value_eV if atomic else 0.0))
    result |= {
        "status": "computed",
        "electronic_difference_eV": electronic * HARTREE_EV,
        "zero_point_difference_eV": zpe,
        "value": value,
    }
    if atomic is not None:
        result["atomic_formation_sum_eV"] = atomic.value_eV
        result["formation_reference"] = asdict(atomic.reference)
        result["atomic_references"] = list(atomic.declarations)
        result["model_scope"] = (
            "neutral atomization; atom term and fine-structure correspondence require review"
        )
    elif quantity.name == "electron_affinity_eV":
        result["model_scope"] = (
            "finite-basis adiabatic difference; electron binding requires independent review"
        )
    if quantity.name in CHARGE_VALUES and value <= 0:
        result["status"] = "unavailable"
        result["reason"] = (
            "the calculated difference does not support the declared bound charge step"
        )
        return result, None
    return result, value


def _snapshot_record(
    quantity: Quantity, value: float, declaration: dict, source: dict, report: dict
) -> dict:
    prop = {
        "value": value,
        "unit": "eV",
        "method": "calculated",
        "tier": "imported",
        "status": "imported",
        "source": source,
        "source_declaration": declaration,
    }
    record: dict = {
        "method": "calculated",
        "tier": "imported",
        "status": "imported",
        "source": source,
        "source_declaration": declaration,
    }
    if request := quantity.reaction:
        record.update(
            reaction=request.equation,
            family=request.candidate.family,
            type=request.process,
            stabilization=request.stabilization,
            channel_scope="energy_relation",
            energy_properties={
                "delta_e_eV": prop
                | {
                    "definition": "products_minus_reactants",
                    "formation_reference": {"temperature_K": 0},
                    "review_scope": ["delta_e_eV"],
                },
            },
        )
        return record
    state_record = (
        record
        | prop
        | {
            "species": quantity.target,
            "phase": "gas",
            "property": quantity.name,
            "review_scope": [quantity.name],
        }
    )
    if quantity.atomic_formation is not None:
        return state_record | {"formation_reference": asdict(quantity.atomic_formation.reference)}
    definition = "atomic" if len(report["states"][quantity.target]["atoms"]) == 1 else "adiabatic"
    return state_record | {"definition": definition, "related_state": quantity.related}


def _scientific_records(
    quantities: list[Quantity],
    points: dict[str, StationaryPoint],
    report: dict,
    source: dict,
    baseline: dict[str, StationaryPoint] | None,
) -> tuple[list[dict], int]:
    records: list[dict] = []
    completed = 0
    outputs = []
    for quantity in quantities:
        result, value = _quantity_result(quantity, points)
        staged = [] if value is None else [_stage_record(quantity, result, value, report, source)]
        if baseline is not None and quantity.coefficients:
            original, original_value = _quantity_result(quantity, baseline)
            result = result | {"baseline": original}
            if value is not None and original_value is not None:
                result["difference_from_baseline_eV"] = value - original_value
                staged.append(
                    _stage_record(quantity, original, original_value, report, source, baseline=True)
                )
            else:
                staged = []
        if staged:
            completed += 1
        outputs.append(list(range(len(records), len(records) + len(staged))))
        records.extend(staged)
        report["quantities"].append(result)
    report["snapshot_outputs"] = outputs
    return records, completed


def _stage_record(
    quantity: Quantity,
    result: dict,
    value: float,
    report: dict,
    source: dict,
    *,
    baseline: bool = False,
) -> dict:
    declaration = {
        "model": report["model"],
        "engine": report["engine"],
        "input": report["input"],
        "zero_reference": "separated gas states; at-rest free electron has zero energy",
        "quantity_components": result,
        "endpoints": {
            key: _source_endpoint(report["states"][key], baseline) for key in quantity.coefficients
        },
        "stoichiometry": quantity.coefficients,
    }
    if "optimization_coordinates" in report and quantity.coefficients:
        declaration["optimization_coordinates"] = report["optimization_coordinates"]
    if "electronic_model" in report and quantity.coefficients:
        declaration["calculation_stage"] = "baseline" if baseline else "refined"
        if not baseline:
            declaration["electronic_model"] = report["electronic_model"]
    return _snapshot_record(quantity, value, declaration, source, report) | {
        "calculation_assets": calculation_files(
            declaration["input"],
            *(endpoint_files(endpoint) for endpoint in declaration["endpoints"].values()),
        )
    }


def _source_endpoint(state: dict, baseline: bool) -> dict:
    omitted = {"wall_time_s", "baseline"}
    if baseline:
        omitted.update(("electronic_refinement", "reason"))
    endpoint = {name: item for name, item in state.items() if name not in omitted}
    return endpoint | state["baseline"] if baseline else endpoint


def optimization_coordinates(document: dict) -> str | None:
    coordinates = document.get("optimization_coordinates")
    if "optimization_coordinates" in document and coordinates not in ("redundant", "cartesian"):
        raise ValueError("optimization_coordinates must be redundant or cartesian")
    return coordinates


def job_inputs(
    document: object,
) -> tuple[Model, Model | None, dict[str, StateInput], list[Quantity], str | None]:
    """Validate the declared calculation without starting the engine."""
    required = {"model", "states", "quantities"}
    if (
        not isinstance(document, dict)
        or not required <= document.keys()
        or document.keys()
        - required
        - {"electronic_model", "optimization_coordinates", "archive_states"}
    ):
        raise ValueError(
            "endpoint job needs model, states, quantities and optionally electronic_model or "
            "optimization_coordinates"
        )
    model = Model.from_document(document["model"])
    electronic_model = (
        Model.from_document(document["electronic_model"])
        if "electronic_model" in document
        else None
    )
    coordinates = optimization_coordinates(document)
    inputs = load_states(document["states"])
    requested = document["quantities"]
    if not isinstance(requested, list) or (not requested and not document.get("archive_states")):
        raise ValueError("quantities must contain at least one explicit calculation")
    _archive_states(document, inputs)
    quantities = [_load_quantity(item, inputs) for item in requested]
    return model, electronic_model, inputs, quantities, coordinates


def _archive_states(document: dict, inputs: dict[str, StateInput]) -> tuple[str, ...]:
    """Explicit endpoint archives are prerequisites, not invented physical quantities."""
    declared = document.get("archive_states", [])
    if not isinstance(declared, list):
        raise ValueError("archive_states must name distinct supplied endpoint states")
    identifiers = tuple(_canonical_state(identifier) for identifier in declared)
    if any(identifier not in inputs for identifier in identifiers) or len(set(identifiers)) != len(
        identifiers
    ):
        raise ValueError("archive_states must name distinct supplied endpoint states")
    return identifiers


def run_job(job: Path, output: Path, *, threads: int = 1, memory: str = "1 GiB") -> int:
    raw = job.read_bytes()
    try:
        document = yamlio.load(raw)
        model, electronic_model, inputs, quantities, coordinates = job_inputs(document)
        archived = _archive_states(document, inputs)
    except ValueError as error:
        raise CalculationInputError(str(error)) from error
    needed = sorted(
        {key for quantity in quantities for key in quantity.coefficients} | set(archived)
    )
    optimization = {"optimization_coordinates": coordinates} if coordinates is not None else {}
    backend = Psi4(model, threads=threads, memory=memory, **optimization) if needed else None
    refinement = (
        Psi4(electronic_model, threads=threads, memory=memory)
        if electronic_model is not None and needed
        else None
    )
    input_reference = archive_input(output, raw) | {"name": job.name}
    (output / "logs").mkdir()
    report: dict = {
        "version": 1,
        "input": input_reference,
        "model": asdict(model),
        "engine": {
            "name": "Psi4",
            "version": backend.engine.__version__,
            "threads": threads,
            "memory": memory,
        }
        if backend is not None
        else None,
        "states": {},
        "quantities": [],
    }
    report.update(optimization)
    if electronic_model is not None:
        report["electronic_model"] = asdict(electronic_model)
    points = {}
    baseline_points = {}
    if backend is not None:
        for position, key in enumerate(needed, start=1):
            result, baseline, details = _calculate_state(
                inputs[key], backend, output / "logs" / f"{position:03}.out", output, refinement
            )
            report["states"][key] = details | {"options": backend.options(inputs[key].geometry)}
            if result is not None:
                points[key] = result
            if baseline is not None:
                baseline_points[key] = baseline
    source = {"provider": "psi4_calculation", "collection": "gas_phase_endpoints"}
    records, completed = _scientific_records(
        quantities, points, report, source, baseline_points if refinement is not None else None
    )
    report_data = (json.dumps(report, indent=2, allow_nan=False) + "\n").encode()
    if records:
        original_report = {"path": "report.json", "sha256": sha256(report_data).hexdigest()}
        for record in records:
            record["source_declaration"]["report"] = original_report
            record["calculation_assets"].append(original_report)
    publish_calculation(output, {"report.json": report_data}, source, records)
    print(f"Endpoint quantities: {completed}/{len(quantities)}; report: {output / 'report.json'}")
    archives_complete = all(key in points for key in archived)
    return 0 if completed == len(quantities) and archives_complete else 1


INPUT_FILE = "job.yaml"
REPORT_FILE = "report.json"
USES_ENGINE = True


def declared_requests(job: dict) -> tuple[tuple[DataRequest, ...], tuple[str, ...]]:
    rows = job.get("quantities")
    if rows == [] and job.get("archive_states"):
        return (), ()  # Internal state archives have no physical-quantity production claims.
    if not isinstance(rows, list) or not rows:
        raise ValueError("quantities must be a nonempty list")
    requests = []
    for item in rows:
        if not isinstance(item, dict) or not isinstance(name := item.get("quantity"), str):
            raise ValueError("each quantity must be a mapping naming its quantity")
        if name in REACTION_VALUES:
            target = RequestedReaction(
                item.get("reaction", ""), item.get("process", ""), item.get("stabilization")
            ).candidate.id
        else:
            target = _canonical_state(item.get("state"))
        related = item.get("related_state")
        requests.append(
            normalize_request(
                DataRequest(
                    target,
                    "state_energy_difference_eV" if name == "delta_e_eV" else name,
                    _canonical_state(related) if related else None,
                )
            )
        )
    return tuple(requests), tuple(f"quantity:{i}" for i in range(len(rows)))


def outcomes(
    out: Path, requests: tuple[DataRequest, ...], outputs: tuple[str, ...]
) -> tuple[DataAttempt, ...]:
    report = json.loads((out / REPORT_FILE).read_bytes())
    attempts = []
    for request, output in zip(requests, outputs, strict=True):
        index = int(output.removeprefix("quantity:"))
        item = report["quantities"][index]
        records = tuple(report["snapshot_outputs"][index])
        status, reason = _endpoint_status(item, report, records)
        attempts.append(
            DataAttempt(
                request,
                status,
                reason,
                "compute.endpoints",
                output=output,
                records=records,
            )
        )
    return tuple(attempts)


def _endpoint_status(item: dict, report: dict, records: tuple[int, ...]) -> tuple[str, str]:
    if records:
        return "produced", ""
    missing = [report["states"][state] for state in item.get("missing_endpoints", [])]
    status = (
        "identity_unresolved"
        if any(state.get("failure_stage") == "state_identity" for state in missing)
        else "failed"
    )
    reason = item.get("reason") or "; ".join(
        state.get("reason", "endpoint unavailable") for state in missing
    )
    return status, reason


FILE_FIELDS: frozenset[str] = frozenset()


DESCRIPTION = "compute and stage bound gas-state quantities at 0 K"


def supports(request: DataRequest) -> bool:
    if request.quantity == "state_energy_difference_eV":
        return request.definition in {None, "products_minus_reactants"}
    return request.quantity in {
        "dissociation_energy_eV",
        *CHARGE_VALUES,
        FORMATION,
    }
