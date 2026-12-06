"""A gas-phase saddle and two mapped IRC branches on a specified spin surface."""

from __future__ import annotations

import json
from collections import Counter
from collections.abc import Iterable, Mapping
from contextlib import chdir
from dataclasses import asdict, dataclass, replace
from importlib import import_module
from math import fsum
from pathlib import Path
from typing import Any

from reactgen import yamlio
from reactgen.calculation_inputs import Model
from reactgen.case import RequestedReaction
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataAttempt, DataRequest, PreparedJob
from reactgen.geometry import IRCBranch, accepted_irc_branch, irc_departure, mapped_fragments_match
from reactgen.mapped_path import (
    BARRIER_SETTINGS,
    barrier_energies,
    mapped_equation,
    mapped_target,
    spin_coupling_supported,
)
from reactgen.model import ReactionCandidate
from reactgen.scientific_assets import sha256_file
from reactgen.stationary_models import StationaryEnergy
from reactgen_compute import prepare
from reactgen_compute.errors import CalculationInputError

from .archive import archive_input
from .observables import write_result
from .psi4 import (
    BackendError,
    Geometry,
    Psi4,
    StationaryPoint,
)
from .states import StateInput, load_states, match_geometry

_SADDLE_OPTIONS = {"opt_type": "ts", "full_hess_every": 0}
_IRC_STEP = 0.2  # OptKing mass-weighted coordinates, bohr sqrt(amu)
_MIN_IMAGINARY_CM = BARRIER_SETTINGS["minimum_imaginary_magnitude_cm-1"]

Coordinates = tuple[tuple[float, float, float], ...]


@dataclass(frozen=True)
class Fragment:
    state: str
    indices: tuple[int, ...]  # zero-based internally


@dataclass(frozen=True)
class BarrierInput:
    model: Model
    states: dict[str, StateInput]
    saddle: Geometry
    reactants: tuple[Fragment, ...]
    products: tuple[Fragment, ...]
    irc_points: int
    target: RequestedReaction | None = None

    @classmethod
    def from_document(cls, document: object) -> BarrierInput:
        document = yamlio.mapping(
            document,
            "barrier job",
            {"model", "states", "saddle", "reaction", "irc_points", "process", "stabilization"},
        )
        model = Model.from_document(document.get("model"))
        states = load_states(document.get("states"))
        saddle_data = document.get("saddle")
        if not isinstance(saddle_data, dict) or type(saddle_data.get("charge")) is not int:
            raise ValueError("saddle needs an explicit integer charge")
        saddle = Geometry.from_document(saddle_data, charge=saddle_data["charge"], name="saddle")
        if len(saddle.atoms) < 2:
            raise ValueError("a saddle must have at least two nuclei")
        reaction = document.get("reaction")
        if not isinstance(reaction, dict) or set(reaction) != {"reactants", "products"}:
            raise ValueError("reaction needs reactants and products with mapped atoms")
        reactants = _mapped_side(reaction["reactants"], states, saddle, "reactants")
        products = _mapped_side(reaction["products"], states, saddle, "products")
        if set(reactants) == set(products):
            raise ValueError("reaction needs distinct mapped reactants and products")
        if {f.state for f in (*reactants, *products)} != set(states):
            raise ValueError("states must contain exactly the states used in the reaction")
        points = _irc_points(document.get("irc_points", 60))
        sides = {
            "reactants": [(f.state, f.indices) for f in reactants],
            "products": [(f.state, f.indices) for f in products],
        }
        return cls(
            model, states, saddle, reactants, products, points, mapped_target(document, sides)
        )


def _mapped_side(
    value: object, states: dict[str, StateInput], saddle: Geometry, name: str
) -> tuple[Fragment, ...]:
    if not isinstance(value, list) or not value:
        raise ValueError(f"reaction.{name} must be a nonempty fragment list")
    side = tuple(_fragment(item, states, saddle) for item in value)
    indices = [index for fragment in side for index in fragment.indices]
    if sorted(indices) != list(range(len(saddle.atoms))):
        raise ValueError(f"reaction.{name} must map exactly one occurrence of every saddle atom")
    geometries = [states[fragment.state].geometry for fragment in side]
    if sum(geo.charge for geo in geometries) != saddle.charge:
        raise ValueError(f"reaction.{name} does not conserve charge")
    if not spin_coupling_supported([geo.multiplicity for geo in geometries], saddle.multiplicity):
        raise ValueError(f"reaction.{name} cannot couple to the declared saddle multiplicity")
    return side


def _fragment(value: object, states: dict[str, StateInput], saddle: Geometry) -> Fragment:
    if not isinstance(value, dict) or set(value) != {"state", "atoms"}:
        raise ValueError("each mapped fragment needs state and atoms")
    written, atoms = value["state"], value["atoms"]
    parsed = parse_state_id(written) if isinstance(written, str) else None
    if parsed is None or parsed.id not in states:
        raise ValueError(f"reaction references an undeclared state {written!r}")
    state = parsed.id
    geometry = states[state].geometry
    indices = _fragment_indices(atoms, state)
    if len(indices) != len(geometry.atoms) or max(indices) >= len(saddle.atoms):
        raise ValueError(f"reaction fragment {state!r} needs one 1-based index per atom")
    mapped = tuple((saddle.atoms[i], saddle.mass_numbers[i]) for i in indices)
    if mapped != tuple(zip(geometry.atoms, geometry.mass_numbers, strict=True)):
        raise ValueError(f"mapped fragment {state!r} disagrees with saddle elements and isotopes")
    return Fragment(state, indices)


def _fragment_indices(atoms: object, name: str) -> tuple[int, ...]:
    if not isinstance(atoms, list) or not atoms or any(type(i) is not int or i < 1 for i in atoms):
        raise ValueError(f"reaction fragment {name!r} needs one 1-based index per atom")
    return tuple(i - 1 for i in atoms)


def _trace(
    backend: Psi4, saddle: Geometry, hessian: Path, output: Path, direction: str, points: int
) -> IRCBranch:
    engine = backend.engine
    stage = output / f"irc-{direction}"
    stage.mkdir()
    with (
        chdir(stage),
        backend.calculation(
            stage / "psi4.out",
            saddle,
            opt_type="irc",
            irc_direction=direction,
            irc_points=points,
            irc_step_size=_IRC_STEP,
            full_hess_every=0,
        ),
    ):
        engine.core.set_active_molecule(backend.molecule(saddle))
        # A recomputed Hessian may reverse the arbitrary sign of the unstable
        # eigenvector. Use the very same Cartesian Hessian for both launches.
        result = import_module("optking").optimize_psi4(
            backend.model.method, cart_hess_read=True, hessian_file=str(hessian)
        )
    encode = import_module("qcelemental.util.serialization").json_dumps
    (stage / "optking.json").write_text(encode(result) + "\n", encoding="utf-8")
    if not result["success"]:
        raise BackendError(f"OptKing {direction} IRC did not converge: {result.get('error')}")
    try:
        return accepted_irc_branch(result, len(saddle.atoms))
    except ValueError as error:
        raise BackendError(str(error)) from error


def _path_quantities(job: BarrierInput, result: dict) -> tuple[tuple[str, dict], ...]:
    if result["status"] != "calculated":
        return ()
    # An atom permutation can have an IRC barrier while sharing its material
    # equation with elastic scattering. Retain it in the mapped-path report.
    if not _distinct_material_sides(
        (fragment.state for fragment in job.reactants),
        (fragment.state for fragment in job.products),
    ):
        return ()
    sides = {
        "reactants": [(f.state, f.indices) for f in job.reactants],
        "products": [(f.state, f.indices) for f in job.products],
    }
    return tuple(
        (
            equation,
            {
                key: {
                    "value": result["energies"][f"{direction}_barrier"][value],
                    "definition": "separated_reactants",
                    "reaction_conditions": {"path_id": result["path_id"], "direction": direction},
                }
                for key, value in (
                    ("electronic_barrier_eV", "electronic_eV"),
                    ("zero_point_corrected_barrier_eV", "electronic_plus_harmonic_zpe_eV"),
                )
            },
        )
        for direction, equation in (
            ("forward", mapped_equation(sides)),
            ("reverse", mapped_equation(sides, reverse=True)),
        )
    )


def _distinct_material_sides(reactants: Iterable[str], products: Iterable[str]) -> bool:
    """An equation-level barrier requires different multisets of states."""
    return Counter(reactants) != Counter(products)


def _endpoint_matches(
    job: BarrierInput,
    backend: Psi4,
    saddle: StationaryPoint,
    hessian: Path,
    reference: dict[str, StationaryPoint],
    raw: Path,
    result: dict[str, Any],
) -> dict[str, str]:
    optimized = replace(job.saddle, coordinates=saddle.geometry_bohr, units="bohr")
    radii_table = import_module("qcelemental").covalentradii
    try:
        radii = [float(radii_table.get(atom, units="bohr")) for atom in optimized.atoms]
    except import_module("qcelemental.exceptions").DataUnavailableError as error:
        raise BackendError(f"covalent radius unavailable for endpoint matching: {error}") from error
    result["endpoint_matching"] = {
        "covalent_radii_bohr": radii,
        "provider": "qcelemental",
        "version": import_module("qcelemental").__version__,
    }
    matches = {}
    result["irc_endpoint_checks"] = {}
    result["irc_saddle_checks"] = {}
    departures = []
    for direction in ("forward", "backward"):
        result["stage"] = f"irc-{direction}"
        branch = _trace(backend, optimized, hessian, raw, direction, job.irc_points)
        diagnostics: dict[str, float] = {}
        result["irc_saddle_checks"][direction] = diagnostics
        try:
            departure, details = irc_departure(branch, asdict(saddle), BARRIER_SETTINGS)
        except ValueError as error:
            raise BackendError(str(error)) from error
        diagnostics.update(details)
        departures.append(departure)
        sides = {
            "reactants": mapped_fragments_match(
                [(f.state, f.indices) for f in job.reactants],
                branch.endpoint,
                {state: point.geometry_bohr for state, point in reference.items()},
                radii,
                BARRIER_SETTINGS,
            ),
            "products": mapped_fragments_match(
                [(f.state, f.indices) for f in job.products],
                branch.endpoint,
                {state: point.geometry_bohr for state, point in reference.items()},
                radii,
                BARRIER_SETTINGS,
            ),
        }
        result["irc_endpoint_checks"][direction] = sides
        assigned = [name for name, check in sides.items() if check["matches"]]
        if len(assigned) == 1:
            matches[direction] = assigned[0]
    direction_cosine = fsum(a * b for a, b in zip(*departures, strict=True))
    result["irc_first_displacement_cosine"] = direction_cosine
    if direction_cosine >= 0:
        result["stage"] = "irc_departure"
        raise BackendError("IRC branches did not depart from the saddle in opposed directions")
    return matches


def _calculate(job: BarrierInput, backend: Psi4, raw: Path, result: dict[str, Any]) -> None:
    result["stationary_points"] = {"endpoints": {}}
    reference = {}
    for number, (name, state) in enumerate(sorted(job.states.items()), 1):
        result["stage"] = f"endpoint:{name}"
        log = raw / f"endpoint-{number:02d}.out"
        reference[name] = backend.minimum(state.geometry, log)
        try:
            match_geometry(state.state, state.geometry, reference[name].geometry_bohr, units="bohr")
        except ValueError as error:
            raise BackendError(str(error)) from error
        result["stationary_points"]["endpoints"][name] = asdict(reference[name]) | {
            "log": f"raw/{log.name}",
            "electronic_state": state.electronic_state,
            **(
                {"electronic_state_records": state.electronic_state_records}
                if state.electronic_state_records
                else {}
            ),
            "charge": state.geometry.charge,
            "multiplicity": state.geometry.multiplicity,
        }
        reference[name].require_reference_spin(state.geometry.multiplicity)
    result["stage"] = "saddle"
    with backend.calculation(
        raw / "saddle.out", job.saddle, hessian_write=True, writer_file_label="reactgen-saddle"
    ):
        saddle = backend.stationary_point(job.saddle, optimize_options=_SADDLE_OPTIONS)
    result["stationary_points"]["saddle"] = asdict(saddle) | {"log": "raw/saddle.out"}
    saddle.require_reference_spin(job.saddle.multiplicity)
    imaginary = [mode for mode in saddle.frequencies_cm if mode < 0]
    if len(imaginary) != 1 or imaginary[0] > -_MIN_IMAGINARY_CM or 0 in saddle.frequencies_cm:
        raise BackendError("saddle Hessian needs one significant imaginary vibrational mode only")
    hessian_files = list(raw.glob("reactgen-saddle.*.hess"))
    if len(hessian_files) != 1:
        raise BackendError("Psi4 did not provide the Cartesian Hessian for the optimized saddle")
    hessian = hessian_files[0].rename(raw / "saddle.hess")
    result["stationary_points"]["saddle"]["cartesian_hessian"] = "raw/saddle.hess"
    matches = _endpoint_matches(job, backend, saddle, hessian, reference, raw, result)
    result["stage"] = "endpoint_assignment"
    if set(matches.values()) != {"reactants", "products"}:
        raise BackendError(
            "IRC endpoints did not uniquely connect the mapped reactants and products"
        )
    result["irc_assignment"] = matches
    result["energies"] = barrier_energies(
        (
            StationaryEnergy(reference[f.state].energy_hartree, reference[f.state].frequencies_cm)
            for f in job.reactants
        ),
        (
            StationaryEnergy(reference[f.state].energy_hartree, reference[f.state].frequencies_cm)
            for f in job.products
        ),
        StationaryEnergy(saddle.energy_hartree, saddle.frequencies_cm),
    )


def run_job(path: Path, out: Path, *, threads: int, memory: str) -> int:
    data = path.read_bytes()
    try:
        job = BarrierInput.from_document(yamlio.load(data))
    except ValueError as error:
        raise CalculationInputError(str(error)) from error
    out = out.resolve()
    input_reference = archive_input(out, data, path="raw/job.yaml")
    raw = out / "raw"
    result: dict[str, Any] = {
        "status": "unresolved",
        "stage": "engine_setup",
        "model": asdict(job.model),
        "input": input_reference,
        "reaction": {
            name: [{"state": f.state, "atoms": [i + 1 for i in f.indices]} for f in side]
            for name, side in (("reactants", job.reactants), ("products", job.products))
        },
        "charge": job.saddle.charge,
        "multiplicity": job.saddle.multiplicity,
        "resources": {"threads": threads, "memory": memory},
        "settings": {
            "saddle_optimizer": _SADDLE_OPTIONS,
            **BARRIER_SETTINGS,
            "irc_points_per_direction": job.irc_points,
            "irc_step_bohr_sqrt_amu": _IRC_STEP,
        },
        "scope": (
            "Local gas-phase path on the specified charge and multiplicity with geometrically "
            "matched IRC endpoints. Fragment charges and electronic spin states follow the "
            "input declarations; IRC endpoint geometry alone cannot resolve these assignments. "
            "Energy differences use independently optimized separated fragment references. "
            "Harmonic ZPE includes positive modes only."
        ),
    }
    if job.target is not None:
        result["target"] = job.target.document()
    try:
        with chdir(raw):
            backend = Psi4(job.model, memory=memory, threads=threads)
            result["engine"] = {
                "psi4": backend.engine.__version__,
                "optking": import_module("optking").__version__,
            }
            _calculate(job, backend, raw, result)
    except BackendError as error:
        result["reason"] = str(error)
    else:
        result["status"] = "calculated"
        del result["stage"]
    result["raw_sha256"] = {
        file.relative_to(out).as_posix(): sha256_file(file)
        for file in sorted(raw.rglob("*"))
        if file.is_file()
    }
    result["irc_originals"] = {
        direction: {"path": name, "sha256": result["raw_sha256"][name]}
        for direction in ("forward", "backward")
        if (name := f"raw/irc-{direction}/optking.json") in result["raw_sha256"]
    }
    report = out / "barrier.json"
    result["path_id"] = f"psi4-path:{input_reference['sha256']}"
    write_result(
        report,
        result,
        collection="gas_phase_mapped_barriers",
        quantities=_path_quantities(job, result),
        target=job.target,
        calculation={
            key: result[key]
            for key in (
                "model",
                "input",
                "reaction",
                "charge",
                "multiplicity",
                "raw_sha256",
                "scope",
                "irc_originals",
            )
        }
        | {"engine": result.get("engine")}
        | ({"target": result["target"]} if "target" in result else {}),
        original_files=[
            {"path": file, "sha256": digest} for file, digest in result["raw_sha256"].items()
        ],
    )
    print(f"Barrier {result['status']}: {report}")
    return 0 if result["status"] == "calculated" else 1


INPUT_FILE = "raw/job.yaml"
REPORT_FILE = "barrier.json"
USES_ENGINE = True


def declared_requests(job: dict) -> tuple[tuple[DataRequest, ...], tuple[str, ...]]:
    reaction = job.get("reaction", {})
    sides = [
        " + ".join(item["state"] for item in reaction.get(side, []))
        for side in ("reactants", "products")
    ]
    requests, slots = [], []
    for direction, ordered in (("forward", sides), ("reverse", list(reversed(sides)))):
        process = job.get("process", "unspecified") if direction == "forward" else "unspecified"
        stabilization = job.get("stabilization") if direction == "forward" else None
        target = RequestedReaction(" -> ".join(ordered), process, stabilization).candidate.id
        for quantity in ("electronic_barrier_eV", "zero_point_corrected_barrier_eV"):
            requests.append(DataRequest(target, quantity, definition="separated_reactants"))
            slots.append(f"{direction}:{quantity}")
    return tuple(requests), tuple(slots)


def outcomes(
    out: Path, requests: tuple[DataRequest, ...], outputs: tuple[str, ...]
) -> tuple[DataAttempt, ...]:
    report = json.loads((out / REPORT_FILE).read_bytes())
    status = "produced" if report["status"] == "calculated" else "failed"
    has_records = (out / "snapshot.yaml").is_file()
    return tuple(
        DataAttempt(
            request,
            status,
            report.get("reason", ""),
            "compute.barrier",
            output=output,
            records=(int(output.startswith("reverse:")),)
            if status == "produced" and has_records
            else (),
        )
        for request, output in zip(requests, outputs, strict=True)
    )


def barrier_subject(
    target: str, candidates: Mapping[str, ReactionCandidate]
) -> tuple[ReactionCandidate, dict]:
    reaction = candidates.get(target)
    if reaction is None:
        raise prepare.RequestUnavailable(
            "the reaction target has no identified candidate", "identity_unresolved"
        )
    if reaction.third_body is not None or reaction.surface is not None:
        raise prepare.RequestUnavailable(
            "the mapped saddle model has no third-body or surface exchange"
        )
    sides = barrier_sides(reaction)
    if not _distinct_material_sides(sides["reactants"], sides["products"]):
        raise prepare.RequestUnavailable(
            "an equation-level barrier requires distinct material sides"
        )
    return reaction, sides


def _barrier_job(target: str, inputs: dict, candidates: Mapping[str, ReactionCandidate]) -> dict:
    reaction, sides = barrier_subject(target, candidates)
    settings = _path_settings(inputs.get("paths"), target)
    mapped = _map_fragments(settings["atom_mapping"], sides)
    prepare.require_model(inputs)
    job = {
        "model": inputs["model"],
        "states": prepare.state_inputs(
            inputs.get("states"), set(sides["reactants"] + sides["products"])
        ),
        "saddle": settings["saddle"],
        "reaction": mapped,
        "process": reaction.process,
    }
    if reaction.stabilization is not None:
        job["stabilization"] = reaction.stabilization
    if "irc_points" in settings:
        job["irc_points"] = settings["irc_points"]
    return job


def barrier_sides(reaction: ReactionCandidate) -> dict:
    sides = {}
    for name, terms in (("reactants", reaction.reactants), ("products", reaction.products)):
        states = []
        for term in terms:
            state = parse_state_id(term.species)
            if (
                state is None
                or state.id == "e"
                or state.phase != "gas"
                or state.state.kind != "ground"
                or int(term.n) != term.n
            ):
                raise prepare.RequestUnavailable(
                    "the mapped saddle requires integer material gas ground endpoints"
                )
            states.extend([state.id] * int(term.n))
        sides[name] = states
    return sides


def _irc_points(value: object) -> int:
    if type(value) is not int or value < 2:
        raise ValueError("irc_points must be an integer of at least 2 (per direction)")
    return value


def _path_settings(paths: object, target: str) -> dict:
    if paths is None:
        raise prepare.RequestUnavailable(
            "specify a saddle and atom_mapping in paths for this reaction", "needs_input"
        )
    if not isinstance(paths, dict):
        raise ValueError("paths must map reaction targets to their saddle and atom mapping")
    settings = paths.get(target)
    if settings is None:
        raise prepare.RequestUnavailable(
            "specify a saddle and atom_mapping for this reaction", "needs_input"
        )
    if missing := {"saddle", "atom_mapping"} - settings.keys():
        raise prepare.RequestUnavailable("specify " + ", ".join(sorted(missing)), "needs_input")
    saddle = settings["saddle"]
    if not isinstance(saddle, dict):
        raise ValueError("saddle must supply a geometry mapping")
    if missing := {"atoms", "geometry", "units", "multiplicity", "charge"} - saddle.keys():
        raise prepare.RequestUnavailable(
            "saddle requires " + ", ".join(sorted(missing)), "needs_input"
        )
    return settings


def _map_fragments(value: object, sides: dict) -> dict:
    mapping = yamlio.mapping(value, "atom_mapping", {"reactants", "products"})
    mapped = {}
    for name, states in sides.items():
        indices = mapping.get(name)
        if indices is None:
            raise prepare.RequestUnavailable(f"specify atom_mapping.{name}", "needs_input")
        if not isinstance(indices, list) or len(indices) != len(states):
            raise ValueError(
                f"atom_mapping.{name} must map each candidate fragment in canonical order"
            )
        mapped[name] = [
            {"state": state, "atoms": atoms} for state, atoms in zip(states, indices, strict=True)
        ]
    return mapped


def validate_barrier_request(request: DataRequest) -> None:
    if (
        request.related_state is not None
        or request.definition not in {None, "separated_reactants"}
        or (request.conditions and request.conditions != {"gas_temperature_K": 0})
        or request.reference
    ):
        raise prepare.RequestUnavailable(
            "only a mapped gas-phase saddle on one spin surface is modeled"
        )


def validate_inputs(inputs: dict) -> None:
    yamlio.mapping(inputs, "barrier inputs", {"model", "states", "paths"})
    prepare.validate_molecular_inputs(inputs)
    paths = inputs.get("paths", {})
    if not isinstance(paths, dict):
        raise ValueError("paths must map reaction targets to their saddle and atom mapping")
    for target, path in paths.items():
        if not isinstance(target, str) or not target.strip():
            raise ValueError("paths must identify reaction targets")
        fields = yamlio.mapping(path, target, {"saddle", "atom_mapping", "irc_points"})
        if "irc_points" in fields:
            _irc_points(fields["irc_points"])
        if "saddle" in fields:
            Geometry.declared_fields(fields["saddle"], charge=None, name="saddle")
        if "atom_mapping" in fields:
            mapping = yamlio.mapping(
                fields["atom_mapping"], "atom_mapping", {"reactants", "products"}
            )
            for name, fragments in mapping.items():
                if not isinstance(fragments, list) or not fragments:
                    raise ValueError(f"atom_mapping.{name} must list fragment atom numbers")
                for atoms in fragments:
                    _fragment_indices(atoms, name)


def prepare_jobs(
    requests: tuple[DataRequest, ...],
    inputs: dict,
    resources: dict | None,
    candidates: Mapping[str, ReactionCandidate],
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    groups: dict[str, list[DataRequest]] = {}
    blocked, jobs = [], []
    for request in requests:
        try:
            validate_barrier_request(request)
        except prepare.RequestUnavailable as error:
            blocked.append(prepare.unavailable(request, "barrier", str(error), error.status))
        else:
            groups.setdefault(request.target, []).append(request)
    for target, group in groups.items():
        try:
            scientific = _barrier_job(target, inputs, candidates)
        except prepare.RequestUnavailable as error:
            blocked.extend(
                prepare.unavailable(request, "barrier", str(error), error.status)
                for request in group
            )
            continue
        jobs.append(
            PreparedJob(
                "compute.barrier",
                prepare.job_payload(scientific),
                tuple(group),
                tuple(f"forward:{request.quantity}" for request in group),
                resources,
            )
        )
    return tuple(jobs), tuple(blocked)


FILE_FIELDS: frozenset[str] = frozenset()


DESCRIPTION = "compute the 0 K barrier on an explicitly mapped reaction path"


def supports(request: DataRequest) -> bool:
    return request.quantity in {"electronic_barrier_eV", "zero_point_corrected_barrier_eV"}
