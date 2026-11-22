"""Prepare endpoint jobs from physical quantity requests and declared model inputs."""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path

from reactgen import yamlio
from reactgen.balance import mass_inventory
from reactgen.case import RequestedReaction
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import DataAttempt, DataRequest, PreparedJob, normalize_quantity
from reactgen.energy import charge_pair_requires_name
from reactgen.model import ReactionCandidate, StateCandidate
from reactgen.structure import physical_state_id
from reactgen_compute import endpoints, seeds
from reactgen_compute.archive import publish_new_files, sha256_file
from reactgen_compute.psi4 import Model

INPUT_FIELDS = frozenset(
    {"model", "electronic_model", "optimization_coordinates", "states", "atomic_references"}
)


class RequestUnavailable(ValueError):
    """The requested target or quantity cannot be prepared by this calculation."""

    def __init__(self, reason: str, status: str = "not_supported") -> None:
        super().__init__(reason)
        self.status = status


def read_requests(document: object) -> tuple[tuple[DataRequest, ...], dict[str, ReactionCandidate]]:
    """Read standalone CLI requests; reaction declarations only identify their targets."""
    data = yamlio.mapping(document, "calculation requests", {"requests", "reactions"})
    rows = data.get("requests")
    if not isinstance(rows, list) or not rows:
        raise ValueError("requests must contain physical target/quantity mappings")
    requests = tuple(DataRequest(**row) for row in rows if isinstance(row, dict))
    if len(requests) != len(rows):
        raise ValueError("requests must contain mappings")
    declarations = data.get("reactions", [])
    if not isinstance(declarations, list):
        raise ValueError("reactions must contain equation/process mappings")
    candidates = {}
    for declaration in declarations:
        if not isinstance(declaration, dict):
            raise ValueError("each reaction declaration must be a mapping")
        reaction = RequestedReaction(**declaration).candidate
        candidates[reaction.id] = reaction
    return requests, candidates


def project(
    request: DataRequest, inputs: dict, candidates: Mapping[str, ReactionCandidate]
) -> dict:
    """Bind one supported 0 K quantity to its declared model and state inputs."""
    if request.conditions and request.conditions != {"gas_temperature_K": 0}:
        raise RequestUnavailable("endpoint calculations supply 0 K quantities only")
    quantity, target = normalize_quantity(request.quantity), request.target
    if (
        request.reference
        and quantity != endpoints.FORMATION
        and request.reference != {"temperature_K": 0}
    ):
        raise RequestUnavailable("this endpoint does not supply the requested scientific reference")
    if quantity == "state_energy_difference_eV":
        quantity = "delta_e_eV"
    if quantity in endpoints.REACTION_VALUES:
        return _reaction_quantity(request, quantity, candidates)
    state = parse_state_id(target)
    if state is None or state.phase != "gas" or state.state.kind != "ground":
        raise RequestUnavailable(
            "an identified gas ground-state endpoint is required", "identity_unresolved"
        )
    if quantity in endpoints.CHARGE_VALUES:
        expected = "atomic" if sum(state.composition.values()) == 1 else "adiabatic"
        if request.definition not in {None, expected}:
            raise RequestUnavailable(
                f"this endpoint supplies the {expected} charge-step definition"
            )
        related = request.related_state or _charge_partner(request, inputs)
        partner = parse_state_id(related)
        if partner is None:
            raise RequestUnavailable("identify the related charge state", "identity_unresolved")
        return {"quantity": quantity, "state": state.id, "related_state": partner.id}
    if quantity == endpoints.FORMATION:
        return _formation_quantity(request, inputs)
    raise RequestUnavailable(f"endpoint calculations do not supply {request.quantity}")


def _reaction_quantity(
    request: DataRequest, quantity: str, candidates: Mapping[str, ReactionCandidate]
) -> dict:
    reaction = candidates.get(request.target)
    if reaction is None:
        raise RequestUnavailable(
            "the reaction target has no identified candidate", "identity_unresolved"
        )
    if reaction.third_body is not None or reaction.surface is not None:
        raise RequestUnavailable("endpoint jobs do not model third-body or surface exchange")
    for term in reaction.reactants + reaction.products:
        state = parse_state_id(term.species)
        if state is None or state.id == "e":
            continue
        if state.phase != "gas" or state.state.kind != "ground":
            raise RequestUnavailable("this endpoint model requires material gas ground states")
    if request.related_state is not None or request.definition not in {
        None,
        "products_minus_reactants",
    }:
        raise RequestUnavailable("the requested endpoint relation definition is not supported")
    left, right = (" + ".join(map(str, terms)) for terms in (reaction.reactants, reaction.products))
    result = {"quantity": quantity, "reaction": f"{left} -> {right}", "process": reaction.process}
    if reaction.stabilization is not None:
        result["stabilization"] = reaction.stabilization
    if not endpoints.reaction_quantity(quantity, result).coefficients:
        raise RequestUnavailable(
            "this reaction has no distinct material endpoint difference to compute"
        )
    return result


def _formation_quantity(request: DataRequest, inputs: dict) -> dict:
    if request.related_state is not None or request.definition is not None:
        raise RequestUnavailable("this neutral formation cycle has no extra definition or partner")
    state = parse_state_id(request.target)
    if state is not None and (state.charge != 0 or sum(state.composition.values()) < 2):
        raise RequestUnavailable("this atomization cycle requires a neutral molecular target")
    references = inputs.get("atomic_references")
    if references is None:
        raise RequestUnavailable(
            "reviewed 0 K atomic formation references are required", "needs_input"
        )
    if state is None or not isinstance(references, list):
        raise ValueError("atomic_references must list 0 K atomic formation references")
    selected = _select_atomic_references(state, references)
    if any(
        field not in {"temperature_K", "basis", "standard_pressure_Pa"}
        or any(entry.get("formation_reference", {}).get(field) != value for entry in selected)
        for field, value in request.reference.items()
    ):
        raise RequestUnavailable(
            "atomic references do not supply the requested formation reference"
        )
    return {"quantity": request.quantity, "state": state.id, "atomic_references": selected}


def _select_atomic_references(state: StateCandidate, references: list) -> list[dict]:
    """Cover each declared nuclear input once, without assigning unspecified isotopes."""
    inventory = mass_inventory(state)
    if inventory is None:
        raise RequestUnavailable(
            "identify the target isotope inventory before selecting atomic references",
            "identity_unresolved",
        )
    remaining = inventory.copy()
    selected = []
    for entry in references:
        identifier = entry.get("state") if isinstance(entry, dict) else None
        atom = parse_state_id(identifier) if isinstance(identifier, str) else None
        if (
            atom is None
            or atom.charge
            or atom.phase != "gas"
            or atom.state.kind != "ground"
            or sum(atom.composition.values()) != 1
        ):
            raise ValueError("atomic_references must name their physical atomic states")
        atomic_inventory = mass_inventory(atom)
        if atomic_inventory is None:
            continue
        (nucleus,) = atomic_inventory
        if nucleus not in inventory:
            continue
        if nucleus not in remaining:
            raise ValueError(
                "atomic references must uniquely cover the target elements and isotopes"
            )
        remaining.pop(nucleus)
        selected.append(entry)
    if remaining:
        raise RequestUnavailable(
            "supply atomic formation references for the target inventory: "
            + ", ".join(sorted(remaining)),
            "needs_input",
        )
    return selected


def _charge_partner(request: DataRequest, inputs: dict) -> str:
    state = parse_state_id(request.target)
    choices = []
    for identifier in state_documents(inputs):
        offered = parse_state_id(identifier)
        if (
            state is not None
            and offered is not None
            and charge_pair_requires_name(state, offered, request.quantity) is not None
        ):
            choices.append(offered.id)
    if len(choices) != 1:
        raise RequestUnavailable(
            "identify one related charge-state endpoint", "identity_unresolved"
        )
    return choices[0]


def build(
    requests: tuple[DataRequest, ...],
    inputs: object,
    candidates: Mapping[str, ReactionCandidate] | None = None,
) -> dict:
    """Share actual contributing endpoints between requests at one declared model level."""
    declared = yamlio.mapping(inputs, "endpoint inputs", set(INPUT_FIELDS))
    if not requests:
        raise ValueError("at least one physical quantity request is required")
    quantities = [project(request, declared, candidates or {}) for request in requests]
    needed: set[str] = set()
    for item in quantities:
        if item["quantity"] in endpoints.REACTION_VALUES:
            needed.update(endpoints.reaction_quantity(item["quantity"], item).coefficients)
        else:
            needed.add(item["state"])
            if "related_state" in item:
                needed.add(item["related_state"])
            needed.update(entry["state"] for entry in item.get("atomic_references", []))
    require_model(declared)
    selected = state_inputs(declared.get("states"), needed)
    job = {
        **{
            key: declared[key]
            for key in ("model", "electronic_model", "optimization_coordinates")
            if key in declared
        },
        "states": selected,
        "quantities": list({str(item): item for item in quantities}.values()),
    }
    return job


def state_inputs(value: object, needed: set[str]) -> dict:
    """Select coordinate/seed declarations without executing their native operations."""
    states = state_documents({"states": value})
    selected = {}
    for identifier in sorted(needed):
        state = parse_state_id(identifier)
        if state is None:
            raise ValueError(f"{identifier!r} must identify an endpoint")
        key = physical_state_id(state.id)
        if key not in states:
            raise RequestUnavailable(f"no geometry was supplied for {identifier}", "needs_input")
        geometry = states[key]
        if not isinstance(geometry, dict):
            raise ValueError(f"{identifier} must supply a geometry mapping")
        required = {"multiplicity", "electronic_state"}
        if "initial_geometry" not in geometry:
            required.update({"atoms", "geometry", "units"})
        if missing := required - geometry.keys():
            raise RequestUnavailable(
                f"{identifier} requires " + ", ".join(sorted(missing)), "needs_input"
            )
        if "initial_geometry" in geometry:
            seeds.validate_initial_geometry(identifier, geometry)
            if not (state.structure or "").startswith("smiles:"):
                raise RequestUnavailable(
                    f"{identifier} requires a selected SMILES structure before embedding",
                    "needs_input",
                )
        selected[identifier] = geometry
    return selected


def state_documents(inputs: dict) -> dict:
    """Index supplied physical states without filling in a structure or a term."""
    value = inputs.get("states")
    if value is None:
        return {}
    if not isinstance(value, dict):
        raise ValueError("states must map physical states to calculation inputs")
    states = {}
    for identifier, document in value.items():
        state = parse_state_id(identifier) if isinstance(identifier, str) else None
        if state is None:
            raise ValueError("states must identify physical states")
        key = physical_state_id(state.id)
        if key in states:
            raise ValueError(f"duplicate physical endpoint: {identifier}")
        states[key] = document
    return states


def require_model(inputs: dict) -> None:
    """Missing model choices are input work; contradictory model syntax is an error."""
    names = ["model", "electronic_model"] if "electronic_model" in inputs else ["model"]
    for name in names:
        value = inputs.get(name)
        if value is None:
            raise RequestUnavailable(f"specify {name}.method and {name}.basis", "needs_input")
        if not isinstance(value, dict):
            raise ValueError(f"{name} must map method and basis")
        if missing := {"method", "basis"} - value.keys():
            fields = ", ".join(f"{name}.{field}" for field in sorted(missing))
            raise RequestUnavailable("specify " + fields, "needs_input")
        Model.from_document(value)


INPUT_FILE = "input.yaml"
REPORT_FILE = None
USES_ENGINE = False


def declared_requests(job: dict) -> tuple[tuple[DataRequest, ...], tuple[str, ...]]:
    return (), ()


def run_job(job: Path, out: Path) -> None:
    data = yamlio.mapping(
        yamlio.load(job.read_bytes()), "prepare job", {"requests", "reactions", "inputs"}
    )
    requests, candidates = read_requests(
        {key: value for key, value in data.items() if key != "inputs"}
    )
    prepared = build(requests, data.get("inputs"), candidates)
    publish_new_files(
        out, {"job.yaml": yamlio.dump(prepared, sort_keys=False, allow_unicode=True).encode()}
    )


def outcomes(
    out: Path, requests: tuple[DataRequest, ...], outputs: tuple[str, ...]
) -> tuple[DataAttempt, ...]:
    return ()


def parent_path(value: object) -> str:
    if value is None:
        raise RequestUnavailable(
            "a verified endpoint archive is required for level calculations", "needs_input"
        )
    if not isinstance(value, str) or not value.strip():
        raise ValueError("endpoint_report must identify an endpoint archive")
    return value


def job_payload(job: dict) -> dict:
    """Include the content identity of a scientific parent, not only its pathname."""
    result: dict = {"job": job}
    if isinstance(parent := job.get("endpoint_report"), str):
        result["parent_sha256"] = sha256_file(Path(parent))
    return result


def unavailable(
    request: DataRequest, operation: str, reason: str, status: str = "not_supported"
) -> DataAttempt:
    return DataAttempt(request, status, reason, f"compute.{operation}")


def prepare_jobs(
    operation: str,
    requests: tuple[DataRequest, ...],
    inputs: dict,
    resources: dict | None,
    candidates: Mapping[str, ReactionCandidate],
) -> tuple[tuple[PreparedJob, ...], tuple[DataAttempt, ...]]:
    yamlio.mapping(inputs, "endpoint inputs", set(INPUT_FIELDS))
    options = dict(resources or {})
    singles, blocked = [], []
    for request in requests:
        try:
            scientific = build((request,), inputs, candidates)
        except RequestUnavailable as error:
            blocked.append(unavailable(request, operation, str(error), error.status))
        else:
            singles.append(
                PreparedJob(
                    f"compute.{operation}",
                    job_payload(scientific),
                    (request,),
                    ("quantity:0",),
                    options,
                )
            )
    if not singles:
        return (), tuple(blocked)
    scientific = singles[0].payload["job"] | {"states": {}, "quantities": []}
    outputs = []
    for single in singles:
        declared = single.payload["job"]
        scientific["states"].update(declared["states"])
        quantity = declared["quantities"][0]
        if quantity not in scientific["quantities"]:
            scientific["quantities"].append(quantity)
        outputs.append(f"quantity:{scientific['quantities'].index(quantity)}")
    return (
        PreparedJob(
            f"compute.{operation}",
            job_payload(scientific),
            tuple(single.requests[0] for single in singles),
            tuple(outputs),
            options,
            tuple(single.key for single in singles),
        ),
    ), tuple(blocked)


FILE_FIELDS: frozenset[str] = frozenset()


DESCRIPTION = "prepare a declared endpoint job"


def supports(request: DataRequest) -> bool:
    return endpoints.supports(request)
