"""Shared requests and production outcomes; production does not approve a record."""

from __future__ import annotations

import json
from collections.abc import Iterator, Mapping, Sequence
from copy import deepcopy
from dataclasses import asdict, dataclass, field, replace
from hashlib import sha256
from pathlib import Path
from types import MappingProxyType
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from reactgen.case import Conditions

TOTAL_INTERNAL_STATE_DIFFERENCE = "total_internal_state_difference"

_SOURCE_QUANTITIES = {
    "state_energy_difference_eV": "delta_e_eV",
    "delta_g_eV": "delta_g_standard_eV",
}


class _OwnedMapping(Mapping):
    """Owned immutable data; dataclass projections receive ordinary dictionaries."""

    __slots__ = ("_data",)
    _data: Mapping

    def __init__(self, value: Mapping) -> None:
        object.__setattr__(
            self, "_data", MappingProxyType({key: owned_value(item) for key, item in value.items()})
        )

    def __setattr__(self, name: str, value: object) -> None:
        raise AttributeError("owned scientific data cannot be changed")

    def __getitem__(self, key: str) -> Any:
        return self._data[key]

    def __iter__(self) -> Iterator:
        return iter(self._data)

    def __len__(self) -> int:
        return len(self._data)

    def __deepcopy__(self, memo: dict) -> dict:
        return {key: deepcopy(value, memo) for key, value in self.items()}

    def __or__(self, other: Mapping) -> dict:
        return deepcopy(self) | deepcopy(dict(other))

    def __ror__(self, other: Mapping) -> dict:
        return deepcopy(dict(other)) | deepcopy(self)


class _OwnedList(Sequence):
    """Preserve list semantics and shape without exposing writable members."""

    __slots__ = ("_data",)
    _data: tuple

    def __init__(self, value: list) -> None:
        object.__setattr__(self, "_data", tuple(owned_value(item) for item in value))

    def __setattr__(self, name: str, value: object) -> None:
        raise AttributeError("owned scientific data cannot be changed")

    def __getitem__(self, index: Any) -> Any:
        return self._data[index]

    def __len__(self) -> int:
        return len(self._data)

    def __eq__(self, other: object) -> bool:
        return isinstance(other, list | _OwnedList) and list(self) == list(other)

    def __deepcopy__(self, memo: dict) -> list:
        return [deepcopy(item, memo) for item in self]


def owned_value(value: Any) -> Any:
    """Own nested document data without changing its public serialization shape."""
    if isinstance(value, _OwnedMapping | _OwnedList):
        return value
    if isinstance(value, Mapping):
        return _OwnedMapping(value)
    if isinstance(value, list):
        return _OwnedList(value)
    if isinstance(value, tuple):
        return tuple(owned_value(item) for item in value)
    return value


def source_quantity(quantity: str) -> str:
    """Project a requested quantity onto its original scientific record field."""
    if quantity in _SOURCE_QUANTITIES.values():
        raise ValueError("quantity must name a requested use, not an original record field")
    return _SOURCE_QUANTITIES.get(quantity, quantity)


@dataclass(frozen=True)
class DataRequest:
    target: str
    quantity: str
    related_state: str | None = None
    definition: str | None = None
    conditions: Mapping = field(default_factory=dict)
    reference: Mapping = field(default_factory=dict)

    def __post_init__(self) -> None:
        if any(
            not isinstance(value, str) or not value.strip()
            for value in (self.target, self.quantity)
        ):
            raise ValueError("a data request needs a target and quantity")
        for value in (self.related_state, self.definition):
            if value is not None and (not isinstance(value, str) or not value.strip()):
                raise ValueError("request definition and related_state must be nonempty text")
        if not isinstance(self.conditions, Mapping):
            raise ValueError("request conditions must be a mapping")
        if not isinstance(self.reference, Mapping):
            raise ValueError("request reference must be a mapping")
        if self.reference:
            from reactgen.records import FormationReference

            try:
                reference = FormationReference(**self.reference)
            except TypeError as error:
                raise ValueError("request reference contains unknown fields") from error
            numeric = {"temperature_K", "standard_pressure_Pa", "electron_enthalpy_eV"}
            object.__setattr__(
                self,
                "reference",
                {
                    key: float(value) if key in numeric else value
                    for key, value in asdict(reference).items()
                    if value is not None
                },
            )
        object.__setattr__(self, "conditions", owned_value(self.conditions))
        object.__setattr__(self, "reference", owned_value(self.reference))

    @property
    def key(self) -> str:
        return "quantity_" + _digest(self.document())[:16]

    def document(self) -> dict:
        return {
            key: value for key, value in asdict(self).items() if value is not None and value != {}
        }

    def __deepcopy__(self, memo: dict) -> DataRequest:
        return self


def normalize_request(request: DataRequest) -> DataRequest:
    """Normalize explicit condition values at the shared input boundary.

    Quantity applicability belongs to its evaluator. This function adds no
    unspecified physical conditions and does not resolve participant identities.
    """
    from reactgen.case import Conditions

    conditions = Conditions.from_document(deepcopy(request.conditions)).document()
    return replace(request, conditions=conditions)


def bind_request_conditions(request: DataRequest, conditions: Conditions) -> Conditions:
    """Bind explicit request coordinates without changing the analysis's base point."""
    from reactgen.case import Conditions

    effective = conditions.document() | deepcopy(dict(request.conditions))
    if request.quantity == "thermochemical_model":
        effective.update(
            {
                key: request.reference[field]
                for key, field in (
                    ("gas_temperature_K", "temperature_K"),
                    ("thermochemistry_standard_pressure_Pa", "standard_pressure_Pa"),
                )
                if field in request.reference
            }
        )
    return Conditions.from_document(effective)


_REFERENCE_CONDITIONS = frozenset({"gas_temperature_K", "thermochemistry_standard_pressure_Pa"})
_COLLISION_CONDITIONS = frozenset(
    {
        "collision_pairs",
        "collision_energy_eV",
        "collision_energy_frame",
        "projectile_state",
        "target_state",
        "target_at_rest",
        "electron_energy_eV",
        "ion_energy_eV",
    }
)


def condition_fields(quantity: str) -> frozenset[str]:
    """Case condition fields the quantity's evaluator can consume.

    A record's own reference is retained even where no condition-query model
    exists. Declaring an unrelated condition on a request is never a conversion.
    """
    from reactgen.model import CONDITION_INPUT_FIELDS, DECLARED_COLLISION_MARGINS
    from reactgen.selection import NUMERICAL_QUANTITIES

    if quantity == "proton_affinity_eV":
        return frozenset({"gas_temperature_K"})
    if quantity in {
        "enthalpy_formation_eV",
        "gas_basicity_eV",
        "thermochemical_model",
        "delta_h_standard_eV",
        "delta_g_eV",
        "equilibrium_constant_number_density",
    }:
        return _REFERENCE_CONDITIONS
    if quantity in NUMERICAL_QUANTITIES:
        return (
            _COLLISION_CONDITIONS
            | frozenset(CONDITION_INPUT_FIELDS.values())
            | ({"distribution_model"} if quantity == "energy_transfer_coefficient" else set())
        )
    if quantity == "collision_energy_margin_eV" or quantity in DECLARED_COLLISION_MARGINS:
        return _COLLISION_CONDITIONS
    return frozenset()


def bound_request(request: DataRequest, conditions: Conditions) -> DataRequest:
    """Normalize a complete request and bind only the physical conditions it consumes."""
    request = normalize_request(request)
    fields = condition_fields(request.quantity)
    explicit = {
        field
        for field, name in (
            ("gas_temperature_K", "temperature_K"),
            ("thermochemistry_standard_pressure_Pa", "standard_pressure_Pa"),
        )
        if name in request.reference
    }
    return replace(
        request,
        conditions={
            name: value
            for name, value in conditions.document().items()
            if name in fields - explicit
        }
        | deepcopy(dict(request.conditions)),
    )


def is_baseline(
    request: DataRequest, conditions: Conditions | Mapping, *, definition: str | None = None
) -> bool:
    """Compare normalized physical coordinates without rebuilding every input object."""
    point = conditions if isinstance(conditions, Mapping) else conditions.document()
    return (
        request.related_state is None
        and request.definition == definition
        and not request.reference
        and request.conditions
        == {
            name: value
            for name, value in point.items()
            if name in condition_fields(request.quantity)
        }
    )


def baseline_quantity_index(
    results: Mapping[str, dict], conditions: Conditions | Mapping, *, definition: str | None = None
) -> dict[str, dict[str, dict]]:
    """Index saved quantities at the case point once, without evaluating a value.

    One explicit definition can be requested; the default indexes reference
    quantities. Other definitions, paired targets, scientific references and
    points remain in the full result map. Values are the saved documents.
    """
    indexed: dict[str, dict[str, dict]] = {}
    for result in results.values():
        request = DataRequest(**result["request"])
        if not is_baseline(request, conditions, definition=definition):
            continue
        target = indexed.setdefault(request.target, {})
        if request.quantity in target:
            raise ValueError("duplicate quantity requests at the case point")
        target[request.quantity] = result
    return indexed


@dataclass(frozen=True)
class DataAttempt:
    request: DataRequest
    status: str
    reason: str = ""
    source: str = ""
    identified_target: str | None = None
    output: str | None = None
    records: tuple[int, ...] = ()

    def __post_init__(self) -> None:
        if not isinstance(self.request, DataRequest):
            raise ValueError("a data attempt must retain its complete request")
        if self.identified_target is not None and (
            not isinstance(self.identified_target, str) or not self.identified_target.strip()
        ):
            raise ValueError("identified_target must be a nonempty physical target identifier")
        if self.status not in {
            "produced",
            "not_found",
            "not_supported",
            "failed",
            "identity_unresolved",
            "needs_input",
        }:
            raise ValueError(f"unknown data production status: {self.status}")
        if (
            not isinstance(self.records, tuple)
            or any(type(index) is not int or index < 0 for index in self.records)
            or len(set(self.records)) != len(self.records)
            or (self.records and self.status != "produced")
        ):
            raise ValueError("only produced attempts can reference unique snapshot records")

    @property
    def target(self) -> str:
        return self.request.target

    @property
    def quantity(self) -> str:
        return self.request.quantity

    def document(self) -> dict:
        return {
            key: list(value) if key == "records" else value
            for key, value in asdict(self).items()
            if value is not None and (key != "records" or value)
        }


@dataclass(frozen=True, init=False)
class PreparedJob:
    """A concrete operation and its explicit request-to-output correspondence.

    Payload owns all scientific output choices. Request labels are coverage,
    not operation inputs; they do not force the same operation to run twice.
    Identity is used within one run, never as a persistent freshness policy.
    """

    operation: str
    _payload_json: str = field(repr=False)
    _requests_json: str = field(repr=False)
    outputs: tuple[str, ...]
    _resources_json: str = field(repr=False)
    input_keys: tuple[str, ...]
    _key: str = field(repr=False)

    def __init__(
        self,
        operation: str,
        payload: dict,
        requests: tuple[DataRequest, ...],
        outputs: tuple[str, ...],
        resources: dict | None = None,
        input_keys: tuple[str, ...] = (),
    ) -> None:
        if not isinstance(operation, str) or not operation:
            raise ValueError("a prepared job needs an operation")
        resources = {} if resources is None else resources
        if not isinstance(payload, dict) or not isinstance(resources, dict):
            raise ValueError("prepared job payload and resources must be mappings")
        if len(requests) != len(outputs) or any(
            not isinstance(request, DataRequest) for request in requests
        ):
            raise ValueError("each prepared request needs an output slot")
        if any(not isinstance(slot, str) or not slot for slot in outputs):
            raise ValueError("prepared output slots must be nonempty text")
        if len({request.key for request in requests}) != len(requests):
            raise ValueError("a prepared job must not repeat a complete request")
        key = "job_" + _digest({"operation": operation, "payload": payload, "resources": resources})
        input_keys = input_keys or (key,) * len(requests)
        if len(input_keys) != len(requests) or any(
            not isinstance(value, str) or not value for value in input_keys
        ):
            raise ValueError("each prepared request needs its scientific input identity")
        object.__setattr__(self, "operation", operation)
        object.__setattr__(
            self, "_payload_json", json.dumps(payload, sort_keys=True, allow_nan=False)
        )
        object.__setattr__(
            self, "_resources_json", json.dumps(resources, sort_keys=True, allow_nan=False)
        )
        object.__setattr__(
            self,
            "_requests_json",
            json.dumps([item.document() for item in requests], sort_keys=True, allow_nan=False),
        )
        object.__setattr__(self, "outputs", tuple(outputs))
        object.__setattr__(self, "input_keys", tuple(input_keys))
        object.__setattr__(self, "_key", key)

    @property
    def payload(self) -> dict:
        """Return an execution copy; the prepared scientific input remains owned."""
        return json.loads(self._payload_json)

    @property
    def resources(self) -> dict:
        return json.loads(self._resources_json)

    @property
    def requests(self) -> tuple[DataRequest, ...]:
        return tuple(DataRequest(**item) for item in json.loads(self._requests_json))

    @property
    def key(self) -> str:
        return self._key

    def document(self) -> dict:
        return {
            "id": self.key,
            "operation": self.operation,
            "payload": self.payload,
            "resources": self.resources,
            "coverage": [
                {"request": request.document(), "output": output, "input": input_key}
                for request, output, input_key in zip(
                    self.requests, self.outputs, self.input_keys, strict=True
                )
            ],
        }


@dataclass(frozen=True)
class DataResult:
    artifacts: dict[str, Path]
    attempts: tuple[DataAttempt, ...] = ()
    status: str = "completed"

    def __post_init__(self) -> None:
        if self.status not in {"completed", "failed"}:
            raise ValueError("data operation must have a terminal status")

    def bind(self, job: PreparedJob) -> DataResult:
        """Bind declared output slots, without inferring request identity from data."""
        outputs: dict[str, DataAttempt] = {}
        for attempt in self.attempts:
            if attempt.output is None or attempt.output in outputs:
                raise ValueError("operation results need unique declared output slots")
            outputs[attempt.output] = attempt
        if missing := set(job.outputs) - outputs.keys():
            raise ValueError(f"operation omitted requested outputs: {', '.join(sorted(missing))}")
        attempts = tuple(
            replace(outputs[slot], request=request)
            for request, slot in zip(job.requests, job.outputs, strict=True)
        )
        return replace(self, attempts=attempts)


def _digest(value: dict) -> str:
    return sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()
