"""Shared requests and production outcomes; production does not approve a record."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field, replace
from hashlib import sha256
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from reactgen.case import Conditions

_QUANTITY_ALIASES = {
    "delta_e_eV": "state_energy_difference_eV",
    "delta_g_standard_eV": "delta_g_eV",
}
_SOURCE_QUANTITIES = {requested: source for source, requested in _QUANTITY_ALIASES.items()}


def normalize_quantity(quantity: str) -> str:
    """Canonicalize a requested use, without changing original scientific records."""
    return _QUANTITY_ALIASES.get(quantity, quantity)


def source_quantity(quantity: str) -> str:
    """Return the stored property/policy name for a canonical requested use."""
    return _SOURCE_QUANTITIES.get(quantity, quantity)


@dataclass(frozen=True)
class DataRequest:
    target: str
    quantity: str
    related_state: str | None = None
    definition: str | None = None
    conditions: dict = field(default_factory=dict)
    reference: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        if any(
            not isinstance(value, str) or not value.strip()
            for value in (self.target, self.quantity)
        ):
            raise ValueError("a data request needs a target and quantity")
        for value in (self.related_state, self.definition):
            if value is not None and (not isinstance(value, str) or not value.strip()):
                raise ValueError("request definition and related_state must be nonempty text")
        if not isinstance(self.conditions, dict):
            raise ValueError("request conditions must be a mapping")
        if not isinstance(self.reference, dict):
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

    @property
    def key(self) -> str:
        return "quantity_" + _digest(self.document())[:16]

    def document(self) -> dict:
        return {
            key: value for key, value in asdict(self).items() if value is not None and value != {}
        }


def normalize_request(request: DataRequest) -> DataRequest:
    """Normalize names and explicit condition values at the shared input boundary.

    Quantity applicability belongs to its evaluator. This function adds no
    unspecified physical conditions and does not resolve participant identities.
    """
    from reactgen.case import Conditions

    conditions = Conditions.from_document(request.conditions).document()
    return replace(request, quantity=normalize_quantity(request.quantity), conditions=conditions)


def bind_request_conditions(request: DataRequest, conditions: Conditions) -> Conditions:
    """Bind explicit request coordinates without changing the analysis's base point."""
    from reactgen.case import Conditions

    effective = conditions.document() | request.conditions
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


@dataclass(frozen=True)
class DataAttempt:
    request: DataRequest
    status: str
    reason: str = ""
    source: str = ""
    identified_target: str | None = None
    output: str | None = None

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

    @property
    def target(self) -> str:
        return self.request.target

    @property
    def quantity(self) -> str:
        return self.request.quantity

    def document(self) -> dict:
        return {key: value for key, value in asdict(self).items() if value is not None}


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
