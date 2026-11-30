"""Explicit quantity source requests, separate from physical conditions.

Numerical preferences rank records that passed quantity assessment. A structure
preference chooses a declared graph input. Neither reviews a source, establishes
a channel or supplies missing physical conditions.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field, replace
from types import MappingProxyType
from typing import TYPE_CHECKING, TypeVar

from reactgen import yamlio
from reactgen.data_requests import DataRequest, bound_request, normalize_request, source_quantity
from reactgen.records import REACTION_BARRIER_DEFINITIONS, source_selection_identity

if TYPE_CHECKING:
    from reactgen.case import Conditions

NUMERICAL_QUANTITIES = frozenset(
    {"rate_coefficient", "cross_section", "sticking_coefficient", "energy_transfer_coefficient"}
)
STATE_QUANTITIES = frozenset(
    {
        "enthalpy_formation_eV",
        "ionization_energy_eV",
        "electron_affinity_eV",
        "excitation_energy_eV",
        "proton_affinity_eV",
        "gas_basicity_eV",
        "mass_amu",
        "polarizability_A3",
        "dipole_moment_D",
        "collision_radius_A",
        "thermochemical_model",
        "structure_identity",
    }
)
REFERENCE_STATE_QUANTITIES = frozenset(
    {
        "enthalpy_formation_eV",
        "ionization_energy_eV",
        "electron_affinity_eV",
        "excitation_energy_eV",
        "structure_identity",
    }
)
REACTION_ENERGY_QUANTITIES = frozenset(
    {"state_energy_difference_eV", "delta_h_standard_eV", "delta_g_eV"}
)
REACTION_RECORD_QUANTITIES = frozenset({"threshold_eV", *REACTION_BARRIER_DEFINITIONS})
SELECTABLE_QUANTITIES = (
    NUMERICAL_QUANTITIES
    | STATE_QUANTITIES
    | REACTION_ENERGY_QUANTITIES
    | REACTION_RECORD_QUANTITIES
)
METHODS = frozenset({"measured", "evaluated", "calculated", "estimated", "unknown"})
_Candidate = TypeVar("_Candidate")


def ranked_candidates(
    candidates: Iterable[tuple[_Candidate, tuple[int, ...] | None]], *, prefer: bool
) -> list[_Candidate]:
    """Select already eligible, comparable offers by their source ranks.

    Callers own scientific qualification, common scope and rank construction.
    None excludes an offer; an empty rank is a valid tie. With only restrictions
    every allowed offer remains. Source-free identities stay with their quantity.
    """
    eligible = [(value, rank) for value, rank in candidates if rank is not None]
    if not eligible:
        return []
    best = min(rank for _, rank in eligible)
    return [value for value, rank in eligible if not prefer or rank == best]


@dataclass(frozen=True)
class QuantitySelection:
    mode: str = "prefer"
    methods: tuple[str, ...] = ()
    providers: tuple[str, ...] = ()
    collections: tuple[str, ...] = ()
    record: str | None = None
    use: str = "reviewed"

    def __post_init__(self) -> None:
        if not isinstance(self.use, str) or self.use not in {"reviewed", "checked_calculation"}:
            raise ValueError("data selection use must be reviewed or checked_calculation")
        if not isinstance(self.mode, str) or self.mode not in {"prefer", "only"}:
            raise ValueError("data selection mode must be prefer or only")
        for name in ("methods", "providers", "collections"):
            values = getattr(self, name)
            if not isinstance(values, tuple) or any(
                not isinstance(value, str) or not value.strip() for value in values
            ):
                raise ValueError(f"data selection {name} must contain nonempty identifiers")
            if len(values) != len(set(values)):
                raise ValueError(f"data selection {name} must not repeat identifiers")
        if set(self.methods) - METHODS:
            raise ValueError("data selection methods contain unsupported method names")
        if self.record is not None and (
            not isinstance(self.record, str) or not self.record.strip()
        ):
            raise ValueError("data selection record must be a nonempty identifier")
        if self.mode == "only" and not (
            self.methods or self.providers or self.collections or self.record
        ):
            raise ValueError("data selection only requires at least one allowed axis")

    @classmethod
    def from_document(cls, value: object) -> QuantitySelection:
        data = yamlio.mapping(
            value,
            "quantity selection",
            {"mode", "methods", "providers", "collections", "record", "use"},
        )
        axes: dict[str, tuple[str, ...]] = {}
        for name in ("methods", "providers", "collections"):
            values = data.get(name, [])
            if not isinstance(values, list):
                raise ValueError(f"data selection {name} must be a list")
            axes[name] = tuple(values)
        return cls(
            mode=data.get("mode", "prefer"),
            record=data.get("record"),
            use=data.get("use", "reviewed"),
            **axes,
        )

    def document(self) -> dict:
        result: dict = {"mode": self.mode}
        if self.use != "reviewed":
            result["use"] = self.use
        for name in ("methods", "providers", "collections"):
            if values := getattr(self, name):
                result[name] = list(values)
        if self.record is not None:
            result["record"] = self.record
        return result

    def allows(self, method: str, provider: str | None, collection: str | None) -> bool:
        if self.mode != "only":
            return True
        offered, actual = self._comparison_axes(method, provider, collection)
        return all(
            not choices or value in choices for choices, value in zip(offered, actual, strict=True)
        )

    def rank(self, method: str, provider: str | None, collection: str | None) -> tuple[int, ...]:
        """Unlisted records share one fallback rank on each specified axis."""
        offered, actual = self._comparison_axes(method, provider, collection)
        return tuple(
            choices.index(value) if value is not None and value in choices else len(choices)
            for choices, value in zip(offered, actual, strict=True)
            if choices
        )

    def _comparison_axes(
        self, method: str, provider: str | None, collection: str | None
    ) -> tuple[tuple[tuple[str, ...], ...], tuple[str | None, ...]]:
        # A generic NIST request needs its own explicit collection. Do not borrow
        # a candidate record's collection to silently make that request specific.
        requested_collection = self.collections[0] if len(self.collections) == 1 else None
        providers = tuple(
            source_selection_identity(value, requested_collection)[0] or value
            for value in self.providers
        )
        collections = tuple(
            source_selection_identity(None, value)[1] or value for value in self.collections
        )
        provider, collection = source_selection_identity(provider, collection)
        if (
            len(collections) > 1
            and "nist" in providers
            and provider in {"nist_webbook", "nist_asd"}
            and collection in collections
        ):
            provider = "nist"
        return (self.methods, providers, collections), (method, provider, collection)

    def route_rank(
        self, sources: Iterable[tuple[str, str | None, str | None]]
    ) -> tuple[int, ...] | None:
        """Rank a derived quantity by its least-preferred contributing source.

        Every noncancelling contribution must satisfy an ``only`` restriction.
        This compares provenance; it does not qualify or construct a route.
        """
        axes = tuple(sources)
        if not axes or any(not self.allows(*source) for source in axes):
            return None
        return max(self.rank(*source) for source in axes)


def _quantity_selection(quantity: str, value: object) -> QuantitySelection:
    if quantity == "structure_identity" and isinstance(value, dict) and "use" in value:
        raise ValueError(
            "structure_identity selects a graph input; use applies to numerical values"
        )
    return QuantitySelection.from_document(value)


def _normalized_request_policies(
    values: tuple[tuple[DataRequest, QuantitySelection], ...],
) -> tuple[tuple[DataRequest, QuantitySelection], ...]:
    if not isinstance(values, tuple) or any(
        not isinstance(item, tuple)
        or len(item) != 2
        or not isinstance(item[0], DataRequest)
        or not isinstance(item[1], QuantitySelection)
        for item in values
    ):
        raise ValueError("data_selection.requests requires DataRequest/QuantitySelection pairs")
    requests: dict[str, tuple[DataRequest, QuantitySelection]] = {}
    for request, policy in values:
        if request.quantity not in SELECTABLE_QUANTITIES:
            raise ValueError("data_selection.requests contain unsupported quantity names")
        request = normalize_request(request)
        if request.quantity == "structure_identity" and policy.use != "reviewed":
            raise ValueError("structure inputs do not use numerical qualification overrides")
        if request.key in requests and requests[request.key][1] != policy:
            raise ValueError("conflicting data_selection policies for the same complete request")
        requests[request.key] = request, policy
    return tuple(requests[key] for key in sorted(requests))


@dataclass(frozen=True)
class DataSelection:
    """An owned, immutable source policy for an analysis and its quantity cache."""

    quantities: Mapping[str, QuantitySelection] = field(default_factory=dict)
    targets: Mapping[str, Mapping[str, QuantitySelection]] = field(default_factory=dict)
    requests: tuple[tuple[DataRequest, QuantitySelection], ...] = ()

    def __post_init__(self) -> None:
        if not isinstance(self.quantities, Mapping):
            raise ValueError("data_selection.quantities must be a mapping")
        if set(self.quantities) - SELECTABLE_QUANTITIES:
            raise ValueError("data_selection.quantities contain unsupported quantity names")
        if any(not isinstance(value, QuantitySelection) for value in self.quantities.values()):
            raise ValueError("data_selection requires validated QuantitySelection values")
        if not isinstance(self.targets, Mapping) or any(
            not isinstance(target, str) or not target.strip() for target in self.targets
        ):
            raise ValueError("data_selection.targets must map nonempty target identifiers")
        for target, policies in self.targets.items():
            if not isinstance(policies, Mapping) or not policies:
                raise ValueError(f"data_selection.targets.{target} must contain quantity policies")
            if set(policies) - SELECTABLE_QUANTITIES:
                raise ValueError("data_selection.targets contain unsupported quantity names")
            if any(not isinstance(value, QuantitySelection) for value in policies.values()):
                raise ValueError("data_selection requires validated QuantitySelection values")
        object.__setattr__(self, "requests", _normalized_request_policies(self.requests))
        groups = [self.quantities, *self.targets.values()]
        if any(
            group.get("structure_identity", QuantitySelection()).use != "reviewed"
            for group in groups
        ):
            raise ValueError("structure inputs do not use numerical qualification overrides")
        object.__setattr__(self, "quantities", MappingProxyType(dict(self.quantities)))
        object.__setattr__(
            self,
            "targets",
            MappingProxyType(
                {
                    target: MappingProxyType(dict(policies))
                    for target, policies in self.targets.items()
                }
            ),
        )

    def __deepcopy__(self, memo: dict[int, object]) -> DataSelection:
        # Policy mappings and request payloads are owned; selections are frozen.
        return self

    @classmethod
    def from_document(cls, value: object) -> DataSelection:
        data = yamlio.mapping(value, "data_selection", {"quantities", "targets", "requests"})
        quantities = yamlio.mapping(
            data.get("quantities", {}), "data_selection.quantities", set(SELECTABLE_QUANTITIES)
        )
        targets = data.get("targets", {})
        if not isinstance(targets, dict):
            raise ValueError("data_selection.targets must be a mapping")
        requests = data.get("requests", [])
        if not isinstance(requests, list):
            raise ValueError("data_selection.requests must be a list")
        exact = []
        for item in requests:
            entry = yamlio.mapping(item, "data_selection request", {"request", "selection"})
            request = yamlio.mapping(
                entry.get("request"),
                "data_selection request",
                {"target", "quantity", "related_state", "definition", "conditions", "reference"},
            )
            try:
                target = DataRequest(**request)
            except TypeError as error:
                raise ValueError("data_selection request needs target and quantity") from error
            exact.append((target, _quantity_selection(target.quantity, entry.get("selection"))))
        return cls(
            {name: _quantity_selection(name, value) for name, value in quantities.items()},
            {
                target: {
                    quantity: _quantity_selection(quantity, policy)
                    for quantity, policy in yamlio.mapping(
                        policies, f"data_selection.targets.{target}", set(SELECTABLE_QUANTITIES)
                    ).items()
                }
                for target, policies in targets.items()
            },
            tuple(exact),
        )

    def document(self) -> dict:
        document: dict = {
            "quantities": {
                name: policy.document() for name, policy in sorted(self.quantities.items())
            }
        }
        if self.targets:
            document["targets"] = {
                target: {
                    quantity: policy.document() for quantity, policy in sorted(policies.items())
                }
                for target, policies in sorted(self.targets.items())
            }
        if self.requests:
            document["requests"] = [
                {"request": request.document(), "selection": policy.document()}
                for request, policy in self.requests
            ]
        return document

    def for_quantity(self, quantity: str, target: str | None = None) -> QuantitySelection | None:
        if target is not None:
            return self.for_request(DataRequest(target, quantity))
        return self.quantities.get(quantity)

    def for_request(self, request: DataRequest) -> QuantitySelection | None:
        """Select an exact complete request before the target/quantity fallback."""
        key = normalize_request(request).key
        return next(
            (policy for declared, policy in self.requests if declared.key == key),
            self.targets.get(request.target, {}).get(
                request.quantity, self.quantities.get(request.quantity)
            ),
        )

    def for_leaf(self, request: DataRequest) -> DataSelection:
        """Bind one request to a leaf evaluator using quantity-only helpers.

        The leaf must not evaluate dependencies or other definitions of this
        same quantity. Their owners select each complete request separately.
        """
        if not any(
            (declared.target, declared.quantity) == (request.target, request.quantity)
            for declared, _ in self.requests
        ):
            return self
        policy = self.for_request(request)
        targets = dict(self.targets)
        if policy is not None:
            targets[request.target] = dict(targets.get(request.target, {})) | {
                request.quantity: policy
            }
        # A leaf's minimal helper request must see this bound policy as well.
        requests = tuple(
            (declared, selected)
            for declared, selected in self.requests
            if (declared.target, declared.quantity) != (request.target, request.quantity)
        )
        return replace(self, targets=targets, requests=requests)

    def bound(self, conditions: Conditions) -> DataSelection:
        """Use the quantity owner's existing condition binding for exact policies."""
        if not self.requests:
            return self
        return replace(
            self,
            requests=tuple(
                (bound_request(request, conditions), policy) for request, policy in self.requests
            ),
        )

    def target_quantities(self) -> dict[str, set[str]]:
        """Declared policy targets, including exact requests; not generated states."""
        targets = {target: set(policies) for target, policies in self.targets.items()}
        for request, _ in self.requests:
            targets.setdefault(request.target, set()).add(request.quantity)
        return targets

    def for_record_quantity(
        self, field: str, target: str | None = None, *, request: DataRequest | None = None
    ) -> QuantitySelection | None:
        """Find a request policy while evaluating an original record field.

        Input policies use request quantities only. Scientific record owners
        retain their native fields and explicitly cross this boundary.
        """
        quantity = next(
            (name for name in REACTION_ENERGY_QUANTITIES if source_quantity(name) == field),
            field,
        )
        if request is not None:
            if request.quantity != quantity or (target is not None and request.target != target):
                raise ValueError("record selection request has a different target or quantity")
            return self.for_request(request)
        return self.for_quantity(quantity, target)

    def validate_targets(
        self,
        states: Iterable[str],
        reactions: Iterable[str],
        *,
        reference_states: Iterable[str] = (),
        allow_unresolved: bool = False,
    ) -> None:
        """Validate requested identities/quantity domains, without evaluating data."""
        state_ids, reaction_ids = set(states), set(reactions)
        reference_ids = set(reference_states)
        for target, policies in self.target_quantities().items():
            if target in state_ids:
                supported = STATE_QUANTITIES
            elif target in reaction_ids:
                supported = (
                    NUMERICAL_QUANTITIES | REACTION_ENERGY_QUANTITIES | REACTION_RECORD_QUANTITIES
                )
            elif target in reference_ids:
                supported = REFERENCE_STATE_QUANTITIES
            elif allow_unresolved:
                continue
            else:
                raise ValueError(
                    "data_selection target is not an analyzed candidate or calculation reference: "
                    f"{target}"
                )
            if unknown := set(policies) - supported:
                raise ValueError(
                    f"data_selection target {target}: unsupported quantities for this target: "
                    + ", ".join(sorted(unknown))
                )
