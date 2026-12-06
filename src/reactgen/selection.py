"""Explicit quantity source requests, separate from physical conditions.

Numerical preferences rank records that passed quantity assessment. A structure
preference chooses a declared graph input. Neither reviews a source, establishes
a channel or supplies missing physical conditions.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field, replace
from re import fullmatch
from types import MappingProxyType
from typing import TYPE_CHECKING, Literal, TypeVar

from reactgen import yamlio
from reactgen.chemistry import parse_state_id
from reactgen.data_requests import (
    RRHO_STATE_POINTS,
    STANDARD_THERMOCHEMISTRY_PAIR,
    TOTAL_INTERNAL_STATE_DIFFERENCE,
    DataRequest,
    bound_request,
    normalize_request,
    source_quantity,
)
from reactgen.model import DECLARED_COLLISION_MARGINS, GROUP_ENERGY_LOWER, GROUP_ENERGY_UPPER
from reactgen.records import (
    REACTION_BARRIER_DEFINITIONS,
    ReactionRecord,
    StateRecord,
    calculation_record_reference,
    records_for_selection,
    source_selection_identity,
)

if TYPE_CHECKING:
    from reactgen.case import Conditions

NUMERICAL_QUANTITIES = frozenset(
    {"rate_coefficient", "cross_section", "sticking_coefficient", "energy_transfer_coefficient"}
)
STATE_QUANTITIES = frozenset(
    {
        *RRHO_STATE_POINTS,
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
        "electronic_state_assignment",
    }
)
REFERENCE_STATE_QUANTITIES = frozenset(
    {
        *RRHO_STATE_POINTS,
        "enthalpy_formation_eV",
        "ionization_energy_eV",
        "electron_affinity_eV",
        "excitation_energy_eV",
        "structure_identity",
        "electronic_state_assignment",
    }
)
REACTION_ENERGY_QUANTITIES = frozenset(
    {"state_energy_difference_eV", "delta_h_standard_eV", "delta_g_eV"}
)
REACTION_RECORD_QUANTITIES = frozenset({"threshold_eV", *REACTION_BARRIER_DEFINITIONS})
CALCULATED_QUANTITIES = frozenset(
    {
        "state_energy_difference_eV",
        "delta_h_eV",
        "delta_h_standard_eV",
        "delta_g_eV",
        STANDARD_THERMOCHEMISTRY_PAIR,
        "equilibrium_constant_number_density",
        "collision_energy_margin_eV",
        "level_gap_1_eV",
        "level_gap_2_eV",
        GROUP_ENERGY_LOWER,
        GROUP_ENERGY_UPPER,
        *DECLARED_COLLISION_MARGINS,
        "proton_transfer_delta_h_eV",
        "proton_transfer_delta_g_eV",
    }
)
REACTION_QUANTITIES = NUMERICAL_QUANTITIES | REACTION_RECORD_QUANTITIES | CALCULATED_QUANTITIES
SELECTABLE_QUANTITIES = (
    NUMERICAL_QUANTITIES
    | STATE_QUANTITIES
    | REACTION_ENERGY_QUANTITIES
    | REACTION_RECORD_QUANTITIES
)
METHODS = frozenset({"measured", "evaluated", "calculated", "estimated", "unknown"})
METHOD_QUANTITIES = frozenset(
    {
        "delta_h_standard_eV",
        "delta_g_eV",
        "state_energy_difference_eV",
        "ionization_energy_eV",
        "electron_affinity_eV",
        "excitation_energy_eV",
        "enthalpy_formation_eV",
    }
)
_Candidate = TypeVar("_Candidate")


def validate_request(
    request: DataRequest, *, subject: Literal["state", "reaction"] | None = None
) -> None:
    """Reject invalid quantity/target combinations before looking for evidence.

    DataRequest also carries acquisition receipts, so the scientific quantity
    vocabulary belongs to this query boundary. Bound callers supply the actual
    subject; standalone configuration can use a physical state or reaction ID.
    Missing records and unimplemented definitions are separate outcomes.
    """
    if request.quantity not in STATE_QUANTITIES | REACTION_QUANTITIES:
        raise ValueError(f"unsupported quantity: {request.quantity}")
    if subject is None:
        if fullmatch(r"rxn_[0-9a-f]{12}", request.target):
            subject = "reaction"
        elif parse_state_id(request.target) is not None:
            subject = "state"
    if subject is not None:
        supported = STATE_QUANTITIES if subject == "state" else REACTION_QUANTITIES
        if request.quantity not in supported:
            raise ValueError(f"quantity {request.quantity!r} does not apply to a {subject} target")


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
    judge_by: str | None = None
    calculation_records: tuple[str, ...] | None = None
    reference_providers: tuple[str, ...] | None = None
    enabled_methods: tuple[str, ...] = ()
    reference_selection: QuantitySelection | None = None

    def __post_init__(self) -> None:
        self._validate_methods()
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

    def _validate_methods(self) -> None:
        if self.reference_selection is not None and (
            self.judge_by is None
            or not isinstance(self.reference_selection, QuantitySelection)
            or self.reference_selection.judge_by is not None
        ):
            raise ValueError("reference_selection must be a source policy on a judgment method")
        if self.judge_by not in (None, "either", "reference", "calculation"):
            raise ValueError("judge_by must be either, reference or calculation")
        for name in ("calculation_records", "reference_providers"):
            values = getattr(self, name)
            if values is not None and (
                not self.judge_by
                or not isinstance(values, tuple)
                or not all(isinstance(value, str) and value.strip() for value in values)
                or len(values) != len(set(values))
            ):
                raise ValueError(f"{name} must bind distinct identifiers to a method policy")
        if self.judge_by is not None:
            if (
                self.record
                or self.methods
                or self.providers
                or self.collections
                or self.mode != "prefer"
            ):
                raise ValueError("a method judgment cannot also rank or select numerical records")
            object.__setattr__(self, "use", "checked_calculation")
            methods = self.enabled_methods or (
                ("reference", "calculation") if self.judge_by == "either" else (self.judge_by,)
            )
            if (
                not isinstance(methods, tuple)
                or any(method not in ("reference", "calculation") for method in methods)
                or len(set(methods)) != len(methods)
                or (self.judge_by == "either" and len(methods) != 2)
                or (self.judge_by != "either" and self.judge_by not in methods)
            ):
                raise ValueError("judge_by requires the selected reference or calculation methods")
            object.__setattr__(self, "enabled_methods", methods)
        elif self.enabled_methods:
            raise ValueError("enabled_methods requires judge_by")

    @classmethod
    def from_document(cls, value: object) -> QuantitySelection:
        data = yamlio.mapping(
            value,
            "quantity selection",
            {
                "mode",
                "methods",
                "providers",
                "collections",
                "record",
                "use",
                "judge_by",
                "calculation_records",
                "enabled_methods",
                "reference_providers",
                "reference_selection",
            },
        )
        axes: dict[str, tuple[str, ...]] = {}
        for name in ("methods", "providers", "collections"):
            values = data.get(name, [])
            if not isinstance(values, list):
                raise ValueError(f"data selection {name} must be a list")
            axes[name] = tuple(values)
        for name in ("calculation_records", "enabled_methods", "reference_providers"):
            if name in data:
                if not isinstance(data[name], list):
                    raise ValueError(f"{name} must be a list")
                axes[name] = tuple(data[name])
        return cls(
            mode=data.get("mode", "prefer"),
            record=data.get("record"),
            use=data.get("use", "reviewed"),
            judge_by=data.get("judge_by"),
            reference_selection=(
                cls.from_document(data["reference_selection"])
                if "reference_selection" in data
                else None
            ),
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
        if self.judge_by is not None:
            result["judge_by"] = self.judge_by
            result["enabled_methods"] = list(self.enabled_methods)
            if self.reference_selection is not None:
                result["reference_selection"] = self.reference_selection.document()
        for name in ("calculation_records", "reference_providers"):
            if (values := getattr(self, name)) is not None:
                result[name] = list(values)
        return result

    @property
    def source_policy(self) -> QuantitySelection | None:
        return self if self.judge_by is None else self.reference_selection

    def combined_with(self, other: QuantitySelection) -> QuantitySelection:
        """Combine independent declarations at the same physical scope, rejecting conflicts."""
        if self == other:
            return self
        source = self.source_policy or other.source_policy
        if self.source_policy and other.source_policy and self.source_policy != other.source_policy:
            raise ValueError("conflicting record selection policies")
        routes = [replace(p, reference_selection=None) for p in (self, other) if p.judge_by]
        if len(routes) == 2 and routes[0] != routes[1]:
            raise ValueError("conflicting judgment methods")
        if routes:
            return replace(routes[0], reference_selection=source)
        raise ValueError("conflicting record selection policies")

    def accepts_reference_source(self, provider: str | None, collection: str | None) -> bool:
        provider, _ = source_selection_identity(provider, collection)
        return self.reference_providers is None or provider in self.reference_providers

    def record_method(self, record: StateRecord | ReactionRecord, quantity: str) -> str | None:
        """Separate qualified engine outputs from source-tabulated quantities."""
        props = record.properties if isinstance(record, StateRecord) else record.energy_properties
        prop = props.get(quantity)
        source = prop.provenance if prop and prop.provenance.provider else record.provenance
        if source.provider != "psi4_calculation":
            if not self.accepts_reference_source(source.provider, source.collection):
                return None
            policy = self.reference_selection
            if (
                policy is not None
                and prop is not None
                and (
                    not policy.allows(prop.method, source.provider, source.collection)
                    or (
                        policy.record is not None
                        and not records_for_selection((record,), policy.record)
                    )
                )
            ):
                return None
            return "reference"
        if quantity not in record.checked_quantities or (
            self.calculation_records is not None
            and calculation_record_reference(record) not in self.calculation_records
        ):
            return None
        return "calculation"

    def accepts_record(self, record: StateRecord | ReactionRecord, quantity: str) -> bool:
        if self.judge_by is None:
            return True
        method = self.record_method(record, quantity)
        return method is not None and self.judge_by in ("either", method)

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

    def unobserved_providers(self, origins: Iterable[tuple[str, str | None]]) -> set[str]:
        """Requested provider labels with no comparable origin in the initial material."""
        missing = set(self.providers)
        for provider, collection in origins:
            offered, actual = self._comparison_axes("", provider, collection)
            missing.difference_update(
                name
                for name, wanted in zip(self.providers, offered[1], strict=True)
                if wanted == actual[1]
            )
        return missing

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


_SOURCE_ATTRIBUTES = frozenset({"structure_identity", "electronic_state_assignment"})


def _quantity_selection(quantity: str, value: object, location: str) -> QuantitySelection:
    if quantity in _SOURCE_ATTRIBUTES and isinstance(value, dict) and "use" in value:
        raise ValueError(
            f"{location}.use: {quantity} selects a state attribute; use applies to numerical values"
        )
    try:
        return QuantitySelection.from_document(value)
    except ValueError as error:
        raise ValueError(f"{location}: {error}") from error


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
        raise ValueError("data.selection.requests requires DataRequest/QuantitySelection pairs")
    requests: dict[str, tuple[DataRequest, QuantitySelection]] = {}
    for index, (request, policy) in enumerate(values):
        location = f"data.selection.requests[{index}]"
        if request.quantity not in SELECTABLE_QUANTITIES:
            raise ValueError(
                f"{location}.request.quantity: unsupported quantity {request.quantity!r}"
            )
        try:
            request = normalize_request(request)
        except ValueError as error:
            raise ValueError(f"{location}.request: {error}") from error
        if request.quantity in _SOURCE_ATTRIBUTES and policy.use != "reviewed":
            raise ValueError(
                f"{location}.selection.use: state attributes do not use numerical "
                "qualification overrides"
            )
        if request.key in requests:
            try:
                policy = requests[request.key][1].combined_with(policy)
            except ValueError as error:
                raise ValueError(
                    f"data.selection.requests: conflicting policies for the same complete request "
                    f"({request.target}, {request.quantity})"
                ) from error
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
            raise ValueError("data.selection.quantities must be a mapping")
        if set(self.quantities) - SELECTABLE_QUANTITIES:
            raise ValueError("data.selection.quantities contain unsupported quantity names")
        if any(not isinstance(value, QuantitySelection) for value in self.quantities.values()):
            raise ValueError("data.selection requires validated QuantitySelection values")
        if not isinstance(self.targets, Mapping) or any(
            not isinstance(target, str) or not target.strip() for target in self.targets
        ):
            raise ValueError("data.selection.targets must map nonempty target identifiers")
        for target, policies in self.targets.items():
            if not isinstance(policies, Mapping) or not policies:
                raise ValueError(f"data.selection.targets.{target} must contain quantity policies")
            if set(policies) - SELECTABLE_QUANTITIES:
                raise ValueError("data.selection.targets contain unsupported quantity names")
            if any(not isinstance(value, QuantitySelection) for value in policies.values()):
                raise ValueError("data.selection requires validated QuantitySelection values")
        object.__setattr__(self, "requests", _normalized_request_policies(self.requests))
        groups = [self.quantities, *self.targets.values()]
        self._validate_method_quantities(groups)
        if any(
            policy.use != "reviewed"
            for group in groups
            for key, policy in group.items()
            if key in _SOURCE_ATTRIBUTES
        ):
            raise ValueError("state attributes do not use numerical qualification overrides")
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

    def _validate_method_quantities(self, groups: list[Mapping[str, QuantitySelection]]) -> None:
        methods = [(k, p) for group in groups for k, p in group.items()]
        methods.extend((request.quantity, policy) for request, policy in self.requests)
        if any(p.judge_by and k not in METHOD_QUANTITIES for k, p in methods):
            raise ValueError("this quantity does not support method judgments")
        if any(
            policy.judge_by
            and request.quantity == "state_energy_difference_eV"
            and request.definition not in (None, "products_minus_reactants")
            for request, policy in self.requests
        ):
            raise ValueError(
                "reaction energy methods require the 0 K products-minus-reactants definition"
            )

    def __deepcopy__(self, memo: dict[int, object]) -> DataSelection:
        # Policy mappings and request payloads are owned; selections are frozen.
        return self

    @classmethod
    def from_document(cls, value: object) -> DataSelection:
        data = yamlio.mapping(value, "data.selection", {"quantities", "targets", "requests"})
        quantities = yamlio.mapping(
            data.get("quantities", {}), "data.selection.quantities", set(SELECTABLE_QUANTITIES)
        )
        targets = data.get("targets", {})
        if not isinstance(targets, dict):
            raise ValueError("data.selection.targets must be a mapping")
        requests = data.get("requests", [])
        if not isinstance(requests, list):
            raise ValueError("data.selection.requests must be a list")
        exact = []
        for index, item in enumerate(requests):
            location = f"data.selection.requests[{index}]"
            entry = yamlio.mapping(item, location, {"request", "selection"})
            request = yamlio.mapping(
                entry.get("request"),
                f"{location}.request",
                {"target", "quantity", "related_state", "definition", "conditions", "reference"},
            )
            try:
                target = DataRequest(**request)
            except TypeError as error:
                raise ValueError(f"{location}.request needs target and quantity") from error
            except ValueError as error:
                raise ValueError(f"{location}.request: {error}") from error
            exact.append(
                (
                    target,
                    _quantity_selection(
                        target.quantity, entry.get("selection"), f"{location}.selection"
                    ),
                )
            )
        return cls(
            {
                name: _quantity_selection(name, value, f"data.selection.quantities.{name}")
                for name, value in quantities.items()
            },
            {
                target: {
                    quantity: _quantity_selection(
                        quantity, policy, f"data.selection.targets.{target}.{quantity}"
                    )
                    for quantity, policy in yamlio.mapping(
                        policies, f"data.selection.targets.{target}", set(SELECTABLE_QUANTITIES)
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
        if not self.requests:
            target = self.targets.get(request.target, {}).get(request.quantity)
            general = self.quantities.get(request.quantity)
            if not ((target and target.judge_by) or (general and general.judge_by)):
                return target or general
        key = normalize_request(request).key
        policies = {declared.key: policy for declared, policy in self.requests}
        exact = policies.get(key)
        target = self.targets.get(request.target, {}).get(request.quantity)
        general = self.quantities.get(request.quantity)
        scopes = [p for p in (exact, target, general) if p is not None]
        source = next((p.source_policy for p in scopes if p.source_policy is not None), None)
        if request.related_state and request.quantity in {
            "ionization_energy_eV",
            "electron_affinity_eV",
            "excitation_energy_eV",
        }:
            # The source can qualify the requested pair more narrowly (e.g. atomic IE
            # or adiabatic IE). Its projection still obeys the user's method for that pair.
            pair = DataRequest(request.target, request.quantity, request.related_state)
            pair_policy = policies.get(pair.key)
            if pair_policy and pair_policy.judge_by and pair.key != key:
                scopes.insert(1 if exact else 0, pair_policy)
        policy = next((p for p in scopes if p.judge_by), None)
        if policy is None or (
            request.quantity == "state_energy_difference_eV"
            and request.definition == TOTAL_INTERNAL_STATE_DIFFERENCE
        ):
            return source
        return (
            policy
            if policy.reference_selection == source
            else replace(policy, reference_selection=source)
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

    def with_request(self, request: DataRequest, policy: QuantitySelection) -> DataSelection:
        """Override one complete quantity in a temporary method evaluation."""
        exact = tuple((r, p) for r, p in self.requests if r.key != request.key)
        return replace(self, requests=(*exact, (request, policy)))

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
                    "data.selection target is not an analyzed candidate or calculation reference: "
                    f"{target}"
                )
            if unknown := set(policies) - supported:
                raise ValueError(
                    f"data.selection target {target}: unsupported quantities for this target: "
                    + ", ".join(sorted(unknown))
                )
