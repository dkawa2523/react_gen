"""Explicit quantity source requests, separate from physical conditions.

Numerical preferences rank records that passed quantity assessment. A structure
preference chooses a declared graph input. Neither reviews a source, establishes
a channel or supplies missing physical conditions.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from types import MappingProxyType

from reactgen import yamlio
from reactgen.records import REACTION_BARRIER_DEFINITIONS, source_selection_identity

NUMERICAL_QUANTITIES = frozenset({"rate_coefficient", "cross_section", "sticking_coefficient"})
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
REACTION_ENERGY_QUANTITIES = frozenset({"delta_e_eV", "delta_h_standard_eV", "delta_g_standard_eV"})
REACTION_RECORD_QUANTITIES = frozenset({"threshold_eV", *REACTION_BARRIER_DEFINITIONS})
SELECTABLE_QUANTITIES = (
    NUMERICAL_QUANTITIES
    | STATE_QUANTITIES
    | REACTION_ENERGY_QUANTITIES
    | REACTION_RECORD_QUANTITIES
)
METHODS = frozenset({"measured", "evaluated", "calculated", "estimated", "unknown"})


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


@dataclass(frozen=True)
class DataSelection:
    """An owned, immutable source policy for an analysis and its quantity cache."""

    quantities: Mapping[str, QuantitySelection] = field(default_factory=dict)
    targets: Mapping[str, Mapping[str, QuantitySelection]] = field(default_factory=dict)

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
        # Both mapping levels are owned; QuantitySelection and its axes are frozen.
        return self

    @classmethod
    def from_document(cls, value: object) -> DataSelection:
        data = yamlio.mapping(value, "data_selection", {"quantities", "targets"})
        quantities = yamlio.mapping(
            data.get("quantities", {}), "data_selection.quantities", set(SELECTABLE_QUANTITIES)
        )
        targets = data.get("targets", {})
        if not isinstance(targets, dict):
            raise ValueError("data_selection.targets must be a mapping")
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
        )

    def document(self) -> dict:
        document = {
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
        return document

    def for_quantity(self, quantity: str, target: str | None = None) -> QuantitySelection | None:
        return self.targets.get(target or "", {}).get(quantity, self.quantities.get(quantity))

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
        for target, policies in self.targets.items():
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
