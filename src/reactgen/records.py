"""Normalized, read-only evidence records.

Registry YAML, reviewed overlays and imported snapshots meet here.  The rest of
the pipeline therefore handles one numerical-data shape and never branches on
where a record came from.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
from collections.abc import Iterable, Mapping, Sequence
from copy import deepcopy
from dataclasses import InitVar, asdict, dataclass, field, fields, is_dataclass, replace
from pathlib import Path
from typing import Any, ClassVar, TypeVar, cast

from reactgen import SNAPSHOT_VERSION
from reactgen.balance import conservation, mass_declaration_matches
from reactgen.chemistry import parse_equation, parse_state_id
from reactgen.data_requests import RRHO_STATE_POINTS, TOTAL_INTERNAL_STATE_DIFFERENCE, owned_value
from reactgen.model import (
    ELECTRON,
    EquationKey,
    Requirement,
    StateCandidate,
    Term,
    canonical_family,
    canonical_process,
    validate_stoichiometric_terms,
)
from reactgen.scientific_assets import (
    ScientificAsset,
    calculation_assets,
    document_references,
    sha256_file,
)
from reactgen.stationary_models import level_component_model
from reactgen.units import (
    DIMENSIONLESS_UNITS,
    canonical_axis_unit,
    numerical_unit_basis,
    quantity_value,
    same_numerical_unit,
)
from reactgen.units import energy_eV as energy_in_eV

REVIEWED_TIERS = frozenset({"curated", "reviewed"})
STRUCTURE_IDENTITY = "structure_identity"
TRUSTED_PROPERTY_TIERS = REVIEWED_TIERS | {"derived"}
TIER_RANK = {"curated": 0, "reviewed": 1, "derived": 2, "estimated": 3, "imported": 4}
COLLISION_PROPERTY_UNITS = {
    "mass_amu": "amu",
    "polarizability_A3": "A3",
    "dipole_moment_D": "D",
    "collision_radius_A": "A",
}

STANDARD_REACTION_DEFINITIONS = {
    "delta_h_standard_eV": "standard_reaction_enthalpy",
    "delta_g_standard_eV": "standard_reaction_gibbs_energy",
}
REACTION_BARRIER_DEFINITIONS = {
    "electronic_barrier_eV": "separated_reactants",
    "zero_point_corrected_barrier_eV": "separated_reactants",
}
REACTION_OBSERVABLE_DEFINITIONS = STANDARD_REACTION_DEFINITIONS | REACTION_BARRIER_DEFINITIONS


def source_selection_identity(
    provider: str | None, collection: str | None
) -> tuple[str | None, str | None]:
    """Compare known source aliases without changing scientific record identity.

    NIST alone names an institution, not a database. Only an explicitly named
    SRD collection identifies WebBook or ASD; the Handbook remains distinct.
    Unknown identifiers retain their spelling and case.
    """
    providers = {
        "atct": "atct",
        "nasa_jpl": "jpl",
        "jpl": "jpl",
        "pubchem": "pubchem",
        "nist": "nist",
        "nist_webbook": "nist_webbook",
        "nist_asd": "nist_asd",
    }
    collections = {
        "srd69": "SRD69",
        "srd 69": "SRD69",
        "nist chemistry webbook": "SRD69",
        "srd78": "SRD78",
        "srd 78": "SRD78",
        "nist atomic spectra database": "SRD78",
    }
    provider = providers.get(provider.casefold(), provider) if provider is not None else None
    collection = (
        collections.get(collection.casefold(), collection) if collection is not None else None
    )
    if provider == "nist" and collection in {"SRD69", "SRD78"}:
        provider = "nist_webbook" if collection == "SRD69" else "nist_asd"
    return provider, collection


@dataclass(frozen=True)
class SourceRef:
    """Stated source identifiers, independent of scientific method or approval.

    Missing identifiers stay missing. A citation alone never identifies its
    provider, release or original measurement by inference.
    """

    provider: str | None = None
    collection: str | None = None
    release: str | None = None
    record_id: str | None = None
    citation: str | None = None
    url: str | None = None
    source_id: str | None = None
    source_type: str | None = None

    def __post_init__(self) -> None:
        for item in fields(self):
            value = getattr(self, item.name)
            if value is not None and (not isinstance(value, str) or not value.strip()):
                raise ValueError(f"source.{item.name} must be nonempty text")

    def label(self, fallback: str | None = None) -> str | None:
        return (
            self.citation
            or self.source_id
            or self.record_id
            or self.provider
            or self.collection
            or self.source_type
            or fallback
        )


def normalized_source(
    value: object, default: object = None, *, native_record_id: object = None
) -> SourceRef:
    """Normalize a citation or source mapping; preserve unknown fields elsewhere."""
    combined = _source_mapping(default) | _source_mapping(value)
    source = SourceRef(**{item.name: combined.get(item.name) for item in fields(SourceRef)})
    if native_record_id is not None:
        if not isinstance(native_record_id, str) or not native_record_id.strip():
            raise ValueError("record_id must be nonempty text")
        if source.record_id not in {None, native_record_id}:
            raise ValueError("record_id contradicts source.record_id")
        source = SourceRef(**(asdict(source) | {"record_id": native_record_id}))
    return source


def _source_mapping(value: object) -> dict[str, str]:
    if value is None:
        return {}
    if isinstance(value, SourceRef):
        return {key: val for key, val in asdict(value).items() if val is not None}
    if isinstance(value, str):
        return {"citation": value} if value.strip() else {}
    if not isinstance(value, dict):
        raise ValueError("source must be text or a mapping")
    return {
        str(key): str(val)
        for key, val in value.items()
        if val is not None and isinstance(val, str | int | float) and str(val).strip()
    }


def source_information(
    entry: dict, default_source: object = None, *, native_record_id: object = None
) -> tuple[SourceRef, object]:
    """Keep the author's declaration separate from its normalized identifiers."""
    source = entry.get("source")
    source_identifiers = source
    if "provenance" in entry and "source_declaration" in entry and isinstance(source, str):
        stated = normalized_source(entry.get("provenance"))
        if source == stated.label():
            # A portable display label is not a newly stated citation.
            source_identifiers = None
    provenance = normalized_source(
        entry.get("provenance"),
        _source_mapping(default_source) | _source_mapping(source_identifiers),
        native_record_id=native_record_id,
    )
    if "source_declaration" in entry:
        declaration = deepcopy(entry["source_declaration"])
    else:
        # The analysis input role is stored separately from the scientific declaration.
        declaration = {
            key: value
            for key, value in entry.items()
            if key not in {"candidate_scope", "calculation_assets"}
        }
    if default_source:
        if not isinstance(declaration, dict):
            declaration = {"record_declaration": declaration}
        context = deepcopy(default_source)
        if isinstance(context, SourceRef):
            context = asdict(context)
        elif isinstance(context, str):
            context = {"citation": context}
        context = cast(dict, context)
        prior = declaration.get("snapshot_source")
        if prior is not None:
            if not isinstance(prior, dict):
                prior = {"record_declaration": prior}
            context = context | prior
        declaration["snapshot_source"] = context
    return provenance, deepcopy(declaration)


def scientific_method(entry: dict, default_source: object = None) -> str:
    """Read canonical method declarations, without consulting provider names."""
    candidates = [entry.get("method")]
    for data in (entry.get("source"), entry.get("source_declaration"), default_source):
        if isinstance(data, dict):
            candidates.append(data.get("method"))
    for value in candidates:
        if value is not None:
            text = str(value).lower()
            return (
                text
                if text in {"measured", "evaluated", "calculated", "estimated", "unknown"}
                else "unknown"
            )
    return "unknown"


def review_scope(entry: dict) -> tuple[str, ...]:
    """Only explicit review scopes qualify particular claims; tiers imply none."""
    value = entry.get("review_scope")
    if value is None:
        value = []
    if not isinstance(value, list | tuple) or any(
        not isinstance(item, str) or not item.strip() for item in value
    ):
        raise ValueError("review_scope must be a list of nonempty claim names")
    return tuple(sorted(set(value)))


def review_scope_covers(scopes: tuple[str, ...], claim: str) -> bool:
    """A review qualifies only the explicitly named scientific claim."""
    return claim in scopes


def _required_candidate_scope(value: object) -> str:
    if not isinstance(value, str) or value not in {"nominate", "reference_only"}:
        raise ValueError("candidate_scope must be nominate or reference_only")
    return value


def scientific_declaration(value: object, source: SourceRef) -> object:
    """Compare a declaration independently of standardized acquisition context.

    This view never replaces the stored declaration. Unknown conditions,
    notes and source fields remain scientific content. Only reserved
    acquisition containers and matching, redundant snapshot identifiers are
    omitted. Known review scopes are unordered claim sets; their declaration
    order remains in storage. Other lists and inconsistent source declarations
    remain distinguishable.
    """
    content = deepcopy(value)
    if not isinstance(content, dict):
        return content
    _normalize_declaration_comparison(content, source)
    declaration = content.get("source_declaration")
    if isinstance(declaration, dict):
        _normalize_declaration_comparison(declaration, source)
    return content


def _normalize_declaration_comparison(content: dict, source: SourceRef) -> None:
    if "review_scope" in content:
        content["review_scope"] = list(review_scope(content))
    content.pop("acquisition", None)
    stated_source = content.get("source")
    if isinstance(stated_source, dict):
        stated_source.pop("acquisition", None)
    snapshot_source = content.get("snapshot_source")
    if isinstance(snapshot_source, dict):
        snapshot_source.pop("acquisition", None)
        for item in fields(SourceRef):
            if item.name in snapshot_source and snapshot_source[item.name] == getattr(
                source, item.name
            ):
                snapshot_source.pop(item.name)
        if not snapshot_source:
            content.pop("snapshot_source")


def scientific_dataset_content(dataset: NumericDataset | dict) -> dict:
    """Shared comparison view for typed datasets and saved canonical evidence.

    Acquisition declarations and paths stay in every stored record. A known
    asset checksum identifies bytes independently of their storage location;
    unknown bytes retain their path and cannot establish that equivalence.
    Typed records check the current bytes; saved result mappings compare the
    recorded observation without reading files or recomputing old results.
    """
    body = dataset_payload(dataset) if isinstance(dataset, NumericDataset) else dataset
    source = normalized_source(body.get("provenance"), body.get("source"))
    content = scientific_declaration(body, source)
    if not isinstance(content, dict):
        raise ValueError("scientific dataset must be a mapping")
    validity = content.get("validity")
    if isinstance(validity, dict) and validity.get("unresolved_conditions") == {}:
        # No additional condition has the same scope as the absent optional
        # field. The original source declaration is never rewritten.
        validity.pop("unresolved_conditions")
    asset = content.get("asset")
    if isinstance(asset, dict):
        asset.pop("local_path", None)
        checksum = asset.get("sha256")
        known_bytes = _is_sha256(checksum)
        if isinstance(dataset, NumericDataset):
            known_bytes = dataset.asset is not None and dataset.asset.read_bytes(False) is not None
        if known_bytes:
            asset.pop("path", None)
            asset.pop("reference", None)
            declaration = content.get("source_declaration")
            if isinstance(declaration, dict):
                _asset_declaration_content(declaration, checksum)
    return content


def scientific_datasets_equivalent(
    left: NumericDataset | dict,
    right: NumericDataset | dict,
) -> bool:
    """Compare known scalar models across unit copies, without changing declarations.

    The scientific fingerprint remains representation-sensitive. This comparison
    permits only explicit constant/Arrhenius numeric unit transformations;
    quantity, observable, order, review, source and unknown annotations stay
    strict. Same-unit numeric changes are strict, whereas different-unit copies
    permit conversion roundoff. Tables and unsupported models stay byte/content
    comparisons, never inferred curve equivalence.
    """
    first, second = scientific_dataset_content(left), scientific_dataset_content(right)
    if first == second:
        return True
    if first.get("kind") not in {
        "rate_coefficient",
        "cross_section",
        "sticking_coefficient",
        "energy_transfer_coefficient",
    }:
        return False
    if first.get("form") not in {"constant", "arrhenius"} or first.get("form") != second.get(
        "form"
    ):
        return False
    first_content, first_numbers = _numerical_comparison_content(first)
    second_content, second_numbers = _numerical_comparison_content(second)
    if first_numbers.keys() != second_numbers.keys():
        return False
    if not all(
        _numerical_fields_equal(value, second_numbers[name])
        for name, value in first_numbers.items()
    ):
        return False
    return first_content == second_content


def _numerical_field(
    value: object,
    unit: object,
    quantity: str,
    kind: str,
) -> tuple[float, str, str, float, float] | None:
    try:
        number = normalized_number(value)
    except ValueError:
        return None
    if number is None or not math.isfinite(number) or not isinstance(unit, str):
        return None
    if quantity == "amplitude":
        basis = numerical_unit_basis(unit, kind)
        canonical, scale = ("", None) if basis is None else basis
    elif quantity == "activation_energy":
        canonical, scale = "eV", energy_in_eV(1.0, unit)
    else:
        canonical = canonical_axis_unit(quantity) or ""
        scale = quantity_value(1.0, quantity, unit, canonical)
    converted = None if scale is None else number * scale
    return (
        (number, unit, canonical, converted, scale)
        if converted is not None
        and scale is not None
        and math.isfinite(converted)
        and (number == 0 or converted != 0)
        else None
    )


def _numerical_fields_equal(
    first: tuple[float, str, str, float, float],
    second: tuple[float, str, str, float, float],
) -> bool:
    if first[2] != second[2]:
        return False
    if first[1] == second[1] or first[4] == second[4]:
        return first[0] == second[0]
    return math.isclose(first[3], second[3], rel_tol=1e-12, abs_tol=0.0)


def _numerical_comparison_content(content: dict) -> tuple[dict, dict]:
    kind, unit = str(content.get("kind")), content.get("unit")
    amplitude = "value" if content.get("form") == "constant" else "A"
    parameters = content.get("parameters")
    if not isinstance(parameters, dict):
        return content, {}
    fields: dict = {}
    _take_numerical_field(fields, "amplitude", parameters, amplitude, unit, "amplitude", kind)
    uncertainty = content.get("uncertainty")
    if isinstance(uncertainty, dict):
        _take_numerical_field(fields, "absolute", uncertainty, "absolute", unit, "amplitude", kind)
    parameter_units = content.get("parameter_units")
    if content.get("form") == "arrhenius" and isinstance(parameter_units, dict):
        if parameter_units.get("b") in DIMENSIONLESS_UNITS:
            parameter_units.pop("b")
        _take_numerical_field(
            fields, "Ea", parameters, "Ea", parameter_units.get("Ea"), "activation_energy", kind
        )
    _take_validity_fields(fields, content, kind)
    # Only a successfully compared output amplitude can make its unit redundant.
    if "amplitude" in fields:
        content.pop("unit", None)
        if isinstance(parameter_units, dict) and same_numerical_unit(
            parameter_units.get(amplitude), unit, kind
        ):
            parameter_units.pop(amplitude)
    if "Ea" in fields and isinstance(parameter_units, dict):
        parameter_units.pop("Ea", None)
    declaration = content.get("source_declaration")
    if isinstance(declaration, dict):
        _normalize_numerical_declaration(declaration, content, fields, amplitude, unit)
        if not declaration:
            content["source_declaration"] = None
    return content, fields


def _take_validity_fields(fields: dict, content: dict, kind: str) -> None:
    validity = content.get("validity")
    if not isinstance(validity, dict):
        return
    quantity = str(validity.get("quantity"))
    for name in ("minimum", "maximum"):
        _take_numerical_field(fields, name, validity, name, validity.get("unit"), quantity, kind)
    if {"minimum", "maximum"} & fields.keys():
        validity.pop("unit", None)


def _take_numerical_field(
    fields: dict,
    name: str,
    owner: dict,
    key: str,
    unit: object,
    quantity: str,
    kind: str,
) -> None:
    if (value := _numerical_field(owner.get(key), unit, quantity, kind)) is not None:
        fields[name] = value
        owner.pop(key, None)


def _normalize_numerical_declaration(
    declaration: dict,
    content: dict,
    fields: dict,
    amplitude: str,
    unit: object,
) -> None:
    """Omit a repeated numeric source field only if it matches its parsed quantity."""
    kind = str(content.get("kind"))
    stated_unit = declaration.get("unit", unit)
    parameter_units = declaration.get("parameter_units")
    ea_unit = parameter_units.get("Ea") if isinstance(parameter_units, dict) else None
    removed_amplitude, removed_ea = False, False
    parameters = declaration.get("parameters")
    if isinstance(parameters, dict):
        removed_amplitude = _remove_numerical_declaration(
            parameters,
            amplitude,
            stated_unit,
            "amplitude",
            kind,
            fields.get("amplitude"),
        )
        removed_ea = _remove_numerical_declaration(
            parameters,
            "Ea",
            ea_unit,
            "activation_energy",
            kind,
            fields.get("Ea"),
        )
        if not parameters:
            declaration.pop("parameters")
    if removed_amplitude and not _declared_parameter_remains(declaration, amplitude):
        declaration.pop("unit", None)
        if isinstance(parameter_units, dict) and same_numerical_unit(
            parameter_units.get(amplitude), stated_unit, kind
        ):
            parameter_units.pop(amplitude)
    if (
        removed_ea
        and not _declared_parameter_remains(declaration, "Ea")
        and isinstance(parameter_units, dict)
    ):
        parameter_units.pop("Ea", None)
    _normalize_numeric_uncertainty(declaration, fields, stated_unit, kind)
    _normalize_numeric_validity(declaration, content, fields, kind)
    if (
        content.get("form") == "arrhenius"
        and declaration.get("form", "arrhenius") == "arrhenius"
        and isinstance(parameter_units, dict)
        and parameter_units.get("b") in DIMENSIONLESS_UNITS
    ):
        parameter_units.pop("b")
    if isinstance(parameter_units, dict) and not parameter_units:
        declaration.pop("parameter_units", None)
    nested = declaration.get("source_declaration")
    if isinstance(nested, dict):
        _normalize_numerical_declaration(nested, content, fields, amplitude, unit)


def _normalize_numeric_uncertainty(
    declaration: dict, fields: dict, unit: object, kind: str
) -> None:
    uncertainty = declaration.get("uncertainty")
    if isinstance(uncertainty, dict) and _remove_numerical_declaration(
        uncertainty,
        "absolute",
        uncertainty.get("unit", unit),
        "amplitude",
        kind,
        fields.get("absolute"),
    ):
        uncertainty.pop("unit", None)
        if not uncertainty:
            declaration.pop("uncertainty")


def _declared_parameter_remains(declaration: dict, parameter: str) -> bool:
    parameters = declaration.get("parameters")
    return isinstance(parameters, dict) and parameter in parameters


def _normalize_numeric_validity(declaration: dict, content: dict, fields: dict, kind: str) -> None:
    validity, parsed = declaration.get("validity"), content.get("validity")
    if not isinstance(validity, dict) or not isinstance(parsed, dict):
        return
    quantity = str(validity.get("quantity", parsed.get("quantity")))
    if quantity != parsed.get("quantity"):
        return
    removed = [
        _remove_numerical_declaration(
            validity, key, validity.get("unit"), quantity, kind, fields.get(key)
        )
        for key in ("minimum", "maximum")
    ]
    if any(removed) and not any(key in validity for key in ("minimum", "maximum")):
        validity.pop("unit", None)
    if not validity:
        declaration.pop("validity")


def _remove_numerical_declaration(
    owner: dict,
    key: str,
    unit: object,
    quantity: str,
    kind: str,
    parsed: tuple[float, str, str, float, float] | None,
) -> bool:
    stated = _numerical_field(owner.get(key), unit, quantity, kind)
    if parsed is None or stated is None or not _numerical_fields_equal(stated, parsed):
        return False
    owner.pop(key, None)
    return True


def _is_sha256(value: object) -> bool:
    return (
        isinstance(value, str)
        and len(value) == 64
        and all(character in "0123456789abcdef" for character in value)
    )


def _asset_declaration_content(declaration: dict, checksum: object) -> None:
    """Omit only the storage fields already represented by the normalized asset."""
    asset = declaration.get("asset")
    if asset is not None:
        retained = (
            {
                key: value
                for key, value in asset.items()
                if key not in {"path", "sha256", "declared_sha256"}
            }
            if isinstance(asset, dict)
            else {}
        )
        declaration["asset"] = retained | {"content_sha256": checksum}
    nested = declaration.get("source_declaration")
    if isinstance(nested, dict):
        _asset_declaration_content(nested, checksum)


def scientific_record_id(entry: dict, fallback: str = "record") -> str:
    """Local content identity when the source supplies no scientific record ID."""
    stated = entry.get("record_id")
    if stated is not None:
        if not isinstance(stated, str) or not stated.strip():
            raise ValueError("record_id must be nonempty text")
        return stated
    body = json.dumps(entry, sort_keys=True, ensure_ascii=True, default=str)
    return f"{fallback}:{hashlib.sha256(body.encode()).hexdigest()[:20]}"


def numerical_record_id(
    entry: dict,
    default_source: object = None,
) -> str:
    """Separate a canonical dataset ID from a source's native record ID.

    A native record keeps one identity within its stated source namespace,
    even when its numerical declaration changes. Without a native ID, both
    the declaration and normalized source context define a local content ID.
    The snapshot container path and filename never define scientific identity.
    """
    stated = entry.get("id")
    if stated is not None:
        if not isinstance(stated, str) or not stated.strip():
            raise ValueError("dataset.id must be nonempty text")
        return stated
    source, declaration = source_information(
        entry, default_source, native_record_id=entry.get("record_id")
    )
    return _source_record_identity(entry, source, declaration, "dataset")


def state_record_id(
    entry: dict,
    default_source: object = None,
    *,
    preserved_record_id: bool = False,
) -> str:
    """Identify a new source declaration while preserving IDs of saved records.

    Snapshot ``record_id`` and ``source.record_id`` are native identifiers.
    Overlay and Registry adapters explicitly preserve their existing canonical
    ``record_id`` instead of interpreting it as a new source declaration.
    """
    if preserved_record_id and entry.get("record_id") is not None:
        return scientific_record_id(entry, "local-state")
    source, declaration = source_information(
        entry, default_source, native_record_id=entry.get("record_id")
    )
    return _source_record_identity(entry, source, declaration, "state")


def _source_record_identity(
    entry: dict,
    source: SourceRef,
    declaration: object,
    kind: str,
) -> str:
    """Shared native namespace and anonymous scientific-content identity."""
    native = source.record_id
    if native is not None:
        namespace = {
            "provider": source.provider,
            "collection": source.collection,
            "release": source.release,
            "source_id": source.source_id,
            "record_id": native,
        }
        body = json.dumps(namespace, sort_keys=True, ensure_ascii=True)
        return f"source-{kind}:{hashlib.sha256(body.encode()).hexdigest()[:20]}"
    content = scientific_declaration(
        entry | {"provenance": asdict(source), "source_declaration": declaration}, source
    )
    local = cast(dict, content)
    local.pop("candidate_scope", None)
    local.pop("calculation_assets", None)
    return scientific_record_id(local, f"local-{kind}")


def scientific_record_key(entry: dict) -> tuple:
    """Match a saved state by its native namespace, or its preserved canonical ID.

    The source namespace and native identifier identify reacquisition. Local
    declarations use their explicit canonical scientific record identifier.
    """
    source = normalized_source(entry.get("provenance"), entry.get("source"))
    native = source.record_id
    return (
        native or entry.get("record_id"),
        source.provider,
        source.collection,
        source.release,
        source.source_id,
    )


def state_record_content(record: StateRecord | dict) -> dict:
    """Normalize declaration defaults without resolving physical graph aliases.

    Compare the normalized meaning of current records while retaining source
    context and unknown scientific fields. Explicit optional defaults are
    equivalent to defaults supplied by the current input boundary.
    """
    body = state_record_payload(record) if isinstance(record, StateRecord) else record
    source = normalized_source(body.get("provenance"), body.get("source"))
    content = deepcopy(body)
    written = content.get("species")
    state = parse_state_id(written) if isinstance(written, str) else None
    if state is not None:
        content["species"] = state.id
    content["provenance"] = asdict(source)
    properties = content.get("properties")
    if isinstance(properties, dict):
        content["properties"] = {
            name: value | asdict(normalized_property(value, quantity=str(name)))
            if isinstance(value, dict)
            else value
            for name, value in properties.items()
        }
    thermo = content.get("thermo")
    if isinstance(thermo, dict):
        normalized_fit = normalized_thermo(thermo)
        if normalized_fit is None:
            raise ValueError("state thermo must normalize to a NASA7 model")
        content["thermo"] = thermo | asdict(normalized_fit)
    return _portable_payload(content)


def scientific_state_content(record: StateRecord | dict) -> dict:
    """Identify declared state science independently of native graph capabilities.

    The canonical ID is compared separately by ``scientific_record_key``.
    The stated target, values, qualification and unknown scientific conditions
    remain in this view; only standardized acquisition context is omitted.
    Physically equivalent graph spellings retain distinct declaration content;
    evidence matching verifies their equivalence only when it is needed.
    """
    body = state_record_content(record)
    source = normalized_source(body.get("provenance"), body.get("source"))
    content = scientific_declaration(body, source)
    if not isinstance(content, dict):
        raise ValueError("scientific state record must be a mapping")
    content.pop("record_id", None)
    content.pop("candidate_scope", None)
    content.pop("calculation_assets", None)
    properties = content.get("properties")
    if isinstance(properties, dict):
        content["properties"] = {
            name: scientific_declaration(
                value, normalized_source(value.get("provenance"), value.get("source"))
            )
            if isinstance(value, dict)
            else value
            for name, value in properties.items()
        }
    thermo = content.get("thermo")
    if isinstance(thermo, dict):
        content["thermo"] = scientific_declaration(
            thermo, normalized_source(thermo.get("provenance"), thermo.get("source"))
        )
    return content


def snapshot_content(document: object) -> tuple[list[dict], dict, str]:
    """Read snapshot records and their common source and quantity context."""
    if not isinstance(document, dict) or not isinstance(document.get("records"), list):
        raise ValueError("snapshot must contain a records list")
    version = document.get("snapshot_version")
    if type(version) is not int or version != SNAPSHOT_VERSION:
        raise ValueError(f"unsupported snapshot_version: {version!r}")
    if any(not isinstance(record, dict) for record in document["records"]):
        raise ValueError("snapshot records must be mappings")
    if any("datasets" in record for record in document["records"]):
        raise ValueError("snapshot numerical records must declare the quantity directly")
    source = document.get("source")
    if source is None:
        source = {}
    if not isinstance(source, dict):
        raise ValueError("snapshot.source must be a mapping")
    # A quantity or source declaration is reference information until its
    # caller explicitly introduces it as a state/channel definition. Registry
    # containers are explicit definitions and keep their separate defaults.
    scope = (
        _required_candidate_scope(document["candidate_scope"])
        if "candidate_scope" in document
        else None
    )
    records = []
    for row in document["records"]:
        declared = _required_candidate_scope(row.get("candidate_scope", scope or "reference_only"))
        if scope == "reference_only" and declared != scope:
            raise ValueError("a reference_only snapshot cannot nominate individual records")
        records.append(row | {"candidate_scope": declared} if scope is not None else row)
    kind = document.get("kind")
    if not isinstance(kind, str) or not kind.strip():
        raise ValueError("snapshot.kind must be nonempty text")
    return records, source, kind


def _record_provenance(
    record: Property | Thermo | NumericDataset | StateRecord | ReactionRecord | RegistryReaction,
    *,
    display_source: bool = False,
) -> None:
    """Also normalize records constructed directly by Python callers."""
    object.__setattr__(record, "review_scope", review_scope({"review_scope": record.review_scope}))
    source = record.source
    source_identifiers = source
    if (
        display_source
        and isinstance(record.provenance, SourceRef)
        and source == record.provenance.label()
    ):
        # Property/Thermo.source may already be the display label derived from
        # a provider/native ID. Reusing it must not fill an unknown citation.
        source_identifiers = None
    provenance = normalized_source(record.provenance, source_identifiers)
    object.__setattr__(record, "provenance", provenance)
    if record.source_declaration is None and source:
        object.__setattr__(record, "source_declaration", deepcopy(source))
    if display_source and source is None:
        object.__setattr__(record, "source", provenance.label())


def _validate_state_values(
    existence: str,
    lifetime_s: float | None,
    degeneracy: float | None,
    existence_source: str | None,
) -> None:
    if existence not in {"unknown", "hypothetical", "confirmed"}:
        raise ValueError(f"unknown existence assertion: {existence}")
    if existence_source is not None and (
        not isinstance(existence_source, str) or not existence_source.strip()
    ):
        raise ValueError("state.existence_source must be nonempty text")
    for name, value in (
        ("lifetime_s", lifetime_s),
        ("degeneracy", degeneracy),
    ):
        if value is None:
            continue
        _typed_number(value, f"state.{name}")
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f"state.{name} must be finite and positive")


@dataclass(frozen=True)
class FormationReference:
    """Reference of a formation enthalpy, independent of source qualification.

    ``standard_elements`` uses each element's standard reference state at the
    stated temperature and pressure. Ion and electron conventions differ at
    finite temperature; an ion-convention reaction with a net free-electron
    contribution additionally needs its declared electron formation enthalpy.
    Missing reference fields remain missing, rather than implying 298.15 K.
    See https://webbook.nist.gov/chemistry/ion/ .
    """

    temperature_K: float | None = None
    basis: str | None = None
    standard_pressure_Pa: float | None = None
    electron_convention: str | None = None
    electron_enthalpy_eV: float | None = None

    def __post_init__(self) -> None:
        for name in ("temperature_K", "standard_pressure_Pa", "electron_enthalpy_eV"):
            value = getattr(self, name)
            _typed_number(value, f"formation_reference.{name}")
            if value is not None and (
                not math.isfinite(value)
                or (name == "temperature_K" and value < 0)
                or (name == "standard_pressure_Pa" and value <= 0)
                or (name == "electron_enthalpy_eV" and value < 0)
            ):
                raise ValueError(f"formation_reference.{name} has an invalid value")
        if self.basis is not None and (
            not isinstance(self.basis, str) or self.basis != "standard_elements"
        ):
            raise ValueError("formation_reference.basis must be standard_elements")
        if self.electron_convention is not None and (
            not isinstance(self.electron_convention, str)
            or self.electron_convention not in {"ion", "electron"}
        ):
            raise ValueError("formation_reference.electron_convention must be ion or electron")
        if (
            self.electron_enthalpy_eV is not None
            and (self.electron_convention != "ion" or self.temperature_K == 0)
            and self.electron_enthalpy_eV != 0
        ):
            raise ValueError(
                "formation_reference nonzero electron enthalpy requires a finite-T ion convention"
            )

    @property
    def complete(self) -> bool:
        """A stated elemental reference; this alone does not qualify an ion."""
        return (
            self.temperature_K is not None
            and self.basis is not None
            and self.standard_pressure_Pa is not None
        )

    def complete_for_charge(self, charge: int, *, electron_term_required: bool = False) -> bool:
        """A finite-T ion needs its convention; a neutral quantity does not."""
        return (
            self.complete
            and (charge == 0 or self.temperature_K == 0 or self.electron_convention is not None)
            and (
                not electron_term_required
                or charge == 0
                or self.temperature_K == 0
                or self.electron_convention != "ion"
                or self.electron_enthalpy_eV is not None
            )
        )


def normalized_formation_reference(value: object) -> FormationReference | None:
    if value is None:
        return None
    if not isinstance(value, dict):
        raise ValueError("formation_reference must be a mapping")
    return FormationReference(
        temperature_K=normalized_number(
            value.get("temperature_K"), "formation_reference.temperature_K"
        ),
        basis=_text(value.get("basis")),
        standard_pressure_Pa=normalized_number(
            value.get("standard_pressure_Pa"), "formation_reference.standard_pressure_Pa"
        ),
        electron_convention=_text(value.get("electron_convention")),
        electron_enthalpy_eV=normalized_number(
            value.get("electron_enthalpy_eV"), "formation_reference.electron_enthalpy_eV"
        ),
    )


@dataclass(frozen=True)
class Property:
    value: float | None = None
    unit: str | None = None
    source: str | None = None
    qualifier: str | None = None
    uncertainty: Uncertainty | None = None
    tier: str = "imported"
    provenance: SourceRef = field(default_factory=SourceRef)
    source_declaration: object = None
    method: str = "unknown"
    review_scope: tuple[str, ...] = ()
    status: str = "imported"
    formation_reference: FormationReference | None = None
    definition: str | None = None
    related_state: str | None = None

    def __post_init__(self) -> None:
        _record_provenance(self, display_source=True)
        _typed_number(self.value, "property.value")
        if self.definition is not None and (
            not isinstance(self.definition, str) or not self.definition.strip()
        ):
            raise ValueError("property.definition must be nonempty text")
        if self.uncertainty is not None and not isinstance(self.uncertainty, Uncertainty):
            raise ValueError("property.uncertainty must be an Uncertainty record")
        if self.formation_reference is not None and not isinstance(
            self.formation_reference, FormationReference
        ):
            raise ValueError("property.formation_reference must be a FormationReference record")
        if self.related_state is not None and (
            not isinstance(self.related_state, str) or not self.related_state.strip()
        ):
            raise ValueError("property.related_state must identify a nonempty state")

    @property
    def known(self) -> bool:
        return self.value is not None and math.isfinite(self.value)

    def reviewed_for(self, quantity: str) -> bool:
        """Qualify this quantity only within the explicitly reviewed scope.

        Source qualification does not establish identity, applicability or
        physical existence. Those questions retain their separate checks.
        """
        return (
            self.tier in TRUSTED_PROPERTY_TIERS
            and self.status not in {"rejected", "conflicting"}
            and review_scope_covers(self.review_scope, quantity)
        )


@dataclass(frozen=True)
class StandardReactionConditions:
    temperature_K: float
    standard_pressure_Pa: float

    def __post_init__(self) -> None:
        for name in ("temperature_K", "standard_pressure_Pa"):
            value = getattr(self, name)
            _typed_number(value, f"reaction_conditions.{name}", optional=False)
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"reaction_conditions.{name} must be positive and finite")


@dataclass(frozen=True)
class ThermalStateProperty(Property):
    point_conditions: StandardReactionConditions = field(kw_only=True)


@dataclass(frozen=True)
class ReactionPathReference:
    path_id: str
    direction: str

    def __post_init__(self) -> None:
        if not isinstance(self.path_id, str) or not self.path_id.strip():
            raise ValueError("reaction_conditions.path_id must identify the calculated path")
        if self.direction not in ("forward", "reverse"):
            raise ValueError("reaction_conditions.direction must be forward or reverse")


@dataclass(frozen=True)
class ReactionObservable(Property):
    """A directional reaction property with a standard state or a mapped-path reference."""

    reaction_conditions: StandardReactionConditions | ReactionPathReference = field(kw_only=True)


def property_has_point_qualifier(prop: Property) -> bool:
    """Whether no declared qualifier prevents ordinary point-value arithmetic.

    This does not qualify a source or infer the meaning of an annotation.
    Quantity-specific meanings, such as electron nonbinding, belong to the
    assessment that explicitly interprets them.
    """
    return prop.qualifier is None or not prop.qualifier.strip()


def collision_point_value(prop: Property, quantity: str, state: StateCandidate) -> float | None:
    """Return a qualified point in the collision property's canonical unit."""
    value = prop.value
    units = {"amu", "Da", "u"} if quantity == "mass_amu" else {COLLISION_PROPERTY_UNITS[quantity]}
    if (
        value is None
        or not math.isfinite(value)
        or value < 0
        or (value == 0 and quantity != "dipole_moment_D")
        or prop.unit not in units
        or not prop.reviewed_for(quantity)
        or not property_has_point_qualifier(prop)
    ):
        return None
    if quantity == "mass_amu" and not mass_declaration_matches(state, prop.source_declaration):
        return None
    return value


def _validate_state_properties(properties: dict[str, Property]) -> None:
    """Validate each declared quantity without inheriting another claim's review."""
    for quantity, prop in properties.items():
        if not isinstance(prop, Property):
            raise ValueError("state.properties must contain Property records")
        validate_property_definition(prop, quantity)
    explicit = properties.get("excitation_energy_eV")
    if (
        explicit is not None
        and explicit.value is not None
        and (not math.isfinite(explicit.value) or explicit.value < 0)
    ):
        raise ValueError("excitation_energy_eV property must be finite and nonnegative")


@dataclass(frozen=True)
class Thermo:
    low: tuple[float, ...]
    high: tuple[float, ...]
    t_min: float
    t_mid: float
    t_max: float
    source: str | None = None
    tier: str = "imported"
    phase: str | None = None
    standard_pressure_Pa: float | None = None
    provenance: SourceRef = field(default_factory=SourceRef)
    source_declaration: object = None
    method: str = "unknown"
    review_scope: tuple[str, ...] = ()
    status: str = "imported"

    def __post_init__(self) -> None:
        _record_provenance(self, display_source=True)

    def coefficients(self, temperature_K: float) -> tuple[float, ...]:
        return self.low if temperature_K < self.t_mid else self.high

    def reviewed_for(self, claim: str) -> bool:
        """Model review is independent of the NASA shape and reference domain."""
        return (
            self.tier in TRUSTED_PROPERTY_TIERS
            and self.status not in {"rejected", "conflicting"}
            and review_scope_covers(self.review_scope, claim)
        )


@dataclass(frozen=True)
class RegistryState:
    kind: str = "ground"
    label: str = ""
    scope: str | None = None
    lifetime_class: str = "unspecified"


@dataclass(frozen=True)
class MolecularIdentity:
    """A reviewed structural identification of a particular Registry species."""

    smiles: str
    source: SourceRef

    def __post_init__(self) -> None:
        if not isinstance(self.smiles, str) or not self.smiles.strip():
            raise ValueError("molecular_identity.smiles must be nonempty text")
        if not (self.source.citation and self.source.url):
            raise ValueError("molecular_identity requires a source citation and URL")


@dataclass(frozen=True)
class Species:
    id: str
    composition: dict[str, int]
    charge: int
    classes: frozenset[str]
    state: RegistryState = RegistryState()
    phase: str = "unknown"
    structure: str | None = None
    records: tuple[StateRecord, ...] = ()
    molecular_identity: MolecularIdentity | None = None
    candidate_scope: str = "nominate"
    identity_scope: str = "state"

    def __post_init__(self) -> None:
        _required_candidate_scope(self.candidate_scope)
        if self.identity_scope not in {"state", "composition"}:
            raise ValueError("unsupported species identity scope")


@dataclass(frozen=True)
class Validity:
    """A native interval and unevaluated source-declared physical conditions.

    ``covers`` checks only the interval; it does not qualify additional conditions.
    """

    quantity: str
    minimum: float | None = None
    maximum: float | None = None
    unit: str | None = None
    unresolved_conditions: dict[str, object] = field(default_factory=dict)

    def __post_init__(self) -> None:
        _typed_number(self.minimum, "validity.minimum")
        _typed_number(self.maximum, "validity.maximum")
        object.__setattr__(
            self,
            "unresolved_conditions",
            _validity_conditions(self.unresolved_conditions, "validity.unresolved_conditions"),
        )

    def covers(self, value: float | None) -> bool | None:
        if value is None or (self.minimum is None and self.maximum is None):
            return None
        below = self.minimum is not None and value < self.minimum
        above = self.maximum is not None and value > self.maximum
        return not (below or above)


@dataclass(frozen=True)
class Uncertainty:
    factor: float | None = None
    relative: float | None = None
    note: str | None = None
    absolute: float | None = None

    def __post_init__(self) -> None:
        for name in ("factor", "relative", "absolute"):
            _typed_number(getattr(self, name), f"uncertainty.{name}")

    def bounds(self, value: float) -> tuple[float, float] | None:
        """Return ordered bounds; invalid declarations cannot support an inference."""

        for name, declared, minimum in (
            ("factor", self.factor, 1.0),
            ("relative", self.relative, 0.0),
            ("absolute", self.absolute, 0.0),
        ):
            if declared is not None and (not math.isfinite(declared) or declared < minimum):
                raise ValueError(f"uncertainty {name} must be finite and >= {minimum:g}")
        if not math.isfinite(value):
            raise ValueError("uncertainty value must be finite")
        if self.absolute is not None:
            bounds = value - self.absolute, value + self.absolute
        elif self.factor is not None:
            bounds = value / self.factor, value * self.factor
        elif self.relative is not None:
            bounds = value * (1 - self.relative), value * (1 + self.relative)
        else:
            return None
        if not all(math.isfinite(bound) for bound in bounds):
            raise ValueError("uncertainty bounds must be finite")
        return min(bounds), max(bounds)


def normalized_properties(
    data: object,
    default_tier: str = "imported",
    default_source: object = None,
) -> dict[str, Property]:
    """Read a complete property mapping; malformed declarations are not gaps."""
    if data is None:
        return {}
    if not isinstance(data, dict) or any(
        not isinstance(name, str) or not name.strip() or not isinstance(entry, dict)
        for name, entry in data.items()
    ):
        raise ValueError("properties must be a mapping of named property records")
    return {
        name: normalized_property(entry, default_tier, default_source, quantity=name)
        for name, entry in data.items()
    }


def normalized_property(
    entry: dict,
    default_tier: str = "imported",
    default_source: object = None,
    *,
    quantity: str | None = None,
) -> Property:
    """Preserve a value and the negative/qualified evidence around it."""
    if quantity in RRHO_STATE_POINTS:
        point = entry.get("point_conditions")
        if not isinstance(point, dict) or point.keys() != {"temperature_K", "standard_pressure_Pa"}:
            raise ValueError(
                f"{quantity} requires temperature_K and standard_pressure_Pa in point_conditions"
            )
        base = normalized_property(
            {k: v for k, v in entry.items() if k != "point_conditions"},
            default_tier,
            default_source,
        )
        point_property = ThermalStateProperty(
            **{f.name: getattr(base, f.name) for f in fields(Property)},
            point_conditions=StandardReactionConditions(**point),
        )
        validate_property_definition(point_property, quantity)
        return point_property
    unsupported = entry.keys() - {item.name for item in fields(Property)}
    if unsupported:
        raise ValueError("unsupported property fields: " + ", ".join(sorted(unsupported)))
    if "provenance" in entry:
        default_source = None
    provenance, declaration = source_information(entry, default_source)
    prop = Property(
        value=normalized_number(entry.get("value")),
        unit=_text(entry.get("unit")),
        source=entry.get("source") if isinstance(entry.get("source"), str) else provenance.label(),
        qualifier=_text(entry.get("qualifier")),
        uncertainty=_uncertainty(entry.get("uncertainty"), _text(entry.get("unit"))),
        tier=_declared_tier(entry, default_tier),
        provenance=provenance,
        source_declaration=declaration,
        method=scientific_method(entry, default_source),
        review_scope=review_scope(entry),
        status=str(entry.get("status") or "imported"),
        formation_reference=normalized_formation_reference(entry.get("formation_reference")),
        definition=entry.get("definition"),
        related_state=entry.get("related_state"),
    )
    validate_property_definition(prop, quantity)
    return prop


def validate_property_definition(prop: Property, quantity: str | None) -> None:
    """Validate declared definitions for quantities currently used in judgments.

    No definition is inferred from a provider or unit. New quantities retain
    their stated definitions until a consumer defines their scientific use.
    Adiabatic and vertical IE/EA are different observables, as described in
    https://webbook.nist.gov/chemistry/ion/ . Appearance energy describes a
    fragment-ion channel and is not a definition of the parent's IE.
    """
    if quantity in RRHO_STATE_POINTS:
        if not isinstance(prop, ThermalStateProperty) or not isinstance(
            prop.point_conditions, StandardReactionConditions
        ):
            raise ValueError(f"{quantity} requires a thermal temperature and standard pressure")
        if prop.formation_reference is not None or prop.related_state is not None:
            raise ValueError(f"{quantity} refers to one RRHO state point")
        if prop.definition != "gas_ideal_rrho" or prop.unit != RRHO_STATE_POINTS[quantity][1]:
            raise ValueError(
                f"{quantity} requires its gas_ideal_rrho definition and canonical unit"
            )
        return
    if isinstance(prop, ThermalStateProperty):
        raise ValueError("thermal point conditions require an RRHO state quantity")
    definitions = {
        "ionization_energy_eV": {"atomic", "adiabatic", "vertical"},
        "electron_affinity_eV": {"atomic", "adiabatic", "vertical"},
        "threshold_eV": {"channel_threshold", "appearance_energy"},
        "delta_e_eV": {"products_minus_reactants", TOTAL_INTERNAL_STATE_DIFFERENCE},
    }
    allowed = definitions.get(quantity or "")
    if prop.definition == TOTAL_INTERNAL_STATE_DIFFERENCE and quantity not in {None, "delta_e_eV"}:
        raise ValueError("total_internal_state_difference belongs to a reaction delta_e_eV")
    if prop.definition is not None and allowed is not None and prop.definition not in allowed:
        raise ValueError(f"{quantity}.definition must be one of {', '.join(sorted(allowed))}")


def normalized_thermo(
    data: object, default_tier: str = "imported", default_source: object = None
) -> Thermo | None:
    """Read an explicitly declared NASA7 fit without inventing its range or phase."""

    if data is None:
        return None
    if not isinstance(data, dict):
        raise ValueError("thermo must be a NASA7 mapping")
    unsupported = data.keys() - {item.name for item in fields(Thermo)}
    if unsupported:
        raise ValueError("unsupported thermo fields: " + ", ".join(sorted(unsupported)))
    if "provenance" in data:
        default_source = None
    low, high = data.get("low"), data.get("high")
    if (
        not isinstance(low, list | tuple)
        or not isinstance(high, list | tuple)
        or len(low) != 7
        or len(high) != 7
    ):
        raise ValueError("thermo.low and thermo.high must contain seven coefficients")
    numbers = [
        normalized_number(value)
        for value in (*low, *high, data.get("t_min"), data.get("t_mid"), data.get("t_max"))
    ]
    if any(value is None or not math.isfinite(value) for value in numbers):
        raise ValueError("thermo coefficients and temperature bounds must be finite numbers")
    numeric = tuple(float(value) for value in numbers if value is not None)
    t_min, t_mid, t_max = numeric[-3:]
    if not 0 < t_min <= t_mid <= t_max or t_min == t_max:
        raise ValueError("thermo requires 0 < t_min <= t_mid <= t_max with a nonzero range")
    pressure = normalized_number(data.get("standard_pressure_Pa"))
    if pressure is not None and (not math.isfinite(pressure) or pressure <= 0):
        raise ValueError("thermo.standard_pressure_Pa must be finite and positive")
    provenance, declaration = source_information(data, default_source)
    return Thermo(
        low=numeric[:7],
        high=numeric[7:14],
        t_min=t_min,
        t_mid=t_mid,
        t_max=t_max,
        source=data.get("source") if isinstance(data.get("source"), str) else provenance.label(),
        tier=_declared_tier(data, default_tier),
        phase=_text(data.get("phase")),
        standard_pressure_Pa=pressure,
        provenance=provenance,
        source_declaration=declaration,
        method=scientific_method(data, default_source),
        review_scope=review_scope(data),
        status=str(data.get("status") or "imported"),
    )


def _declared_tier(entry: dict, default: str) -> str:
    declared = entry.get("tier", default)
    if declared not in TIER_RANK:
        raise ValueError("tier must be one of " + ", ".join(sorted(TIER_RANK)))
    return declared


def evidence_tier(status: str) -> str:
    """Interpret an explicit qualification; a source name never qualifies data."""

    if status in {"curated", "literature_supported"}:
        return "curated"
    if status == "reviewed":
        return "reviewed"
    if status == "estimated":
        return "estimated"
    if status == "derived":
        return "derived"
    return "imported"


def _observe_asset(path: Path) -> tuple[Path, str] | None:
    try:
        return path, sha256_file(path)
    except OSError:
        return None


@dataclass(frozen=True)
class AssetReference:
    """Stored byte observation and author declaration, separate from location."""

    reference: str
    local_path: Path | None = field(default=None, compare=False, repr=False)
    sha256: str | None = None
    declared_sha256: str | None = None
    observed: InitVar[tuple[Path, str] | None] = None
    observe_path: InitVar[bool] = True
    _observed_input: ClassVar[tuple[Path, str] | None] = None
    _live_observation: ClassVar[bool] = False

    def __post_init__(self, observed: tuple[Path, str] | None, observe_path: bool) -> None:
        if not isinstance(self.reference, str) or not self.reference.strip():
            raise ValueError("asset reference must be nonempty text")
        if self.local_path is not None and not isinstance(self.local_path, Path):
            raise ValueError("asset local_path must be a Path")
        for name in ("sha256", "declared_sha256"):
            value = getattr(self, name)
            if value is not None and not isinstance(value, str):
                raise ValueError(f"asset.{name} must be text")
        if (
            observe_path
            and observed is None
            and self.local_path is not None
            and _is_sha256(self.sha256)
        ):
            observed = _observe_asset(self.local_path)
        object.__setattr__(self, "_observed_input", observed)
        object.__setattr__(self, "_live_observation", observe_path)

    @property
    def available(self) -> bool:
        return self.local_path is not None and self.local_path.is_file()

    @property
    def integrity_ok(self) -> bool:
        return self.read_bytes() is not None

    @property
    def observed_input(self) -> tuple[Path, str] | None:
        observation = self._observed_input
        return (
            observation if observation is not None and observation[0] == self.local_path else None
        )

    def read_bytes(self, check_declaration: bool = True) -> bytes | None:
        """Return exactly the bytes whose saved observation has been checked.

        Calculation also checks the author's checksum. Copying an invalid
        declaration may preserve its observed bytes, but never qualifies it.
        Direct Python references without a byte observation remain unusable.
        """
        if self.local_path is None or not _is_sha256(self.sha256):
            return None
        if self._live_observation:
            observation = self.observed_input
            if observation is None or observation[1] != self.sha256:
                return None
        try:
            content = self.local_path.read_bytes()
        except OSError:
            return None
        if hashlib.sha256(content).hexdigest() != self.sha256:
            return None
        if check_declaration and self.declared_sha256 not in (None, self.sha256):
            return None
        return content


def asset_payload(asset: AssetReference) -> dict[str, str | None]:
    """Serialize the observation and author checksum without rereading the bytes."""
    return {
        "path": asset.reference,
        "sha256": asset.sha256,
        "declared_sha256": asset.declared_sha256,
    }


def relocated_asset_payload(
    asset: AssetReference, source_base: Path, destination_base: Path
) -> dict[str, str | None]:
    """Change only the storage spelling of the same source asset.

    Missing or changed assets retain their original resolved location and
    observed/declared checksums. Relocation never repairs their qualification.
    Cross-volume Windows paths remain absolute when no relative path exists.
    """
    location = asset.local_path or Path(asset.reference)
    if not location.is_absolute():
        location = source_base / location
    location = location.resolve()
    try:
        reference = os.path.relpath(location, destination_base.resolve()).replace("\\", "/")
    except ValueError:
        reference = location.as_posix()
    return asset_payload(asset) | {"path": reference}


def asset_reference(
    value: object,
    base: Path | None = None,
    allowed_root: Path | None = None,
) -> AssetReference | None:
    if not value:
        return None
    written = value.get("path") if isinstance(value, dict) else value
    # A serialized reference separates the author's declaration from our
    # measured checksum. Never replace a failed declaration on reloading.
    if isinstance(value, dict):
        declaration = (
            value.get("declared_sha256") if "declared_sha256" in value else value.get("sha256")
        )
        declared = str(declaration) if declaration is not None else None
    else:
        declared = None
    if not written:
        return None
    reference = str(written).replace("\\", "/")
    path = Path(str(written))
    if not path.is_absolute() and base is not None:
        path = (base / path).resolve()
    elif path.is_absolute():
        path = path.resolve()
    local = path if path.is_file() else None
    if local is not None and allowed_root is not None:
        root = allowed_root.resolve()
        if local != root and root not in local.parents:
            local = None
    observation = _observe_asset(local) if local is not None else None
    local, observed = observation if observation is not None else (None, None)
    checksum = (
        value.get("sha256")
        if isinstance(value, dict) and "declared_sha256" in value and "sha256" in value
        else observed
    )
    return AssetReference(reference, local, checksum, declared, observation)


@dataclass(frozen=True)
class NumericDataset:
    id: str
    kind: str
    form: str
    unit: str | None = None
    independent_variable: str | None = None
    observable: str | None = None
    channel_scope: str = "product_resolved"
    parameters: dict[str, float] = field(default_factory=dict)
    asset: AssetReference | None = None
    validity: Validity | None = None
    uncertainty: Uncertainty | None = None
    source: dict[str, str] = field(default_factory=dict)
    status: str = "imported"
    tier: str = "imported"
    reaction_order: float | None = None
    parameter_units: dict[str, str] = field(default_factory=dict)
    reference_temperature_K: float | None = None
    provenance: SourceRef = field(default_factory=SourceRef)
    source_declaration: object = None
    method: str = "unknown"
    review_scope: tuple[str, ...] = ()
    reaction_target: str | None = None
    declared_target: dict[str, str | None] = field(default_factory=dict)

    def __post_init__(self) -> None:
        _record_provenance(self)
        if self.reaction_target is not None and (
            not isinstance(self.reaction_target, str) or not self.reaction_target.strip()
        ):
            raise ValueError("dataset.reaction_target must be nonempty text")
        object.__setattr__(self, "declared_target", normalized_dataset_target(self.declared_target))
        if self.asset is not None and not isinstance(self.asset, AssetReference):
            raise ValueError("dataset.asset must be an AssetReference")
        if not isinstance(self.parameters, dict):
            raise ValueError("dataset.parameters must be a mapping")
        if not isinstance(self.parameter_units, dict) or not all(
            isinstance(key, str) and isinstance(unit, str) and unit.strip()
            for key, unit in self.parameter_units.items()
        ):
            raise ValueError(
                "dataset.parameter_units must map parameter names to nonempty unit strings"
            )
        object.__setattr__(self, "parameter_units", dict(self.parameter_units))
        allowed = {
            "constant": {"value"},
            "arrhenius": {"A", "b", "Ea"},
            "table": set(),
            "reference_only": set(),
        }.get(self.form)
        if allowed is not None and (unsupported := self.parameters.keys() - allowed):
            raise ValueError("unsupported dataset parameters: " + ", ".join(sorted(unsupported)))
        unit_fields = {"x"} if self.form == "table" else allowed
        if unit_fields is not None and (unsupported := self.parameter_units.keys() - unit_fields):
            raise ValueError(
                "unsupported parameter_units fields: " + ", ".join(sorted(unsupported))
            )
        for name, value in self.parameters.items():
            _typed_number(value, f"dataset.parameters.{name}", optional=False)
        _typed_number(self.reaction_order, "dataset.reaction_order")
        _typed_number(self.reference_temperature_K, "dataset.reference_temperature_K")
        if self.validity is not None and not isinstance(self.validity, Validity):
            raise ValueError("dataset.validity must be a Validity record")
        if self.uncertainty is not None and not isinstance(self.uncertainty, Uncertainty):
            raise ValueError("dataset.uncertainty must be an Uncertainty record")

    @property
    def estimated(self) -> bool:
        return self.tier == "estimated"


DATASET_TARGET_FIELDS = frozenset(
    {"reaction", "reaction_id", "family", "type", "third_body", "surface", "stabilization"}
)


def normalized_dataset_target(value: object) -> dict[str, str | None]:
    """Keep explicit physical assertions separate from an uninterpreted source declaration."""
    if not isinstance(value, dict) or set(value) - DATASET_TARGET_FIELDS:
        raise ValueError("dataset.declared_target must contain supported reaction target fields")
    result: dict[str, str | None] = {}
    for name, stated in value.items():
        if stated is None and name in {"third_body", "surface", "stabilization"}:
            result[name] = None
        elif not isinstance(stated, str) or not stated.strip():
            raise ValueError(f"dataset.declared_target.{name} must be nonempty text")
        else:
            result[name] = stated.strip()
    return result


def dataset_target_declaration(record: dict) -> dict[str, str | None]:
    saved = normalized_dataset_target(record.get("declared_target", {}))
    explicit = normalized_dataset_target(
        {
            name: record[name]
            for name in DATASET_TARGET_FIELDS
            if name in record
            and (record[name] is not None or name in {"third_body", "surface", "stabilization"})
        }
    )
    if any(name in saved and saved[name] != value for name, value in explicit.items()):
        raise ValueError("dataset physical target declarations conflict")
    return saved | explicit


def bind_dataset_target(dataset: NumericDataset, target: str) -> NumericDataset:
    """Bind a quantity record to its enclosing physical channel, without approving it."""
    if dataset.reaction_target is not None and dataset.reaction_target != target:
        raise ValueError(f"dataset {dataset.id} contradicts its physical reaction target")
    return (
        dataset if dataset.reaction_target == target else replace(dataset, reaction_target=target)
    )


def validate_numerical_targets(bindings: Iterable[tuple[str, str]]) -> None:
    """One canonical numerical scientific ID cannot identify different channels."""
    targets: dict[str, str] = {}
    for identifier, target in bindings:
        if identifier in targets and targets[identifier] != target:
            raise ValueError(
                "numerical dataset ID is assigned to different physical targets: " + identifier
            )
        targets[identifier] = target


@dataclass
class RegistryReaction:
    id: str
    family: str
    type: str
    reactants: list[Term]
    products: list[Term]
    energy_properties: dict[str, Property] = field(default_factory=dict)
    third_body: str | None = None
    surface: str | None = None
    datasets: list[NumericDataset] = field(default_factory=list)
    source: dict[str, str] = field(default_factory=dict)
    status: str = "draft"
    stabilization: str | None = None
    provenance: SourceRef = field(default_factory=SourceRef)
    source_declaration: object = None
    method: str = "unknown"
    review_scope: tuple[str, ...] = ()
    records: tuple[ReactionRecord, ...] = ()
    transformation: dict = field(default_factory=dict)
    candidate_scope: str = "nominate"

    def __post_init__(self) -> None:
        _required_candidate_scope(self.candidate_scope)
        validate_stoichiometric_terms(self.reactants)
        validate_stoichiometric_terms(self.products)
        _record_provenance(self)
        validate_reaction_energy_properties(self.energy_properties)
        if self.energy_properties.keys() & REACTION_OBSERVABLE_DEFINITIONS.keys():
            raise ValueError("standard reaction and path properties belong in nested records")
        if not isinstance(self.transformation, dict):
            raise ValueError("reaction.transformation must be a mapping")


@dataclass(frozen=True)
class Material:
    id: str
    name: str
    notes: str = ""


@dataclass(frozen=True)
class StateRecord:
    id: str
    candidate: StateCandidate
    properties: dict[str, Property] = field(default_factory=dict)
    thermo: Thermo | None = None
    existence: str = "unknown"
    configuration: str | None = None
    term: str | None = None
    j: str | None = None
    parity: str | None = None
    degeneracy: float | None = None
    lifetime_s: float | None = None
    status: str = "imported"
    tier: str = "imported"
    source: dict[str, str] = field(default_factory=dict)
    origin: str = "snapshot"
    existence_source: str | None = None
    members: tuple[str, ...] = ()
    record_id: str | None = None
    provenance: SourceRef = field(default_factory=SourceRef)
    source_declaration: object = None
    method: str = "unknown"
    review_scope: tuple[str, ...] = ()
    molecular_identity: MolecularIdentity | None = None
    candidate_scope: str = "reference_only"
    calculation_assets: tuple[ScientificAsset, ...] = ()
    calculation_asset_error: str | None = None
    endpoint_series: tuple[str, str, str] | None = field(default=None, compare=False, repr=False)
    checked_quantities: frozenset[str] = field(default=frozenset(), compare=False, repr=False)
    calculation_issues: Mapping[str, Requirement] = field(
        default_factory=dict, compare=False, repr=False
    )
    calculation_reports: dict[str, str] = field(default_factory=dict, compare=False, repr=False)

    def __post_init__(self) -> None:
        object.__setattr__(self, "calculation_issues", owned_value(self.calculation_issues))
        _required_candidate_scope(self.candidate_scope)
        if self.molecular_identity is not None and self.origin != "registry":
            raise ValueError("molecular_identity belongs to a Registry state record")
        _record_provenance(self)
        if self.asserts_structure:
            _validate_structure_assertion(self.candidate, self.provenance)
        if "electronic_state_assignment" in self.review_scope and (
            not isinstance(self.term, str)
            or not self.term.strip()
            or not (self.provenance.record_id or self.provenance.citation or self.provenance.url)
        ):
            raise ValueError(
                "electronic_state_assignment requires a term and an identifiable source"
            )
        _validate_state_values(
            self.existence, self.lifetime_s, self.degeneracy, self.existence_source
        )
        _validate_state_properties(self.properties)

    def value(self, name: str) -> float | None:
        prop = self.properties.get(name)
        return prop.value if prop else None

    @property
    def asserts_structure(self) -> bool:
        """An explicit graph claim, independent of state existence or energy."""
        return STRUCTURE_IDENTITY in self.review_scope

    @property
    def reviewed(self) -> bool:
        """Qualification of the existence assertion, never of nested quantities."""
        return self.reviewed_for("state_existence")

    def reviewed_for(self, claim: str) -> bool:
        return (
            self.tier in REVIEWED_TIERS
            and self.status not in {"rejected", "conflicting"}
            and review_scope_covers(self.review_scope, claim)
        )

    @property
    def label(self) -> str:
        return self.provenance.label(f"{self.origin}:{self.id}") or f"{self.origin}:{self.id}"


def _validate_structure_assertion(candidate: StateCandidate, source: SourceRef) -> None:
    """Validate declaration shape; using its graph requires separate verification."""
    if (
        not (candidate.structure or "").startswith("smiles:")
        or candidate.phase == "unknown"
        or candidate.identity_scope == "composition"
        or candidate.state.scope not in {"level", "term"}
    ):
        raise ValueError(
            "structure_identity requires explicit SMILES for a specific state and phase"
        )
    if not (source.record_id or source.citation or source.url):
        raise ValueError("structure_identity requires an identifiable source")


@dataclass(frozen=True)
class ReactionRecord:
    id: str
    equation_key: EquationKey
    family: str | None
    process: str
    states: tuple[StateCandidate, ...]
    datasets: tuple[NumericDataset, ...] = ()
    energy_properties: dict[str, Property] = field(default_factory=dict)
    channel_scope: str = "product_resolved"
    status: str = "imported"
    tier: str = "imported"
    source: dict[str, str] = field(default_factory=dict)
    origin: str = "snapshot"
    stabilization: str | None = None
    provenance: SourceRef = field(default_factory=SourceRef)
    source_declaration: object = None
    method: str = "unknown"
    review_scope: tuple[str, ...] = ()
    transformation: dict = field(default_factory=dict)
    molecular_identities: dict[str, MolecularIdentity] = field(default_factory=dict)
    candidate_scope: str = "reference_only"
    calculation_assets: tuple[ScientificAsset, ...] = ()
    calculation_asset_error: str | None = None
    endpoint_series: tuple[str, str, str] | None = field(default=None, compare=False, repr=False)
    checked_quantities: frozenset[str] = field(default=frozenset(), compare=False, repr=False)
    calculation_issues: Mapping[str, Requirement] = field(
        default_factory=dict, compare=False, repr=False
    )
    calculation_reports: dict[str, str] = field(default_factory=dict, compare=False, repr=False)

    def __post_init__(self) -> None:
        object.__setattr__(self, "calculation_issues", owned_value(self.calculation_issues))
        _required_candidate_scope(self.candidate_scope)
        if self.molecular_identities and self.origin != "registry":
            raise ValueError("molecular_identities belong to a Registry reaction record")
        validate_stoichiometric_terms(self.equation_key[2])
        validate_stoichiometric_terms(self.equation_key[3])
        _record_provenance(self)
        validate_reaction_energy_properties(self.energy_properties)
        if self.energy_properties.keys() & REACTION_OBSERVABLE_DEFINITIONS.keys():
            self._validate_observable_context()
        if not isinstance(self.transformation, dict):
            raise ValueError("reaction.transformation must be a mapping")
        object.__setattr__(
            self,
            "family",
            canonical_family(self.family) if self.family is not None else None,
        )
        object.__setattr__(self, "process", canonical_process(self.process))
        if self.stabilization is None and self.process in {"attachment", "recombination"}:
            object.__setattr__(self, "stabilization", "unspecified")

    def _validate_observable_context(self) -> None:
        names = self.energy_properties.keys()
        if (
            self.channel_scope != "energy_relation"
            or self.candidate_scope != "reference_only"
            or self.datasets
            or self.transformation
            or names - REACTION_OBSERVABLE_DEFINITIONS.keys()
            or set(self.review_scope) - names
        ):
            raise ValueError(
                "standard reaction and path properties require an independent "
                "reference_only energy_relation record with quantity-only scope"
            )
        third_body, surface, reactants, products = self.equation_key
        participants = {target for target, _ in (*reactants, *products)}
        if (
            third_body is not None
            or surface is not None
            or ELECTRON in participants
            or not reactants
            or not products
            or participants != {state.id for state in self.states if state.phase == "gas"}
        ):
            raise ValueError("reaction observables require a complete material gas equation")
        if names & REACTION_BARRIER_DEFINITIONS.keys() and (
            reactants == products
            or any(count != int(count) for _, count in (*reactants, *products))
        ):
            raise ValueError("a directional barrier requires distinct integer equation sides")
        balance = conservation(
            tuple(Term(*term) for term in reactants),
            tuple(Term(*term) for term in products),
            {state.id: state for state in self.states},
        )
        if (
            not balance.elements_conserved
            or not balance.charge_conserved
            or balance.isotope_conflicts
            or balance.isotope_unresolved
        ):
            raise ValueError("reaction observables require a conserved material gas equation")

    @property
    def is_observable(self) -> bool:
        return bool(self.energy_properties.keys() & REACTION_OBSERVABLE_DEFINITIONS.keys())

    @property
    def reviewed(self) -> bool:
        return self.tier in REVIEWED_TIERS and self.status not in {"rejected", "conflicting"}

    def reviewed_for(self, claim: str) -> bool:
        """Explicit scopes restrict approval to the stated scientific claim.

        Review qualifies only the explicitly named channel claim.
        Approval of a coefficient cannot qualify a channel or a different
        energy declaration.
        """
        if self.is_observable:
            prop = self.energy_properties.get(claim)
            return (
                isinstance(prop, ReactionObservable)
                and self.status not in {"rejected", "conflicting"}
                and prop.reviewed_for(claim)
                and property_has_point_qualifier(prop)
            )
        return self.reviewed and review_scope_covers(self.review_scope, claim)

    @property
    def label(self) -> str:
        return self.provenance.label(f"{self.origin}:{self.id}") or f"{self.origin}:{self.id}"


def validate_reaction_energy_properties(properties: dict[str, Property]) -> None:
    """Check independently supplied reaction quantities at their typed boundary."""
    if not isinstance(properties, dict):
        raise ValueError("reaction.energy_properties must be a mapping")
    for quantity, prop in properties.items():
        if quantity in REACTION_OBSERVABLE_DEFINITIONS:
            _validate_reaction_observable(prop, quantity)
            continue
        if quantity not in {"threshold_eV", "delta_e_eV"} or not isinstance(prop, Property):
            raise ValueError(f"invalid reaction.energy_properties declaration for {quantity}")
        validate_property_definition(prop, quantity)
        if prop.value is not None and (
            not math.isfinite(prop.value) or (quantity == "threshold_eV" and prop.value < 0)
        ):
            raise ValueError(
                f"{quantity} must be finite"
                + (" and nonnegative" if quantity == "threshold_eV" else "")
            )


def _validate_reaction_observable(prop: Property, quantity: str) -> None:
    reference_type = (
        StandardReactionConditions
        if quantity in STANDARD_REACTION_DEFINITIONS
        else ReactionPathReference
    )
    if (
        not isinstance(prop, ReactionObservable)
        or not isinstance(prop.reaction_conditions, reference_type)
        or prop.definition != REACTION_OBSERVABLE_DEFINITIONS[quantity]
        or prop.formation_reference is not None
        or prop.related_state is not None
    ):
        raise ValueError(f"{quantity} requires its observable definition and reaction conditions")
    if prop.value is None or energy_in_eV(prop.value, prop.unit) is None:
        raise ValueError(f"{quantity} requires a finite value in a supported energy unit")
    if set(prop.review_scope) - {quantity}:
        raise ValueError(f"{quantity} review_scope can approve only the stated observable")


def reaction_observable_offer(
    record: ReactionRecord, quantity: str, *, allow_checked_calculation: bool = False
) -> ReactionObservable | None:
    """Offer a declared observable under its stated review and use policy.

    This inspects the supplied declaration and assessment fields; it does not
    validate originals or establish physical identity. Quantity evaluation
    consumes these offers through a qualified evidence view.
    """
    prop = record.energy_properties.get(quantity)
    return (
        prop
        if isinstance(prop, ReactionObservable)
        and record.status not in {"rejected", "conflicting"}
        and quantity in prop.review_scope
        and property_use_policy_allows(
            record, quantity, allow_checked_calculation=allow_checked_calculation
        )
        and property_has_point_qualifier(prop)
        else None
    )


def reaction_energy_definition_compatible(prop: Property, quantity: str) -> bool:
    """Whether this declaration expresses the consumed channel energy quantity.

    An unspecified definition supports only a declared-value comparison.
    Appearance energy is not an incident collision threshold. Free qualifiers
    can express limits or a different observable; no numerical limit is inferred
    from such text until an explicit interpretation is implemented.
    """
    if prop.qualifier is not None and (
        not isinstance(prop.qualifier, str) or prop.qualifier.strip()
    ):
        return False
    if quantity == "threshold_eV":
        return prop.definition in {None, "channel_threshold"}
    if quantity == "delta_e_eV":
        return prop.definition in {
            None,
            "products_minus_reactants",
            TOTAL_INTERNAL_STATE_DIFFERENCE,
        } and zero_kelvin_reference_compatible(prop)
    return False


def zero_kelvin_reference_compatible(prop: Property) -> bool:
    """An explicitly referenced thermal quantity cannot supply a 0 K endpoint difference."""
    return prop.formation_reference is None or prop.formation_reference.temperature_K == 0


def excitation_endpoint_issue(prop: Property, state: StateCandidate | None = None) -> str | None:
    """Only an offset above the same material ground state can enter a 0 K balance."""
    if not zero_kelvin_reference_compatible(prop):
        return "formation_reference.temperature_K"
    definition = prop.definition
    if definition is None or definition == "level_energy_above_ground":
        return None
    if definition in {"harmonic_fundamental", "rigid_rotor_at_equilibrium_geometry"}:
        return (
            "definition"
            if state is not None and level_component_model(state, definition) is None
            else None
        )
    axis = {
        "adiabatic_0k_term_gap": "electronic",
    }.get(definition)
    if axis is None or (
        state is not None and (sum(state.composition.values()) <= 1 or state.state.manifold != axis)
    ):
        return "definition"
    return None


def channel_energy_status(record: ReactionRecord, quantity: str) -> str | None:
    """A rejected/conflicting enclosing declaration stops its nested quantity.

    Other parent tiers, scopes and statuses never approve or downgrade an
    independently reviewed Property. A missing quantity has no lifecycle claim.
    """
    prop = record.energy_properties.get(quantity)
    if prop is None:
        return None
    return record.status if record.status in {"rejected", "conflicting"} else prop.status


def calculation_originals_unavailable(
    record: StateRecord | ReactionRecord, value: Property | Thermo | NumericDataset
) -> bool:
    """Whether this value depends on the originals which this record could not verify.

    A separate measured/evaluated value is independent of an enclosing engine
    report. Explicit references to the same originals and calculation source
    assignments determine dependence, without changing the declared review.
    """
    if record.calculation_asset_error is None:
        return False
    assets = {asset.sha256 for asset in record.calculation_assets}
    if any(
        reference["sha256"] in assets for reference in document_references(value.source_declaration)
    ):
        return True
    if value.provenance.provider is not None:
        return value.provenance.provider == "psi4_calculation"
    return value.method == "calculated" or (
        value.method == "unknown" and record.provenance.provider == "psi4_calculation"
    )


def property_use_policy_allows(
    record: StateRecord | ReactionRecord,
    quantity: str,
    *,
    allow_checked_calculation: bool = False,
) -> bool:
    """Inspect declared review and supplied calculation assessment for a use policy.

    This is a policy-support predicate, not a final numerical-use assessment.
    The evidence view owns original/model qualification and target binding;
    raw declarations alone do not establish those conclusions. No declaration
    tier, status or scope is changed by the requested policy.
    """
    properties = record.properties if isinstance(record, StateRecord) else record.energy_properties
    prop = properties.get(quantity)
    if (
        prop is None
        or record.status in {"rejected", "conflicting"}
        or calculation_originals_unavailable(record, prop)
        or (
            (issue := record.calculation_issues.get(quantity)) is not None
            and issue.responsibility != "external_models"
        )
    ):
        return False
    return prop.reviewed_for(quantity) or (
        allow_checked_calculation
        and record.calculation_asset_error is None
        and quantity in record.checked_quantities
        and prop.method == "calculated"
        and prop.status not in {"rejected", "conflicting"}
        and review_scope_covers(prop.review_scope, quantity)
    )


def channel_energy_offer(
    record: ReactionRecord, quantity: str, *, allow_checked_calculation: bool = False
) -> Property | None:
    """Offer a policy-supported channel declaration with a compatible definition.

    Parent channel review never approves this Property. Final quantity use
    requires a qualified evidence view and evaluation of value, units,
    applicability, uncertainty and competing sources.
    """
    prop = record.energy_properties.get(quantity)
    return (
        prop
        if prop is not None
        and channel_energy_status(record, quantity) not in {"rejected", "conflicting"}
        and property_use_policy_allows(
            record, quantity, allow_checked_calculation=allow_checked_calculation
        )
        and reaction_energy_definition_compatible(prop, quantity)
        else None
    )


def property_energy_bounds(prop: Property) -> tuple[float, float] | None:
    """Convert a finite energy and its declared interval to eV.

    With no numerical uncertainty this returns a nominal point, not a measured
    zero-width error interval. Invalid/absent numerical bounds remain unusable.
    """
    if prop.value is None or energy_in_eV(prop.value, prop.unit) is None:
        return None
    try:
        bounds = (
            prop.uncertainty.bounds(prop.value)
            if prop.uncertainty is not None
            else (prop.value, prop.value)
        )
    except ValueError:
        return None
    if bounds is None:
        return None
    lower, upper = (energy_in_eV(value, prop.unit) for value in bounds)
    return None if lower is None or upper is None else (lower, upper)


def energy_declarations_agree(properties: Sequence[Property]) -> bool:
    """Compare declared centers; tolerate only roundoff from different energy units."""
    for index, left in enumerate(properties):
        for right in properties[index + 1 :]:
            if left.value is None or right.value is None:
                return False
            if left.unit == right.unit:
                if left.value != right.value:
                    return False
                continue
            first = energy_in_eV(left.value, left.unit)
            second = energy_in_eV(right.value, right.unit)
            if first is None or second is None:
                if (left.value, left.unit) != (right.value, right.unit):
                    return False
            elif first != second and not math.isclose(first, second, rel_tol=1e-12, abs_tol=0.0):
                return False
    return True


def energy_properties_equivalent(left: Property, right: Property) -> bool:
    """Compare one scientific declaration across equivalent energy-unit copies.

    Only redundant value/unit and absolute-error declarations are normalized.
    Definitions, review, sources and additional scientific annotations remain
    meaningful. Original records and their raw declarations are never changed.
    """
    if (left.value is not None or right.value is not None) and not energy_declarations_agree(
        (left, right)
    ):
        return False
    if not _absolute_energy_errors_match(left, right):
        return False
    return _energy_property_comparison_content(left) == _energy_property_comparison_content(right)


def _absolute_energy_errors_match(left: Property, right: Property) -> bool:
    first = left.uncertainty.absolute if left.uncertainty is not None else None
    second = right.uncertainty.absolute if right.uncertainty is not None else None
    if first is None or second is None:
        return first is None and second is None
    return _energy_values_equal(first, left.unit, second, right.unit)


def _energy_property_comparison_content(prop: Property) -> dict:
    """Retain metadata after the caller has compared center and absolute error."""
    content = scientific_declaration(asdict(prop), prop.provenance)
    if not isinstance(content, dict):
        raise ValueError("energy Property comparison requires mapping content")
    if prop.value is not None and energy_in_eV(prop.value, prop.unit) is not None:
        content.pop("value", None)
        content.pop("unit", None)
    if (
        prop.uncertainty is not None
        and prop.uncertainty.absolute is not None
        and energy_in_eV(prop.uncertainty.absolute, prop.unit) is not None
    ):
        content["uncertainty"].pop("absolute", None)
    declaration = content.get("source_declaration")
    if isinstance(declaration, dict):
        _normalize_energy_declaration(declaration, prop)
        if not declaration:
            content["source_declaration"] = None
    return content


def _energy_values_equal(
    first: float, first_unit: str | None, second: float, second_unit: str | None
) -> bool:
    if first_unit == second_unit:
        return first == second
    converted_first = energy_in_eV(first, first_unit)
    converted_second = energy_in_eV(second, second_unit)
    return (
        converted_first is not None
        and converted_second is not None
        and math.isclose(converted_first, converted_second, rel_tol=1e-12, abs_tol=0.0)
    )


def _normalize_energy_declaration(declaration: dict, prop: Property) -> None:
    """Omit a repeated numeric declaration only when it matches the parsed quantity."""
    stated_unit = declaration.get("unit")
    unit = (
        stated_unit
        if isinstance(stated_unit, str)
        else (None if "unit" in declaration else prop.unit)
    )
    if prop.value is not None and _declared_energy_matches(
        declaration.get("value"), unit, prop.value, prop.unit
    ):
        declaration.pop("value", None)
        declaration.pop("unit", None)
    uncertainty = declaration.get("uncertainty")
    if (
        isinstance(uncertainty, dict)
        and prop.uncertainty is not None
        and prop.uncertainty.absolute is not None
        and _declared_energy_matches(
            uncertainty.get("absolute"),
            uncertainty.get("unit")
            if isinstance(uncertainty.get("unit"), str)
            else (None if "unit" in uncertainty else unit),
            prop.uncertainty.absolute,
            prop.unit,
        )
    ):
        uncertainty.pop("absolute", None)
        uncertainty.pop("unit", None)
        if not uncertainty:
            declaration.pop("uncertainty", None)
    nested = declaration.get("source_declaration")
    if isinstance(nested, dict):
        _normalize_energy_declaration(nested, prop)


def _declared_energy_matches(
    value: object, unit: str | None, parsed: float, parsed_unit: str | None
) -> bool:
    try:
        number = normalized_number(value)
    except ValueError:
        # Original source annotations need not follow the normalized value schema.
        return False
    return number is not None and _energy_values_equal(number, unit, parsed, parsed_unit)


def normalized_reaction_energy_properties(
    record: dict, default_source: object = None
) -> dict[str, Property]:
    """Read explicit reaction quantities with their own definition and review."""
    entries = record.get("energy_properties")
    if entries is None:
        entries = {}
    if not isinstance(entries, dict) or any(
        not isinstance(value, dict) for value in entries.values()
    ):
        raise ValueError("reaction.energy_properties must be a mapping of property records")
    source = _source_mapping(default_source) | _source_mapping(record.get("source"))
    properties = {}
    for name, entry in entries.items():
        # A portable Property has already resolved its source context.
        # Reloading it must not invent a link to the enclosing channel.
        context = None if "provenance" in entry and "source_declaration" in entry else source
        property_entry = {
            key: value for key, value in entry.items() if key != "reaction_conditions"
        }
        if "reaction_conditions" in entry:
            provenance, declaration = source_information(entry, context)
            property_entry.update(provenance=asdict(provenance), source_declaration=declaration)
        prop = normalized_property(
            property_entry,
            default_source=context,
            quantity=str(name),
        )
        if name in REACTION_OBSERVABLE_DEFINITIONS:
            prop = ReactionObservable(
                **{item.name: getattr(prop, item.name) for item in fields(Property)},
                reaction_conditions=_reaction_observable_conditions(name, entry),
            )
        elif "reaction_conditions" in entry:
            raise ValueError(f"{name} does not accept reaction_conditions")
        properties[str(name)] = prop
    validate_reaction_energy_properties(properties)
    return properties


def _reaction_observable_conditions(
    quantity: str,
    entry: dict,
) -> StandardReactionConditions | ReactionPathReference:
    conditions = entry.get("reaction_conditions")
    if not isinstance(conditions, dict):
        raise ValueError(f"{quantity} requires a reaction_conditions mapping")
    if quantity in STANDARD_REACTION_DEFINITIONS:
        names = ("temperature_K", "standard_pressure_Pa")
        if conditions.keys() != set(names):
            raise ValueError(f"{quantity} requires temperature_K and standard_pressure_Pa")
        values = [
            normalized_number(conditions[name], f"reaction_conditions.{name}") for name in names
        ]
        if any(value is None for value in values):
            raise ValueError(f"{quantity} requires temperature_K and standard_pressure_Pa")
        return StandardReactionConditions(*cast(list[float], values))
    if conditions.keys() != {"path_id", "direction"}:
        raise ValueError(f"{quantity} requires path_id and direction")
    return ReactionPathReference(conditions["path_id"], conditions["direction"])


def reaction_has_numeric_declaration(record: dict) -> bool:
    """A quantity record must be stated, rather than inferred from a channel claim."""
    return any(
        name in record
        for name in (
            "kind",
            "form",
            "parameters",
            "asset",
            "data",
            "value",
            "unit",
        )
    )


def parse_reaction_record(
    record: dict,
    default_source: dict | None = None,
    *,
    origin: str = "snapshot",
    datasets: tuple[NumericDataset, ...] = (),
    preserved_record_id: bool = False,
) -> ReactionRecord | None:
    """Normalize the same physical reaction claim at every local data boundary."""
    parsed = parse_equation(str(record.get("reaction") or ""))
    if parsed is None:
        return None
    equation, states = parsed
    stated_third = record.get("third_body")
    if stated_third is not None and stated_third != equation[0]:
        raise ValueError("reaction record third_body contradicts its equation")
    equation = equation[0], record.get("surface"), equation[2], equation[3]
    return normalized_reaction_record(
        record,
        equation,
        states,
        default_source,
        origin=origin,
        datasets=datasets,
        preserved_record_id=preserved_record_id,
    )


def normalized_reaction_record(
    record: dict,
    equation_key: EquationKey,
    states: tuple[StateCandidate, ...],
    default_source: object = None,
    *,
    origin: str = "snapshot",
    datasets: tuple[NumericDataset, ...] = (),
    preserved_record_id: bool = False,
) -> ReactionRecord:
    """Normalize a channel declaration independently of its numerical datasets.

    The caller identifies the physical equation; approval is retained only for
    its declared claims. New source IDs occupy a reaction-record namespace,
    distinct from coefficient records. Portable overlays preserve that ID.
    """
    provenance, declaration = source_information(
        record,
        default_source,
        native_record_id=record.get("record_id") if not preserved_record_id else None,
    )
    source = _source_mapping(default_source) | _source_mapping(record.get("source"))
    status = str(record.get("status") or "imported")
    scopes = review_scope(record)
    if preserved_record_id:
        identifier = record.get("id")
        if not isinstance(identifier, str) or not identifier.strip():
            raise ValueError("reaction record id must be nonempty text")
    elif record.get("id") is not None:
        identifier = f"reaction-record:{numerical_record_id(record, default_source)}"
    else:
        identity = deepcopy(record) | {"review_scope": list(scopes)}
        _reaction_quantity_declaration_content(identity)
        claim_declaration = deepcopy(declaration)
        if isinstance(claim_declaration, dict):
            _reaction_quantity_declaration_content(claim_declaration)
        identifier = _source_record_identity(identity, provenance, claim_declaration, "reaction")
    family = record.get("family")
    return ReactionRecord(
        id=identifier,
        equation_key=equation_key,
        family=canonical_family(str(family)) if family is not None else None,
        process=str(record.get("type") or "attested"),
        states=states,
        datasets=datasets,
        energy_properties=normalized_reaction_energy_properties(
            record | {"review_scope": list(scopes)}, default_source
        ),
        channel_scope=str(record.get("channel_scope") or "product_resolved"),
        status=status,
        tier=_declared_tier(record, evidence_tier(status)),
        source=source,
        origin=origin,
        stabilization=record.get("stabilization"),
        provenance=provenance,
        source_declaration=declaration,
        method=scientific_method(record, default_source),
        review_scope=scopes,
        transformation=deepcopy(record.get("transformation", {})),
        candidate_scope=record.get("candidate_scope", "reference_only"),
        calculation_assets=calculation_assets(record),
    )


def reaction_record_payload(record: ReactionRecord) -> dict:
    """One portable scientific declaration for overlays and Registry channels.

    Numerical records normally travel in their quantity collection so saving a
    channel claim does not duplicate or change numerical qualification.
    """
    third_body, surface, reactants, products = record.equation_key
    left = " + ".join(str(Term(name, count)) for name, count in reactants)
    right = " + ".join(str(Term(name, count)) for name, count in products)
    if third_body is not None:
        left, right = f"{left} + {third_body}", f"{right} + {third_body}"
    payload = {
        "id": record.id,
        "reaction": f"{left} -> {right}",
        "family": record.family,
        "type": record.process,
        "third_body": third_body,
        "surface": surface,
        "stabilization": record.stabilization,
        "channel_scope": record.channel_scope,
        "energy_properties": {
            name: asdict(prop) for name, prop in record.energy_properties.items()
        },
        "status": record.status,
        "tier": record.tier,
        "source": record.source,
        "provenance": asdict(record.provenance),
        "source_declaration": deepcopy(record.source_declaration),
        "method": record.method,
        "review_scope": list(record.review_scope),
        "transformation": deepcopy(record.transformation),
        "candidate_scope": record.candidate_scope,
        "calculation_assets": [asset.payload() for asset in record.calculation_assets] or None,
    }
    return _portable_payload({name: value for name, value in payload.items() if value is not None})


def scientific_reaction_content(record: ReactionRecord | dict) -> dict:
    """Compare reaction claims; independent numerical datasets compare themselves."""
    payload = reaction_record_payload(record) if isinstance(record, ReactionRecord) else record
    source = normalized_source(payload.get("provenance"), payload.get("source"))
    content = scientific_declaration(payload, source)
    if not isinstance(content, dict):
        raise ValueError("scientific reaction record must be a mapping")
    content.pop("candidate_scope", None)
    content.pop("calculation_assets", None)
    properties = normalized_reaction_energy_properties(payload)
    content["energy_properties"] = {
        name: scientific_declaration(asdict(prop), prop.provenance)
        for name, prop in properties.items()
    }
    _reaction_quantity_declaration_content(content)
    return content


def _reaction_quantity_declaration_content(content: dict) -> None:
    """A mixed input retains its original quantity declaration only for provenance."""
    remove_reaction_dataset(content)
    declaration = content.get("source_declaration")
    if isinstance(declaration, dict):
        _reaction_quantity_declaration_content(declaration)


def remove_reaction_dataset(content: dict) -> None:
    """Remove the numerical dataset fields without changing the channel or its provenance."""
    content.pop("datasets", None)
    if reaction_has_numeric_declaration(content):
        for name in (
            "kind",
            "form",
            "parameters",
            "asset",
            "data",
            "value",
            "unit",
            "independent_variable",
            "observable",
            "reaction_order",
            "parameter_units",
            "reference_temperature_K",
            "validity",
            "uncertainty",
        ):
            content.pop(name, None)


def normalized_state_record(
    record: dict,
    candidate: StateCandidate,
    default_source: object = None,
    *,
    origin: str = "snapshot",
    preserved_record_id: bool = False,
) -> StateRecord:
    """Normalize one independent scientific declaration for an identified state.

    ``id`` identifies the physical target for existing callers; ``record_id``
    identifies this declaration. Neither properties nor a NASA fit assert that
    the state exists. Identification is supplied by the calling input adapter.
    """
    provenance, declaration = source_information(
        record,
        default_source,
        native_record_id=record.get("record_id") if not preserved_record_id else None,
    )
    source = _source_mapping(default_source) | _source_mapping(record.get("source"))
    status = str(record.get("status") or "imported")
    tier = _declared_tier(record, evidence_tier(status))
    properties = normalized_properties(record.get("properties"), default_source=source)
    name = record.get("property")
    fit = record.get("thermo")
    if name:
        property_entry = {
            item.name: record[item.name]
            for item in fields(ThermalStateProperty if name in RRHO_STATE_POINTS else Property)
            if item.name in record
        }
        property_entry["provenance"] = asdict(provenance)
        property_entry["source_declaration"] = declaration
        properties[str(name)] = normalized_property(
            property_entry, tier, source, quantity=str(name)
        )
    scopes = review_scope(record)
    return StateRecord(
        id=str(record.get("species") or candidate.id),
        candidate=candidate,
        record_id=state_record_id(record, default_source, preserved_record_id=preserved_record_id),
        properties=properties,
        thermo=normalized_thermo(fit, default_source=source),
        existence=str(record.get("existence") or "unknown"),
        existence_source=record.get("existence_source"),
        status=status,
        tier=tier,
        source=source,
        provenance=provenance,
        source_declaration=declaration,
        method=scientific_method(record, default_source),
        review_scope=scopes,
        origin=origin,
        configuration=record.get("configuration"),
        term=record.get("term"),
        j=None if record.get("J") is None else str(record["J"]),
        parity=record.get("parity"),
        degeneracy=normalized_number(record.get("degeneracy")),
        lifetime_s=normalized_number(record.get("lifetime_s")),
        members=tuple(record.get("members") or ()),
        candidate_scope=record.get("candidate_scope", "reference_only"),
        calculation_assets=calculation_assets(record),
    )


def state_record_payload(record: StateRecord) -> dict:
    """Portable declaration, shared by overlay and Registry record arrays."""
    state = record.candidate.state
    payload = {
        "species": record.candidate.id,
        "record_id": record.record_id,
        "phase": record.candidate.phase,
        "structure": record.candidate.structure,
        "state": asdict(state),
        "identity_scope": record.candidate.identity_scope,
        "properties": {name: asdict(prop) for name, prop in record.properties.items()},
        "thermo": asdict(record.thermo) if record.thermo is not None else None,
        "existence": record.existence,
        "existence_source": record.existence_source,
        "configuration": record.configuration,
        "term": record.term,
        "J": record.j,
        "parity": record.parity,
        "degeneracy": record.degeneracy,
        "lifetime_s": record.lifetime_s,
        "members": list(record.members),
        "status": record.status,
        "tier": record.tier,
        "source": record.source,
        "provenance": asdict(record.provenance),
        "source_declaration": deepcopy(record.source_declaration),
        "method": record.method,
        "review_scope": list(record.review_scope),
        "candidate_scope": record.candidate_scope,
        "calculation_assets": [asset.payload() for asset in record.calculation_assets] or None,
    }
    return _portable_payload({name: value for name, value in payload.items() if value is not None})


def selectable_state_record_id(record: StateRecord) -> str:
    """Name an anonymous scientific declaration by its source and content.

    Existing IDs are preserved. Naming a new result does not change the stored
    Registry declaration or invent a native source identifier.
    """
    return record.record_id or state_record_id(
        state_record_payload(record), preserved_record_id=True
    )


SelectableRecord = TypeVar("SelectableRecord", bound=StateRecord | ReactionRecord)


def records_for_selection(
    records: Iterable[SelectableRecord], selector: str
) -> tuple[SelectableRecord, ...]:
    """Prefer an exact scientific reference; otherwise preserve native record ID selection."""
    offered = tuple(records)
    exact = tuple(record for record in offered if calculation_record_reference(record) == selector)
    return exact or tuple(
        record
        for record in offered
        if (selectable_state_record_id(record) if isinstance(record, StateRecord) else record.id)
        == selector
    )


def calculation_record_reference(record: StateRecord | ReactionRecord | dict) -> str:
    """Identify a calculation declaration even when sources reuse a portable ID.

    Use the raw record's source and science, not the applicable candidate or
    selection policy. Saved records can reconstruct the same reference without
    re-reading the catalog or relying on the container's storage key.
    """
    identity: tuple
    quantities: tuple
    if isinstance(record, StateRecord):
        identity = (selectable_state_record_id(record), record.candidate.id)
        quantities = (record.properties, record.thermo, record.molecular_identity)
    elif isinstance(record, ReactionRecord):
        identity = (record.id, record.equation_key, record.family, record.process)
        quantities = (record.energy_properties, record.molecular_identities)
    elif "candidate" in record:
        identity = (record.get("record_id"), record["candidate"]["id"])
        quantities = (
            record.get("properties", {}),
            record.get("thermo"),
            record.get("molecular_identity"),
        )
    else:
        identity = (
            record.get("id"),
            record.get("equation_key"),
            record.get("family"),
            record.get("process"),
        )
        quantities = (record.get("energy_properties", {}), record.get("molecular_identities", {}))
    names = (
        "provenance",
        "source",
        "source_declaration",
        "status",
        "tier",
        "method",
        "review_scope",
    )
    context = [
        record.get(name) if isinstance(record, dict) else getattr(record, name) for name in names
    ]
    scopes = context[-1] or ()
    if "state_membership_complete" in scopes:
        if isinstance(record, StateRecord):
            context.append(record.members)
        elif isinstance(record, dict) and "candidate" in record:
            context.append(record.get("members", ()))
    if "electronic_state_assignment" in scopes:
        context.append(
            [
                record.get(name) if isinstance(record, dict) else getattr(record, name)
                for name in ("term", "configuration", "j", "parity")
            ]
        )
    body = json.dumps(
        _calculation_declaration((identity, quantities, context)),
        sort_keys=True,
        ensure_ascii=True,
        default=str,
    )
    return f"record-ref:{hashlib.sha256(body.encode()).hexdigest()}"


def _calculation_declaration(value: Any) -> Any:
    if is_dataclass(value) and not isinstance(value, type):
        return _calculation_declaration(asdict(value))
    if isinstance(value, dict):
        return {str(name): _calculation_declaration(item) for name, item in value.items()}
    if isinstance(value, tuple | list):
        return [_calculation_declaration(item) for item in value]
    if isinstance(value, set | frozenset):
        return [_calculation_declaration(item) for item in sorted(value)]
    if isinstance(value, float) and not math.isfinite(value):
        return repr(value)
    return value


def _portable_payload(value: Any) -> Any:
    """Use YAML sequence shapes consistently before comparing or persisting records."""
    if isinstance(value, dict):
        return {key: _portable_payload(item) for key, item in value.items()}
    if isinstance(value, list | tuple):
        return [_portable_payload(item) for item in value]
    return value


def normalized_dataset(
    record: dict,
    *,
    base: Path | None = None,
    default_kind: str = "rate_coefficient",
    default_source: dict[str, str] | None = None,
    allowed_asset_root: Path | None = None,
) -> NumericDataset:
    """Normalize either a Registry Dataset or one snapshot/overlay mapping."""
    allowed = (
        {item.name for item in fields(NumericDataset)}
        | DATASET_TARGET_FIELDS
        | {
            # Flat reaction snapshots also carry the enclosing record's roles.
            "calculation_assets",
            "record_id",
            "energy_properties",
            "transformation",
            "candidate_scope",
        }
    )
    if unsupported := record.keys() - allowed:
        raise ValueError("unsupported dataset fields: " + ", ".join(sorted(unsupported)))
    source = _source_mapping(default_source) | _source_mapping(record.get("source"))
    provenance, declaration = source_information(
        record, default_source, native_record_id=record.get("record_id")
    )
    status = str(record.get("status") or "imported")
    form = str(record.get("form") or "reference_only")
    parameters = record.get("parameters")
    if parameters is None:
        parameters = {}
    if not isinstance(parameters, dict):
        raise ValueError("dataset.parameters must be a mapping")
    kind = str(record.get("kind") or default_kind)
    observable = _text(record.get("observable")) or {
        "rate_coefficient": "reaction_rate",
        "sticking_coefficient": "sticking_probability",
    }.get(kind)
    asset = asset_reference(record.get("asset"), base, allowed_asset_root)
    identity = record
    if (
        record.get("id") is None
        and provenance.record_id is None
        and asset is not None
        and asset.read_bytes(False) is not None
    ):
        identity = deepcopy(record)
        _asset_declaration_content(identity, asset.sha256)
        identity["asset"]["declared_sha256"] = asset.declared_sha256
    return NumericDataset(
        id=numerical_record_id(identity, default_source),
        kind=kind,
        form=form,
        unit=_text(record.get("unit")),
        independent_variable=_text(record.get("independent_variable")),
        observable=observable,
        channel_scope=str(record.get("channel_scope") or "product_resolved"),
        parameters={
            key: number
            for key, value in parameters.items()
            if (number := normalized_number(value, f"dataset.parameters.{key}")) is not None
        },
        asset=asset,
        validity=_validity(record.get("validity"), _text(record.get("independent_variable"))),
        uncertainty=_uncertainty(
            record.get("uncertainty"),
            _text(record.get("unit")),
            kind,
        ),
        source=source,
        status=status,
        tier=_declared_tier(record, evidence_tier(status)),
        reaction_order=normalized_number(record.get("reaction_order"), "dataset.reaction_order"),
        parameter_units=record.get("parameter_units", {}),
        reference_temperature_K=normalized_number(
            record.get("reference_temperature_K"), "dataset.reference_temperature_K"
        ),
        provenance=provenance,
        source_declaration=declaration,
        method=scientific_method(record, default_source),
        review_scope=review_scope(record),
        reaction_target=record.get("reaction_target"),
        declared_target=dataset_target_declaration(record),
    )


def dataset_payload(dataset: NumericDataset) -> dict:
    """Public/overlay representation shared by export, ingest and adopt."""

    return {
        "id": dataset.id,
        "kind": dataset.kind,
        "form": dataset.form,
        "unit": dataset.unit,
        "independent_variable": dataset.independent_variable,
        "observable": dataset.observable,
        "channel_scope": dataset.channel_scope,
        "parameters": dataset.parameters,
        "asset": asset_payload(dataset.asset) if dataset.asset else None,
        "validity": _validity_payload(dataset.validity),
        "uncertainty": _uncertainty_payload(dataset.uncertainty),
        "source": dataset.source,
        "provenance": asdict(dataset.provenance),
        "source_declaration": deepcopy(dataset.source_declaration),
        "method": dataset.method,
        "review_scope": list(dataset.review_scope),
        "status": dataset.status,
        "tier": dataset.tier,
        "reaction_order": dataset.reaction_order,
        "parameter_units": dataset.parameter_units,
        "reference_temperature_K": dataset.reference_temperature_K,
        "reaction_target": dataset.reaction_target,
        "declared_target": dict(dataset.declared_target),
    }


def _validity(data: object, independent_variable: str | None = None) -> Validity | None:
    if data is None:
        return None
    if not isinstance(data, dict):
        raise ValueError("validity must be a mapping")
    allowed = {item.name for item in fields(Validity)}
    unsupported = data.keys() - allowed
    if unsupported:
        raise ValueError("unsupported validity fields: " + ", ".join(sorted(map(str, unsupported))))
    unit = _text(data.get("unit"))
    default_quantity = independent_variable or {
        "K": "unspecified_temperature",
        "Td": "reduced_field",
        "eV": "collision_energy",
    }.get(unit or "", "unspecified")
    unresolved = _validity_conditions(
        data.get("unresolved_conditions", {}), "validity.unresolved_conditions"
    )
    return Validity(
        quantity=str(data.get("quantity") or default_quantity),
        minimum=normalized_number(data.get("minimum"), "validity.minimum"),
        maximum=normalized_number(data.get("maximum"), "validity.maximum"),
        unit=unit,
        unresolved_conditions=unresolved,
    )


def _validity_conditions(data: object, name: str) -> dict[str, object]:
    """Retain unevaluated declarations without inferring their physical meaning."""
    if not isinstance(data, dict) or any(
        not isinstance(key, str) or not key.strip() for key in data
    ):
        raise ValueError(f"{name} must be a mapping with nonempty text keys")
    return deepcopy(data)


def _uncertainty(
    data: object,
    parent_unit: str | None = None,
    quantity_kind: str | None = None,
) -> Uncertainty | None:
    if data is None:
        return None
    if not isinstance(data, dict):
        raise ValueError("uncertainty must be a mapping")
    unsupported = data.keys() - {"factor", "relative", "absolute", "note", "unit"}
    if unsupported:
        raise ValueError("unsupported uncertainty fields: " + ", ".join(sorted(unsupported)))
    absolute, conversion = _absolute_uncertainty(data, parent_unit, quantity_kind)
    note = "; ".join(text for text in (_text(data.get("note")), conversion) if text) or None
    return Uncertainty(
        factor=normalized_number(data.get("factor")),
        relative=normalized_number(data.get("relative")),
        note=note,
        absolute=absolute,
    )


def _absolute_uncertainty(
    data: dict,
    parent_unit: str | None,
    quantity_kind: str | None = None,
) -> tuple[float | None, str | None]:
    """Absolute bounds use the parent value's unit in the normalized record."""
    absolute = normalized_number(data.get("absolute"))
    declared_unit = _text(data.get("unit"))
    if absolute is None or declared_unit is None or declared_unit == parent_unit:
        return absolute, None
    if quantity_kind is not None:
        declared = numerical_unit_basis(declared_unit, quantity_kind)
        parent = numerical_unit_basis(parent_unit, quantity_kind)
        if declared is None or parent is None or declared[0] != parent[0]:
            raise ValueError(
                "absolute uncertainty unit cannot be converted to the parent value unit"
            )
        # Original units stay in source_declaration; note remains the author's
        # annotation, not an implementation-generated comparison difference.
        normalized = absolute * declared[1] / parent[1]
        if not math.isfinite(normalized) or (absolute != 0 and normalized == 0):
            raise ValueError("absolute uncertainty conversion is outside the numerical range")
        return normalized, None
    converted = energy_in_eV(absolute, declared_unit)
    parent_scale = energy_in_eV(1.0, parent_unit)
    if converted is None or parent_scale is None:
        raise ValueError("absolute uncertainty unit cannot be converted to the parent value unit")
    normalized = converted / parent_scale
    return normalized, (
        f"absolute uncertainty {absolute!r} {declared_unit} converted to "
        f"{normalized!r} {parent_unit} using energy-per-particle unit conversion"
    )


def _validity_payload(value: Validity | None) -> dict | None:
    if value is None:
        return None
    payload: dict[str, object] = {
        "quantity": value.quantity,
        "minimum": value.minimum,
        "maximum": value.maximum,
        "unit": value.unit,
    }
    if value.unresolved_conditions:
        payload["unresolved_conditions"] = deepcopy(value.unresolved_conditions)
    return payload


def _uncertainty_payload(value: Uncertainty | None) -> dict | None:
    if value is None:
        return None
    return {
        "factor": value.factor,
        "relative": value.relative,
        "note": value.note,
        "absolute": value.absolute,
    }


def _text(value: object) -> str | None:
    return None if value is None else str(value)


def _typed_number(value: object, name: str, *, optional: bool = True) -> None:
    """Internal records require numbers; invalid physical values remain inspectable."""
    if value is None and optional:
        return
    if isinstance(value, bool) or not isinstance(value, int | float):
        raise ValueError(f"{name} must be a number" + (" or null" if optional else ""))


def normalized_number(value: object, name: str = "value") -> float | None:
    """Accept explicit numeric text at an external boundary, never malformed omissions.

    Nonfinite numeric declarations are retained for numerical invalidity checks
    and result round trips; bools and nonnumeric text are format errors.
    """
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int | float | str):
        raise ValueError(f"{name} must be numeric or null")
    try:
        return float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be numeric or null") from None
