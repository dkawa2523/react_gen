"""Mechanical current-format scientific records, without external normalization.

The public result validator owns identity, source qualification and archived
calculation checks. This codec only preserves typed records and their stored
declarations; decoding never reads assets or discovers another physical target.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from copy import deepcopy
from dataclasses import MISSING, fields, is_dataclass
from pathlib import Path
from typing import Any, TypeVar

from reactgen.model import CandidateState, StateCandidate
from reactgen.records import (
    AssetReference,
    FormationReference,
    MolecularIdentity,
    NumericDataset,
    Property,
    ReactionObservable,
    ReactionPathReference,
    ReactionRecord,
    SourceRef,
    StandardReactionConditions,
    StateRecord,
    ThermalStateProperty,
    Thermo,
    Uncertainty,
    Validity,
    selectable_state_record_id,
)
from reactgen.scientific_assets import ScientificAsset

_RUNTIME_FIELDS = frozenset({"checked_quantities", "calculation_issues", "calculation_reports"})
_T = TypeVar("_T")


def scientific_record_payload(record: StateRecord | ReactionRecord) -> dict:
    """Encode a source record, preserving numbers and explicit absent declarations."""
    saved = _payload(record)
    if not record.calculation_assets:
        saved.pop("calculation_assets")
    if not record.calculation_asset_error:
        saved.pop("calculation_asset_error")
    if isinstance(record, StateRecord):
        saved["record_id"] = selectable_state_record_id(record)
    return saved


def _payload(value: Any) -> Any:
    if isinstance(value, float) and not math.isfinite(value):
        return repr(value)
    if is_dataclass(value) and not isinstance(value, type):
        return {
            item.name: _payload(getattr(value, item.name))
            for item in fields(value)
            if not (
                isinstance(value, StateRecord | ReactionRecord) and item.name in _RUNTIME_FIELDS
            )
        }
    if isinstance(value, Mapping):
        return {str(key): _payload(item) for key, item in value.items()}
    if isinstance(value, set | frozenset):
        return [_payload(item) for item in sorted(value)]
    if isinstance(value, Sequence) and not isinstance(value, str | bytes | bytearray):
        return [_payload(item) for item in value]
    return str(value) if isinstance(value, Path) else value


def saved_scientific_record(document: dict) -> StateRecord | ReactionRecord:
    """Decode a current canonical record; qualification remains the caller's job."""
    if "candidate_scope" not in document:
        raise ValueError("saved scientific record requires explicit candidate_scope")
    common = {
        "calculation_assets": tuple(
            ScientificAsset(**_attributes(ScientificAsset, asset))
            for asset in document.get("calculation_assets", ())
        ),
        "endpoint_series": tuple(document["endpoint_series"])
        if document.get("endpoint_series") is not None
        else None,
    }
    if "candidate" in document:
        return _source_record(
            StateRecord,
            document,
            **common,
            candidate=_state(document["candidate"]),
            properties={name: _property(raw) for name, raw in document["properties"].items()},
            thermo=_thermo(document["thermo"]) if document.get("thermo") is not None else None,
            molecular_identity=_identity(document.get("molecular_identity")),
            members=tuple(document["members"]),
        )
    third, surface, reactants, products = document["equation_key"]
    return _source_record(
        ReactionRecord,
        document,
        **common,
        equation_key=(third, surface, tuple(map(tuple, reactants)), tuple(map(tuple, products))),
        states=tuple(_state(state) for state in document["states"]),
        datasets=tuple(_dataset(raw) for raw in document["datasets"]),
        energy_properties={
            name: _property(raw) for name, raw in document["energy_properties"].items()
        },
        molecular_identities={
            name: _identity(raw) for name, raw in document.get("molecular_identities", {}).items()
        },
    )


def _attributes(kind: type, document: dict) -> dict:
    if not isinstance(document, dict) or any(not isinstance(key, str) for key in document):
        raise ValueError(f"saved {kind.__name__} must be a mapping with text keys")
    declared = {item.name: item for item in fields(kind)}
    required = {
        name
        for name, item in declared.items()
        if item.default is MISSING and item.default_factory is MISSING
    }
    if missing := required - document.keys():
        raise ValueError(f"saved {kind.__name__} is missing fields: {', '.join(sorted(missing))}")
    annotations = (
        {"record_ref", "calculation_target"} if kind in {StateRecord, ReactionRecord} else set()
    )
    if unknown := document.keys() - declared.keys() - annotations:
        raise ValueError(
            f"saved {kind.__name__} has unsupported fields: {', '.join(sorted(unknown))}"
        )
    return {
        item.name: deepcopy(document[item.name])
        for item in declared.values()
        if item.name in document and item.name not in _RUNTIME_FIELDS
    }


def _source_record(kind: type[_T], document: dict, **values: Any) -> _T:
    attributes = _attributes(kind, document)
    attributes.update(
        provenance=SourceRef(**_attributes(SourceRef, document["provenance"])),
        review_scope=tuple(document["review_scope"]),
        **values,
    )
    restored = kind(**attributes)
    # Direct Python construction may derive a declaration from a display
    # source. The canonical record explicitly states whether one was retained.
    object.__setattr__(restored, "source_declaration", deepcopy(document["source_declaration"]))
    return restored


def _state(document: dict) -> StateCandidate:
    return StateCandidate(
        **(
            _attributes(StateCandidate, document)
            | {
                "state": CandidateState(**_attributes(CandidateState, document["state"])),
                "classes": frozenset(document["classes"]),
                "introduced_by": tuple(document["introduced_by"]),
                "members": tuple(document["members"]),
            }
        )
    )


def _identity(document: dict | None) -> MolecularIdentity | None:
    if document is None:
        return None
    return MolecularIdentity(
        document["smiles"], SourceRef(**_attributes(SourceRef, document["source"]))
    )


def _number(value: Any) -> Any:
    # Nonfinite declarations use these exact spellings in canonical documents;
    # restore only typed numerical fields, never text in original annotations.
    return float(value) if isinstance(value, str) and value in {"nan", "inf", "-inf"} else value


def _uncertainty(document: dict | None) -> Uncertainty | None:
    if document is None:
        return None
    return Uncertainty(
        **{
            name: _number(value) if name != "note" else value
            for name, value in _attributes(Uncertainty, document).items()
        }
    )


def _property(document: dict) -> Property:
    values = {
        "value": _number(document["value"]),
        "uncertainty": _uncertainty(document["uncertainty"]),
        "formation_reference": FormationReference(
            **_attributes(FormationReference, document["formation_reference"])
        )
        if document["formation_reference"] is not None
        else None,
    }
    if "point_conditions" in document:
        return _source_record(
            ThermalStateProperty,
            document,
            **values,
            point_conditions=StandardReactionConditions(
                **_attributes(StandardReactionConditions, document["point_conditions"])
            ),
        )
    if "reaction_conditions" in document:
        reference = document["reaction_conditions"]
        return _source_record(
            ReactionObservable,
            document,
            **values,
            reaction_conditions=StandardReactionConditions(
                **_attributes(StandardReactionConditions, reference)
            )
            if "temperature_K" in reference
            else ReactionPathReference(**_attributes(ReactionPathReference, reference)),
        )
    return _source_record(Property, document, **values)


def _thermo(document: dict) -> Thermo:
    return _source_record(
        Thermo,
        document,
        low=tuple(_number(value) for value in document["low"]),
        high=tuple(_number(value) for value in document["high"]),
        standard_pressure_Pa=_number(document["standard_pressure_Pa"]),
        **{name: _number(document[name]) for name in ("t_min", "t_mid", "t_max")},
    )


def _dataset(document: dict) -> NumericDataset:
    asset = document["asset"]
    validity = document["validity"]
    return _source_record(
        NumericDataset,
        document,
        parameters={name: _number(value) for name, value in document["parameters"].items()},
        reaction_order=_number(document["reaction_order"]),
        reference_temperature_K=_number(document["reference_temperature_K"]),
        asset=AssetReference(
            observe_path=False,
            **(
                _attributes(AssetReference, asset)
                | {"local_path": Path(asset["local_path"]) if asset["local_path"] else None}
            ),
        )
        if asset is not None
        else None,
        validity=Validity(
            **(
                _attributes(Validity, validity)
                | {name: _number(validity[name]) for name in ("minimum", "maximum")}
            )
        )
        if validity is not None
        else None,
        uncertainty=_uncertainty(document["uncertainty"]),
    )
