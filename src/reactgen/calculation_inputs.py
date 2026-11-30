"""Shared normalization of calculation declarations without physical inference."""

from __future__ import annotations

from dataclasses import dataclass

from reactgen.chemistry import parse_state_id


def state_input_mapping(value: object) -> dict[str, object]:
    """Normalize declared state keys and reject duplicate canonical IDs.

    This is the shared input vocabulary, not graph equivalence or scientific
    qualification. Values and each calculation's allowed physical states are
    interpreted by the owning calculation.
    """
    if not isinstance(value, dict):
        raise ValueError("states must be a mapping")
    normalized = {}
    for written, declaration in value.items():
        state = parse_state_id(written) if isinstance(written, str) else None
        if state is None:
            raise ValueError(f"states: {written!r} must identify a state")
        if state.id in normalized:
            raise ValueError(f"states: duplicate canonical state {state.id}")
        normalized[state.id] = declaration
    return normalized


@dataclass(frozen=True)
class Model:
    method: str
    basis: str

    @classmethod
    def from_document(cls, value: object) -> Model:
        if not isinstance(value, dict) or set(value) != {"method", "basis"}:
            raise ValueError("model needs method and basis")
        fields = {}
        for key in ("method", "basis"):
            item = value[key]
            if not isinstance(item, str) or not item.strip() or any(c.isspace() for c in item):
                raise ValueError(f"model.{key} must be a nonempty calculation name")
            fields[key] = item.lower()
        return cls(**fields)


def model_matches(declared: object, reported: object) -> bool:
    """Compare the same normalized method/basis, without asserting model accuracy."""
    try:
        return Model.from_document(declared) == Model.from_document(reported)
    except ValueError:
        return False
