"""Public output requests shared by configured runs and saved-result queries."""

from __future__ import annotations

import hashlib
import json
import re

from reactgen.chemistry import parse_state_id
from reactgen.reaction_selection import (
    reaction_scope_fields,
    selected_reactions,
    validate_view_filters,
    view_scope,
)

NETWORKS = ("state-network", "reaction-network")
SCIENCE = ("energy-profile", "level-diagram", "screening-outcomes")
FIGURES = NETWORKS + SCIENCE
KINDS = ("report", *FIGURES)
PATH_KINDS = frozenset(("report", *NETWORKS, "energy-profile"))
PATH_KEYS = {"target", "start_state", "via_state", "terminal_reaction", "seeds"}
FILTER_KEYS = {"scope", "family", "process", "require", "require_available", "level_resolution"}


class ViewSelectionError(ValueError):
    """A requested path or state cannot be selected for a figure."""


def _validate_path(out: dict) -> None:
    for key in ("target", "start_state", "via_state", "terminal_reaction"):
        if key in out and (not isinstance(out[key], str) or not out[key].strip()):
            raise ValueError(f"{key} must be a nonempty identifier")
    if any(key in out for key in ("via_state", "start_state", "terminal_reaction")) and not out.get(
        "target"
    ):
        raise ValueError("start_state, via_state and terminal_reaction require a target")
    if "terminal_reaction" in out and not re.fullmatch(
        r"rxn_[0-9a-f]{12}", out["terminal_reaction"]
    ):
        raise ValueError("terminal_reaction must be a saved reaction ID (rxn_ and 12 hex digits)")
    if "via_state" in out:
        states = {}
        for key in ("via_state", "start_state", "target"):
            if key in out:
                state = parse_state_id(out[key])
                states[key] = state.id if state is not None else out[key]
        if states["via_state"] in (states.get("start_state"), states["target"]):
            raise ViewSelectionError("via_state must differ from both start_state and target")


def _identifiers(key: str, items: object) -> list[str]:
    if not isinstance(items, list | tuple) or not all(
        isinstance(item, str) and item.strip() for item in items
    ):
        raise ValueError(f"{key} must be a list of nonempty identifiers")
    if not items:
        raise ValueError(f"{key} requires at least one identifier")
    return sorted(set(items))


def query_name(kind: str, options: dict) -> str:
    if not options:
        return kind
    encoded = json.dumps(options, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return f"{kind}-{hashlib.sha256(encoded.encode()).hexdigest()[:12]}"


def filter_label(request: dict) -> str:
    return ", ".join(
        [f"{key}={request[key]}" for key in ("family", "process") if key in request]
        + [f"{name}={value}" for name, value in sorted(request.get("require", {}).items())]
        + [f"{name} available" for name in sorted(set(request.get("require_available", ())))]
        + (
            [f"level_resolution={request['level_resolution']}"]
            if "level_resolution" in request
            else []
        )
    )


def filter_reactions(document: dict, request: dict, scope: str) -> list[dict]:
    return selected_reactions(
        document,
        scope=scope,
        family=request.get("family"),
        process=request.get("process"),
        verdicts=request.get("require"),
        available=request.get("require_available", ()),
        level_resolution=request.get("level_resolution"),
    )


def _normalize_defaults(out: dict, kind: str, has_delivery: bool) -> str:
    for key in ("scope", "level_resolution"):
        if key in out and out[key] is None:
            raise ValueError(f"{key} requires a named choice")
    scope = view_scope(out.get("scope"), has_delivery=has_delivery, kind=kind)
    if scope == view_scope(None, has_delivery=has_delivery, kind=kind):
        out.pop("scope", None)
    if "format" in out:
        if out["format"] not in ("svg", "png"):
            raise ValueError("format must be one of svg, png")
        if out["format"] == "svg":
            del out["format"]
    if out.get("require") == {}:
        del out["require"]
    return scope


def view_request(kind: str, options: dict, inputs: dict, *, has_delivery: bool) -> dict:
    """Bind known stages, quantity names and scope before computing or drawing a result."""
    if kind not in (*KINDS, "dnt"):
        raise ValueError(f"unknown view kind: {kind!r}; choose from {', '.join((*KINDS, 'dnt'))}")
    allowed = FILTER_KEYS | (PATH_KEYS if kind in PATH_KINDS else set())
    if kind in FIGURES:
        allowed.add("format")
    if extra := set(options) - allowed:
        raise ValueError(f"{kind} does not accept {', '.join(sorted(extra))}")
    out = dict(options)
    _validate_path(out)
    for key in {"require_available", "seeds"}.intersection(out):
        out[key] = _identifiers(key, out[key])
    predicates = out.get("require", {})
    if not isinstance(predicates, dict) or not all(isinstance(k, str) and k for k in predicates):
        raise ValueError("require must map saved proposition names to verdicts")
    scope = _normalize_defaults(out, kind, has_delivery)
    validate_view_filters(
        inputs, scope, predicates, out.get("require_available", ()), out.get("level_resolution")
    )
    out.update(reaction_scope_fields(out, kind))
    return out
