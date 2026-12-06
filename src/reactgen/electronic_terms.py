"""Resolve source-assigned electronic terms for the specified gas state."""

from __future__ import annotations

import re
from fractions import Fraction
from unicodedata import normalize

from reactgen.data_requests import DataRequest
from reactgen.elements import ATOMIC_NUMBERS
from reactgen.evidence import StateEvidence
from reactgen.model import StateCandidate
from reactgen.records import StateRecord, calculation_record_reference, records_for_selection

ASSIGNMENT = "electronic_state_assignment"
_ORBITAL_LETTERS = "SPDFGHIKLMNOQRTUVWXYZ"
_ATOMIC_LS = re.compile(rf"([1-9][0-9]*)([{_ORBITAL_LETTERS}])°?")
_DIATOMIC_TERM = re.compile(
    r"([A-Za-z]'*)?([1-9][0-9]*)(Σ|Π|Δ|Φ|Γ|Sigma|Pi|Delta|Phi|Gamma)(?:_?([gu]))?([+-]?)"
)
_GREEK = {"Sigma": "Σ", "Pi": "Π", "Delta": "Δ", "Phi": "Φ", "Gamma": "Γ"}


def term_key(term: str, *, atomic: bool) -> str:
    """Equivalent typography in source exports and printed term symbols."""
    text = "".join(normalize("NFKC", term).split())
    if atomic:
        return re.sub(r"(?<=[A-Z\]\)])o$", "°", text.replace("*", "°"))
    text = text.replace("\N{MINUS SIGN}", "-").replace("\N{PRIME}", "'")
    if match := _DIATOMIC_TERM.fullmatch(text):
        prefix, mult, symbol, inversion, sign = match.groups()
        return f"{prefix or ''}{mult}{_GREEK.get(symbol, symbol)}{inversion or ''}{sign}"
    return text


def _spin_multiplicity(term: str, *, atomic: bool) -> int | None:
    """Only a total-spin LS/molecular term has a leading 2S+1 (NIST notation)."""
    # Parent terms in configurations and pair terms such as 2[3/2] do not
    # specify total S. J and a statistical weight never enter this conversion.
    match = (_ATOMIC_LS if atomic else _DIATOMIC_TERM).fullmatch(term)
    return int(match[1 if atomic else 2]) if match else None


def _assigned_term(record: StateRecord, atomic: bool) -> str:
    term = term_key(str(record.term), atomic=atomic)
    parity = str(record.parity).strip().casefold() if atomic and record.parity else None
    if parity == "even" and term.endswith("°"):
        raise _AssignmentConflict("odd term symbol contradicts the record's even parity")
    if parity == "odd" and not term.endswith("°"):
        return term + "°"
    return term


class _AssignmentConflict(ValueError):
    def __init__(self, reason: str, task: str = "source_review") -> None:
        super().__init__(reason)
        self.task = task


def _level_j(record: StateRecord, term: str, electrons: int) -> Fraction | None:
    """Check a definite electronic J. Lists and uncertain labels do not locate a level."""
    if record.j is None:
        return None
    try:
        momentum = Fraction(record.j)
    except ValueError:
        return None
    except ZeroDivisionError as error:
        raise _AssignmentConflict("invalid denominator in the assigned J") from error
    twice_j = 2 * momentum
    if momentum < 0 or twice_j.denominator != 1 or twice_j % 2 != electrons % 2:
        raise _AssignmentConflict("assigned J is incompatible with electronic angular momentum")
    if match := _ATOMIC_LS.fullmatch(term):
        twice_s = int(match[1]) - 1
        twice_l = 2 * _ORBITAL_LETTERS.index(match[2])
        if not abs(twice_l - twice_s) <= twice_j <= twice_l + twice_s:
            raise _AssignmentConflict("assigned J is outside the atomic LS term's allowed range")
    return momentum


def _atomic_level_j(records: list[StateRecord], term: str, electrons: int) -> dict:
    momenta = {j for r in records if (j := _level_j(r, term, electrons)) is not None}
    if len(momenta) > 1:
        raise _AssignmentConflict(
            "resolve conflicting J assignments to the same atomic level", "source_selection"
        )
    if not momenta:
        return {}
    (momentum,) = momenta
    return {"j": int(momentum) if momentum.denominator == 1 else float(momentum)}


def selected_assignment(records: list[StateRecord], state: StateCandidate) -> dict:
    """Resolve the term, spin and level J from selected, reviewed state declarations."""
    atomic = sum(state.composition.values()) == 1
    electrons = sum(ATOMIC_NUMBERS[e] * n for e, n in state.composition.items()) - state.charge
    terms = {_assigned_term(record, atomic) for record in records}
    if len(terms) > 1:
        raise _AssignmentConflict("resolve conflicting state assignments", "source_selection")
    (term,) = terms
    mult = _spin_multiplicity(term, atomic=atomic)
    if mult is not None and (mult > electrons + 1 or (electrons - mult + 1) % 2):
        raise _AssignmentConflict("term spin is incompatible with the state's electron count")
    value: dict = {"electronic_state": term}
    if mult is not None:
        value["multiplicity"] = mult
    if atomic and state.state.scope == "level":
        value.update(_atomic_level_j(records, term, electrons))
    return value


def assignment_target(state: StateCandidate) -> bool:
    return (
        state.phase == "gas"
        and state.identity_scope == "state"
        and state.state.scope in {"level", "term"}
        and state.id != "e"
    )


def state_assignment(request: DataRequest, state: StateCandidate, evidence: StateEvidence) -> dict:
    """Choose a reviewed assignment, preserving usable terms with unresolved total spin."""
    records = [r for r in evidence.records if r.term and r.calculation_asset_error is None]
    policy = evidence.selection.for_request(request) if evidence.selection else None
    if policy and policy.record is not None:
        records = list(records_for_selection(records, policy.record))
    if policy:
        records = [
            r
            for r in records
            if policy.allows(r.method, r.provenance.provider, r.provenance.collection)
        ]
    eligible = [r for r in records if r.reviewed_for(ASSIGNMENT) and evidence.match == "exact"]
    if eligible and policy and policy.mode == "prefer":

        def rank(record: StateRecord) -> tuple[int, ...]:
            return policy.rank(
                record.method, record.provenance.provider, record.provenance.collection
            )

        best = min(map(rank, eligible))
        eligible = [r for r in eligible if rank(r) == best]
    considered = sorted({calculation_record_reference(r) for r in records})
    if not assignment_target(state):
        status, task, reason = (
            "not_applicable",
            None,
            "an identified, individual gas state is required",
        )
    elif evidence.match in {"compatible", "ambiguous"}:
        status, task, reason = (
            "identity_unresolved",
            "identity",
            "identify the specific state of the source term",
        )
    elif not eligible:
        status, task, reason = (
            (
                "review_required",
                "source_review",
                "review the electronic term assignment for this state",
            )
            if records
            else (
                "unavailable",
                "source_information",
                "obtain the electronic term assignment for this state",
            )
        )
    else:
        try:
            value = selected_assignment(sorted(eligible, key=calculation_record_reference), state)
        except _AssignmentConflict as error:
            status, task, reason = "conflict", error.task, str(error)
        else:
            return {
                **request.document(),
                "status": "available",
                **value,
                "record_refs": considered,
                "selected_record_refs": sorted({calculation_record_reference(r) for r in eligible}),
            }
    return {
        **request.document(),
        "status": status,
        "reason": reason,
        "record_refs": considered,
        "requirements": []
        if task is None
        else [
            {
                "responsibility": task,
                "target": state.id,
                "quantity": ASSIGNMENT,
                "reason": reason,
                "related_state": None,
                "data_request": request.document(),
            }
        ],
    }
