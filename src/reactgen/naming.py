"""Parse external species spellings into composition, charge and state claims."""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from reactgen.elements import ATOMIC_NUMBERS
from reactgen.model import DiatomicQuantumAssignment

# Charge written after the formula. Digits *before* the sign are a subscript
# (``SF5-`` is SF5 with charge -1), so a magnitude only counts when a caret or a
# space separates it, or when it follows the sign.
CHARGE = re.compile(
    r"(?:"
    r"\^(?P<cmag>\d*)(?P<csign>[+-])"  # Ar^2+, Ar^+
    r"|\s+(?P<smag>\d*)(?P<ssign>[+-])"  # "Ar 2+", "Ar +"
    r"|(?P<sign>[+-])(?P<tmag>\d*)"  # Ar+, Ar+2, SF5-
    r"|\((?P<paren>[+-])\)"  # Ar(+)
    r"|_(?P<suffix>[pm])"  # Ar_p, SF5_m
    r")$"
)
ELEMENT = re.compile(r"([A-Z][a-z]?)(\d*)")
STATE_IN_PARENS = re.compile(r"\((?P<label>[^)]+)\)$")
ELECTRON_NAMES = {"e", "e-", "e^-", "electron", "elec"}
_STATE_SIGNS = str.maketrans("\u2212\u207b\u208b\uff0d\ufe63\u207a\u208a\uff0b\ufe62", "-----++++")


@dataclass(frozen=True)
class Name:
    """What a written name asserts about a species."""

    composition: dict[str, int] = field(default_factory=dict)
    charge: int = 0
    state: str | None = None
    excited: bool = False


def parse(text: str) -> Name:
    """Split a written name into composition, charge and state."""

    body = text.strip()
    if body.lower() in ELECTRON_NAMES:
        return Name(composition={}, charge=-1)

    starred = body.endswith("*")
    body = body.rstrip("*").strip()
    state_text, outer_charge = _take_charge(body)
    outer_declared = state_text != body
    formula_text, state, excited = _take_state(state_text)
    uncharged, inner_charge = _take_charge(formula_text)
    # A charge can follow the complete state spelling or the formula before
    # its state suffix. Two charge declarations are not one larger charge.
    if outer_declared and uncharged != formula_text:
        return Name()
    return Name(
        composition=_composition(uncharged),
        charge=outer_charge or inner_charge,
        state=state,
        excited=starred or excited,
    )


def normalize_state(label: str | None) -> str | None:
    """Normalize typography and complete quantum syntax, retaining opaque labels."""

    if not label:
        return None
    # A sign can identify reflection symmetry or a signed projection. Fold
    # typographic forms of +/- without erasing a sign or interpreting another
    # symbol (such as an en dash or ±) as one of those scientific labels.
    normalized = label.translate(_STATE_SIGNS).strip()
    assignment = DiatomicQuantumAssignment.from_label(normalized)
    return assignment.label if assignment is not None else normalized or None


def _take_charge(text: str) -> tuple[str, int]:
    match = CHARGE.search(text)
    if match is None:
        return (text, 0)
    body = text[: match.start()]
    groups = match.groupdict()

    if groups["suffix"]:
        return (body, 1 if groups["suffix"] == "p" else -1)
    if groups["paren"]:
        return (body, 1 if groups["paren"] == "+" else -1)

    sign = groups["csign"] or groups["ssign"] or groups["sign"]
    magnitude = groups["cmag"] or groups["smag"] or groups["tmag"] or "1"
    return (body, int(magnitude) * (1 if sign == "+" else -1))


def _take_state(text: str) -> tuple[str, str | None, bool]:
    excited = text.endswith("*")
    body = text.rstrip("*").strip()

    match = STATE_IN_PARENS.search(body)
    if match:
        return (body[: match.start()], match.group("label"), True)

    head, separator, tail = body.partition("_")
    if separator and tail and not _composition(tail):
        return (head, tail, True)
    return (body, None, excited)


def _composition(text: str) -> dict[str, int]:
    """Element counts, or empty when the text is not a plain formula.

    All-caps spellings such as Chemkin's ``AR`` are retried title-cased, so they
    resolve without every caller having to know about that convention.
    """

    parsed = parse_formula(text)
    if parsed or not text.isupper():
        return parsed
    return parse_formula(text.title())


def parse_formula(text: str | None) -> dict[str, int]:
    """Read a complete plain formula without charge, state or identity suffixes.

    Repeated element symbols add their counts. Unsupported structural notation
    is unresolved rather than partially interpreted as another composition.
    Species-name parsing separately interprets charges and state labels.
    """
    if not text or not text[0].isupper():
        return {}
    counts: dict[str, int] = {}
    consumed = 0
    for element, digits in ELEMENT.findall(text):
        if element not in ATOMIC_NUMBERS:
            return {}
        count = int(digits) if digits else 1
        if count < 1:
            return {}
        counts[element] = counts.get(element, 0) + count
        consumed += len(element) + len(digits)
    return counts if consumed == len(text) else {}
