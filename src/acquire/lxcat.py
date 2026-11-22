"""Parse an LXCat export into per-process cross sections.

An export is a sequence of blocks. Each opens with a process kind, carries
``KEY: value`` headers, and holds its table between two dashed rules::

    IONIZATION
    Ar -> Ar^+
     1.575960e+1
    SPECIES: e / Ar
    PROCESS: E + Ar -> E + E + Ar+, Ionization
    PARAM.:  E = 15.7596 eV, complete set
    COLUMNS: Energy (eV) | Cross section (m2)
    -----------------------------
     1.575960e+1  0.000000e+0
     1.600000e+1  2.020000e-22
    -----------------------------

Downloading is a separate step: this reads a file the user already has.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

from acquire import download, snapshot
from acquire.results import Acquired
from reactgen.chemistry import parse_equation
from reactgen.data_requests import DataRequest

RULE = re.compile(r"^-{5,}\s*$")
HEADER = re.compile(r"^([A-Z][A-Z._ ]*):\s*(.*)$")
KINDS = {
    "ELASTIC",
    "EFFECTIVE",
    "EXCITATION",
    "IONIZATION",
    "ATTACHMENT",
    "ROTATION",
    "VIBRATION",
}


def process_type(kind: str, equation: str = "", *, scope: str = "unknown") -> str:
    """Normalize the declared kind, refining only identified product channels.

    LXCat's IONIZATION/ATTACHMENT headings also contain dissociative channels.
    The explicit products, rather than the heading, distinguish these equations.
    Total-process data keep their original broad type and acquire no products.
    """
    broad = {
        "ELASTIC": "elastic",
        "EFFECTIVE": "elastic",
        "IONIZATION": "ionization",
        "ATTACHMENT": "attachment",
        "EXCITATION": "excitation",
        "ROTATION": "excitation",
        "VIBRATION": "excitation",
    }.get(kind.upper(), kind.lower())
    if scope != "product_resolved" or not equation:
        return broad
    parsed = parse_equation(equation)
    if parsed is None:
        return broad
    key, _states = parsed
    left, right = key[-2:]
    incoming = [(name, count) for name, count in left if name != "e"]
    fragments = sum(count for name, count in right if name != "e")
    if len(incoming) != 1 or incoming[0][1] != 1 or fragments < 2:
        return broad
    return {
        "ionization": "dissociative_ionization",
        "attachment": "dissociative_attachment",
        "excitation": "dissociation",
    }.get(broad, broad)


def observable(kind: str, headers: dict[str, str] | None = None) -> str | None:
    declared = (headers or {}).get("OBSERVABLE")
    if declared is not None:
        return declared.strip().lower().replace(" ", "_").replace("-", "_")
    return {
        # The ELASTIC label alone does not identify total vs momentum-transfer
        # cross section. Preserve the curve without inventing its observable.
        "ELASTIC": None,
        "EFFECTIVE": "effective_momentum_transfer",
    }.get(kind.upper(), "reaction")


def channel_scope(process: Process) -> str:
    declared = (
        process.headers.get("CHANNEL SCOPE")
        or process.headers.get("CHANNEL_SCOPE")
        or process.headers.get("SCOPE")
    )
    if declared is None:
        return "unknown"
    scope = declared.strip().lower().replace(" ", "_").replace("-", "_")
    if scope not in {"product_resolved", "total", "total_process", "unknown"}:
        raise ValueError(f"{process.label}: unsupported channel scope {declared!r}")
    return scope


@dataclass
class Process:
    kind: str
    target: str = ""
    equation: str = ""
    threshold_eV: float | None = None
    headers: dict[str, str] = field(default_factory=dict)
    table: list[tuple[float, float]] = field(default_factory=list)

    @property
    def label(self) -> str:
        return f"{self.target or 'unknown'}_{self.kind.lower()}"


def parse(path: str | Path) -> list[Process]:
    return parse_text(Path(path).read_text(encoding="utf-8", errors="replace"))


def parse_text(body: str) -> list[Process]:
    processes: list[Process] = []
    current: Process | None = None
    in_table = False

    for line in body.splitlines():
        text = line.strip()
        if not text:
            continue
        if RULE.match(text):
            in_table = not in_table
            if not in_table and current is not None:
                _validate_columns(current)
                processes.append(current)
                current = None
            continue
        if in_table:
            if current is not None:
                _add_row(current, text)
            continue
        if text.upper() in KINDS:
            _require_closed_process(current)
            current = Process(kind=text.upper())
            continue
        if current is not None:
            _add_header(current, text)

    if in_table:
        raise ValueError("LXCat table has no closing separator")
    _require_closed_process(current)
    return [item for item in processes if item.table]


def _require_closed_process(process: Process | None) -> None:
    if process is not None:
        raise ValueError(f"{process.label}: process block has no table")


def _add_row(process: Process, text: str) -> None:
    parts = text.replace(",", " ").split()
    if len(parts) != 2:
        raise ValueError(f"{process.label}: table row must contain exactly two numbers")
    try:
        process.table.append((float(parts[0]), float(parts[1])))
    except ValueError as error:
        raise ValueError(f"{process.label}: table row is not numeric") from error


def _validate_columns(process: Process) -> None:
    """The supported LXCat/BOLSIG+ table has energy in eV and area in m2.

    A headerless block uses that format's fixed units. An explicit declaration
    must agree; unsupported units or quantities must never be relabelled as SI.
    https://us.lxcat.net/notes/index.php?download=lxcat_team28
    """
    columns = process.headers.get("COLUMNS")
    if columns is not None and not re.fullmatch(
        r"energy\s*\(eV\)\s*\|\s*cross[\s-]*section\s*\(m(?:2|\^2|²)\)",
        columns,
        flags=re.IGNORECASE,
    ):
        raise ValueError(f"{process.label}: expected COLUMNS Energy (eV) | Cross section (m2)")


def _add_header(process: Process, text: str) -> None:
    match = HEADER.match(text)
    if match is None:
        # The bare lines under the kind are the target and the threshold.
        if not process.target:
            process.target = text.split("->")[0].strip()
        elif process.threshold_eV is None:
            process.threshold_eV = _number(text)
        return

    key, value = match.group(1).strip().rstrip("."), match.group(2).strip()
    process.headers[key] = value
    if key == "PROCESS":
        process.equation = value.split(",")[0].strip()
    elif key == "SPECIES" and not process.target:
        process.target = value.split("/")[-1].strip()
    elif key == "PARAM" and process.threshold_eV is None:
        process.threshold_eV = _threshold(value)


def _threshold(param: str) -> float | None:
    match = re.search(r"E\s*=\s*([0-9.eE+-]+)", param)
    return _number(match.group(1)) if match else None


def _number(text: str) -> float | None:
    try:
        return float(text)
    except ValueError:
        return None


def acquire(inputs: dict, requests: tuple[DataRequest, ...], out: Path) -> Acquired:
    data = download.file_input("lxcat", inputs, out, requests)
    if data.raw is None:
        return data
    raw = data.raw[0]
    data.kind = "cross_section"
    for index, process in enumerate(parse_text(raw.decode("utf-8", errors="replace"))):
        scope = channel_scope(process)
        asset = snapshot.write_table(
            out, f"{process.label}_{index}", process.table, "energy_eV,cross_section_m2"
        )
        data.records.append(
            {
                "reaction": process.equation or None,
                "type": process_type(process.kind, process.equation, scope=scope),
                "form": "table",
                "unit": "m2",
                "independent_variable": "electron_energy",
                "observable": observable(process.kind, process.headers),
                "channel_scope": scope,
                "asset": asset,
                "energy_properties": (
                    {
                        "threshold_eV": {
                            "value": process.threshold_eV,
                            "unit": "eV",
                            "status": "imported",
                        }
                    }
                    if process.threshold_eV is not None
                    else {}
                ),
                "status": "imported",
                "notes": process.headers.get("COMMENT"),
                "source_declaration": {
                    "kind": process.kind,
                    "target": process.target,
                    "headers": dict(process.headers),
                },
            }
        )
    return data


INPUT_FIELDS = frozenset(["catalog", "citation", "file", "source_id"])
FILE_FIELDS = frozenset(["catalog", "file"])
