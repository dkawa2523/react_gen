"""Pure Cartesian comparison for calculations and their preserved originals."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from math import dist, fsum, hypot, isfinite, sqrt

from reactgen.units import BOHR_M

Coordinates = Sequence[Sequence[float]]


@dataclass(frozen=True)
class IRCBranch:
    start: Coordinates
    start_energy_hartree: float
    first: Coordinates
    endpoint: Coordinates


def accepted_irc_branch(result: dict, atom_count: int) -> IRCBranch:
    """Read accepted OptKing start/departure and final geometry, not a trial tail."""
    try:
        path = result["extras"]["irc_rxn_path"]
        start, first = path[:2]
        energy = float(start["energy"])
        if len(path) < 3 or start["step_number"] != 0 or first["step_number"] not in (-1, 1):
            raise ValueError("missing accepted initial steps")
        frames = tuple(
            tuple(tuple(float(value) for value in row) for row in rows)
            for rows in (start["x"], first["x"], result["final_geometry"])
        )
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError("IRC did not return accepted start, first step and endpoint") from error
    if not isfinite(energy) or any(len(frame) != atom_count for frame in frames):
        raise ValueError("IRC data must cover the complete finite atom map")
    for frame in frames:
        _centered(frame)
    return IRCBranch(frames[0], energy, frames[1], frames[2])


def irc_departure(
    branch: IRCBranch, saddle: dict, limits: Mapping[str, float]
) -> tuple[tuple[float, ...], dict[str, float]]:
    """Validate a branch's common saddle and resolved mass-weighted departure."""
    geometry = saddle["geometry_bohr"]
    if len(branch.start) != len(geometry) or len(branch.first) != len(geometry):
        raise ValueError("IRC atom count differs from its saddle")
    geometry_error = max(dist(p, q) for p, q in zip(branch.start, geometry, strict=True))
    energy_error = branch.start_energy_hartree - saddle["energy_hartree"]
    if (
        geometry_error > limits["maximum_irc_start_geometry_displacement_bohr"]
        or abs(energy_error) > limits["maximum_irc_start_energy_difference_hartree"]
    ):
        raise ValueError("IRC initial geometry or energy disagrees with the optimized saddle")
    weighted = tuple(
        sqrt(mass) * (b - a)
        for start, first, mass in zip(branch.start, branch.first, saddle["masses_amu"], strict=True)
        for a, b in zip(start, first, strict=True)
    )
    norm = sqrt(fsum(value * value for value in weighted))
    if not isfinite(norm) or norm <= limits["minimum_irc_first_displacement_bohr_sqrt_amu"]:
        raise ValueError("IRC has no resolved displacement from the saddle")
    return tuple(value / norm for value in weighted), {
        "start_geometry_max_displacement_bohr": geometry_error,
        "start_energy_difference_hartree": energy_error,
        "first_displacement_bohr_sqrt_amu": norm,
    }


def mapped_fragments_match(
    side: Sequence[tuple[str, Sequence[int]]],
    xyz: Coordinates,
    references: Mapping[str, Coordinates],
    radii: Sequence[float],
    limits: Mapping[str, float],
) -> dict:
    """Compare a fixed fragment map by proper rotation and interfragment distance."""
    rows: list[dict] = []
    for state, indices in side:
        rmsd, maximum = aligned_displacement(
            tuple(xyz[index] for index in indices), references[state]
        )
        rows.append(
            {
                "state": state,
                "atoms": [index + 1 for index in indices],
                "rmsd_angstrom": rmsd,
                "max_displacement_angstrom": maximum,
            }
        )
    ratio = min(
        (
            dist(xyz[i], xyz[j]) / (radii[i] + radii[j])
            for n, (_, a) in enumerate(side)
            for _, b in side[n + 1 :]
            for i in a
            for j in b
        ),
        default=None,
    )
    return {
        "matches": (
            ratio is None or ratio >= limits["minimum_interfragment_covalent_radii_sum_factor"]
        )
        and all(
            row["rmsd_angstrom"] <= limits["maximum_fragment_rmsd_angstrom"]
            and row["max_displacement_angstrom"]
            <= limits["maximum_aligned_atom_displacement_angstrom"]
            for row in rows
        ),
        "minimum_interfragment_distance_over_covalent_radii_sum": ratio,
        "fragments": rows,
    }


def aligned_displacement(observed: Coordinates, reference: Coordinates) -> tuple[float, float]:
    """Equal-weight proper-rotation RMSD and maximum residual, in angstrom.

    Inputs are atom-corresponding Cartesian coordinates in bohr. Horn's unit
    quaternion formulation (JOSA A 4, 629, 1987, doi:10.1364/JOSAA.4.000629)
    excludes reflections and preserves the atom map. It solves the same least
    squares problem as the determinant-corrected Kabsch rotation.
    """
    if not observed or len(observed) != len(reference):
        raise ValueError("aligned geometry needs equal nonempty atom maps")
    left, right = _centered(observed), _centered(reference)
    matrix = [
        [fsum(a[i] * b[j] for a, b in zip(left, right, strict=True)) for j in range(3)]
        for i in range(3)
    ]
    xx, xy, xz = matrix[0]
    yx, yy, yz = matrix[1]
    zx, zy, zz = matrix[2]
    quaternion = _largest_eigenvector(
        [
            [xx + yy + zz, yz - zy, zx - xz, xy - yx],
            [yz - zy, xx - yy - zz, xy + yx, zx + xz],
            [zx - xz, xy + yx, -xx + yy - zz, yz + zy],
            [xy - yx, zx + xz, yz + zy, -xx - yy + zz],
        ]
    )
    rotation = _rotation(quaternion)
    residuals = [
        dist(tuple(fsum(row[j] * a[j] for j in range(3)) for row in rotation), b) * BOHR_M * 1e10
        for a, b in zip(left, right, strict=True)
    ]
    return sqrt(fsum(value**2 for value in residuals) / len(residuals)), max(residuals)


def _centered(points: Coordinates) -> tuple[tuple[float, ...], ...]:
    if any(len(row) != 3 or not all(isfinite(value) for value in row) for row in points):
        raise ValueError("geometry needs finite Cartesian triples")
    center = tuple(fsum(row[i] for row in points) / len(points) for i in range(3))
    return tuple(tuple(value - center[i] for i, value in enumerate(row)) for row in points)


def _largest_eigenvector(matrix: list[list[float]]) -> tuple[float, ...]:
    """Jacobi rotations of a real symmetric 4 by 4 matrix; no native dependency."""
    vectors = [[float(i == j) for j in range(4)] for i in range(4)]
    scale = max(abs(value) for row in matrix for value in row)
    for _ in range(80):
        p, q = max(
            ((i, j) for i in range(4) for j in range(i + 1, 4)),
            key=lambda ij: abs(matrix[ij[0]][ij[1]]),
        )
        if abs(matrix[p][q]) <= 1e-14 * scale:
            break
        tau = (matrix[q][q] - matrix[p][p]) / (2 * matrix[p][q])
        tangent = (1 if tau >= 0 else -1) / (abs(tau) + hypot(1, tau))
        cosine = 1 / hypot(1, tangent)
        sine = tangent * cosine
        app, aqq, apq = matrix[p][p], matrix[q][q], matrix[p][q]
        matrix[p][p], matrix[q][q] = app - tangent * apq, aqq + tangent * apq
        matrix[p][q] = matrix[q][p] = 0.0
        for index in range(4):
            if index not in (p, q):
                left, right = matrix[index][p], matrix[index][q]
                matrix[index][p] = matrix[p][index] = cosine * left - sine * right
                matrix[index][q] = matrix[q][index] = sine * left + cosine * right
            left, right = vectors[index][p], vectors[index][q]
            vectors[index][p], vectors[index][q] = (
                cosine * left - sine * right,
                sine * left + cosine * right,
            )
    else:
        raise ValueError("proper-rotation fit did not converge")
    column = max(range(4), key=lambda index: matrix[index][index])
    return tuple(row[column] for row in vectors)


def _rotation(quaternion: tuple[float, ...]) -> tuple[tuple[float, ...], ...]:
    w, x, y, z = quaternion
    return (
        (1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)),
        (2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)),
        (2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)),
    )
