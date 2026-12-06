"""Small, optional Psi4 adapter for explicitly declared stationary points."""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, replace
from importlib import import_module
from math import isfinite
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

from reactgen import yamlio
from reactgen.calculation_inputs import Model
from reactgen.elements import ATOMIC_NUMBERS
from reactgen.stationary_models import SPIN_SQUARED_TOLERANCE
from reactgen.thermo import molecular_motion
from reactgen.units import BOHR_M

BOHR_ANGSTROM = BOHR_M * 1e10


class BackendError(RuntimeError):
    """Psi4 could not execute the requested calculation."""


def _coordinate(value: object, name: str) -> tuple[float, float, float]:
    if (
        not isinstance(value, list)
        or len(value) != 3
        or any(type(x) not in (int, float) or not isfinite(x) for x in value)
    ):
        raise ValueError(f"{name} must contain three finite coordinates")
    return float(value[0]), float(value[1]), float(value[2])


def _mass_numbers(value: object, count: int | None, name: str) -> tuple[int | None, ...]:
    if (
        not isinstance(value, list)
        or (count is not None and len(value) != count)
        or any(item is not None and (type(item) is not int or item < 1) for item in value)
    ):
        raise ValueError(f"{name}.mass_numbers must name one isotope or null per atom")
    return tuple(value)


@dataclass(frozen=True)
class Geometry:
    atoms: tuple[str, ...]
    coordinates: tuple[tuple[float, float, float], ...]
    units: str
    charge: int
    multiplicity: int
    mass_numbers: tuple[int | None, ...]

    @classmethod
    def from_document(cls, value: object, *, charge: int, name: str) -> Geometry:
        data = cls.declared_fields(value, charge=charge, name=name)
        if missing := {"atoms", "geometry", "units", "multiplicity"} - data.keys():
            raise ValueError(f"{name} requires {', '.join(sorted(missing))}")
        atoms = data["atoms"]
        return cls(
            atoms,
            data["geometry"],
            data["units"],
            charge,
            data["multiplicity"],
            data.get("mass_numbers") or (None,) * len(atoms),
        )

    @staticmethod
    def declared_fields(value: object, *, charge: int | None, name: str) -> dict:
        """Read the Cartesian fields that were declared, without filling a missing geometry."""
        data = dict(
            yamlio.mapping(
                value,
                name,
                {"atoms", "geometry", "units", "multiplicity", "mass_numbers", "charge"},
            )
        )
        if "atoms" in data:
            atoms = data["atoms"]
            if (
                not isinstance(atoms, list)
                or not atoms
                or any(not isinstance(atom, str) or atom not in ATOMIC_NUMBERS for atom in atoms)
            ):
                raise ValueError(f"{name}.atoms must be a nonempty list of element symbols")
            data["atoms"] = tuple(atoms)
        if "geometry" in data:
            xyz = data["geometry"]
            if (
                not isinstance(xyz, list)
                or not xyz
                or ("atoms" in data and len(xyz) != len(data["atoms"]))
            ):
                raise ValueError(f"{name}.geometry needs one Cartesian triple per atom")
            data["geometry"] = tuple(_coordinate(row, f"{name}.geometry") for row in xyz)
        if "units" in data and data["units"] not in ("angstrom", "bohr"):
            raise ValueError(f"{name}.units must be angstrom or bohr")
        if "multiplicity" in data and (
            type(data["multiplicity"]) is not int or data["multiplicity"] < 1
        ):
            raise ValueError(f"{name} requires an explicit positive multiplicity")
        if "charge" in data and (
            type(data["charge"]) is not int or (charge is not None and data["charge"] != charge)
        ):
            raise ValueError(f"{name}.charge contradicts the declared charge")
        masses = data.get("mass_numbers")
        if masses is not None:
            count = len(data["atoms"]) if "atoms" in data else None
            data["mass_numbers"] = _mass_numbers(masses, count, name)
        return data


@dataclass(frozen=True)
class StationaryPoint:
    energy_hartree: float
    frequencies_cm: tuple[float, ...]
    geometry_bohr: tuple[tuple[float, float, float], ...]
    masses_amu: tuple[float, ...]
    spin_squared: float | None = None
    normal_modes: tuple[tuple[float, ...], ...] = ()

    def require_reference_spin(self, multiplicity: int) -> None:
        """Check the reference determinant against the stated multiplicity."""
        spin = (multiplicity - 1) / 2
        expected = spin * (spin + 1)
        measured = self.spin_squared
        if (
            measured is None
            or not isfinite(measured)
            or abs(measured - expected) > SPIN_SQUARED_TOLERANCE
        ):
            raise BackendError(
                f"reference determinant fails the declared spin-purity criterion: "
                f"spin_squared={measured}, expected={expected:g}, "
                f"tolerance={SPIN_SQUARED_TOLERANCE:g}"
            )


class Psi4:
    def __init__(
        self,
        model: Model,
        *,
        memory: str,
        threads: int,
        optimization_coordinates: str | None = None,
    ) -> None:
        try:
            self.engine = import_module("psi4")
            qcel_errors = import_module("qcelemental.exceptions")
        except (ImportError, OSError, RuntimeError) as error:
            raise BackendError(f"Psi4 environment could not load: {error}") from error
        self.model = model
        self.memory = memory
        self.threads = threads
        self.optimization_coordinates = optimization_coordinates
        self._errors = (
            RuntimeError,
            import_module("psi4.driver.p4util.exceptions").PsiException,
            import_module("psi4.driver.qcdb.exceptions").BasisSetNotFound,
            import_module("qcengine.exceptions").QCEngineException,
            qcel_errors.ValidationError,
            qcel_errors.NotAnElementError,
        )

    def options(self, geometry: Geometry) -> dict[str, str | float | int | bool]:
        # Derivative capabilities depend on the pinned engine and method. Use
        # its normal analytic/numerical dispatch; the native log retains it.
        return {
            "basis": self.model.basis,
            "reference": self._reference(geometry),
            "scf_type": "df",
            "e_convergence": 1e-8,
            "d_convergence": 1e-8,
            "dft_radial_points": 99,
            "dft_spherical_points": 590,
            "dft_pruning_scheme": "robust",
            "g_convergence": "gau_tight",
            "fail_on_maxiter": True,
        }

    def _reference(self, geometry: Geometry) -> str:
        dft = import_module("psi4.driver.procrouting.dft.dft_builder")
        closed = geometry.multiplicity == 1
        if self.model.method not in {"hf", "scf"} and self.model.method in dft.functionals:
            return "rks" if closed else "uks"
        return "rhf" if closed else "uhf"

    def molecule(self, geometry: Geometry, *, symmetry: str = "c1") -> Any:
        return self.engine.core.Molecule.from_arrays(
            geom=[x for row in geometry.coordinates for x in row],
            elem=list(geometry.atoms),
            elea=[mass or -1 for mass in geometry.mass_numbers],
            units=geometry.units.title(),
            molecular_charge=geometry.charge,
            molecular_multiplicity=geometry.multiplicity,
            fix_com=True,
            fix_orientation=True,
            fix_symmetry=symmetry,
        )

    @contextmanager
    def calculation(self, output: Path, geometry: Geometry, **options: object) -> Iterator[None]:
        """Set Psi4's process-global options for a single explicit calculation."""
        engine = self.engine
        scratch_manager = engine.core.IOManager.shared_object()
        previous_path = scratch_manager.get_default_path()
        logger = engine.logger
        previous_handlers = frozenset(logger.handlers)
        previous_level = logger.level
        with TemporaryDirectory(prefix="reactgen-psi4-") as scratch:
            try:
                engine.core.clean_options()
                engine.core.clean_variables()
                scratch_manager.set_default_path(scratch)
                engine.set_output_file(str(output.resolve()), False)
                engine.set_memory(self.memory)
                engine.set_num_threads(self.threads)
                engine.set_options(self.options(geometry) | options)
                yield
            except self._errors as error:
                raise BackendError(str(error)) from error
            finally:
                engine.core.clean()
                engine.core.clean_options()
                engine.core.clean_variables()
                scratch_manager.set_default_path(previous_path)
                engine.core.close_outfile()
                # Psi4's output helper adds a Python file handler each time.
                # Close this stage's handler before another state starts logging.
                for handler in set(logger.handlers) - previous_handlers:
                    logger.removeHandler(handler)
                    handler.close()
                logger.setLevel(previous_level)

    def minimum(self, geometry: Geometry, output: Path) -> StationaryPoint:
        options = (
            {"optking__opt_coordinates": self.optimization_coordinates}
            if self.optimization_coordinates is not None and len(geometry.atoms) > 1
            else {}
        )
        with self.calculation(output, geometry, **options):
            result = self.stationary_point(geometry)
            if any(mode <= 0 for mode in result.frequencies_cm):
                raise BackendError("optimized endpoint is not a verified vibrational minimum")
            return result

    def refine(self, geometry: Geometry, minimum: StationaryPoint, output: Path) -> StationaryPoint:
        """Evaluate electronic energy at the minimum's fixed geometry; reuse its modes."""
        fixed = replace(geometry, coordinates=minimum.geometry_bohr, units="bohr")
        with self.calculation(output, fixed):
            energy, wfn = self.engine.energy(
                self.model.method, molecule=self.molecule(fixed), return_wfn=True
            )
            result = _stationary_result(
                fixed, energy, wfn, minimum.frequencies_cm, minimum.normal_modes
            )
        displacement = max(
            abs(a - b)
            for original, observed in zip(fixed.coordinates, result.geometry_bohr, strict=True)
            for a, b in zip(original, observed, strict=True)
        )
        if displacement > 1e-9 or result.masses_amu != minimum.masses_amu:
            raise BackendError("electronic refinement changed the optimized geometry or masses")
        return replace(
            minimum, energy_hartree=result.energy_hartree, spin_squared=result.spin_squared
        )

    def stationary_point(
        self,
        geometry: Geometry,
        *,
        optimize_options: dict | None = None,
    ) -> StationaryPoint:
        engine = self.engine
        molecule = self.molecule(geometry)
        modes: tuple[float, ...]
        vectors: tuple[tuple[float, ...], ...]
        if len(geometry.atoms) == 1:
            energy, wfn = engine.energy(self.model.method, molecule=molecule, return_wfn=True)
            modes, vectors = (), ()
        else:
            if optimize_options:
                engine.set_options(optimize_options)
            _, optimized = engine.optimize(self.model.method, molecule=molecule, return_wfn=True)
            _, vibrational = engine.frequency(
                self.model.method,
                molecule=optimized.molecule(),
                project_trans=True,
                project_rot=True,
                return_wfn=True,
            )
            modes, vectors = _vibrations(vibrational)
            # The finite-difference Hessian can return a skeleton wavefunction.
            # Retain the electronic energy and reference orbitals from a
            # single-point evaluation at the identical stationary geometry.
            energy, wfn = engine.energy(
                self.model.method, molecule=vibrational.molecule(), return_wfn=True
            )
        return _stationary_result(geometry, energy, wfn, modes, vectors)


def _vibrations(wfn: Any) -> tuple[tuple[float, ...], tuple[tuple[float, ...], ...]]:
    analysis = wfn.frequency_analysis
    modes, vectors = [], []
    for index, kind in enumerate(analysis["TRV"].data):
        if kind != "V":
            continue
        omega = complex(analysis["omega"].data[index])
        modes.append(-abs(omega.imag) if omega.imag else omega.real)
        # x is the Cartesian displacement vector. q is mass-weighted.
        vectors.append(tuple(float(x) for x in analysis["x"].data[:, index]))
    return tuple(modes), tuple(vectors)


def _stationary_result(
    geometry: Geometry,
    energy: float,
    wfn: Any,
    modes: tuple[float, ...],
    vectors: tuple[tuple[float, ...], ...],
) -> StationaryPoint:
    molecule = wfn.molecule()
    indices = range(molecule.natom())
    if (
        tuple(molecule.symbol(i).capitalize() for i in indices) != geometry.atoms
        or molecule.molecular_charge() != geometry.charge
        or molecule.multiplicity() != geometry.multiplicity
        or any(
            a is not None and molecule.mass_number(i) != a
            for i, a in enumerate(geometry.mass_numbers)
        )
    ):
        raise BackendError(
            "optimized wavefunction changes atom, isotope, charge or spin declarations"
        )
    masses = tuple(float(molecule.mass(i)) for i in indices)
    spin = _reference_spin(wfn)
    xyz = tuple((molecule.x(i), molecule.y(i), molecule.z(i)) for i in indices)
    if not isfinite(energy) or (spin is not None and not isfinite(spin)):
        raise BackendError("Psi4 returned nonfinite energy, geometry, vibrational or spin data")
    try:
        molecular_motion(xyz, masses, modes)
    except ValueError as error:
        raise BackendError(str(error)) from error
    return StationaryPoint(float(energy), modes, xyz, masses, spin, vectors)


def _reference_spin(wfn: Any) -> float:
    """Spin expectation of the underlying occupied-orbital determinant."""
    np = import_module("numpy")
    alpha = np.asarray(wfn.Ca_subset("AO", "OCC"))
    beta = np.asarray(wfn.Cb_subset("AO", "OCC"))
    occupied_overlap = alpha.T @ np.asarray(wfn.S()) @ beta
    ms = (wfn.nalpha() - wfn.nbeta()) / 2
    return float(ms * (ms + 1) + wfn.nbeta() - np.sum(abs(occupied_overlap) ** 2))
