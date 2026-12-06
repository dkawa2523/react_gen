"""State identity, geometry matching and harmonic reduction shared by calculations."""

from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass
from math import radians, sin
from typing import Any, cast

from reactgen import yamlio
from reactgen.calculation_inputs import state_input_mapping
from reactgen.chemistry import parse_state_id
from reactgen.model import ELECTRON, StateCandidate
from reactgen.rdkit_support import RDKitUnavailable, rdkit_modules
from reactgen.structure import has_declared_stereo
from reactgen_compute.psi4 import BOHR_ANGSTROM, BackendError, Geometry
from reactgen_compute.seeds import (
    EMBEDDING_METHOD,
    MAX_SEED,
    initial_geometry,
    validate_initial_geometry,
)


@dataclass(frozen=True)
class StateInput:
    state: StateCandidate
    geometry: Geometry
    electronic_state: str
    geometry_source: dict[str, str | int] | None = None
    electronic_state_records: tuple[str, ...] = ()


def load_states(value: object) -> dict[str, StateInput]:
    declarations = state_input_mapping(value)
    if not declarations:
        raise ValueError("states must map gas-state IDs to endpoint geometries")
    states = {}
    for written, document in declarations.items():
        state = parse_state_id(written)
        if (
            state is None
            or state.id == ELECTRON
            or state.phase != "gas"
            or state.state.kind != "ground"
        ):
            raise ValueError(f"{written!r} must identify a gas-phase ground state")
        states[state.id] = load_state_input(state, document)
    return states


def validate_state_fields(identifier: str, document: dict) -> None:
    """Check declared inputs without requiring an assignment or embedding a molecule."""
    state = parse_state_id(identifier)
    if state is None:
        raise ValueError(f"{identifier!r} must identify a physical state")
    if "initial_geometry" in document:
        validate_initial_geometry(identifier, document)
    Geometry.declared_fields(
        {key: value for key, value in document.items() if key not in _STATE_METADATA},
        charge=state.charge,
        name=identifier,
    )
    if "electronic_state" in document:
        _electronic_state(document["electronic_state"], identifier)
    if "geometry_source" in document:
        _geometry_source(document["geometry_source"])
    if "electronic_state_records" in document:
        _electronic_state_refs(document["electronic_state_records"], identifier)


_STATE_METADATA = {
    "electronic_state",
    "geometry_source",
    "electronic_state_records",
    "initial_geometry",
}


def _electronic_state(label: object, identifier: str) -> str:
    if not isinstance(label, str) or not label.strip():
        raise ValueError(f"{identifier}.electronic_state must state the target electronic state")
    return label


def load_state_input(state: StateCandidate, document: object) -> StateInput:
    """Read geometry and a term assignment for an already selected physical state."""
    if not isinstance(document, dict):
        raise ValueError(f"{state.id} requires a geometry and electronic_state")
    document = cast(dict, initial_geometry(state.id, document))
    label = _electronic_state(document.get("electronic_state"), state.id)
    geometry = Geometry.from_document(
        {key: value for key, value in document.items() if key not in _STATE_METADATA},
        charge=state.charge,
        name=state.id,
    )
    match_geometry(state, geometry, geometry.coordinates, units=geometry.units)
    source = (
        _geometry_source(document["geometry_source"]) if "geometry_source" in document else None
    )
    refs = _electronic_state_refs(document.get("electronic_state_records", []), state.id)
    return StateInput(state, geometry, label, source, refs)


def _electronic_state_refs(refs: object, identifier: str) -> tuple[str, ...]:
    if (
        not isinstance(refs, list)
        or not all(
            isinstance(ref, str) and re.fullmatch(r"record-ref:[0-9a-f]{64}", ref) for ref in refs
        )
        or len(refs) != len(set(refs))
    ):
        raise ValueError(
            f"{identifier}: electronic_state_records must identify unique scientific records"
        )
    return tuple(refs)


def _geometry_source(value: object) -> dict[str, str | int]:
    source = yamlio.mapping(
        value, "geometry_source", {"method", "seed", "rdkit_version", "structure_record"}
    )
    seed, version = source.get("seed"), source.get("rdkit_version")
    if (
        source.get("method") != EMBEDDING_METHOD
        or type(seed) is not int
        or not 1 <= seed <= MAX_SEED
        or not isinstance(version, str)
        or not version.strip()
    ):
        raise ValueError("geometry_source needs an ETKDG method, seed and RDKit version")
    reference = source.get("structure_record")
    if reference is not None and (
        not isinstance(reference, str) or not reference.startswith("record-ref:")
    ):
        raise ValueError(
            "geometry_source.structure_record must identify its original scientific record"
        )
    return {
        "method": EMBEDDING_METHOD,
        "seed": seed,
        "rdkit_version": version,
        **({"structure_record": reference} if reference is not None else {}),
    }


def nuclear_counts(geometry: Geometry) -> Counter[tuple[str, int | None]]:
    return Counter(zip(geometry.atoms, geometry.mass_numbers, strict=True))


def _rdkit() -> tuple[Any, Any]:
    try:
        chem, bonds = rdkit_modules("Chem", "Chem.rdDetermineBonds")
    except RDKitUnavailable as error:
        raise BackendError(f"molecular geometry checks: {error}") from error
    return chem, bonds


def match_geometry(
    state: StateCandidate,
    geometry: Geometry,
    coordinates: tuple[tuple[float, float, float], ...],
    *,
    units: str,
) -> None:
    """Check nuclear identity and declared stereo against Cartesian coordinates."""
    if dict(Counter(geometry.atoms)) != state.composition:
        raise ValueError(f"{state.id}: Cartesian atoms contradict the state composition")
    if not state.structure and len(geometry.atoms) == 1:
        if any(geometry.mass_numbers):
            raise ValueError(f"{state.id}: Cartesian mass numbers contradict the state structure")
        return
    chem, bonds = _rdkit()
    expected = _declared_molecule(chem, state, geometry)
    masses = _expected_counts(expected, geometry)
    if nuclear_counts(geometry) != masses:
        raise ValueError(f"{state.id}: Cartesian mass numbers contradict the state structure")
    if len(geometry.atoms) == 1:
        return
    observed = _cartesian_molecule(chem, bonds, state, geometry, coordinates, units)
    if expected is None and observed.GetNumBonds() == 1:
        return  # An otherwise unambiguous unlabelled diatomic.
    actual_graph = _nuclear_graph(chem, observed)
    expected_graph = _nuclear_graph(chem, expected) if expected is not None else None
    if expected_graph is None or _canonical_graph(chem, expected_graph) != _canonical_graph(
        chem, actual_graph
    ):
        raise ValueError(
            f"{state.id}: Cartesian geometry does not retain its declared connectivity"
        )
    stereo = _declared_stereo(chem, expected, state.id)
    if stereo:
        _match_stereo(chem, expected, expected_graph, observed, actual_graph, stereo, state.id)
    elif has_declared_stereo(state):
        raise ValueError(f"{state.id}: SMILES does not specify a supported stereochemical site")


def _cartesian_molecule(
    chem: Any,
    bonds: Any,
    state: StateCandidate,
    geometry: Geometry,
    coordinates: tuple[tuple[float, float, float], ...],
    units: str,
) -> Any:
    factor = BOHR_ANGSTROM if units == "bohr" else 1.0
    lines = [str(len(geometry.atoms)), "geometry"]
    lines.extend(
        f"{element} " + " ".join(f"{x * factor:.12f}" for x in row)
        for element, row in zip(geometry.atoms, coordinates, strict=True)
    )
    observed = chem.MolFromXYZBlock("\n".join(lines) + "\n")
    if observed is None:
        raise ValueError(f"{state.id}: invalid Cartesian geometry")
    bonds.DetermineConnectivity(observed, charge=state.charge, useVdw=True)
    for atom, mass in zip(observed.GetAtoms(), geometry.mass_numbers, strict=True):
        if mass is not None:
            atom.SetIsotope(mass)
    return observed


def nuclear_identity(
    state: StateCandidate, geometry: Geometry
) -> tuple[str | None, Counter[tuple[str, int | None]]]:
    if state.structure is None and len(geometry.atoms) < 3:
        return None, _expected_counts(None, geometry)
    chem, _ = _rdkit()
    molecule = _declared_molecule(chem, state, geometry)
    return _canonical_graph(chem, _nuclear_graph(chem, molecule)), _expected_counts(
        molecule, geometry
    )


def _declared_molecule(chem: Any, state: StateCandidate, geometry: Geometry) -> Any:
    if state.structure is None and len(geometry.atoms) < 3:
        return None
    if not state.structure or not state.structure.startswith("smiles:"):
        raise ValueError(f"{state.id}: this endpoint needs an explicit SMILES structure")
    molecule = chem.MolFromSmiles(state.structure.removeprefix("smiles:"))
    if molecule is None or chem.GetFormalCharge(molecule) != state.charge:
        raise ValueError(f"{state.id}: SMILES could not be read or contradicts the charge")
    for atom in molecule.GetAtoms():
        atom.SetAtomMapNum(0)
    expanded = chem.AddHs(molecule)
    if len(chem.GetMolFrags(expanded)) != 1:
        raise ValueError(f"{state.id}: supply isolated component geometries separately")

    return expanded


def _expected_counts(molecule: Any, geometry: Geometry) -> Counter[tuple[str, int | None]]:
    if molecule is None:
        return Counter((symbol, None) for symbol in geometry.atoms)
    return Counter((atom.GetSymbol(), atom.GetIsotope() or None) for atom in molecule.GetAtoms())


def _nuclear_graph(chem: Any, molecule: Any) -> Any:
    """A labelled adjacency graph independent of the Lewis representation."""
    graph = chem.RWMol()
    for atom in molecule.GetAtoms():
        node = chem.Atom(atom.GetAtomicNum())
        node.SetNoImplicit(True)
        node.SetIsotope(atom.GetIsotope())
        graph.AddAtom(node)
    for bond in molecule.GetBonds():
        graph.AddBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), chem.BondType.SINGLE)
    graph.UpdatePropertyCache(strict=False)
    return graph


def _canonical_graph(chem: Any, graph: Any) -> str:
    return str(chem.MolToSmiles(graph, canonical=True))


def _stereo_sites(chem: Any, molecule: Any) -> list:
    supported = {chem.StereoType.Atom_Tetrahedral, chem.StereoType.Bond_Double}
    return [site for site in chem.FindPotentialStereo(molecule) if site.type in supported]


def _declared_stereo(chem: Any, molecule: Any, state_id: str) -> dict:
    atom_types = {
        chem.ChiralType.CHI_UNSPECIFIED,
        chem.ChiralType.CHI_TETRAHEDRAL_CW,
        chem.ChiralType.CHI_TETRAHEDRAL_CCW,
    }
    bond_types = {
        chem.BondStereo.STEREONONE,
        chem.BondStereo.STEREOE,
        chem.BondStereo.STEREOZ,
        chem.BondStereo.STEREOCIS,
        chem.BondStereo.STEREOTRANS,
    }
    if (
        molecule.GetStereoGroups()
        or any(atom.GetChiralTag() not in atom_types for atom in molecule.GetAtoms())
        or any(bond.GetStereo() not in bond_types for bond in molecule.GetBonds())
    ):
        raise ValueError(
            f"{state_id}: only absolute tetrahedral and double-bond stereo is supported"
        )
    sites = _stereo_sites(chem, molecule)
    if any(site.specified != chem.StereoSpecified.Specified for site in sites):
        raise ValueError(f"{state_id}: specify the tetrahedral and double-bond stereochemistry")
    return {(site.type, site.centeredOn): site.descriptor for site in sites}


def _match_stereo(
    chem: Any,
    expected: Any,
    expected_graph: Any,
    observed: Any,
    actual_graph: Any,
    stereo: dict,
    state_id: str,
) -> None:
    """Perceive stereo afresh on the declared chemistry, using only mapped XYZ positions."""
    # XYZ supplies no bond-order or formal-charge assignments. Using any one
    # symmetry mapping could silently assign physically distinct Lewis sites.
    max_matches = 4096
    mappings = actual_graph.GetSubstructMatches(
        expected_graph, uniquify=False, maxMatches=max_matches + 1
    )
    if not mappings or len(mappings) > max_matches:
        raise ValueError(f"{state_id}: nuclear correspondence cannot be verified for stereo")
    inferred = set()
    xyz = observed.GetConformer()
    probe = chem.Mol(expected)
    probe.RemoveAllConformers()
    chem.RemoveStereochemistry(probe)
    for mapping in mappings:
        candidate = chem.Mol(probe)
        conformer = chem.Conformer(len(mapping))
        conformer.Set3D(True)
        for index, observed_index in enumerate(mapping):
            conformer.SetAtomPosition(index, xyz.GetAtomPosition(observed_index))
        candidate.AddConformer(conformer)
        chem.AssignStereochemistryFrom3D(candidate, replaceExistingTags=True)
        actual = {
            (site.type, site.centeredOn): site.descriptor
            for site in _stereo_sites(chem, candidate)
            if site.specified == chem.StereoSpecified.Specified
            and (
                site.type != chem.StereoType.Bond_Double
                or _defined_double_bond(candidate.GetBondWithIdx(site.centeredOn), conformer)
            )
        }
        inferred.add(tuple(actual.get(site) for site in stereo))
        if len(inferred) > 1:
            raise ValueError(f"{state_id}: nuclear correspondences give different stereochemistry")
    assignment = next(iter(inferred))
    if any(value is None for value in assignment):
        raise ValueError(f"{state_id}: Cartesian stereochemistry is indeterminate")
    if assignment != tuple(stereo.values()):
        raise ValueError(f"{state_id}: Cartesian geometry contradicts the declared stereochemistry")


def _defined_double_bond(bond: Any, conformer: Any) -> bool:
    """Exclude collinear or nearly perpendicular ligand planes from E/Z verification."""
    controls = bond.GetStereoAtoms()
    if len(controls) != 2:
        return False
    begin = conformer.GetAtomPosition(bond.GetBeginAtomIdx())
    end = conformer.GetAtomPosition(bond.GetEndAtomIdx())
    left, right = (conformer.GetAtomPosition(index) for index in controls)
    axis = end - begin
    ligands = (left - begin, right - end)
    normal_a, normal_b = (axis.CrossProduct(ligand) for ligand in ligands)
    lengths = normal_a.Length(), normal_b.Length()
    # A nearly collinear substituent has no reliable orientation around the axis.
    if any(
        normal_length <= 1e-6 * axis.Length() * ligand.Length()
        for normal_length, ligand in zip(lengths, ligands, strict=True)
    ):
        return False
    # RDKit can assign a sign even at 90 degrees. Require at least 15 degrees
    # of separation from that geometric boundary before comparing its assignment.
    return abs(normal_a.DotProduct(normal_b)) >= lengths[0] * lengths[1] * sin(radians(15))
