"""Create optional starting coordinates for an already identified endpoint."""

from __future__ import annotations

from importlib import import_module
from typing import Any

from reactgen import yamlio
from reactgen.chemistry import parse_state_id
from reactgen.structure import StructureUnavailable, structure_key
from reactgen_compute.psi4 import BackendError

EMBEDDING_METHOD = "etkdgv3"
MAX_SEED = 2**31 - 1


def validate_initial_geometry(identifier: str, document: dict) -> dict:
    """Validate a seed declaration without running RDKit or generating coordinates."""
    source = yamlio.mapping(
        document["initial_geometry"], "initial_geometry", {"method", "seed", "structure_record"}
    )
    seed = source.get("seed")
    if (
        source.get("method") != EMBEDDING_METHOD
        or type(seed) is not int
        or not 1 <= seed <= MAX_SEED
    ):
        raise ValueError(f"{identifier}: initial_geometry needs etkdgv3 and a positive 32-bit seed")
    declared = yamlio.mapping(
        document,
        identifier,
        {"initial_geometry", "multiplicity", "electronic_state"},
    )
    state = parse_state_id(identifier)
    if state is None:
        raise ValueError(f"{identifier}: initial geometry needs a physical state")
    reference = source.get("structure_record")
    if reference is not None and (
        not isinstance(reference, str) or not reference.startswith("record-ref:")
    ):
        raise ValueError(
            "initial geometry structure_record must reference its original scientific record"
        )
    return declared


def initial_geometry(identifier: str, document: object) -> object:
    """Generate one reproducible starting conformer inside the calculation worker."""
    if not isinstance(document, dict) or "initial_geometry" not in document:
        return document
    declared = validate_initial_geometry(identifier, document)
    source = declared["initial_geometry"]
    state = parse_state_id(identifier)
    if state is None or not (state.structure or "").startswith("smiles:"):
        raise ValueError(
            f"{identifier}: ETKDG needs an explicit SMILES structure; supply coordinates"
        )
    try:
        smiles = structure_key(state)
    except StructureUnavailable as error:
        raise BackendError(f"{identifier}: {error}") from error
    if smiles is None:
        raise ValueError(f"{identifier}: add a verified SMILES structure or supply coordinates")
    molecule = _embed(identifier, smiles, source["seed"])
    atoms = tuple(molecule.GetAtoms())
    reference = source.get("structure_record")
    return {
        **{key: value for key, value in declared.items() if key != "initial_geometry"},
        "atoms": [atom.GetSymbol() for atom in atoms],
        "mass_numbers": [atom.GetIsotope() or None for atom in atoms],
        "geometry": molecule.GetConformer().GetPositions().tolist(),
        "units": "angstrom",
        "geometry_source": {
            "method": EMBEDDING_METHOD,
            "seed": source["seed"],
            "rdkit_version": import_module("rdkit").__version__,
            **({"structure_record": reference} if reference is not None else {}),
        },
    }


def _embed(identifier: str, smiles: str, seed: int) -> Any:
    try:
        chem = import_module("rdkit.Chem")
        embed = import_module("rdkit.Chem.rdDistGeom")
    except (ImportError, OSError) as error:
        raise BackendError("ETKDG requires an available RDKit installation") from error
    molecule = chem.AddHs(chem.MolFromSmiles(smiles))
    if len(chem.GetMolFrags(molecule)) != 1:
        raise ValueError(f"{identifier}: supply coordinates for a single connected endpoint")
    options = embed.ETKDGv3()
    options.randomSeed = seed
    options.enforceChirality = True
    try:
        conformer = embed.EmbedMolecule(molecule, options)
    except (RuntimeError, ValueError) as error:
        raise ValueError(
            f"{identifier}: ETKDG could not embed this structure; supply coordinates"
        ) from error
    if conformer < 0:
        raise ValueError(f"{identifier}: ETKDG could not embed this structure; supply coordinates")
    return molecule
