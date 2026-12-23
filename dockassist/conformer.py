"""2D depictions and docking-ready 3D conformers."""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

from dockassist.core import to_mol


def mol_svg(smiles: str, width: int = 420, height: int = 280) -> str:
    """Return a crisp 2D SVG depiction of a SMILES string."""
    molecule = to_mol(smiles)
    rdMolDescriptors.CalcMolFormula(molecule)  # force sanitisation side effects
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    options = drawer.drawOptions()
    options.clearBackground = True
    options.bondLineWidth = 2
    options.padding = 0.08
    drawer.DrawMolecule(molecule)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    if svg.startswith("<?xml"):
        svg = svg.split("?>", 1)[-1].strip()
    return svg


def embed_conformer(smiles: str, seed: int = 0xC0FFEE) -> Chem.Mol:
    """Generate a 3D conformer with ETKDGv3 and MMFF, falling back to UFF."""
    molecule = Chem.AddHs(to_mol(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    status = AllChem.EmbedMolecule(molecule, params)
    if status != 0:
        params.useRandomCoords = True
        status = AllChem.EmbedMolecule(molecule, params)
    if status != 0:
        raise ValueError("RDKit could not generate a 3D conformer for this molecule.")

    try:
        mmff_status = AllChem.MMFFOptimizeMolecule(molecule, maxIters=400)
    except Exception:
        mmff_status = -1
    if mmff_status != 0:
        try:
            AllChem.UFFOptimizeMolecule(molecule, maxIters=400)
        except Exception as error:
            raise ValueError("RDKit could not optimise a 3D conformer.") from error
    return molecule


def mol_to_sdf(smiles: str, name: str = "ligand") -> str:
    """Return a single-molecule SDF block with a 3D conformer."""
    molecule = embed_conformer(smiles)
    molecule.SetProp("_Name", name or "ligand")
    molecule.SetProp("SMILES", smiles)
    block = Chem.MolToMolBlock(molecule)
    return f"{block.rstrip()}\n$$$$\n"


def molecules_to_sdf(records: list[dict]) -> str:
    """Build a multi-molecule SDF from screened rows with name and smiles."""
    blocks = []
    errors = []
    for record in records:
        smiles = str(record.get("smiles") or "").strip()
        name = str(record.get("name") or "ligand")
        try:
            blocks.append(mol_to_sdf(smiles, name).rstrip())
        except ValueError as error:
            errors.append(f"{name}: {error}")
    if not blocks:
        detail = "; ".join(errors) if errors else "No molecules were provided."
        raise ValueError(f"Could not generate any 3D conformers. {detail}")
    return "\n".join(blocks) + "\n"
