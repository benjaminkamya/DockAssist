from rdkit import Chem

from dockassist.conformer import embed_conformer, mol_svg, mol_to_sdf, molecules_to_sdf


def test_svg_depiction_contains_svg_root():
    svg = mol_svg("CCO")
    assert "<svg" in svg
    assert "ethanol" not in svg.lower()


def test_etkdg_conformer_has_3d_coordinates():
    molecule = embed_conformer("CCO")
    assert molecule.GetNumConformers() == 1
    conf = molecule.GetConformer()
    assert conf.Is3D()
    zs = [conf.GetAtomPosition(i).z for i in range(molecule.GetNumAtoms())]
    assert any(abs(z) > 1e-3 for z in zs)


def test_single_sdf_export_is_readable():
    sdf = mol_to_sdf("CC(=O)OC1=CC=CC=C1C(=O)O", "Aspirin")
    assert "$$$$" in sdf
    mol = Chem.MolFromMolBlock(sdf.split("$$$$")[0], removeHs=False)
    assert mol is not None
    assert mol.GetNumConformers() == 1


def test_multi_molecule_sdf_export():
    sdf = molecules_to_sdf([
        {"name": "Ethanol", "smiles": "CCO"},
        {"name": "Aspirin", "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"},
    ])
    assert sdf.count("$$$$") == 2
