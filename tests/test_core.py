import pytest

from dockassist.core import (
    Ligand,
    canonical,
    detect_input_type,
    from_smiles,
    guess_type,
    screen,
    to_mol,
)


ASPIRIN = "CC(=O)OC1=CC=CC=C1C(=O)O"


def test_canonical_smiles_are_stable():
    assert canonical(ASPIRIN) == canonical("CC(=O)Oc1ccccc1C(=O)O")


def test_invalid_smiles_raise():
    with pytest.raises(ValueError, match="Invalid or empty SMILES"):
        to_mol("C1=CC=CC=C1C(")


def test_guess_type_detects_cid_smiles_and_name():
    assert guess_type("2244") == "cid"
    assert guess_type(ASPIRIN) == "smiles"
    assert guess_type("ibuprofen") == "name"


def test_detect_input_type_recognises_pdb_ids():
    assert detect_input_type("1HSG") == "pdb"
    assert detect_input_type("CCO") == "smiles"
    assert detect_input_type("C1=CC=CC=C1C(") == "smiles"
    assert detect_input_type("ibuprofen") == "name"


def test_screen_aspirin_lipinski_and_descriptors():
    ligand = from_smiles(ASPIRIN)
    row = screen(ligand)
    assert row["molecular_weight"] == pytest.approx(180.16, abs=0.1)
    assert row["hbd"] == 1
    assert row["hba"] == 3
    assert row["passes_lipinski"] is True
    assert row["lipinski_violations"] == 0
    assert "smiles" in row


def test_screen_large_ligand_fails_lipinski():
    # Itraconazole is a classic Lipinski failure in the example set.
    ligand = Ligand(
        "Itraconazole",
        "SMILES",
        "itraconazole",
        canonical(
            "CCC(C)N1N=CN(C1=O)c1ccc(cc1)N1CCN(CC1)c1ccc(OC[C@H]2CO[C@@](Cn3cncn3)(O2)c2ccc(Cl)cc2Cl)cc1"
        ),
    )
    row = screen(ligand)
    assert row["molecular_weight"] > 500
    assert row["passes_lipinski"] is False
    assert row["lipinski_violations"] >= 2
