import pytest

from dockassist.core import (
    DOCKING_CHECKS,
    Ligand,
    canonical,
    detect_input_type,
    docking_rule_results,
    from_smiles,
    guess_type,
    screen,
    screen_report,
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


def test_near_zero_logp_is_not_negative_zero():
    row = screen(from_smiles("CCO"))
    assert row["logp"] == 0
    logp_rule = next(rule for rule in docking_rule_results(row) if rule["id"] == "logp")
    assert logp_rule["comparison"].startswith("0 ")
    assert "-0" not in logp_rule["comparison"]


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


def _rules_by_id(smiles: str) -> dict:
    row = screen(from_smiles(smiles))
    return {rule["id"]: rule for rule in docking_rule_results(row)}


def test_docking_rules_include_value_threshold_and_explanation():
    report = screen_report(from_smiles(ASPIRIN))
    rules = report["docking"]["rules"]
    assert len(rules) == len(DOCKING_CHECKS)
    assert report["docking"]["flags"] == 0
    assert report["docking"]["failed"] == []
    for rule in rules:
        assert rule["label"]
        assert rule["passed"] is True
        assert "value" in rule
        assert rule["threshold"]
        assert " vs " in rule["comparison"]
        assert rule["explanation"]
        assert str(rule["value"]) in rule["comparison"] or f"{rule['value']:g}" in rule["comparison"]


def test_tiny_ligand_flags_low_mw_and_heavy_atoms():
    rules = _rules_by_id("CCO")
    assert rules["molecular_weight"]["passed"] is False
    assert rules["molecular_weight"]["value"] < 100
    assert "100" in rules["molecular_weight"]["threshold"]
    assert "fragment" in rules["molecular_weight"]["explanation"].lower()
    assert rules["heavy_atoms"]["passed"] is False
    assert rules["heavy_atoms"]["value"] < 5
    assert "specific" in rules["heavy_atoms"]["explanation"].lower()


def test_large_ligand_flags_high_molecular_weight():
    smiles = (
        "CCC(C)N1N=CN(C1=O)c1ccc(cc1)N1CCN(CC1)c1ccc(OC[C@H]2CO[C@@]"
        "(Cn3cncn3)(O2)c2ccc(Cl)cc2Cl)cc1"
    )
    rules = _rules_by_id(smiles)
    assert rules["molecular_weight"]["passed"] is False
    assert rules["molecular_weight"]["value"] > 600
    assert "pocket" in rules["molecular_weight"]["explanation"].lower()


def test_out_of_range_logp_explanations():
    high = _rules_by_id(
        "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O"
    )
    assert high["logp"]["passed"] is False
    assert high["logp"]["value"] > 6
    assert "solubility" in high["logp"]["explanation"].lower()

    low = _rules_by_id("CN(C)C(=N)N=C(N)N")
    assert low["logp"]["passed"] is False
    assert low["logp"]["value"] < -1
    assert "desolvation" in low["logp"]["explanation"].lower()


def test_high_tpsa_and_rotatable_bonds_are_explained():
    sucrose = _rules_by_id(
        "OC[C@H]1O[C@@](CO)(O[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@@H](O)[C@@H]1O"
    )
    assert sucrose["tpsa"]["passed"] is False
    assert sucrose["tpsa"]["value"] > 140
    assert "desolvation" in sucrose["tpsa"]["explanation"].lower() or "water" in sucrose["tpsa"]["explanation"].lower()

    peg = _rules_by_id("OCCOCCOCCOCCOCCOCCOCCOCCOCCOCCOCCOCCOCCOCCOCCOCCO")
    assert peg["rotatable_bonds"]["passed"] is False
    assert peg["rotatable_bonds"]["value"] > 15
    explanation = peg["rotatable_bonds"]["explanation"].lower()
    assert "conformational" in explanation or "pose" in explanation
