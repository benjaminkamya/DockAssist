import pytest

from dockassist.complex import (
    classify_waters,
    cleaned_receptor_pdb,
    find_chain_breaks,
    list_organic_ligands,
    parse_pdb,
    precheck_candidate,
    receptor_flags,
    validate_complex,
)
from fixtures_pdb import sample_complex_pdb


def test_parse_pdb_reads_header_resolution_and_atoms():
    parsed = parse_pdb(sample_complex_pdb(), pdb_id="TEST")
    assert parsed.pdb_id == "TEST"
    assert parsed.resolution == 2.8
    assert "X-RAY" in parsed.method
    assert parsed.missing_residues == ["GLY A 6"]
    assert any(atom.resname == "BEN" for atom in parsed.atoms)
    assert any(atom.altloc == "B" for atom in parsed.atoms)


def test_receptor_flags_cover_prep_issues():
    parsed = parse_pdb(sample_complex_pdb())
    flags = {item["id"]: item for item in receptor_flags(parsed)}
    assert flags["crystal_waters"]["value"] == 2
    assert flags["crystal_waters"]["passed"] is False
    assert flags["polymer_chains"]["details"]["chains"] == ["A", "B"]
    assert flags["alternate_conformations"]["value"] >= 2
    assert "BEN" in flags["hetero_groups"]["details"]["ligands"]
    assert "ZN" in flags["hetero_groups"]["details"]["additives"]
    assert flags["resolution"]["passed"] is False
    assert flags["missing_residues"]["value"] == 1
    assert flags["hydrogens"]["passed"] is False
    assert "pH 7.4" in flags["hydrogens"]["explanation"]


def test_hydrogens_pass_when_present():
    parsed = parse_pdb(sample_complex_pdb(hydrogens=True, resolution="1.80"))
    flags = {item["id"]: item for item in receptor_flags(parsed)}
    assert flags["hydrogens"]["passed"] is True
    assert flags["resolution"]["passed"] is True


def test_chain_break_detects_residue_gap():
    parsed = parse_pdb(sample_complex_pdb())
    breaks = find_chain_breaks(parsed.atoms)
    assert any(item["chain"] == "A" and "backbone jumps" in item["reason"] for item in breaks)


def test_pocket_waters_are_separated_from_bulk():
    parsed = parse_pdb(sample_complex_pdb())
    ligand = list_organic_ligands(parsed.atoms)[0]
    waters = classify_waters(parsed.atoms, ligand)
    assert waters["total"] == 2
    assert waters["pocket_count"] == 1
    assert waters["bulk_count"] == 1
    assert waters["pocket"][0]["resseq"] == 201


def test_validate_complex_builds_student_checklist_and_box():
    report = validate_complex(sample_complex_pdb(), pdb_id="TEST", ligand_code="BEN")
    assert report["needs_ligand_choice"] is False
    assert report["pocket"]["ligand"]["code"] == "BEN"
    assert report["pocket"]["box"]["center_x"]
    assert "center_x" in report["pocket"]["vina_config"]
    assert report["pocket"]["residues"]
    assert report["waters"]["pocket_count"] == 1
    badges = {item["badge"] for item in report["checklist"]}
    assert badges <= {"Ready", "Needs Prep", "Note"}
    assert [item["step"] for item in report["checklist"]] == list(range(1, 9))
    assert report["checklist"][7]["badge"] == "Note"
    assert "HOH" not in report["cleaned_pdb"]
    assert "ZN" not in report["cleaned_pdb"]
    assert "BEN" in report["cleaned_pdb"]
    assert "ATOM" in report["cleaned_pdb"]


def test_cleaned_receptor_strips_waters_and_unused_hetatms():
    text = sample_complex_pdb()
    parsed = parse_pdb(text)
    ligand = list_organic_ligands(parsed.atoms)[0]
    cleaned = cleaned_receptor_pdb(text, ligand)
    assert "HOH" not in cleaned
    assert "SO4" not in cleaned
    assert "BEN" in cleaned


def test_ligand_precheck_reports_prep_reminders():
    report = validate_complex(sample_complex_pdb(), ligand_code="BEN")
    precheck = precheck_candidate("c1ccccc1", report["pocket"], candidate_type="smiles")
    assert precheck["descriptors"]["rotatable_bonds"] == 0
    assert precheck["prep"]["minimisation"]["ok"] is True
    assert precheck["prep"]["minimisation"]["method"] in {"MMFF", "UFF"}
    assert "pH 7.4" in precheck["prep"]["protonation"]
    assert "Gasteiger" in precheck["prep"]["charges"]
    assert "not a binding-affinity" in precheck["limitation"]
    assert precheck["insights"]


def test_invalid_pdb_text_raises():
    with pytest.raises(ValueError, match="ATOM or HETATM"):
        parse_pdb("HEADER only\n")
