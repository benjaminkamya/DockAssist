from io import BytesIO

from fastapi.testclient import TestClient

from dockassist.app import app
from fixtures_pdb import sample_complex_pdb


client = TestClient(app)


def test_health_and_homepage():
    health = client.get("/api/health")
    assert health.status_code == 200
    assert health.json()["status"] == "ok"
    assert health.json()["version"] == "2.0.0"
    home = client.get("/")
    assert home.status_code == 200
    assert "DockAssist" in home.text
    assert "v2.0.0" in home.text
    assert "Diversity & ADMET" in home.text
    assert "Load example batch" in home.text
    assert "Group similar molecules" in home.text
    assert "Find similar groups" in home.text
    assert "Quick ADMET check" in home.text
    assert "Run ADMET check" in home.text
    assert "teaching-model estimates" in home.text
    assert "3Dmol" in home.text or "3dmol" in home.text.lower()
    assert 'id="batch-file"' in home.text
    assert 'id="choose-file"' in home.text
    batch_input = home.text.split('id="batch-file"', 1)[1][:180]
    assert "hidden" not in batch_input
    assert 'accept=".csv,text/csv"' not in home.text
    assert "Choose CSV" in home.text
    script = client.get("/static/app.js")
    assert script.status_code == 200
    assert 'batch-file").click' not in script.text
    assert "csvUploadError" in script.text
    assert "Protein & Complex Validation" in home.text
    assert 'id="complex-file"' in home.text
    assert 'id="choose-pdb"' in home.text
    complex_input = home.text.split('id="complex-file"', 1)[1][:180]
    assert "hidden" not in complex_input
    assert "Choose PDB" in home.text
    assert "1HVR" in home.text


def test_screen_smiles_returns_svg_and_descriptors():
    response = client.post("/api/screen", json={"query": "CCO", "type": "smiles"})
    assert response.status_code == 200
    payload = response.json()
    assert payload["ligand"]["smiles"]
    assert "<svg" in payload["svg"]
    assert payload["descriptors"]["heavy_atoms"] >= 2
    assert payload["lipinski"]["passes"] is True
    docking_rules = payload["docking"]["rules"]
    assert docking_rules
    assert {"label", "passed", "value", "threshold", "comparison", "explanation"} <= set(docking_rules[0])
    heavy = next(rule for rule in docking_rules if rule["id"] == "heavy_atoms")
    assert heavy["passed"] is False
    assert heavy["value"] < 5
    assert heavy["explanation"]
    assert payload["docking"]["failed"]
    assert payload["docking"]["failed"][0]["explanation"]


def test_screen_rejects_invalid_smiles():
    typed = client.post("/api/screen", json={"query": "C1=CC=CC=C1C(", "type": "smiles"})
    assert typed.status_code == 400
    assert "SMILES" in typed.json()["detail"]
    auto = client.post("/api/screen", json={"query": "C1=CC=CC=C1C("})
    assert auto.status_code == 400
    assert "SMILES" in auto.json()["detail"]


def test_sdf_endpoint_returns_molfile():
    posted = client.post("/api/sdf", json={"smiles": "CCO", "name": "ethanol"})
    assert posted.status_code == 200
    assert "$$$$" in posted.text
    assert "V2000" in posted.text or "V3000" in posted.text
    fetched = client.get("/api/sdf", params={"smiles": "CCO", "name": "ethanol"})
    assert fetched.status_code == 200
    assert "V2000" in fetched.text or "V3000" in fetched.text


def test_batch_upload_and_exports():
    csv_text = (
        "input,type,name\n"
        "CCO,smiles,Ethanol\n"
        "CC(=O)OC1=CC=CC=C1C(=O)O,smiles,Aspirin\n"
        "C1=CC=CC=C1C(,smiles,Broken\n"
        "CCO,smiles,Ethanol again\n"
    )
    response = client.post(
        "/api/batch",
        files={"file": ("ligands.csv", BytesIO(csv_text.encode()), "text/csv")},
    )
    assert response.status_code == 200
    payload = response.json()
    assert payload["summary"]["screened"] == 2
    assert payload["summary"]["skipped"] == 1
    assert payload["summary"]["duplicates_removed"] == 1
    ethanol = next(row for row in payload["results"] if row["name"] == "Ethanol")
    aspirin = next(row for row in payload["results"] if row["name"] == "Aspirin")
    assert ethanol["docking_flags"] >= 1
    assert ethanol["docking_rules"]
    failed = [rule for rule in ethanol["docking_rules"] if not rule["passed"]]
    assert failed
    assert all(rule["comparison"] and rule["explanation"] for rule in failed)
    assert aspirin["docking_flags"] == 0
    assert all(rule["passed"] for rule in aspirin["docking_rules"])

    csv_export = client.post("/api/batch/export/csv", json={"molecules": payload["results"]})
    assert csv_export.status_code == 200
    assert "Aspirin" in csv_export.text
    assert "docking_rules" not in csv_export.text

    sdf_export = client.post("/api/batch/export/sdf", json={"molecules": payload["results"]})
    assert sdf_export.status_code == 200
    assert sdf_export.text.count("$$$$") == 2


def test_batch_upload_accepts_excel_csv_mime_and_bom():
    csv_text = "input,type,name\nCCO,smiles,Ethanol\n"
    bom_csv = ("\ufeff" + csv_text).encode("utf-8")
    response = client.post(
        "/api/batch",
        files={"file": ("ligands.csv", BytesIO(bom_csv), "application/vnd.ms-excel")},
    )
    assert response.status_code == 200
    assert response.json()["summary"]["screened"] == 1
    assert response.json()["results"][0]["name"] == "Ethanol"


def test_batch_upload_rejects_empty_file():
    response = client.post(
        "/api/batch",
        files={"file": ("empty.csv", BytesIO(b""), "text/csv")},
    )
    assert response.status_code == 400
    assert "empty" in response.json()["detail"].lower()


def test_pca_endpoint():
    response = client.post("/api/ml/pca", json={
        "smiles": ["CCO", "c1ccccc1", "CC(=O)O", "CCN"],
        "names": ["ethanol", "benzene", "acetic", "ethylamine"],
    })
    assert response.status_code == 200
    payload = response.json()
    assert len(payload["points"]) == 4
    assert "pc1" in payload["explained_variance_ratio"]
    assert payload["kmeans"]["k"] == 3
    assert "silhouette" in payload["kmeans"]


def test_score_batch_endpoint_returns_bbb_and_logs():
    response = client.post("/api/ml/score-batch", json={
        "molecules": [
            {"name": "Aspirin", "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"},
            {"name": "Caffeine", "smiles": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"},
            {"name": "Broken", "smiles": "C1=CC=CC=C1C("},
        ]
    })
    assert response.status_code == 200
    payload = response.json()
    assert payload["n_molecules"] == 2
    assert payload["errors"]
    assert payload["bbb_model"] == "logistic_regression"
    assert payload["solubility_model"] == "ridge"
    row = payload["results"][0]
    assert row["bbb_prediction"] in {"BBB+", "BBB-"}
    assert 0 <= row["bbb_probability"] <= 1
    assert "predicted_logs" in row
    assert "passes_lipinski" in row
    assert "docking_ready" in row
    assert any("teaching" in note.lower() or "admet" in note.lower() for note in payload["notes"])


def test_score_batch_rejects_empty_and_invalid_molecules():
    empty = client.post("/api/ml/score-batch", json={"molecules": []})
    assert empty.status_code == 400
    invalid_only = client.post("/api/ml/score-batch", json={
        "molecules": [{"name": "Broken", "smiles": "not-a-smiles-$$$"}],
    })
    assert invalid_only.status_code == 400


def test_score_batch_csv_export():
    body = {
        "molecules": [
            {"name": "Aspirin", "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"},
            {"name": "Ibuprofen", "smiles": "CC(C)Cc1ccc(C(C)C(=O)O)cc1"},
        ]
    }
    scored = client.post("/api/ml/score-batch", json=body)
    assert scored.status_code == 200
    exported = client.post("/api/ml/score-batch/export", json=body)
    assert exported.status_code == 200
    assert "bbb_prediction" in exported.text
    assert "predicted_logs" in exported.text
    assert "Aspirin" in exported.text


def test_removed_coursework_endpoints_are_gone():
    assert client.post("/api/ml/classify-json", json={"use_example": True}).status_code == 404
    assert client.get("/api/ml/example").status_code == 404


def test_complex_upload_validation_and_cleaned_download():
    pdb_text = sample_complex_pdb()
    response = client.post(
        "/api/complex/validate-upload",
        files={"file": ("complex.pdb", BytesIO(pdb_text.encode()), "chemical/x-pdb")},
        data={"ligand_code": "BEN"},
    )
    assert response.status_code == 200
    payload = response.json()
    assert payload["pocket"]["ligand"]["code"] == "BEN"
    assert payload["checklist"][0]["badge"] in {"Ready", "Needs Prep", "Note"}
    assert payload["waters"]["pocket_count"] == 1
    assert "pdb_text" in payload

    cleaned = client.post(
        "/api/complex/cleaned",
        json={"pdb_text": pdb_text, "ligand_code": "BEN", "ligand_chain": "A", "ligand_resseq": 101},
    )
    assert cleaned.status_code == 200
    assert "HOH" not in cleaned.text
    assert "BEN" in cleaned.text


def test_complex_precheck_and_invalid_pdb_id(monkeypatch):
    pdb_text = sample_complex_pdb()

    def fake_fetch(pdb_id: str) -> str:
        assert pdb_id == "1HVR"
        return pdb_text

    monkeypatch.setattr("dockassist.complex.fetch_pdb_text", fake_fetch)
    checked = client.post("/api/complex/validate", json={"pdb_id": "1HVR", "ligand_code": "BEN"})
    assert checked.status_code == 200
    pre = client.post("/api/complex/precheck", json={
        "pdb_id": "1HVR",
        "ligand_code": "BEN",
        "candidate": "CCO",
        "candidate_type": "smiles",
    })
    assert pre.status_code == 200
    body = pre.json()["precheck"]
    assert body["prep"]["minimisation"]["ok"] is True
    assert "pH 7.4" in body["prep"]["protonation"]
    assert "Gasteiger" in body["prep"]["charges"]

    bad = client.post("/api/complex/validate", json={"pdb_id": "ZZ"})
    assert bad.status_code == 400


def test_complex_examples_are_listed():
    response = client.get("/api/complex/examples")
    assert response.status_code == 200
    ids = {item["pdb_id"] for item in response.json()["examples"]}
    assert {"1HVR", "3PTB", "4PH9"} <= ids
