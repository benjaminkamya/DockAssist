from io import BytesIO

from fastapi.testclient import TestClient

from dockassist.app import app


client = TestClient(app)


def test_health_and_homepage():
    health = client.get("/api/health")
    assert health.status_code == 200
    assert health.json()["status"] == "ok"
    home = client.get("/")
    assert home.status_code == 200
    assert "DockAssist" in home.text
    assert "ML explorer" in home.text


def test_screen_smiles_returns_svg_and_descriptors():
    response = client.post("/api/screen", json={"query": "CCO", "type": "smiles"})
    assert response.status_code == 200
    payload = response.json()
    assert payload["ligand"]["smiles"]
    assert "<svg" in payload["svg"]
    assert payload["descriptors"]["heavy_atoms"] >= 2
    assert payload["lipinski"]["passes"] is True


def test_screen_rejects_invalid_smiles():
    typed = client.post("/api/screen", json={"query": "C1=CC=CC=C1C(", "type": "smiles"})
    assert typed.status_code == 400
    assert "SMILES" in typed.json()["detail"]
    auto = client.post("/api/screen", json={"query": "C1=CC=CC=C1C("})
    assert auto.status_code == 400
    assert "SMILES" in auto.json()["detail"]


def test_sdf_endpoint_returns_molfile():
    response = client.post("/api/sdf", json={"smiles": "CCO", "name": "ethanol"})
    assert response.status_code == 200
    assert "$$$$" in response.text
    assert "V2000" in response.text or "V3000" in response.text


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

    csv_export = client.post("/api/batch/export/csv", json={"molecules": payload["results"]})
    assert csv_export.status_code == 200
    assert "Aspirin" in csv_export.text

    sdf_export = client.post("/api/batch/export/sdf", json={"molecules": payload["results"]})
    assert sdf_export.status_code == 200
    assert sdf_export.text.count("$$$$") == 2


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


def test_classify_example_dataset():
    response = client.post("/api/ml/classify-json", json={"use_example": True, "tune": False})
    assert response.status_code == 200
    payload = response.json()
    assert payload["cv"]["n_splits"] == 5
    assert len(payload["models"]) == 4
    assert "specificity" in payload["models"][0]["metrics"]
    assert "precision" in payload["models"][0]["metrics"]
    assert "recall" in payload["models"][0]["metrics"]


def test_regression_example_dataset():
    response = client.post(
        "/api/ml/classify-json",
        json={"example": "solubility", "task": "regression"},
    )
    assert response.status_code == 200
    payload = response.json()
    assert payload["task"] == "regression"
    assert {model["id"] for model in payload["models"]} == {"ridge", "lasso"}
    assert "rmse" in payload["models"][0]["metrics"]
    assert "r2" in payload["models"][0]["metrics"]
