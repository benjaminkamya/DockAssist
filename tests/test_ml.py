from pathlib import Path

import pandas as pd
from sklearn.pipeline import Pipeline

from dockassist.ml import (
    FEATURE_COLUMNS,
    _classifier_pipeline,
    _regression_pipeline,
    descriptor_frame,
    pca_projection,
    prepare_labelled_dataset,
    score_batch_molecules,
)


ROOT = Path(__file__).resolve().parent.parent
EXAMPLE_BBB = ROOT / "data" / "example_bbb.csv"


def test_pca_returns_two_components_loadings_and_kmeans():
    smiles = ["CCO", "CC(=O)O", "c1ccccc1", "CC(=O)OC1=CC=CC=C1C(=O)O", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"]
    frame = descriptor_frame(smiles, ["ethanol", "acetic", "benzene", "aspirin", "caffeine"])
    result = pca_projection(frame, k=2)
    assert result["n_molecules"] == 5
    assert 0 < result["explained_variance_ratio"]["pc1"] <= 1
    assert len(result["points"]) == 5
    assert {row["feature"] for row in result["loadings"]} == set(FEATURE_COLUMNS)
    assert result["kmeans"]["k"] == 2
    assert result["kmeans"]["silhouette"] is not None
    assert {point["cluster"] for point in result["points"]} <= {0, 1}
    assert [row["k"] for row in result["kmeans"]["elbow"]] == [2, 3, 4]


def test_scoring_pipelines_keep_scaler_inside():
    bbb = _classifier_pipeline("logistic_regression", balanced=True)
    solubility = _regression_pipeline("ridge")
    assert isinstance(bbb, Pipeline)
    assert list(bbb.named_steps) == ["scaler", "model"]
    assert bbb.named_steps["model"].class_weight == "balanced"
    assert list(solubility.named_steps) == ["scaler", "model"]


def test_labelled_dataset_rejects_non_binary_target():
    table = pd.DataFrame({
        "smiles": ["CCO", "CCC", "CCCO", "CCCCO", "c1ccccc1", "CCN", "CCCl", "CCBr", "CCF", "CCI"],
        "target": [0.2, 1.4, 0.1, 1.8, 0.3, 1.1, 0.4, 1.2, 0.5, 1.3],
    })
    try:
        prepare_labelled_dataset(table, target_column="target")
        raised = False
    except ValueError:
        raised = True
    assert raised


def test_score_batch_molecules_combines_screening_and_predictions():
    payload = score_batch_molecules([
        {"name": "Aspirin", "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"},
        {"name": "Metformin", "smiles": "CN(C)C(=N)N=C(N)N"},
    ])
    assert payload["n_molecules"] == 2
    assert payload["bbb_model"] == "logistic_regression"
    assert payload["solubility_model"] == "ridge"
    names = {row["name"] for row in payload["results"]}
    assert names == {"Aspirin", "Metformin"}
    assert payload["results"][0]["rank"] == 1
    assert all(row["bbb_prediction"] in {"BBB+", "BBB-"} for row in payload["results"])
    assert EXAMPLE_BBB.exists()
