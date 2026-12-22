from pathlib import Path

import pandas as pd
from sklearn.pipeline import Pipeline

from dockassist.ml import (
    FEATURE_COLUMNS,
    _classifier_pipeline,
    _regression_pipeline,
    classify_from_csv,
    descriptor_frame,
    pca_projection,
    prepare_labelled_dataset,
    regress_from_csv,
)


ROOT = Path(__file__).resolve().parent.parent
EXAMPLE_BBB = ROOT / "data" / "example_bbb.csv"
EXAMPLE_SOLUBILITY = ROOT / "data" / "example_solubility.csv"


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


def test_classifier_pipelines_keep_scaler_inside():
    for kind in ("logistic_regression", "decision_tree", "svm_rbf", "random_forest"):
        pipeline = _classifier_pipeline(kind, balanced=True)
        assert isinstance(pipeline, Pipeline)
        assert list(pipeline.named_steps) == ["scaler", "model"]
        assert pipeline.named_steps["model"].class_weight == "balanced"


def test_example_bbb_dataset_trains_without_leakage():
    result = classify_from_csv(EXAMPLE_BBB, tune=False, balanced=True)
    assert result["n_molecules"] >= 40
    assert result["cv"]["strategy"] == "StratifiedKFold"
    assert result["cv"]["n_splits"] == 5
    assert result["leakage_control"]["scaler_inside_cv"] is True
    assert {model["id"] for model in result["models"]} == {
        "logistic_regression",
        "decision_tree",
        "svm_rbf",
        "random_forest",
    }
    for model in result["models"]:
        assert model["pipeline_steps"] == ["scaler", "model"]
        for metric in ("f1", "precision", "recall", "specificity", "roc_auc"):
            assert 0 <= model["metrics"][metric]["mean"] <= 1
        if model["id"] != "svm_rbf":
            assert len(model["feature_importance"]) == len(FEATURE_COLUMNS)
    assert any("binding" in note.lower() or "affinity" in note.lower() for note in result["notes"])
    assert any("specificity" in note.lower() for note in result["notes"])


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


def test_ridge_and_lasso_pipelines_and_cv_metrics():
    for kind in ("ridge", "lasso"):
        pipeline = _regression_pipeline(kind)
        assert list(pipeline.named_steps) == ["scaler", "model"]
    result = regress_from_csv(EXAMPLE_SOLUBILITY)
    assert result["task"] == "regression"
    assert result["cv"]["strategy"] == "KFold"
    assert result["cv"]["n_splits"] == 5
    assert {model["id"] for model in result["models"]} == {"ridge", "lasso"}
    for model in result["models"]:
        assert model["metrics"]["rmse"]["mean"] > 0
        assert model["pipeline_steps"] == ["scaler", "model"]
        assert len(model["feature_importance"]) == len(FEATURE_COLUMNS)
    assert any("affinity" in note.lower() or "qsar" in note.lower() for note in result["notes"])
