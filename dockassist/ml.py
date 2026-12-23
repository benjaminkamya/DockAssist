"""Unsupervised chemical-space analysis and leakage-free supervised models.

Pipelines keep StandardScaler inside cross-validation so test folds never
influence scaling. Classification uses stratified CV; regression uses K-fold
CV. Teaching-set scores are illustrative, not validated QSAR performance.
"""

from __future__ import annotations

from io import StringIO
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import Lasso, LogisticRegression, Ridge
from sklearn.metrics import (
    confusion_matrix,
    f1_score,
    make_scorer,
    precision_score,
    recall_score,
    silhouette_score,
)
from sklearn.model_selection import GridSearchCV, KFold, StratifiedKFold, cross_validate
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from sklearn.tree import DecisionTreeClassifier

from dockassist.core import DESCRIPTORS, DESCRIPTOR_LABELS, Ligand, canonical, screen

FEATURE_COLUMNS = list(DESCRIPTORS)
SMILES_COLUMNS = ("smiles", "SMILES", "canonical_smiles", "input")
NAME_COLUMNS = ("name", "compound", "title", "molecule")
CLASS_TARGET_HINTS = (
    "target", "label", "y", "class", "bbb_permeable", "bbb", "soluble",
    "active", "toxic", "druglike", "drug_like",
)
REGRESSION_TARGET_HINTS = (
    "logs", "logS", "solubility", "logp_exp", "activity", "value", "y", "target",
)

SCIENTIFIC_NOTE = (
    "These models learn a user-supplied label from RDKit descriptors. "
    "They do not predict docking scores, binding affinity, pose accuracy or "
    "clinical efficacy. Cross-validated scores on a small teaching set are "
    "unstable and must not be treated as a validated QSAR model. Scaling is "
    "fit inside each training fold through sklearn.pipeline.Pipeline so that "
    "held-out molecules never leak into StandardScaler."
)

CLASSIFIERS = (
    ("logistic_regression", "Logistic Regression"),
    ("decision_tree", "Decision Tree"),
    ("svm_rbf", "RBF SVM"),
    ("random_forest", "Random Forest"),
)


def descriptor_frame(smiles_list: list[str], names: list[str] | None = None) -> pd.DataFrame:
    rows = []
    for index, smiles in enumerate(smiles_list):
        mol_smiles = canonical(smiles)
        ligand = Ligand(
            names[index] if names else f"mol_{index + 1}",
            "SMILES",
            smiles,
            mol_smiles,
        )
        rows.append(screen(ligand))
    if not rows:
        raise ValueError("No valid molecules were available for featurisation.")
    frame = pd.DataFrame(rows)
    return frame.drop_duplicates(subset="smiles").reset_index(drop=True)


def _cluster_scan(features: np.ndarray, k: int) -> dict:
    """K-Means on standardised descriptors, with elbow and silhouette guides."""
    n_samples = len(features)
    max_k = min(6, n_samples - 1)
    if max_k < 2:
        raise ValueError("K-Means needs at least three molecules.")
    chosen = int(min(max(k, 2), max_k))

    elbow = []
    for candidate in range(2, max_k + 1):
        model = KMeans(n_clusters=candidate, n_init=10, random_state=42)
        labels = model.fit_predict(features)
        silhouette = (
            float(silhouette_score(features, labels))
            if len(set(labels)) > 1 and n_samples > candidate
            else None
        )
        elbow.append({
            "k": candidate,
            "inertia": round(float(model.inertia_), 3),
            "silhouette": None if silhouette is None else round(silhouette, 4),
        })

    fitted = KMeans(n_clusters=chosen, n_init=10, random_state=42)
    labels = fitted.fit_predict(features)
    selected = next(row for row in elbow if row["k"] == chosen)
    best = max(
        (row for row in elbow if row["silhouette"] is not None),
        key=lambda row: row["silhouette"],
        default=selected,
    )
    return {
        "k": chosen,
        "labels": [int(label) for label in labels],
        "inertia": selected["inertia"],
        "silhouette": selected["silhouette"],
        "suggested_k_by_silhouette": best["k"],
        "elbow": elbow,
        "note": (
            "K-Means was fit on StandardScaler descriptors, not on the PCA "
            "coordinates. Use the elbow plot of inertia and the silhouette "
            "score as guides for k; neither is a proof of chemical classes."
        ),
    }


def pca_projection(frame: pd.DataFrame, k: int = 3) -> dict:
    """Standardise descriptors, run PCA, and colour the map by K-Means cluster."""
    if len(frame) < 3:
        raise ValueError("PCA and K-Means need at least three screened molecules.")

    features = frame[FEATURE_COLUMNS].astype(float)
    scaler = StandardScaler()
    scaled = scaler.fit_transform(features)
    pca = PCA(n_components=2, random_state=42)
    coords = pca.fit_transform(scaled)
    clusters = _cluster_scan(scaled, k)
    explained = [round(float(value), 4) for value in pca.explained_variance_ratio_]

    points = []
    for i, row in frame.iterrows():
        points.append({
            "name": row.get("name", f"mol_{i + 1}"),
            "smiles": row.get("smiles"),
            "pc1": round(float(coords[i, 0]), 4),
            "pc2": round(float(coords[i, 1]), 4),
            "cluster": clusters["labels"][i],
            "passes_lipinski": bool(row.get("passes_lipinski", False)),
            "molecular_weight": float(row["molecular_weight"]),
            "logp": float(row["logp"]),
        })

    loadings = []
    for feature, pc1, pc2 in zip(FEATURE_COLUMNS, pca.components_[0], pca.components_[1]):
        loadings.append({
            "feature": feature,
            "label": DESCRIPTOR_LABELS.get(feature, feature),
            "pc1": round(float(pc1), 4),
            "pc2": round(float(pc2), 4),
        })

    return {
        "n_molecules": int(len(frame)),
        "explained_variance_ratio": {"pc1": explained[0], "pc2": explained[1]},
        "explained_variance_total": round(float(sum(explained)), 4),
        "points": points,
        "loadings": loadings,
        "kmeans": {
            "k": clusters["k"],
            "inertia": clusters["inertia"],
            "silhouette": clusters["silhouette"],
            "suggested_k_by_silhouette": clusters["suggested_k_by_silhouette"],
            "elbow": clusters["elbow"],
            "note": clusters["note"],
        },
        "note": (
            "PCA is unsupervised: it summarises descriptor diversity and does "
            "not use activity labels. Descriptors were standardised before PCA "
            "and K-Means."
        ),
    }


def _find_column(columns: list[str], candidates: tuple[str, ...]) -> str | None:
    lowered = {column.lower(): column for column in columns}
    for candidate in candidates:
        if candidate.lower() in lowered:
            return lowered[candidate.lower()]
    return None


def load_labelled_table(source) -> pd.DataFrame:
    if isinstance(source, pd.DataFrame):
        table = source.copy()
    elif isinstance(source, (str, Path)):
        table = pd.read_csv(source)
    else:
        table = pd.read_csv(source)
    table.columns = [str(column).strip() for column in table.columns]
    return table


def _iter_rows(table: pd.DataFrame):
    for record in table.itertuples(index=False):
        if hasattr(record, "_asdict"):
            yield record._asdict()
        else:
            yield dict(zip(table.columns, record))


def _resolve_smiles_and_name(table: pd.DataFrame) -> tuple[str, str | None]:
    smiles_col = _find_column(list(table.columns), SMILES_COLUMNS)
    name_col = _find_column(list(table.columns), NAME_COLUMNS)
    if smiles_col is None:
        raise ValueError("The labelled CSV needs a SMILES column (smiles or input).")
    return smiles_col, name_col


def _is_binary_series(series: pd.Series) -> bool:
    values = pd.to_numeric(series, errors="coerce").dropna().unique()
    return len(values) == 2 and set(np.unique(values)).issubset({0, 1})


def detect_task(table: pd.DataFrame, target_column: str | None = None) -> tuple[str, str]:
    smiles_col, name_col = _resolve_smiles_and_name(table)
    if target_column:
        if target_column not in table.columns:
            raise ValueError(f"Target column '{target_column}' was not found.")
        target_col = target_column
    else:
        target_col = _find_column(list(table.columns), CLASS_TARGET_HINTS)
        if target_col is None:
            leftover = [
                column for column in table.columns
                if column not in {smiles_col, name_col, "type"}
            ]
            binary = [column for column in leftover if _is_binary_series(table[column])]
            numeric = []
            for column in leftover:
                converted = pd.to_numeric(table[column], errors="coerce")
                if converted.notna().sum() >= 10 and converted.nunique(dropna=True) > 2:
                    numeric.append(column)
            if len(binary) == 1:
                target_col = binary[0]
            elif len(numeric) == 1:
                target_col = numeric[0]
            else:
                target_col = _find_column(list(table.columns), REGRESSION_TARGET_HINTS)
            if target_col is None:
                raise ValueError(
                    "Could not identify a target column. Use a binary column "
                    "with values 0 and 1, or a continuous numeric column such as logS."
                )

    task = "classification" if _is_binary_series(table[target_col]) else "regression"
    return task, target_col


def _featurise_labelled_rows(table: pd.DataFrame, smiles_col: str, name_col: str | None,
                             target_col: str, binary: bool) -> tuple[pd.DataFrame, list[dict]]:
    rows = []
    errors = []
    seen = set()
    for mapping in _iter_rows(table):
        smiles = str(mapping.get(smiles_col, "")).strip()
        name = str(mapping.get(name_col, "")).strip() if name_col else smiles
        raw_target = mapping.get(target_col)
        try:
            numeric = float(raw_target)
            if binary:
                if numeric not in (0.0, 1.0):
                    raise ValueError("target must be 0 or 1")
                target = int(numeric)
            else:
                target = numeric
            mol_smiles = canonical(smiles)
            if mol_smiles in seen:
                continue
            seen.add(mol_smiles)
            ligand = Ligand(name or mol_smiles, "SMILES", smiles, mol_smiles)
            screened = screen(ligand)
            screened["target"] = target
            rows.append(screened)
        except (TypeError, ValueError) as error:
            errors.append({"input": smiles or name, "error": str(error)})
    if len(rows) < 10:
        raise ValueError("Need at least 10 valid labelled molecules after cleaning.")
    return pd.DataFrame(rows), errors


def prepare_labelled_dataset(table: pd.DataFrame, target_column: str | None = None) -> dict:
    """Turn a labelled CSV into a descriptor matrix and binary target."""
    smiles_col, name_col = _resolve_smiles_and_name(table)
    task, target_col = detect_task(table, target_column=target_column)
    if task != "classification":
        raise ValueError("Classification needs a binary target column with values 0 and 1.")

    frame, errors = _featurise_labelled_rows(table, smiles_col, name_col, target_col, binary=True)
    y = frame["target"].astype(int)
    class_counts = y.value_counts().to_dict()
    if len(class_counts) < 2:
        raise ValueError("The target column must contain both classes (0 and 1).")
    if min(class_counts.values()) < 2:
        raise ValueError("Each class needs at least two molecules for stratified CV.")

    return {
        "frame": frame,
        "target_column": target_col,
        "smiles_column": smiles_col,
        "errors": errors,
        "class_counts": {str(key): int(value) for key, value in class_counts.items()},
        "n_molecules": int(len(frame)),
        "task": "classification",
    }


def prepare_regression_dataset(table: pd.DataFrame, target_column: str | None = None) -> dict:
    smiles_col, name_col = _resolve_smiles_and_name(table)
    task, target_col = detect_task(table, target_column=target_column)
    if task != "regression":
        # A binary column can still be modelled as regression only if the user
        # explicitly asked for a continuous target; otherwise keep the tasks apart.
        values = pd.to_numeric(table[target_col], errors="coerce")
        if values.nunique(dropna=True) <= 2:
            raise ValueError("Regression needs a continuous numeric target, such as logS.")

    frame, errors = _featurise_labelled_rows(table, smiles_col, name_col, target_col, binary=False)
    if frame["target"].nunique() < 3:
        raise ValueError("Regression needs a continuous numeric target with several distinct values.")
    return {
        "frame": frame,
        "target_column": target_col,
        "smiles_column": smiles_col,
        "errors": errors,
        "n_molecules": int(len(frame)),
        "task": "regression",
    }


def _class_weight(balanced: bool):
    return "balanced" if balanced else None


def _classifier_pipeline(kind: str, balanced: bool = True) -> Pipeline:
    weight = _class_weight(balanced)
    if kind == "logistic_regression":
        model = LogisticRegression(
            max_iter=2000,
            class_weight=weight,
            solver="lbfgs",
            random_state=42,
        )
    elif kind == "decision_tree":
        model = DecisionTreeClassifier(class_weight=weight, random_state=42)
    elif kind == "svm_rbf":
        model = SVC(
            kernel="rbf",
            probability=True,
            class_weight=weight,
            random_state=42,
        )
    elif kind == "random_forest":
        model = RandomForestClassifier(
            n_estimators=200,
            class_weight=weight,
            random_state=42,
        )
    else:
        raise ValueError(f"Unknown model '{kind}'.")
    return Pipeline([
        ("scaler", StandardScaler()),
        ("model", model),
    ])


def _param_grid(kind: str) -> dict:
    if kind == "logistic_regression":
        return {"model__C": [0.1, 1.0, 10.0]}
    if kind == "decision_tree":
        return {
            "model__max_depth": [2, 3, 4, 6, None],
            "model__min_samples_leaf": [1, 2, 4],
        }
    if kind == "svm_rbf":
        return {"model__C": [0.5, 1.0, 5.0], "model__gamma": ["scale", 0.1]}
    return {"model__n_estimators": [100, 200], "model__max_depth": [3, 6, None]}


def _cv_splits(y: pd.Series) -> int:
    return int(min(5, y.value_counts().min()))


def _specificity(y_true, y_pred) -> float:
    matrix = confusion_matrix(y_true, y_pred, labels=[0, 1])
    tn, fp, _fn, _tp = matrix.ravel()
    denom = tn + fp
    return float(tn / denom) if denom else 0.0


def _feature_importance(kind: str, pipeline: Pipeline) -> list[dict]:
    model = pipeline.named_steps["model"]
    if kind == "svm_rbf":
        return []
    if kind == "logistic_regression":
        values = np.abs(model.coef_[0])
        signed = model.coef_[0]
    elif kind in {"ridge", "lasso"}:
        values = np.abs(model.coef_)
        signed = model.coef_
    else:
        values = model.feature_importances_
        signed = model.feature_importances_
    order = np.argsort(values)[::-1]
    rows = []
    for index in order:
        feature = FEATURE_COLUMNS[index]
        rows.append({
            "feature": feature,
            "label": DESCRIPTOR_LABELS.get(feature, feature),
            "importance": round(float(values[index]), 4),
            "signed": round(float(signed[index]), 4),
        })
    return rows


def evaluate_classifiers(frame: pd.DataFrame, tune: bool = False, balanced: bool = True) -> dict:
    """Compare four classifiers with leakage-free stratified CV."""
    X = frame[FEATURE_COLUMNS].astype(float)
    y = frame["target"].astype(int)
    n_splits = _cv_splits(y)
    if n_splits < 2:
        raise ValueError("Not enough molecules in each class for cross-validation.")

    warnings.filterwarnings("ignore", message="'C' was deprecated", category=FutureWarning)
    warnings.filterwarnings("ignore", message=".*probability.*deprecated.*", category=FutureWarning)

    cv = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=42)
    scoring = {
        "accuracy": "accuracy",
        "precision": make_scorer(precision_score, zero_division=0),
        "recall": make_scorer(recall_score, zero_division=0),
        "specificity": make_scorer(_specificity),
        "f1": make_scorer(f1_score, zero_division=0),
        "roc_auc": "roc_auc",
    }

    models = []
    for kind, title in CLASSIFIERS:
        pipeline = _classifier_pipeline(kind, balanced=balanced)
        best_params = {}
        estimator = pipeline
        if tune:
            inner = StratifiedKFold(n_splits=min(3, n_splits), shuffle=True, random_state=42)
            estimator = GridSearchCV(
                pipeline, _param_grid(kind), scoring="f1", cv=inner, n_jobs=1, refit=True
            )

        scores = cross_validate(
            estimator, X, y, cv=cv, scoring=scoring, n_jobs=1, return_train_score=False
        )
        fitted = estimator.fit(X, y)
        final_pipeline = fitted.best_estimator_ if tune else fitted
        if tune:
            best_params = {
                key.replace("model__", ""): value
                for key, value in fitted.best_params_.items()
            }

        models.append({
            "id": kind,
            "name": title,
            "cv_folds": n_splits,
            "tuned": bool(tune),
            "best_params": best_params,
            "metrics": {
                "accuracy": _metric_summary(scores["test_accuracy"]),
                "precision": _metric_summary(scores["test_precision"]),
                "recall": _metric_summary(scores["test_recall"]),
                "sensitivity": _metric_summary(scores["test_recall"]),
                "specificity": _metric_summary(scores["test_specificity"]),
                "f1": _metric_summary(scores["test_f1"]),
                "roc_auc": _metric_summary(scores["test_roc_auc"]),
            },
            "feature_importance": _feature_importance(kind, final_pipeline),
            "importance_note": (
                "RBF SVM has no native descriptor coefficients."
                if kind == "svm_rbf" else None
            ),
            "pipeline_steps": [name for name, _ in final_pipeline.steps],
        })

    winner = max(models, key=lambda item: item["metrics"]["f1"]["mean"])
    notes = [SCIENTIFIC_NOTE]
    notes.append(
        "Recall is sensitivity for the positive class. Specificity is the true "
        "negative rate. On imbalanced labels, F1, recall, specificity and ROC-AUC "
        "are more informative than accuracy alone."
    )
    if n_splits < 5:
        notes.append(
            f"Only {n_splits}-fold CV was possible because the smaller class "
            "has fewer than five molecules."
        )
    if len(frame) < 40:
        notes.append(
            "This dataset is small. Treat differences between models as "
            "illustrative, not as evidence that one algorithm is superior."
        )

    return {
        "task": "classification",
        "n_molecules": int(len(frame)),
        "class_counts": {str(k): int(v) for k, v in y.value_counts().to_dict().items()},
        "class_weight": "balanced" if balanced else None,
        "features": FEATURE_COLUMNS,
        "cv": {
            "strategy": "StratifiedKFold",
            "n_splits": n_splits,
            "shuffle": True,
            "random_state": 42,
        },
        "leakage_control": {
            "pipeline": True,
            "scaler_inside_cv": True,
            "steps": ["StandardScaler", "classifier"],
            "deduplicated_by_canonical_smiles": True,
        },
        "models": models,
        "preferred_by_cv_f1": winner["id"],
        "notes": notes,
    }


def _regression_pipeline(kind: str) -> Pipeline:
    if kind == "ridge":
        model = Ridge(alpha=1.0, random_state=42)
    elif kind == "lasso":
        model = Lasso(alpha=0.05, max_iter=5000, random_state=42)
    else:
        raise ValueError(f"Unknown regression model '{kind}'.")
    return Pipeline([
        ("scaler", StandardScaler()),
        ("model", model),
    ])


def evaluate_regressors(frame: pd.DataFrame) -> dict:
    """Compare Ridge and Lasso with leakage-free 5-fold CV."""
    X = frame[FEATURE_COLUMNS].astype(float)
    y = frame["target"].astype(float)
    n_splits = int(min(5, len(frame)))
    if n_splits < 2:
        raise ValueError("Not enough molecules for cross-validation.")

    cv = KFold(n_splits=n_splits, shuffle=True, random_state=42)
    scoring = {"rmse": "neg_root_mean_squared_error", "r2": "r2"}
    models = []
    for kind, title in (("ridge", "Ridge"), ("lasso", "Lasso")):
        pipeline = _regression_pipeline(kind)
        scores = cross_validate(
            pipeline, X, y, cv=cv, scoring=scoring, n_jobs=1, return_train_score=False
        )
        fitted = pipeline.fit(X, y)
        rmse = -np.asarray(scores["test_rmse"], dtype=float)
        models.append({
            "id": kind,
            "name": title,
            "cv_folds": n_splits,
            "metrics": {
                "rmse": _metric_summary(rmse),
                "r2": _metric_summary(scores["test_r2"]),
            },
            "feature_importance": _feature_importance(kind, fitted),
            "pipeline_steps": [name for name, _ in fitted.steps],
        })

    winner = min(models, key=lambda item: item["metrics"]["rmse"]["mean"])
    notes = [
        SCIENTIFIC_NOTE,
        "Ridge shrinks coefficients with an L2 penalty. Lasso uses an L1 penalty "
        "and can set some descriptor coefficients to zero. RMSE and R² come from "
        "held-out folds, not from the fitted training set.",
    ]
    if len(frame) < 40:
        notes.append(
            "This dataset is small. Treat differences between Ridge and Lasso as "
            "illustrative, not as a validated solubility model."
        )
    return {
        "task": "regression",
        "n_molecules": int(len(frame)),
        "features": FEATURE_COLUMNS,
        "cv": {
            "strategy": "KFold",
            "n_splits": n_splits,
            "shuffle": True,
            "random_state": 42,
        },
        "leakage_control": {
            "pipeline": True,
            "scaler_inside_cv": True,
            "steps": ["StandardScaler", "regressor"],
            "deduplicated_by_canonical_smiles": True,
        },
        "models": models,
        "preferred_by_cv_rmse": winner["id"],
        "notes": notes,
    }


def _metric_summary(values) -> dict:
    array = np.asarray(values, dtype=float)
    return {
        "mean": round(float(np.nanmean(array)), 4),
        "std": round(float(np.nanstd(array)), 4),
        "folds": [round(float(value), 4) for value in array],
    }


def classify_from_csv(
    source,
    target_column: str | None = None,
    tune: bool = False,
    balanced: bool = True,
) -> dict:
    table = load_labelled_table(source)
    prepared = prepare_labelled_dataset(table, target_column=target_column)
    result = evaluate_classifiers(prepared["frame"], tune=tune, balanced=balanced)
    result["target_column"] = prepared["target_column"]
    result["skipped"] = prepared["errors"]
    result["preview"] = prepared["frame"][
        ["name", "smiles", "target", *FEATURE_COLUMNS]
    ].to_dict(orient="records")
    return result


def regress_from_csv(source, target_column: str | None = None) -> dict:
    table = load_labelled_table(source)
    prepared = prepare_regression_dataset(table, target_column=target_column)
    result = evaluate_regressors(prepared["frame"])
    result["target_column"] = prepared["target_column"]
    result["skipped"] = prepared["errors"]
    result["preview"] = prepared["frame"][
        ["name", "smiles", "target", *FEATURE_COLUMNS]
    ].to_dict(orient="records")
    return result


def fit_supervised(
    source,
    task: str = "auto",
    target_column: str | None = None,
    tune: bool = False,
    balanced: bool = True,
) -> dict:
    table = load_labelled_table(source)
    detected, _target = detect_task(table, target_column=target_column)
    chosen = detected if task in (None, "", "auto") else task
    if chosen == "classification":
        return classify_from_csv(table, target_column=target_column, tune=tune, balanced=balanced)
    if chosen == "regression":
        return regress_from_csv(table, target_column=target_column)
    raise ValueError("Task must be classification, regression or auto.")


def pca_from_csv_or_smiles(
    smiles_list: list[str],
    names: list[str] | None = None,
    k: int = 3,
) -> dict:
    frame = descriptor_frame(smiles_list, names)
    return pca_projection(frame, k=k)


def example_labelled_path() -> Path:
    return Path(__file__).resolve().parent.parent / "data" / "example_bbb.csv"


def example_regression_path() -> Path:
    return Path(__file__).resolve().parent.parent / "data" / "example_solubility.csv"


def parse_csv_text(text: str) -> pd.DataFrame:
    return pd.read_csv(StringIO(text))


SCORE_NOTE = (
    "Built-in BBB and solubility models are fitted on small teaching datasets. "
    "They complement Lipinski and docking-readiness checks and never replace "
    "docking scores or experimental ADMET. Molecules that also appear in a "
    "teaching set can receive optimistic scores."
)

_SCORE_CACHE: dict[tuple, dict] = {}
BBB_MODEL_IDS = {kind for kind, _title in CLASSIFIERS}
SOLUBILITY_MODEL_IDS = {"ridge", "lasso"}


def _bbb_probability(pipeline: Pipeline, features: pd.DataFrame) -> np.ndarray:
    model = pipeline.named_steps["model"]
    if hasattr(pipeline, "predict_proba"):
        proba = pipeline.predict_proba(features)
        classes = list(model.classes_)
        if 1 in classes:
            return proba[:, classes.index(1)]
    if hasattr(pipeline, "decision_function"):
        scores = np.asarray(pipeline.decision_function(features), dtype=float)
        return 1.0 / (1.0 + np.exp(-scores))
    predictions = pipeline.predict(features)
    return np.asarray(predictions, dtype=float)


def fit_scoring_models(balanced: bool = True) -> dict:
    """Fit one leakage-free BBB classifier and one solubility regressor."""
    cache_key = ("logistic_regression", "ridge", bool(balanced))
    if cache_key in _SCORE_CACHE:
        return _SCORE_CACHE[cache_key]

    bbb_frame = prepare_labelled_dataset(load_labelled_table(example_labelled_path()))["frame"]
    bbb_pipeline = _classifier_pipeline("logistic_regression", balanced=balanced)
    bbb_pipeline.fit(bbb_frame[FEATURE_COLUMNS].astype(float), bbb_frame["target"].astype(int))

    sol_frame = prepare_regression_dataset(load_labelled_table(example_regression_path()))["frame"]
    sol_pipeline = _regression_pipeline("ridge")
    sol_pipeline.fit(sol_frame[FEATURE_COLUMNS].astype(float), sol_frame["target"].astype(float))

    fitted = {
        "bbb_model": "logistic_regression",
        "bbb_model_name": "Logistic Regression",
        "solubility_model": "ridge",
        "solubility_model_name": "Ridge",
        "bbb_pipeline": bbb_pipeline,
        "solubility_pipeline": sol_pipeline,
        "balanced": bool(balanced),
    }
    _SCORE_CACHE[cache_key] = fitted
    return fitted


def score_batch_molecules(
    molecules: list[dict],
    balanced: bool = True,
) -> dict:
    """Score a screened batch with BBB classification and logS regression."""
    if not molecules:
        raise ValueError("No screened molecules were provided. Run a batch screen first.")

    models = fit_scoring_models(balanced=balanced)

    rows = []
    errors = []
    seen = set()
    for molecule in molecules:
        smiles = str(molecule.get("smiles") or molecule.get("input") or "").strip()
        name = str(molecule.get("name") or smiles or "ligand")
        try:
            mol_smiles = canonical(smiles)
            if mol_smiles in seen:
                continue
            seen.add(mol_smiles)
            ligand = Ligand(name, "SMILES", smiles, mol_smiles)
            screened = screen(ligand)
            rows.append(screened)
        except ValueError as error:
            errors.append({"input": smiles or name, "error": str(error)})

    if not rows:
        raise ValueError("No valid molecules could be scored.")

    frame = pd.DataFrame(rows)
    features = frame[FEATURE_COLUMNS].astype(float)
    bbb_labels = models["bbb_pipeline"].predict(features)
    bbb_proba = _bbb_probability(models["bbb_pipeline"], features)
    predicted_logs = models["solubility_pipeline"].predict(features)

    scored = []
    for index, row in frame.iterrows():
        probability = float(bbb_proba[index])
        docking_ready = int(row["docking_flags"]) == 0
        scored.append({
            "name": row["name"],
            "smiles": row["smiles"],
            "molecular_weight": float(row["molecular_weight"]),
            "logp": float(row["logp"]),
            "passes_lipinski": bool(row["passes_lipinski"]),
            "lipinski_violations": int(row["lipinski_violations"]),
            "docking_flags": int(row["docking_flags"]),
            "docking_ready": docking_ready,
            "bbb_prediction": "BBB+" if int(bbb_labels[index]) == 1 else "BBB-",
            "bbb_probability": round(probability, 4),
            "predicted_logs": round(float(predicted_logs[index]), 4),
        })

    scored.sort(
        key=lambda item: (
            not (item["docking_ready"] and item["bbb_prediction"] == "BBB+"),
            not item["docking_ready"],
            -item["bbb_probability"],
            -item["predicted_logs"],
        )
    )
    for rank, item in enumerate(scored, start=1):
        item["rank"] = rank

    return {
        "n_molecules": len(scored),
        "bbb_model": models["bbb_model"],
        "bbb_model_name": models["bbb_model_name"],
        "solubility_model": models["solubility_model"],
        "solubility_model_name": models["solubility_model_name"],
        "class_weight": "balanced" if balanced else None,
        "results": scored,
        "errors": errors,
        "shortlist_count": sum(
            1 for item in scored
            if item["docking_ready"] and item["bbb_prediction"] == "BBB+"
        ),
        "notes": [SCORE_NOTE],
    }
