# DockAssist

DockAssist is a ligand pre-screener for molecular docking. It supports compound names, SMILES, PubChem CIDs and PDB structure IDs, calculates molecular descriptors using RDKit, evaluates Lipinski's Rule of Five, and provides a ligand-level assessment. Version 1 keeps the original command-line tool and adds a local web app with batch visualisation, 3D SDF export, and an ML explorer built from MSc Machine Learning methods.

![DockAssist Demo](demo.png)

## Features

- Compound name, SMILES, PubChem CID and PDB structure ID input
- Automatic ligand retrieval from PubChem and the RCSB Protein Data Bank
- Molecular descriptor calculation
- Lipinski's Rule of Five assessment
- Docking-oriented physicochemical screening
- PDB structure metadata retrieval
- Human-readable terminal reports
- Batch screening of a CSV of ligands, with data cleaning:
  - failed lookups and invalid SMILES are logged instead of crashing the run
  - duplicates are removed by canonical SMILES
  - results table, error log and summary statistics are saved
- Chemical-space plot (molecular weight vs logP) with the Lipinski region marked
- Web app for single-ligand screening, batch CSV upload, 2D depictions and 3D SDF export
- ML explorer: PCA and K-Means chemical-space analysis, leakage-free classifiers, and Ridge/Lasso regression

## Installation

```bash
pip install -r requirements.txt
```

## Command-line usage

The CLI is unchanged:

```bash
python DockAssist.py
```

Choose an input type:

```text
1. Compound or drug name
2. SMILES
3. PubChem CID
4. PDB structure ID
5. Batch screen a CSV file (with chemical-space plot)
```

Option 5 asks for a CSV file; press Enter to use the included `example_ligands.csv`. The plot opens automatically and is saved, with the results table, to a `results/` folder.

To run a batch directly:

```bash
python DockAssist.py --batch example_ligands.csv --out results
```

### Batch CSV format

| Column | Required | Meaning |
|---|---|---|
| `input` | yes | Compound name, SMILES or PubChem CID |
| `type` | no | `name`, `smiles` or `cid` (guessed if blank) |
| `name` | no | Label used in the results table and plot |

## Web app

Start the local server from the repository root:

```bash
python -m dockassist.app
```

Then open [http://127.0.0.1:8000](http://127.0.0.1:8000).

The web app has three views:

1. **Single ligand** — resolve a name, SMILES, CID or PDB ID, inspect the 2D structure, descriptor cards and pass/fail badges, then download a 3D SDF conformer generated with RDKit ETKDGv3 and MMFF/UFF optimisation.
2. **Batch CSV** — drag-and-drop a CSV or load `example_ligands.csv`, filter the deduplicated table, inspect the MW vs LogP plot, and export CSV or a multi-molecule 3D SDF.
3. **ML explorer** — map chemical space with PCA and K-Means, compare leakage-free classifiers, or fit Ridge/Lasso regression on a continuous target.

If a PDB entry contains several ligands, the web app asks you to choose one.

## ML explorer

The ML views reuse the same RDKit descriptors as the screener and follow methods from the MSc Machine Learning module (SPC707P):

**Unsupervised analysis (Lectures 6 and 8)**
- `StandardScaler` + PCA (`n_components=2`) with explained variance and descriptor loadings
- K-Means on the standardised descriptors, with selectable `k` from 2 to 6
- Elbow inertias and silhouette scores to help choose `k`
- PCA scatter plot coloured by cluster

**Classification (Lectures 3, 9, 10 and Seminar 11)**
- `pandas` tables of SMILES and labels
- `StandardScaler` fitted **inside** each training fold
- `sklearn.pipeline.Pipeline` so preprocessing cannot leak into held-out molecules
- `LogisticRegression`, `DecisionTreeClassifier`, RBF `SVC` and `RandomForestClassifier`
- optional `class_weight="balanced"` for imbalanced labels
- 5-fold `StratifiedKFold` cross-validation reporting F1, precision, recall (sensitivity), specificity and ROC-AUC
- optional `GridSearchCV` tuning

**Regularised regression (Lectures 4 and 5)**
- `Ridge` and `Lasso` inside a `Pipeline` with `StandardScaler`
- 5-fold CV reporting RMSE and R²

A small curated teaching set is included at `data/example_bbb.csv`. The labels are illustrative blood-brain barrier classes for practising the workflow. They are **not** a validated BBB model.

A second teaching set, `data/example_solubility.csv`, contains approximate logS values for Ridge/Lasso practice. Those values are illustrative, not a curated experimental solubility benchmark.

Classification CSVs need a SMILES column (`smiles` or `input`) and a binary target column with values `0` and `1`. Regression CSVs need a continuous numeric target such as `logS`.

## Example batch result

![Screened ligands in chemical space](chemical_space.png)

In the example set, atorvastatin and itraconazole both fail two of Lipinski's rules, yet both are approved oral drugs. The rules are useful for prioritising compounds, not for ruling them out.

## Tests

```bash
python -m pytest
```

## Origin

DockAssist was developed following my undergraduate dissertation:

**Docking Reproducibility: Vina, Smina and GOLD Compared**

The project was created to streamline ligand pre-screening tasks commonly performed before molecular docking.

DockAssist was created to make computational chemistry more accessible. During my studies, I found that many tools and tutorials assumed prior knowledge and were difficult for beginners to approach. DockAssist aims to bridge that gap by providing clear, visual, and educational ligand pre-screening without paywalls or unnecessary complexity.

The V1 ML explorer extends that teaching aim with methods from my MSc Machine Learning module (SPC707P): PCA, K-Means, regularised linear models, trees, SVMs, ensembles, imbalanced-class metrics, and strict leakage control.

📄 Dissertation:
https://github.com/benjaminkamya/Undergraduate-Dissertation 

## Technologies

- Python
- RDKit
- pandas
- Matplotlib
- scikit-learn
- FastAPI
- PubChem
- RCSB Protein Data Bank

## Scientific Limitations

DockAssist is a ligand pre-screening tool. It does **not** perform molecular docking or predict binding affinity, docking scores, binding poses, selectivity, or biological activity.

The ML explorer learns a user-supplied label or continuous value from physicochemical descriptors. Cross-validated scores on small teaching sets are unstable and must not be treated as evidence of target binding, solubility in a new chemical series, or clinical performance.

## License

Released under the MIT License.
