# DockAssist

DockAssist is a ligand pre-screener for molecular docking. It supports compound names, SMILES, PubChem CIDs and PDB structure IDs, calculates molecular descriptors using RDKit, evaluates Lipinski's Rule of Five, and provides a ligand-level assessment. Version 2.0.0 keeps the original command-line tool and adds a local web app with batch visualisation, an interactive 3D viewer, 3D SDF export, and docking-oriented diversity and ADMET pre-filters.

![DockAssist Demo](demo.png)

## Features

- Compound name, SMILES, PubChem CID and PDB structure ID input
- Automatic ligand retrieval from PubChem and the RCSB Protein Data Bank
- Molecular descriptor calculation
- Lipinski's Rule of Five assessment
- Docking-oriented physicochemical screening, with each flag reporting the measured value, the threshold, and why the property matters for docking
- PDB structure metadata retrieval
- Human-readable terminal reports
- Batch screening of a CSV of ligands, with data cleaning:
  - failed lookups and invalid SMILES are logged instead of crashing the run
  - duplicates are removed by canonical SMILES
  - results table, error log and summary statistics are saved
- Chemical-space plot (molecular weight vs logP) with the Lipinski region marked
- Web app for single-ligand screening, batch CSV upload, 2D depictions and 3D SDF export
- Interactive 3D viewer for RDKit conformers, with stick, ball-and-stick, spacefill and surface styles
- Diversity and ADMET tools: PCA/K-Means on a screened batch, plus BBB and solubility pre-filter scores
- Protein and complex validation: a short pre-docking checklist for receptor quality, pocket location, search-box settings and optional ligand prep notes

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

The batch plot opens automatically in an interactive terminal. Use `--no-open` or `DOCKASSIST_NO_OPEN=1` to skip that, including in tests and other non-interactive sessions.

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

Local runs bind to `127.0.0.1:8000`. If `PORT` is set, DockAssist binds to `0.0.0.0` unless `HOST` is provided.

## Deploy on Render

The repository includes a `Dockerfile` and `render.yaml` for Render's free Docker web service.

1. Create a new Render Blueprint or Docker web service from this repository.
2. Render will build the image, inject `PORT`, and use `/api/health` as the health check.
3. After the deploy finishes, open the Render URL to use the web app.

To run the same production command locally:

```bash
PORT=10000 python -m dockassist.app
```

The web app has four views:

1. **Single ligand** — resolve a name, SMILES, CID or PDB ID, inspect the 2D structure and an interactive 3D conformer, review descriptor cards and pass/fail badges, read why any docking flags triggered, then download a 3D SDF generated with RDKit ETKDGv3 and MMFF/UFF optimisation.
2. **Batch CSV** — drag-and-drop a CSV, choose a file on desktop or mobile, or load `example_ligands.csv`, filter the deduplicated table, inspect which docking flags triggered and why, open a 3D preview for any row, inspect the MW vs LogP plot, and export CSV or a multi-molecule 3D SDF.
3. **Protein & Complex Validation** — load a PDB ID or `.pdb` file and follow a short checklist: pick a structure, note gaps, strip extra molecules, handle waters, add hydrogens, find the pocket, set a Vina/Smina box, and optionally check a candidate ligand. Status badges read Ready, Needs Prep or Note. This is prep guidance, not a docking score.
4. **Diversity & ADMET** — load a screened batch or the built-in example, group similar molecules so you can pick one starter ligand per group, then run a quick solubility and brain-entry check. Raw PCA and model scores stay under Details.

If a PDB entry contains several ligands, the web app asks you to choose one.

## Diversity and ADMET pre-filter

These tools reuse the same RDKit descriptors as the screener and keep only the ML steps that help docking preparation:

- `StandardScaler` + PCA and K-Means on the user's screened batch, to spot redundant analogues and pick a diverse subset
- one leakage-free BBB pipeline: `StandardScaler` + `LogisticRegression` with balanced class weights, fitted on `data/example_bbb.csv`
- one leakage-free solubility pipeline: `StandardScaler` + `Ridge`, fitted on `data/example_solubility.csv`

If no batch is loaded, **Diversity & ADMET** offers **Load example batch**. After a batch screen, use **Find similar groups** to cluster the ligands and **Run ADMET check** for solubility and brain-entry badges. DockAssist still returns each molecule's Lipinski result, docking-readiness, predicted BBB class and probability, and predicted logS. The shortlist can be downloaded as CSV.

The BBB labels and logS values are small teaching datasets. They are **not** validated ADMET models.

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

The v2.0.0 web app keeps that teaching aim and uses a small set of MSc Machine Learning methods where they help docking preparation: PCA, K-Means, and leakage-free BBB and solubility pre-filters.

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

The Protein & Complex Validation tab is a fast pre-docking checklist. Receptor flags, pocket summaries, suggested search boxes and ligand-fit notes are heuristics to help you prepare a run. They are not docking results.

Batch BBB and logS predictions are teaching-model estimates from physicochemical descriptors. They must not be treated as evidence of target binding, experimental solubility, or clinical performance.

## License

Released under the MIT License.
