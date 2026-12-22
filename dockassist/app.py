"""FastAPI web application for DockAssist V1."""

from __future__ import annotations

from io import BytesIO, StringIO
from pathlib import Path

import pandas as pd
from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from dockassist.batch import (
    batch_summary,
    deduplicate_results,
    load_batch_table,
    prepare_batch_table,
    screen_batch_table,
)
from dockassist.conformer import mol_svg, mol_to_sdf, molecules_to_sdf
from dockassist.core import (
    LigandChoiceRequired,
    detect_input_type,
    list_pdb_ligands,
    resolve_ligand,
    screen_report,
)
from dockassist.ml import (
    example_labelled_path,
    example_regression_path,
    fit_supervised,
    pca_from_csv_or_smiles,
)

ROOT = Path(__file__).resolve().parent.parent
WEB_DIR = ROOT / "web"
EXAMPLE_LIGANDS = ROOT / "example_ligands.csv"

app = FastAPI(
    title="DockAssist",
    description="Ligand pre-screening, 3D export and leakage-free ML exploration.",
    version="1.0.0",
)
app.mount("/static", StaticFiles(directory=WEB_DIR), name="static")


class ScreenRequest(BaseModel):
    query: str
    type: str | None = None
    ligand_code: str | None = None


class SdfRequest(BaseModel):
    smiles: str
    name: str = "ligand"


class BatchExportRequest(BaseModel):
    molecules: list[dict] = Field(default_factory=list)


class PcaRequest(BaseModel):
    smiles: list[str]
    names: list[str] | None = None
    k: int = 3


class ClassifyRequest(BaseModel):
    csv_text: str | None = None
    use_example: bool = False
    example: str | None = None
    target_column: str | None = None
    tune: bool = False
    balanced: bool = True
    task: str = "auto"


def _http_error(error: Exception, status: int = 400) -> HTTPException:
    return HTTPException(status_code=status, detail=str(error))


@app.get("/", response_class=HTMLResponse)
def index() -> FileResponse:
    return FileResponse(WEB_DIR / "index.html")


@app.get("/api/health")
def health() -> dict:
    return {"status": "ok", "app": "DockAssist", "version": "1.0.0"}


@app.post("/api/screen")
def api_screen(payload: ScreenRequest) -> dict:
    try:
        kind = payload.type or detect_input_type(payload.query)
        if kind == "pdb" and not payload.ligand_code:
            try:
                _, options = list_pdb_ligands(payload.query)
            except ValueError as error:
                raise _http_error(error) from error
            if len(options) > 1:
                return {
                    "needs_ligand_choice": True,
                    "pdb_id": payload.query.strip().upper(),
                    "ligands": [{"code": code, "name": name} for code, name in options],
                }
        ligand, structure = resolve_ligand(
            payload.query,
            kind=kind,
            ligand_code=payload.ligand_code,
            interactive=False,
        )
        report = screen_report(ligand, structure)
        report["svg"] = mol_svg(ligand.smiles)
        report["detected_type"] = kind
        return report
    except LigandChoiceRequired as error:
        return {
            "needs_ligand_choice": True,
            "pdb_id": error.pdb_id,
            "ligands": [{"code": code, "name": name} for code, name in error.options],
        }
    except ValueError as error:
        raise _http_error(error) from error


@app.get("/api/svg")
def api_svg(smiles: str) -> Response:
    try:
        svg = mol_svg(smiles)
    except ValueError as error:
        raise _http_error(error) from error
    return Response(content=svg, media_type="image/svg+xml")


@app.post("/api/sdf")
def api_sdf(payload: SdfRequest) -> Response:
    try:
        sdf = mol_to_sdf(payload.smiles, payload.name)
    except ValueError as error:
        raise _http_error(error) from error
    filename = "".join(ch if ch.isalnum() else "_" for ch in payload.name) or "ligand"
    return Response(
        content=sdf,
        media_type="chemical/x-mdl-sdfile",
        headers={"Content-Disposition": f'attachment; filename="{filename}.sdf"'},
    )


def _batch_payload(table) -> dict:
    rows, errors = screen_batch_table(table, pause=True)
    if not rows:
        raise ValueError("No ligands could be screened.")
    results, duplicates = deduplicate_results(rows)
    records = results.to_dict(orient="records")
    for record in records:
        record["passes_lipinski"] = bool(record["passes_lipinski"])
        record["svg"] = mol_svg(record["smiles"], width=180, height=120)
    return {
        "summary": batch_summary(table, results, errors, duplicates),
        "results": records,
        "errors": errors,
        "duplicates_removed": duplicates,
    }


@app.post("/api/batch")
async def api_batch(file: UploadFile = File(...)) -> dict:
    try:
        raw = await file.read()
        table = pd.read_csv(BytesIO(raw), dtype=str).fillna("")
        table = prepare_batch_table(table)
        return _batch_payload(table)
    except ValueError as error:
        raise _http_error(error) from error
    except Exception as error:
        raise _http_error(ValueError(f"Could not read the CSV file: {error}")) from error


@app.get("/api/batch/example")
def api_batch_example() -> dict:
    try:
        table = load_batch_table(EXAMPLE_LIGANDS)
        payload = _batch_payload(table)
        payload["source"] = EXAMPLE_LIGANDS.name
        return payload
    except ValueError as error:
        raise _http_error(error) from error


@app.post("/api/batch/export/csv")
def api_batch_export_csv(payload: BatchExportRequest) -> Response:
    if not payload.molecules:
        raise _http_error(ValueError("No screened molecules to export."))
    frame = pd.DataFrame(payload.molecules)
    drop = [column for column in ("svg",) if column in frame.columns]
    csv_text = frame.drop(columns=drop).to_csv(index=False)
    return Response(
        content=csv_text,
        media_type="text/csv",
        headers={"Content-Disposition": 'attachment; filename="dockassist_results.csv"'},
    )


@app.post("/api/batch/export/sdf")
def api_batch_export_sdf(payload: BatchExportRequest) -> Response:
    try:
        sdf = molecules_to_sdf(payload.molecules)
    except ValueError as error:
        raise _http_error(error) from error
    return Response(
        content=sdf,
        media_type="chemical/x-mdl-sdfile",
        headers={"Content-Disposition": 'attachment; filename="dockassist_ligands_3d.sdf"'},
    )


@app.post("/api/ml/pca")
def api_pca(payload: PcaRequest) -> dict:
    try:
        return pca_from_csv_or_smiles(payload.smiles, payload.names, k=payload.k)
    except ValueError as error:
        raise _http_error(error) from error


@app.get("/api/ml/example")
def api_ml_example() -> dict:
    path = example_labelled_path()
    if not path.exists():
        raise _http_error(ValueError("The example labelled dataset is missing."), 500)
    table = pd.read_csv(path)
    return {
        "filename": path.name,
        "n_rows": int(len(table)),
        "columns": list(table.columns),
        "preview": table.head(8).to_dict(orient="records"),
        "note": (
            "Illustrative blood-brain barrier labels for teaching the ML workflow. "
            "They are curated teaching labels, not a clinical BBB model."
        ),
    }


def _example_source(example: str | None, use_example: bool, task: str):
    if example == "solubility" or (use_example and task == "regression"):
        return example_regression_path()
    if example == "bbb" or use_example:
        return example_labelled_path()
    return None


@app.post("/api/ml/classify")
async def api_classify(
    file: UploadFile | None = File(None),
    use_example: bool = Form(False),
    example: str | None = Form(None),
    target_column: str | None = Form(None),
    tune: bool = Form(False),
    balanced: bool = Form(True),
    task: str = Form("auto"),
    csv_text: str | None = Form(None),
) -> dict:
    try:
        source = _example_source(example, use_example, task)
        if source is None and file is not None:
            source = StringIO((await file.read()).decode("utf-8"))
        elif source is None and csv_text:
            source = StringIO(csv_text)
        if source is None:
            raise ValueError("Upload a labelled CSV or use a built-in example dataset.")
        return fit_supervised(
            source,
            task=task,
            target_column=target_column or None,
            tune=tune,
            balanced=balanced,
        )
    except ValueError as error:
        raise _http_error(error) from error
    except Exception as error:
        raise _http_error(ValueError(f"Could not train the models: {error}")) from error


@app.post("/api/ml/classify-json")
def api_classify_json(payload: ClassifyRequest) -> dict:
    try:
        source = _example_source(payload.example, payload.use_example, payload.task)
        if source is None and payload.csv_text:
            source = StringIO(payload.csv_text)
        if source is None:
            raise ValueError("Upload a labelled CSV or use a built-in example dataset.")
        return fit_supervised(
            source,
            task=payload.task,
            target_column=payload.target_column,
            tune=payload.tune,
            balanced=payload.balanced,
        )
    except ValueError as error:
        raise _http_error(error) from error


def main() -> None:
    import uvicorn

    uvicorn.run("dockassist.app:app", host="127.0.0.1", port=8000, reload=False)


if __name__ == "__main__":
    main()
