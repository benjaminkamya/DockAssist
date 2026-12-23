"""FastAPI web application for DockAssist v2.0.0."""

from __future__ import annotations

from io import BytesIO
from pathlib import Path

import pandas as pd
from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from dockassist import __version__
from dockassist.batch import (
    batch_summary,
    deduplicate_results,
    load_batch_table,
    prepare_batch_table,
    screen_batch_table,
)
from dockassist.complex import (
    EXAMPLE_COMPLEXES,
    cleaned_receptor_pdb,
    decode_pdb_bytes,
    list_organic_ligands,
    parse_pdb,
    precheck_candidate,
    select_ligand,
    validate_complex,
    validate_pdb_id,
)
from dockassist.conformer import mol_svg, mol_to_sdf, molecules_to_sdf
from dockassist.core import (
    LigandChoiceRequired,
    detect_input_type,
    docking_rule_results,
    list_pdb_ligands,
    resolve_ligand,
    screen_report,
)
from dockassist.ml import (
    pca_from_csv_or_smiles,
    score_batch_molecules,
)

ROOT = Path(__file__).resolve().parent.parent
WEB_DIR = ROOT / "web"
EXAMPLE_LIGANDS = ROOT / "example_ligands.csv"

app = FastAPI(
    title="DockAssist",
    description="Ligand pre-screening, 3D export and leakage-free ML exploration.",
    version=__version__,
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


class ScoreBatchRequest(BaseModel):
    molecules: list[dict] = Field(default_factory=list)
    balanced: bool = True


class ComplexValidateRequest(BaseModel):
    pdb_id: str
    ligand_code: str | None = None
    ligand_chain: str | None = None
    ligand_resseq: int | None = None
    candidate: str | None = None
    candidate_type: str | None = None


class ComplexPrecheckRequest(BaseModel):
    pdb_id: str | None = None
    pdb_text: str | None = None
    ligand_code: str
    ligand_chain: str | None = None
    ligand_resseq: int | None = None
    candidate: str
    candidate_type: str | None = None


class ComplexCleanRequest(BaseModel):
    pdb_id: str | None = None
    pdb_text: str | None = None
    ligand_code: str | None = None
    ligand_chain: str | None = None
    ligand_resseq: int | None = None


def _http_error(error: Exception, status: int = 400) -> HTTPException:
    return HTTPException(status_code=status, detail=str(error))


@app.get("/", response_class=HTMLResponse)
def index() -> FileResponse:
    return FileResponse(WEB_DIR / "index.html")


@app.get("/api/health")
def health() -> dict:
    return {"status": "ok", "app": "DockAssist", "version": __version__}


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


@app.get("/api/sdf")
def api_sdf_get(smiles: str, name: str = "ligand") -> Response:
    try:
        sdf = mol_to_sdf(smiles, name)
    except ValueError as error:
        raise _http_error(error) from error
    return Response(content=sdf, media_type="chemical/x-mdl-sdfile")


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
        record["docking_rules"] = docking_rule_results(record)
    return {
        "summary": batch_summary(table, results, errors, duplicates),
        "results": records,
        "errors": errors,
        "duplicates_removed": duplicates,
    }


def _read_uploaded_csv(raw: bytes):
    if not raw or not raw.strip():
        raise ValueError("The uploaded CSV file is empty.")
    last_error = None
    for encoding in ("utf-8-sig", "utf-8", "latin-1"):
        try:
            text = raw.decode(encoding)
        except UnicodeDecodeError as error:
            last_error = error
            continue
        return pd.read_csv(BytesIO(text.encode("utf-8")), dtype=str).fillna("")
    raise ValueError("Could not decode the CSV file as text.") from last_error


@app.post("/api/batch")
async def api_batch(file: UploadFile = File(...)) -> dict:
    try:
        raw = await file.read()
        table = _read_uploaded_csv(raw)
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
    drop = [column for column in ("svg", "docking_rules") if column in frame.columns]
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


@app.post("/api/ml/score-batch")
def api_score_batch(payload: ScoreBatchRequest) -> dict:
    try:
        return score_batch_molecules(payload.molecules, balanced=payload.balanced)
    except ValueError as error:
        raise _http_error(error) from error
    except Exception as error:
        raise _http_error(ValueError(f"Could not score the batch: {error}")) from error


@app.get("/api/complex/examples")
def api_complex_examples() -> dict:
    return {"examples": EXAMPLE_COMPLEXES}


@app.post("/api/complex/validate")
def api_complex_validate(payload: ComplexValidateRequest) -> dict:
    try:
        return validate_pdb_id(
            payload.pdb_id,
            ligand_code=payload.ligand_code,
            ligand_chain=payload.ligand_chain,
            ligand_resseq=payload.ligand_resseq,
            candidate=payload.candidate,
            candidate_type=payload.candidate_type,
        )
    except ValueError as error:
        raise _http_error(error) from error


@app.post("/api/complex/validate-upload")
async def api_complex_validate_upload(
    file: UploadFile = File(...),
    ligand_code: str | None = Form(None),
    ligand_chain: str | None = Form(None),
    ligand_resseq: str | None = Form(None),
    candidate: str | None = Form(None),
    candidate_type: str | None = Form(None),
) -> dict:
    try:
        raw = await file.read()
        text = decode_pdb_bytes(raw)
        filename = file.filename or "upload.pdb"
        resseq = None
        if ligand_resseq not in (None, ""):
            try:
                resseq = int(ligand_resseq)
            except ValueError as error:
                raise ValueError("Ligand residue number must be an integer.") from error
        return validate_complex(
            text,
            source=f"Uploaded file {filename}",
            ligand_code=ligand_code or None,
            ligand_chain=ligand_chain or None,
            ligand_resseq=resseq,
            candidate=candidate or None,
            candidate_type=candidate_type or None,
        )
    except ValueError as error:
        raise _http_error(error) from error
    except Exception as error:
        raise _http_error(ValueError(f"Could not read the PDB file: {error}")) from error


@app.post("/api/complex/precheck")
def api_complex_precheck(payload: ComplexPrecheckRequest) -> dict:
    try:
        if payload.pdb_text:
            report = validate_complex(
                payload.pdb_text,
                pdb_id=payload.pdb_id,
                source="Loaded complex",
                ligand_code=payload.ligand_code,
                ligand_chain=payload.ligand_chain,
                ligand_resseq=payload.ligand_resseq,
            )
        elif payload.pdb_id:
            report = validate_pdb_id(
                payload.pdb_id,
                ligand_code=payload.ligand_code,
                ligand_chain=payload.ligand_chain,
                ligand_resseq=payload.ligand_resseq,
            )
        else:
            raise ValueError("Load a PDB ID or upload a PDB file before pre-checking a ligand.")
        if not report.get("pocket"):
            raise ValueError("Choose a bound ligand before pre-checking a candidate against the pocket.")
        report["precheck"] = precheck_candidate(
            payload.candidate,
            report["pocket"],
            payload.candidate_type,
        )
        return report
    except ValueError as error:
        raise _http_error(error) from error


def _load_complex_text(pdb_id: str | None, pdb_text: str | None) -> tuple[str, str | None]:
    if pdb_text:
        return pdb_text, pdb_id
    if pdb_id:
        from dockassist.complex import fetch_pdb_text, normalise_pdb_id
        resolved = normalise_pdb_id(pdb_id)
        return fetch_pdb_text(resolved), resolved
    raise ValueError("Load a PDB ID or upload a PDB file first.")


@app.post("/api/complex/cleaned")
def api_complex_cleaned(payload: ComplexCleanRequest) -> Response:
    try:
        text, pdb_id = _load_complex_text(payload.pdb_id, payload.pdb_text)
        parsed = parse_pdb(text, pdb_id=pdb_id)
        ligands = list_organic_ligands(parsed.atoms)
        selected = None
        if payload.ligand_code:
            selected = select_ligand(
                ligands,
                payload.ligand_code,
                payload.ligand_chain,
                payload.ligand_resseq,
            )
        cleaned = cleaned_receptor_pdb(parsed.pdb_text, selected)
    except ValueError as error:
        raise _http_error(error) from error
    label = (pdb_id or "receptor").lower()
    return Response(
        content=cleaned,
        media_type="chemical/x-pdb",
        headers={"Content-Disposition": f'attachment; filename="{label}_cleaned_receptor.pdb"'},
    )


@app.post("/api/ml/score-batch/export")
def api_score_batch_export(payload: ScoreBatchRequest) -> Response:
    try:
        scored = score_batch_molecules(payload.molecules, balanced=payload.balanced)
    except ValueError as error:
        raise _http_error(error) from error
    frame = pd.DataFrame(scored["results"])
    return Response(
        content=frame.to_csv(index=False),
        media_type="text/csv",
        headers={"Content-Disposition": 'attachment; filename="dockassist_ml_shortlist.csv"'},
    )


def resolve_bind() -> tuple[str, int]:
    """Bind locally by default, and on 0.0.0.0 when PORT is provided by a host."""
    import os

    port_value = os.environ.get("PORT")
    host = os.environ.get("HOST")
    if not host:
        host = "0.0.0.0" if port_value else "127.0.0.1"
    return host, int(port_value or "8000")


def main() -> None:
    import uvicorn

    host, port = resolve_bind()
    uvicorn.run("dockassist.app:app", host=host, port=port, reload=False)


if __name__ == "__main__":
    main()
