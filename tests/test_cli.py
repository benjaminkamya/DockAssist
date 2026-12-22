import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent


def test_cli_batch_smiles_csv(tmp_path):
    csv_path = tmp_path / "ligands.csv"
    csv_path.write_text(
        "input,type,name\n"
        "CCO,smiles,Ethanol\n"
        "CC(=O)OC1=CC=CC=C1C(=O)O,smiles,Aspirin\n"
        "C1=CC=CC=C1C(,smiles,Broken\n",
        encoding="utf-8",
    )
    out_dir = tmp_path / "results"
    completed = subprocess.run(
        [sys.executable, str(ROOT / "DockAssist.py"), "--batch", str(csv_path), "--out", str(out_dir)],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert (out_dir / "dockassist_results.csv").exists()
    assert (out_dir / "dockassist_errors.csv").exists()
    assert (out_dir / "dockassist_chemical_space.png").exists()
    assert "Aspirin" in (out_dir / "dockassist_results.csv").read_text(encoding="utf-8")
    assert "Batch Summary" in completed.stdout


def test_cli_help():
    completed = subprocess.run(
        [sys.executable, str(ROOT / "DockAssist.py"), "--help"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0
    assert "--batch" in completed.stdout
