import os
import subprocess
import sys
import time
from pathlib import Path

from dockassist.cli import should_open_plot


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
    env = os.environ.copy()
    env["DISPLAY"] = env.get("DISPLAY") or ":0"
    started = time.monotonic()
    completed = subprocess.run(
        [sys.executable, str(ROOT / "DockAssist.py"), "--batch", str(csv_path), "--out", str(out_dir)],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
        env=env,
        timeout=20,
    )
    elapsed = time.monotonic() - started
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert elapsed < 15
    assert (out_dir / "dockassist_results.csv").exists()
    assert (out_dir / "dockassist_errors.csv").exists()
    assert (out_dir / "dockassist_chemical_space.png").exists()
    assert "Aspirin" in (out_dir / "dockassist_results.csv").read_text(encoding="utf-8")
    assert "Batch Summary" in completed.stdout


def test_cli_no_open_flag_and_env_guard(tmp_path, monkeypatch):
    csv_path = tmp_path / "ligands.csv"
    csv_path.write_text("input,type,name\nCCO,smiles,Ethanol\n", encoding="utf-8")
    out_dir = tmp_path / "results"
    env = os.environ.copy()
    env["DISPLAY"] = env.get("DISPLAY") or ":0"
    env["DOCKASSIST_NO_OPEN"] = "1"
    completed = subprocess.run(
        [
            sys.executable, str(ROOT / "DockAssist.py"),
            "--batch", str(csv_path), "--out", str(out_dir), "--no-open",
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
        env=env,
        timeout=20,
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr

    monkeypatch.setenv("PYTEST_CURRENT_TEST", "tests/test_cli.py::test_cli_no_open_flag_and_env_guard")
    assert should_open_plot() is False
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)
    monkeypatch.setenv("DOCKASSIST_NO_OPEN", "1")
    assert should_open_plot() is False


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
    assert "--no-open" in completed.stdout
