from pathlib import Path

from dockassist.batch import (
    deduplicate_results,
    prepare_batch_table,
    screen_batch_table,
)
import pandas as pd


def test_batch_cleaning_skips_invalid_smiles_and_deduplicates():
    table = pd.DataFrame({
        "input": [
            "CC(=O)OC1=CC=CC=C1C(=O)O",
            "C1=CC=CC=C1C(",
            "CC(=O)Oc1ccccc1C(=O)O",
            "CCO",
        ],
        "type": ["smiles", "smiles", "smiles", "smiles"],
        "name": ["Aspirin", "Broken", "Aspirin again", "Ethanol"],
    })
    prepared = prepare_batch_table(table)
    rows, errors = screen_batch_table(prepared, pause=False)
    results, duplicates = deduplicate_results(rows)

    assert len(errors) == 1
    assert errors[0]["input"] == "C1=CC=CC=C1C("
    assert duplicates == 1
    assert set(results["name"]) == {"Aspirin", "Ethanol"}


def test_example_csv_has_required_column():
    path = Path(__file__).resolve().parent.parent / "example_ligands.csv"
    table = pd.read_csv(path, dtype=str).fillna("")
    prepared = prepare_batch_table(table)
    assert "input" in prepared.columns
    assert len(prepared) >= 10
