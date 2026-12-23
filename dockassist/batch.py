"""Batch CSV screening, cleaning and chemical-space plotting."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path
import time

from dockassist.core import PUBCHEM_PAUSE, RESOLVERS, guess_type, screen


def load_batch_table(csv_path: Path):
    import pandas as pd

    try:
        table = pd.read_csv(csv_path, dtype=str).fillna("")
    except FileNotFoundError as error:
        raise ValueError(f"could not find {csv_path}") from error
    return prepare_batch_table(table)


def prepare_batch_table(table):
    import pandas as pd

    if "input" not in table.columns:
        raise ValueError('the CSV needs a column called "input".')
    table = table.copy()
    for column in ("type", "name"):
        if column not in table.columns:
            table[column] = ""
        else:
            table[column] = table[column].fillna("").astype(str)

    table["input"] = table["input"].fillna("").astype(str).str.strip()
    table = table[table["input"] != ""]
    return table.reset_index(drop=True)


def screen_batch_table(table, pause: bool = True, progress=None) -> tuple[list[dict], list[dict]]:
    """Resolve and screen every row. Failed lookups are logged, not fatal."""
    rows, errors = [], []
    for record in table.itertuples():
        kind = str(record.type).strip().lower() or guess_type(record.input)
        try:
            if kind not in RESOLVERS:
                raise ValueError(f"Unknown type '{kind}'.")
            ligand = RESOLVERS[kind](record.input)
            if str(record.name).strip():
                ligand = replace(ligand, name=str(record.name).strip())
            rows.append({"input": record.input, **screen(ligand)})
            if progress:
                progress("ok", ligand.name, None)
        except ValueError as error:
            errors.append({"input": record.input, "error": str(error)})
            if progress:
                progress("skip", record.input, str(error))
        if pause and kind in ("name", "cid"):
            time.sleep(PUBCHEM_PAUSE)
    return rows, errors


def deduplicate_results(rows: list[dict]):
    """Drop repeated molecules using canonical SMILES."""
    import pandas as pd

    results = pd.DataFrame(rows)
    duplicates = int(results.duplicated(subset="smiles").sum()) if not results.empty else 0
    if not results.empty:
        results = results.drop_duplicates(subset="smiles").reset_index(drop=True)
    return results, duplicates


def batch_summary(table, results, errors: list[dict], duplicates: int) -> dict:
    n = len(results)
    medians = {}
    if n:
        median_series = results[["molecular_weight", "logp", "tpsa", "rotatable_bonds"]].median()
        medians = {key: round(float(value), 2) for key, value in median_series.items()}
    return {
        "ligands_in_file": int(len(table)),
        "screened": int(n),
        "skipped": int(len(errors)),
        "duplicates_removed": int(duplicates),
        "pass_lipinski": int(results["passes_lipinski"].sum()) if n else 0,
        "no_docking_flags": int((results["docking_flags"] == 0).sum()) if n else 0,
        "medians": medians,
    }


def plot_chemical_space(results, plot_path: Path) -> None:
    """Scatter MW against logP with the Lipinski region marked."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    surface, ink, muted = "#fcfcfb", "#1f1e1d", "#6b6a66"
    blue, orange = "#2a78d6", "#eb6834"

    fig, ax = plt.subplots(figsize=(8, 5.5), dpi=200, facecolor=surface)
    ax.set_facecolor(surface)
    y_min = min(-2.0, results["logp"].min() - 0.8)
    y_max = max(7.0, results["logp"].max() + 0.8)

    ax.fill_between([0, 500], y_min, 5, color=blue, alpha=0.07, linewidth=0)
    ax.axvline(500, color=muted, linewidth=1, linestyle="--")
    ax.axhline(5, color=muted, linewidth=1, linestyle="--")
    ax.text(15, 4.75, "MW ≤ 500 Da and logP ≤ 5", color=muted, fontsize=9, va="top")

    passed = results[results["passes_lipinski"]]
    failed = results[~results["passes_lipinski"]]
    for subset, colour, marker, label in (
        (passed, blue, "o", f"Passes Lipinski, 0–1 violations ({len(passed)})"),
        (failed, orange, "D", f"2+ Lipinski violations ({len(failed)})"),
    ):
        ax.scatter(subset["molecular_weight"], subset["logp"], s=75, marker=marker,
                   color=colour, edgecolor=surface, linewidth=1.5, label=label, zorder=3)

    for row in failed.itertuples():  # label only the failures
        ax.annotate(row.name, (row.molecular_weight, row.logp), xytext=(7, 5),
                    textcoords="offset points", fontsize=9, color=ink)

    ax.set(xlim=(0, max(650.0, results["molecular_weight"].max() * 1.08)),
           ylim=(y_min, y_max))
    ax.set_xlabel("Molecular weight (Da)", color=ink)
    ax.set_ylabel("logP (Crippen)", color=ink)
    ax.set_title("DockAssist: screened ligands in chemical space",
                 color=ink, fontsize=13, loc="left", pad=12)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(muted)
    ax.tick_params(colors=muted)
    ax.grid(color=muted, alpha=0.15, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(loc="upper left", frameon=False, fontsize=9, labelcolor=ink)

    fig.tight_layout()
    fig.savefig(plot_path, facecolor=surface)
    plt.close(fig)
