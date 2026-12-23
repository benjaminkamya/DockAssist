"""Command-line interface for DockAssist."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys

from dockassist.batch import (
    batch_summary,
    deduplicate_results,
    load_batch_table,
    plot_chemical_space,
    screen_batch_table,
)
from dockassist.core import (
    LIPINSKI_RULES,
    Ligand,
    Structure,
    docking_rule_results,
    resolve_ligand,
    screen,
)


def print_report(ligand: Ligand, row: dict, structure: Structure | None) -> None:
    def section(title: str) -> None:
        print(f"\n{title}\n" + "-" * 58)

    def checks(rules: dict) -> None:
        for label, rule in rules.items():
            print(f"{'[PASS]' if rule(row) else '[FAIL]':<8} {label}")

    print("\n" + "=" * 58 + "\nDockAssist — Ligand Pre-Screening Report\n" + "=" * 58)

    section("Resolved Ligand")
    print(f"Name            : {ligand.name}\nInput source    : {ligand.source}\n"
          f"Original input  : {ligand.original_value}")
    if ligand.external_id:
        print(f"External ID     : {ligand.external_id}")
    print(f"Canonical SMILES: {ligand.smiles}")

    if structure:
        section("PDB Structure")
        res = f"{structure.resolution:.2f} A" if structure.resolution else "Not reported"
        print(f"PDB ID              : {structure.pdb_id}\n"
              f"Structure title     : {structure.title}\n"
              f"Experimental method : {structure.method}\n"
              f"Resolution          : {res}\n"
              f"Selected ligand     : {ligand.name} ({structure.ligand_code})")

    section("Molecular Descriptors")
    print(f"Molecular Weight : {row['molecular_weight']:.2f} Da\n"
          f"LogP             : {row['logp']:.2f}\n"
          f"TPSA             : {row['tpsa']:.2f} A^2\n"
          f"H-Bond Donors    : {row['hbd']}\nH-Bond Acceptors : {row['hba']}\n"
          f"Rotatable Bonds  : {row['rotatable_bonds']}\n"
          f"Heavy Atoms      : {row['heavy_atoms']}\nRing Count       : {row['ring_count']}")

    section("Lipinski Assessment")
    checks(LIPINSKI_RULES)
    print(f"\nViolations: {row['lipinski_violations']}\nOverall: " +
          ("Passes the conventional Lipinski assessment." if row["passes_lipinski"]
           else "More than one Lipinski violation."))

    section("Docking-Oriented Ligand Assessment")
    for rule in docking_rule_results(row):
        status = "[PASS]" if rule["passed"] else "[FAIL]"
        print(f"{status:<8} {rule['label']}")
        print(f"         Measured: {rule['comparison']}")
        if not rule["passed"]:
            print(f"         Why it matters: {rule['explanation']}")

    section("Interpretation")
    n = row["docking_flags"]
    if n == 0:
        print("No obvious ligand-level physicochemical concerns were detected. "
              "Target-specific suitability still depends on the receptor and binding site.")
    elif n <= 2:
        print("The ligand may still be dockable, but review the flagged properties "
              "before preparation. Target-specific suitability remains unknown.")
    else:
        print("Several ligand-level properties may complicate preparation or docking. "
              "Manual review is recommended before continuing.")

    section("Scientific Limitation")
    print("DockAssist does not predict receptor binding, docking score, pose accuracy, "
          "selectivity, or biological activity.")


def run_interactive() -> int:
    print("\nDockAssist\n" + "=" * 58 + "\nChoose an input type:\n"
          "1. Compound or drug name\n2. SMILES\n3. PubChem CID\n4. PDB structure ID\n"
          "5. Batch screen a CSV file (with chemical-space plot)")
    menu = {"1": "name", "2": "smiles", "3": "cid", "4": "pdb", "5": "batch"}
    try:
        choice = menu.get(input("\nSelection: ").strip())
        if choice is None:
            raise ValueError("Choose 1, 2, 3, 4 or 5.")
        if choice == "batch":
            default = Path(__file__).resolve().parent.parent / "example_ligands.csv"
            entered = input(f"CSV file [Enter for {default.name}]: ").strip().strip('"')
            csv_path = Path(entered) if entered else default
            return run_batch(csv_path, csv_path.parent / "results", open_plot=True)
        value = input(f"Enter {'PDB structure ID' if choice == 'pdb' else choice}: ").strip()
        ligand, structure = resolve_ligand(value, kind=choice, interactive=True)
        print_report(ligand, screen(ligand), structure)
    except ValueError as error:
        print(f"\nError: {error}")
        return 1
    except KeyboardInterrupt:
        print("\nOperation cancelled.")
        return 1
    return 0


def run_batch(csv_path: Path, out_dir: Path, open_plot: bool = True) -> int:
    """Screen every ligand in a CSV, clean the results, save table and plot."""
    import pandas as pd

    try:
        table = load_batch_table(csv_path)
    except ValueError as error:
        message = str(error)
        if message.startswith("could not find"):
            print(f"Error: {message}")
        elif "column called" in message:
            print(f"Error: {message}")
        else:
            print(f"Error: {message}")
        return 1

    print(f"\nScreening {len(table)} ligands from {csv_path.name}...")

    def progress(status: str, label: str, error: str | None) -> None:
        if status == "ok":
            print(f"  [OK]   {label}")
        else:
            print(f"  [SKIP] {label}: {error}")

    rows, errors = screen_batch_table(table, pause=True, progress=progress)

    if not rows:
        print("\nNo ligands could be screened.")
        return 1

    results, duplicates = deduplicate_results(rows)

    out_dir.mkdir(parents=True, exist_ok=True)
    results.to_csv(out_dir / "dockassist_results.csv", index=False)
    if errors:
        pd.DataFrame(errors).to_csv(out_dir / "dockassist_errors.csv", index=False)
    plot_path = out_dir / "dockassist_chemical_space.png"
    plot_chemical_space(results, plot_path)

    summary = batch_summary(table, results, errors, duplicates)
    n = summary["screened"]
    print("\n" + "=" * 58 + "\nDockAssist — Batch Summary\n" + "=" * 58)
    print(f"Ligands in file           : {summary['ligands_in_file']}\n"
          f"Screened                  : {n}\n"
          f"Skipped (errors)          : {summary['skipped']}\n"
          f"Duplicates removed        : {summary['duplicates_removed']}\n"
          f"Pass Lipinski (<=1 viol.) : {summary['pass_lipinski']} of {n}\n"
          f"No docking-oriented flags : {summary['no_docking_flags']} of {n}")
    print("\nMedian descriptors of screened set\n" + "-" * 58)
    medians = results[["molecular_weight", "logp", "tpsa", "rotatable_bonds"]].median()
    print(medians.round(2).to_string())
    print(f"\nOutputs saved to {out_dir.resolve()}")
    if open_plot and should_open_plot():
        open_file(plot_path)
    return 0


def should_open_plot() -> bool:
    """Skip GUI opening in tests, CI, or other non-interactive sessions."""
    if os.environ.get("PYTEST_CURRENT_TEST"):
        return False
    if os.environ.get("DOCKASSIST_NO_OPEN", "").strip() in {"1", "true", "TRUE", "yes"}:
        return False
    if not sys.stdout.isatty():
        return False
    return True


def open_file(path: Path) -> None:
    """Open a file in the system's default viewer (best effort)."""
    if not should_open_plot():
        return
    try:
        if sys.platform.startswith("win"):
            os.startfile(path)  # type: ignore[attr-defined]
        elif sys.platform == "darwin":
            subprocess.run(["open", str(path)], check=False)
        else:
            subprocess.run(["xdg-open", str(path)], check=False,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except OSError:
        print(f"Open the plot here: {path.resolve()}")


def main() -> int:
    parser = argparse.ArgumentParser(description="DockAssist ligand pre-screener")
    parser.add_argument("--batch", type=Path, help="CSV of ligands ('input' column)")
    parser.add_argument("--out", type=Path, default=Path("results"),
                        help="folder for batch outputs (default: results)")
    parser.add_argument("--no-open", action="store_true",
                        help="do not open the batch chemical-space plot")
    args = parser.parse_args()
    if args.batch:
        return run_batch(args.batch, args.out, open_plot=not args.no_open)
    return run_interactive()
