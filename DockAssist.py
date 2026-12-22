"""
DockAssist — Ligand Pre-Screener for Molecular Docking :)

Screens ligands with RDKit descriptors, Lipinski's rules and docking-oriented
checks. Input can be a compound name, SMILES, PubChem CID or PDB structure ID.

Usage:
    python DockAssist.py                                 # menu (single or batch)
    python DockAssist.py --batch ligands.csv [--out dir] # batch straight away

In batch mode the chemical-space plot is saved to the output folder and opened.

Batch CSV columns: "input" (required: name, SMILES or CID), "type" (optional:
name, smiles or cid; guessed if blank) and "name" (optional display label).

The web app is started separately:
    python -m dockassist.app
"""

from dockassist.cli import main, print_report, run_batch, run_interactive
from dockassist.core import (  # re-exported so existing imports keep working
    Ligand,
    Structure,
    canonical,
    from_pdb,
    from_pubchem,
    from_smiles,
    guess_type,
    screen,
    to_mol,
)

__all__ = [
    "Ligand",
    "Structure",
    "canonical",
    "from_pdb",
    "from_pubchem",
    "from_smiles",
    "guess_type",
    "main",
    "print_report",
    "run_batch",
    "run_interactive",
    "screen",
    "to_mol",
]


if __name__ == "__main__":
    raise SystemExit(main())
