"""Shared ligand lookup, descriptor and rule-checking logic.

The CLI and the web app both call these functions so screening stays
identical in both interfaces.
"""

from __future__ import annotations

from dataclasses import dataclass
import re
from typing import Callable

import requests
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.*")  # bad SMILES are reported by DockAssist itself

PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
RCSB = "https://data.rcsb.org/rest/v1/core"
TIMEOUT = 20
PUBCHEM_PAUSE = 0.25  # PubChem allows at most 5 requests per second

# Common solvents, ions and crystallisation additives to ignore in PDB entries
NON_LIGAND_CODES = {
    "HOH", "DOD", "SO4", "PO4", "CL", "NA", "K", "CA", "MG", "MN", "ZN", "FE",
    "CU", "CO", "NI", "CD", "IOD", "BR", "GOL", "EDO", "PEG", "PG4", "ACT",
    "ACE", "FMT", "BME", "DMS", "MPD",
}
NON_LIGAND_TERMS = (
    "water", "sulfate", "phosphate", "chloride", "sodium", "potassium",
    "calcium", "magnesium", "zinc", "glycerol", "ethylene glycol",
)

DESCRIPTORS = {
    "molecular_weight": Descriptors.MolWt,
    "logp": Descriptors.MolLogP,
    "tpsa": Descriptors.TPSA,
    "hbd": Descriptors.NumHDonors,
    "hba": Descriptors.NumHAcceptors,
    "rotatable_bonds": Descriptors.NumRotatableBonds,
    "heavy_atoms": Descriptors.HeavyAtomCount,
    "ring_count": Descriptors.RingCount,
}

DESCRIPTOR_LABELS = {
    "molecular_weight": "Molecular weight (Da)",
    "logp": "LogP (Crippen)",
    "tpsa": "TPSA (Å²)",
    "hbd": "H-bond donors",
    "hba": "H-bond acceptors",
    "rotatable_bonds": "Rotatable bonds",
    "heavy_atoms": "Heavy atoms",
    "ring_count": "Ring count",
}

LIPINSKI_RULES = {
    "Molecular weight <= 500 Da": lambda d: d["molecular_weight"] <= 500,
    "LogP <= 5": lambda d: d["logp"] <= 5,
    "Hydrogen-bond donors <= 5": lambda d: d["hbd"] <= 5,
    "Hydrogen-bond acceptors <= 10": lambda d: d["hba"] <= 10,
}

@dataclass(frozen=True)
class DockingCheck:
    """One docking-oriented physicochemical check with a teaching explanation."""

    id: str
    label: str
    property: str
    unit: str
    threshold: str
    minimum: float | None
    maximum: float | None
    pass_explanation: str
    fail_low_explanation: str | None = None
    fail_high_explanation: str | None = None

    def evaluate(self, descriptors: dict) -> bool:
        value = descriptors[self.property]
        if self.minimum is not None and value < self.minimum:
            return False
        if self.maximum is not None and value > self.maximum:
            return False
        return True

    def explanation_for(self, descriptors: dict) -> str:
        value = descriptors[self.property]
        if self.minimum is not None and value < self.minimum:
            return self.fail_low_explanation or self.pass_explanation
        if self.maximum is not None and value > self.maximum:
            return self.fail_high_explanation or self.pass_explanation
        return self.pass_explanation


DOCKING_CHECKS = (
    DockingCheck(
        id="molecular_weight",
        label="Molecular weight between 100 and 600 Da",
        property="molecular_weight",
        unit="Da",
        threshold="100–600 Da",
        minimum=100,
        maximum=600,
        pass_explanation=(
            "Molecular weight is inside the 100–600 Da window commonly used "
            "for dockable small molecules."
        ),
        fail_low_explanation=(
            "This ligand is lighter than 100 Da. Very small fragments usually "
            "make few contacts with a binding pocket, so they often bind weakly "
            "and can dock into many sites. A docking score for such a fragment "
            "is a poor guide to specific binding."
        ),
        fail_high_explanation=(
            "This ligand is heavier than 600 Da. Large molecules often struggle "
            "to fit a typical binding pocket, can clash with the receptor, and "
            "have more shapes to sample, which makes pose prediction less reliable."
        ),
    ),
    DockingCheck(
        id="logp",
        label="LogP between -1 and 6",
        property="logp",
        unit="",
        threshold="-1 to 6",
        minimum=-1,
        maximum=6,
        pass_explanation=(
            "LogP is inside the -1 to 6 window used to flag extreme polarity "
            "or lipophilicity before docking."
        ),
        fail_low_explanation=(
            "LogP is below -1. Highly hydrophilic ligands pay a large desolvation "
            "penalty when they leave water to enter a binding site, and they often "
            "interact weakly with typical pockets."
        ),
        fail_high_explanation=(
            "LogP is above 6. Extremely lipophilic ligands often have poor aqueous "
            "solubility, bind non-specifically to hydrophobic surfaces, and can "
            "produce misleading docking scores."
        ),
    ),
    DockingCheck(
        id="tpsa",
        label="TPSA <= 140 A^2",
        property="tpsa",
        unit="Å²",
        threshold="<= 140 Å²",
        minimum=None,
        maximum=140,
        pass_explanation=(
            "TPSA is at or below 140 Å², so polar desolvation is less likely "
            "to dominate binding."
        ),
        fail_high_explanation=(
            "TPSA is above 140 Å². A large polar surface means the ligand must "
            "strip more water before binding, which is energetically costly, and "
            "high polarity can also reduce membrane permeability."
        ),
    ),
    DockingCheck(
        id="rotatable_bonds",
        label="Rotatable bonds <= 15",
        property="rotatable_bonds",
        unit="",
        threshold="<= 15",
        minimum=None,
        maximum=15,
        pass_explanation=(
            "The ligand has 15 or fewer rotatable bonds, which keeps "
            "conformational search more tractable."
        ),
        fail_high_explanation=(
            "More than 15 rotatable bonds greatly expands conformational space. "
            "Docking search can then undersample poses, so the reported pose may "
            "be wrong even when a score is returned."
        ),
    ),
    DockingCheck(
        id="heavy_atoms",
        label="At least 5 heavy atoms",
        property="heavy_atoms",
        unit="",
        threshold=">= 5",
        minimum=5,
        maximum=None,
        pass_explanation=(
            "The ligand has at least 5 heavy atoms, enough to form a more "
            "distinctive interaction pattern than a tiny fragment."
        ),
        fail_low_explanation=(
            "Fewer than 5 heavy atoms usually means a tiny fragment. Such "
            "molecules can fit many pockets and rarely form a distinctive "
            "interaction pattern, so docking scores are hard to interpret as "
            "specific binding."
        ),
    ),
)


def _docking_predicate(check: DockingCheck):
    return lambda descriptors: check.evaluate(descriptors)


# Kept as a label -> predicate map so the CLI can still iterate docking rules.
DOCKING_RULES = {check.label: _docking_predicate(check) for check in DOCKING_CHECKS}

LigandChooser = Callable[[list[tuple[str, str]]], tuple[str, str]]


@dataclass(frozen=True)
class Ligand:
    name: str
    source: str
    original_value: str
    smiles: str
    external_id: str | None = None


@dataclass(frozen=True)
class Structure:
    pdb_id: str
    title: str
    method: str
    resolution: float | None
    ligand_code: str


class LigandChoiceRequired(ValueError):
    """Raised when a PDB entry has several ligands and none was selected."""

    def __init__(self, pdb_id: str, options: list[tuple[str, str]]):
        self.pdb_id = pdb_id
        self.options = options
        labels = ", ".join(f"{name} ({code})" for code, name in options)
        super().__init__(
            f"PDB {pdb_id} contains several ligands. Choose one: {labels}"
        )


def get_json(url: str) -> dict:
    """GET a URL and turn network problems into readable errors."""
    try:
        response = requests.get(url, timeout=TIMEOUT)
        response.raise_for_status()
        return response.json()
    except requests.Timeout as error:
        raise ValueError("The external database request timed out.") from error
    except requests.ConnectionError as error:
        raise ValueError("Could not connect to the external database. "
                         "Check your internet connection.") from error
    except requests.HTTPError as error:
        status = getattr(error.response, "status_code", "unknown")
        if status == 404:
            raise ValueError("No matching record was found.") from error
        raise ValueError(f"External database request failed with HTTP {status}.") from error
    except ValueError as error:
        raise ValueError("The external database returned invalid JSON data.") from error


def to_mol(smiles: str) -> Chem.Mol:
    """Parse SMILES into an RDKit molecule, or raise a readable error."""
    molecule = Chem.MolFromSmiles(smiles.strip()) if smiles.strip() else None
    if molecule is None:
        raise ValueError("Invalid or empty SMILES string.")
    return molecule


def canonical(smiles: str) -> str:
    return Chem.MolToSmiles(to_mol(smiles))


def from_smiles(value: str) -> Ligand:
    return Ligand("User-supplied molecule", "SMILES", value, canonical(value))


def from_pubchem(value: str, by: str) -> Ligand:
    """Look up a compound in PubChem by 'name' or 'cid'."""
    if by == "cid":
        if not value.strip().isdigit() or int(value) <= 0:
            raise ValueError("PubChem CID must be a positive whole number.")
        key = value.strip()
    else:
        key = requests.utils.quote(value.strip(), safe="")

    data = get_json(f"{PUBCHEM}/{by}/{key}/property/"
                    "Title,CanonicalSMILES,IsomericSMILES/JSON")
    try:
        record = data["PropertyTable"]["Properties"][0]
    except (KeyError, IndexError, TypeError) as error:
        raise ValueError("No matching PubChem compound was found.") from error

    # PubChem has renamed its SMILES fields over time, so try each in turn
    smiles = next((record[k] for k in ("ConnectivitySMILES", "CanonicalSMILES",
                                       "SMILES", "IsomericSMILES") if record.get(k)), None)
    if not smiles:
        raise ValueError("PubChem did not provide a usable SMILES string.")

    cid = str(record.get("CID") or value.strip())
    source = "PubChem CID" if by == "cid" else "PubChem compound name"
    return Ligand(record.get("Title") or value, source, value, canonical(smiles), cid)


def _pdb_ligand_options(pdb_id: str, entry: dict) -> list[tuple[str, str]]:
    entity_ids = entry.get("rcsb_entry_container_identifiers", {}).get(
        "non_polymer_entity_ids") or []

    options = []
    for entity_id in entity_ids:
        try:
            entity = get_json(f"{RCSB}/nonpolymer_entity/{pdb_id}/{entity_id}")
        except ValueError:
            continue
        nonpoly = entity.get("pdbx_entity_nonpoly", {})
        info = entity.get("rcsb_nonpolymer_entity", {})
        code = (entity.get("rcsb_nonpolymer_entity_container_identifiers", {})
                .get("nonpolymer_comp_id") or nonpoly.get("comp_id"))
        if not code:
            continue
        name = str(info.get("pdbx_description") or nonpoly.get("name") or code)
        try:
            weight = float(info["formula_weight"]) * 1000  # stored in kDa
        except (KeyError, TypeError, ValueError):
            weight = None

        is_additive = (code.upper() in NON_LIGAND_CODES
                       or any(term in name.lower() for term in NON_LIGAND_TERMS)
                       or (weight is not None and weight < 70))
        if not is_additive:
            options.append((code.upper(), name))
    return options


def list_pdb_ligands(value: str) -> tuple[dict, list[tuple[str, str]]]:
    """Return the RCSB entry JSON and likely small-molecule ligands."""
    pdb_id = value.strip().upper()
    if not re.fullmatch(r"[A-Z0-9]{4}", pdb_id):
        raise ValueError("PDB structure IDs contain exactly four letters or numbers.")

    entry = get_json(f"{RCSB}/entry/{pdb_id}")
    options = _pdb_ligand_options(pdb_id, entry)
    if not options:
        raise ValueError("No likely small-molecule ligand was found in this entry.")
    return entry, options


def _cli_choose_ligand(options: list[tuple[str, str]]) -> tuple[str, str]:
    print("\nBound ligands found:")
    for i, (code, name) in enumerate(options, start=1):
        print(f"{i}. {name} ({code})")
    try:
        return options[int(input("\nChoose ligand number: ")) - 1]
    except (ValueError, IndexError) as error:
        raise ValueError("Invalid ligand selection.") from error


def from_pdb(
    value: str,
    ligand_code: str | None = None,
    chooser: LigandChooser | None = None,
) -> tuple[Ligand, Structure]:
    """Resolve a PDB entry and select a bound ligand.

    The CLI keeps the original numbered prompt. The web app passes
    ``ligand_code`` after the user picks from the returned options.
    """
    pdb_id = value.strip().upper()
    entry, options = list_pdb_ligands(pdb_id)

    if ligand_code:
        wanted = ligand_code.strip().upper()
        match = next((item for item in options if item[0] == wanted), None)
        if match is None:
            raise ValueError(f"Ligand {wanted} was not found in PDB {pdb_id}.")
        code, name = match
    elif len(options) == 1:
        code, name = options[0]
    elif chooser is not None:
        code, name = chooser(options)
    else:
        raise LigandChoiceRequired(pdb_id, options)

    descriptors = get_json(f"{RCSB}/chemcomp/{code}").get("rcsb_chem_comp_descriptor", {})
    smiles = next((descriptors[k] for k in ("smiles_stereo", "smiles", "SMILES_stereo",
                                            "SMILES") if descriptors.get(k)), None)
    if not smiles:
        raise ValueError("RCSB did not provide a usable SMILES string for this ligand.")

    resolution = (entry.get("rcsb_entry_info", {}).get("resolution_combined") or [None])[0]
    methods = ", ".join(m["method"] for m in entry.get("exptl") or [] if m.get("method"))

    ligand = Ligand(name.title(), "RCSB PDB structure", value, canonical(smiles), code)
    structure = Structure(
        pdb_id=pdb_id,
        title=entry.get("struct", {}).get("title") or f"PDB structure {pdb_id}",
        method=methods or "Not reported",
        resolution=float(resolution) if resolution is not None else None,
        ligand_code=code,
    )
    return ligand, structure


RESOLVERS = {
    "name": lambda v: from_pubchem(v, "name"),
    "smiles": from_smiles,
    "cid": lambda v: from_pubchem(v, "cid"),
}


def guess_type(value: str) -> str:
    """Whole numbers are CIDs, parseable strings are SMILES, the rest are names."""
    if value.strip().isdigit():
        return "cid"
    return "smiles" if Chem.MolFromSmiles(value.strip()) else "name"


def looks_like_pdb_id(value: str) -> bool:
    return bool(re.fullmatch(r"[A-Za-z0-9]{4}", value.strip()))


def looks_like_smiles_attempt(value: str) -> bool:
    """True when a string is more likely a broken SMILES than a compound name."""
    text = value.strip()
    if not text or " " in text:
        return False
    return bool(re.search(r"[=#\[\]()@+\\/]", text))


def detect_input_type(value: str) -> str:
    """Guess a web-app input type, including 4-character PDB IDs."""
    text = value.strip()
    if looks_like_pdb_id(text) and not text.isdigit() and Chem.MolFromSmiles(text) is None:
        return "pdb"
    guessed = guess_type(text)
    if guessed == "name" and looks_like_smiles_attempt(text):
        return "smiles"
    return guessed


def resolve_ligand(
    value: str,
    kind: str | None = None,
    ligand_code: str | None = None,
    chooser: LigandChooser | None = None,
    interactive: bool = False,
) -> tuple[Ligand, Structure | None]:
    """Resolve any supported input into a Ligand, plus PDB metadata if used."""
    text = value.strip()
    if not text:
        raise ValueError("Enter a compound name, SMILES, PubChem CID or PDB ID.")

    resolved_kind = (kind or detect_input_type(text)).strip().lower()
    if resolved_kind == "pdb":
        selected_chooser = chooser
        if selected_chooser is None and interactive and not ligand_code:
            selected_chooser = _cli_choose_ligand
        ligand, structure = from_pdb(
            text,
            ligand_code=ligand_code,
            chooser=selected_chooser,
        )
        return ligand, structure
    if resolved_kind not in RESOLVERS:
        raise ValueError(f"Unknown type '{resolved_kind}'.")
    return RESOLVERS[resolved_kind](text), None


def rule_results(rules: dict, descriptors: dict) -> list[dict]:
    return [
        {"label": label, "passed": bool(rule(descriptors))}
        for label, rule in rules.items()
    ]


def _format_measured(value, unit: str) -> str:
    text = f"{value:g}" if isinstance(value, float) else str(value)
    return f"{text} {unit}".strip()


def docking_rule_results(descriptors: dict) -> list[dict]:
    """Return docking checks with measured values, thresholds and explanations."""
    results = []
    for check in DOCKING_CHECKS:
        value = descriptors[check.property]
        passed = check.evaluate(descriptors)
        measured = _format_measured(value, check.unit)
        results.append({
            "id": check.id,
            "label": check.label,
            "passed": passed,
            "property": check.property,
            "value": value,
            "unit": check.unit,
            "threshold": check.threshold,
            "minimum": check.minimum,
            "maximum": check.maximum,
            "comparison": f"{measured} vs {check.threshold}",
            "explanation": check.explanation_for(descriptors),
        })
    return results


def _round_descriptor(value) -> float:
    rounded = round(float(value), 2)
    return 0.0 if rounded == 0 else rounded


def screen(ligand: Ligand) -> dict:
    """Calculate descriptors and rule checks for one ligand as a flat row."""
    molecule = to_mol(ligand.smiles)
    d = {key: _round_descriptor(func(molecule)) for key, func in DESCRIPTORS.items()}
    violations = sum(not rule(d) for rule in LIPINSKI_RULES.values())
    flags = [item["label"] for item in docking_rule_results(d) if not item["passed"]]
    return {
        "name": ligand.name, "source": ligand.source,
        "external_id": ligand.external_id, "smiles": ligand.smiles, **d,
        "lipinski_violations": violations,
        "passes_lipinski": violations <= 1,
        "docking_flags": len(flags),
        "flagged_properties": "; ".join(flags),
    }


def screen_report(ligand: Ligand, structure: Structure | None = None) -> dict:
    """Full screening payload used by the web app."""
    row = screen(ligand)
    docking_rules = docking_rule_results(row)
    payload = {
        "ligand": {
            "name": ligand.name,
            "source": ligand.source,
            "original_value": ligand.original_value,
            "smiles": ligand.smiles,
            "external_id": ligand.external_id,
        },
        "descriptors": {key: row[key] for key in DESCRIPTORS},
        "lipinski": {
            "violations": row["lipinski_violations"],
            "passes": row["passes_lipinski"],
            "rules": rule_results(LIPINSKI_RULES, row),
        },
        "docking": {
            "flags": row["docking_flags"],
            "flagged_properties": row["flagged_properties"],
            "rules": docking_rules,
            "failed": [rule for rule in docking_rules if not rule["passed"]],
        },
        "row": row,
        "structure": None,
        "limitation": (
            "DockAssist does not predict receptor binding, docking score, "
            "pose accuracy, selectivity, or biological activity."
        ),
    }
    if structure:
        payload["structure"] = {
            "pdb_id": structure.pdb_id,
            "title": structure.title,
            "method": structure.method,
            "resolution": structure.resolution,
            "ligand_code": structure.ligand_code,
        }
    return payload
