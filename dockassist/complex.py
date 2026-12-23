"""Lightweight PDB receptor, pocket and ligand-fit pre-docking checks.

These helpers parse a PDB file with the standard library, flag common
receptor-prep issues, summarise a bound-ligand pocket, and compare an
optional candidate ligand with that pocket. The results are heuristics
for deciding whether a complex is worth docking. They are not docking
scores, poses or binding-affinity predictions.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
import math
import re

import requests
from rdkit.Chem import rdMolDescriptors

from rdkit import Chem
from rdkit.Chem import AllChem

from dockassist.core import (
    NON_LIGAND_CODES,
    TIMEOUT,
    detect_input_type,
    resolve_ligand,
    screen,
    to_mol,
)

PDB_DOWNLOAD = "https://files.rcsb.org/download/{pdb_id}.pdb"
MAX_PDB_CHARS = 12_000_000
POCKET_RADIUS = 5.0
BOX_PADDING = 9.0
BOX_MIN = 16.0
BOX_MAX = 40.0
RESOLUTION_FLAG = 2.5
CHAIN_BREAK_DISTANCE = 4.5
PREP_TOOL_NOTE = "Fix this in your prep tool before docking. DockAssist only points it out."

WATER_CODES = {"HOH", "DOD", "WAT", "H2O"}
STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "SEC", "PYL", "ASX", "GLX", "UNK",
}
NUCLEOTIDES = {
    "A", "C", "G", "U", "I", "DA", "DC", "DG", "DT", "DU", "DI",
    "ADE", "CYT", "GUA", "THY", "URA",
}
HYDROPHOBIC = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "GLY"}
POLAR = {"SER", "THR", "ASN", "GLN", "TYR", "CYS"}
POSITIVE = {"LYS", "ARG", "HIS"}
NEGATIVE = {"ASP", "GLU"}
AROMATIC = {"PHE", "TYR", "TRP", "HIS"}
ION_OR_BUFFER = {
    "ZN", "MG", "MN", "CA", "FE", "CU", "CO", "NI", "CD", "NA", "K", "CL",
    "BR", "IOD", "SO4", "PO4", "GOL", "EDO", "DMS", "PEG", "PG4", "ACT",
    "ACE", "FMT", "BME", "MPD", "NO3", "NH4", "AZI", "SCN",
}
MODIFIED_RESIDUES = {
    "CSO", "MSE", "SEP", "TPO", "PTR", "CSD", "CME", "OCS", "KCX", "LLP",
    "PCA", "MLY", "M3L", "HYP", "SEC", "PYL", "CAS", "ALY", "NEP", "SMC",
}
COFACTOR_OR_SUGAR = {
    "HEM", "HEC", "HEA", "NAD", "NAP", "FAD", "FMN", "ATP", "ADP", "AMP",
    "SAM", "SAH", "COA", "NAG", "MAN", "BMA", "FUC", "NDG", "GAL", "GLC",
    "BOG", "LDA", "OLC", "PLM",
}

EXAMPLE_COMPLEXES = [
    {
        "pdb_id": "1HVR",
        "label": "1HVR HIV-1 protease",
        "note": "Classic protease–inhibitor docking benchmark",
    },
    {
        "pdb_id": "3PTB",
        "label": "3PTB trypsin–benzamidine",
        "note": "Small serine-protease pocket with a compact ligand",
    },
    {
        "pdb_id": "4PH9",
        "label": "4PH9 COX-2",
        "note": "Membrane-enzyme NSAID pocket used in docking tutorials",
    },
]

LIMITATION = (
    "DockAssist is a pre-docking validation aid. These receptor flags, pocket "
    "summaries and ligand-fit notes are fast heuristics. They are not a docking "
    "score, binding pose, binding affinity, or evidence that a ligand will bind."
)


@dataclass
class Atom:
    record: str
    serial: int
    name: str
    altloc: str
    resname: str
    chain: str
    resseq: int
    icode: str
    x: float
    y: float
    z: float
    element: str
    occupancy: float = 1.0

    @property
    def residue_key(self) -> tuple[str, str, int, str]:
        return (self.resname, self.chain, self.resseq, self.icode)

    @property
    def is_hydrogen(self) -> bool:
        element = (self.element or "").strip().upper()
        if element:
            return element in {"H", "D"}
        name = self.name.strip().upper()
        return name.startswith("H") or name.startswith("D")

    @property
    def is_polymer(self) -> bool:
        if self.resname in MODIFIED_RESIDUES:
            return True
        return self.record == "ATOM" and (
            self.resname in STANDARD_AA or self.resname in NUCLEOTIDES
        )


@dataclass
class LigandInstance:
    code: str
    chain: str
    resseq: int
    icode: str
    atoms: list[Atom] = field(default_factory=list)

    @property
    def key(self) -> str:
        insert = self.icode.strip()
        return f"{self.code}:{self.chain}:{self.resseq}{insert}"

    @property
    def label(self) -> str:
        insert = self.icode.strip()
        chain = self.chain or "?"
        return f"{self.code} {chain} {self.resseq}{insert}".strip()

    @property
    def heavy_atoms(self) -> int:
        return sum(1 for atom in self.atoms if not atom.is_hydrogen)


@dataclass
class ParsedComplex:
    pdb_id: str | None
    title: str
    method: str
    atoms: list[Atom]
    resolution: float | None
    missing_residues: list[str]
    source: str
    pdb_text: str


def _field(line: str, start: int, end: int) -> str:
    if len(line) < start:
        return ""
    return line[start - 1:end]


def _parse_float(text: str) -> float | None:
    try:
        return float(text.strip())
    except (TypeError, ValueError):
        return None


def _parse_int(text: str) -> int | None:
    try:
        return int(text.strip())
    except (TypeError, ValueError):
        return None


def normalise_pdb_id(value: str) -> str:
    pdb_id = (value or "").strip().upper()
    if not re.fullmatch(r"[A-Z0-9]{4}", pdb_id):
        raise ValueError("PDB structure IDs contain exactly four letters or numbers.")
    return pdb_id


def fetch_pdb_text(pdb_id: str) -> str:
    """Download a PDB-format structure from RCSB."""
    pdb_id = normalise_pdb_id(pdb_id)
    url = PDB_DOWNLOAD.format(pdb_id=pdb_id)
    try:
        response = requests.get(url, timeout=TIMEOUT)
        response.raise_for_status()
    except requests.Timeout as error:
        raise ValueError("The RCSB PDB download timed out.") from error
    except requests.ConnectionError as error:
        raise ValueError(
            "Could not connect to RCSB PDB. Check your internet connection."
        ) from error
    except requests.HTTPError as error:
        status = getattr(error.response, "status_code", "unknown")
        if status == 404:
            raise ValueError(f"No PDB file was found for {pdb_id}.") from error
        raise ValueError(f"RCSB PDB download failed with HTTP {status}.") from error
    text = response.text or ""
    if "ATOM" not in text and "HETATM" not in text:
        raise ValueError(f"RCSB did not return a usable PDB structure for {pdb_id}.")
    return text


def decode_pdb_bytes(raw: bytes) -> str:
    if not raw or not raw.strip():
        raise ValueError("The uploaded PDB file is empty.")
    if len(raw) > MAX_PDB_CHARS:
        raise ValueError("The uploaded PDB file is too large for this pre-check.")
    for encoding in ("utf-8-sig", "utf-8", "latin-1"):
        try:
            return raw.decode(encoding)
        except UnicodeDecodeError:
            continue
    raise ValueError("Could not decode the PDB file as text.")


def _guess_element(atom_name: str, element_field: str) -> str:
    element = element_field.strip().upper()
    if element:
        return element
    name = atom_name.strip()
    letters = "".join(ch for ch in name if ch.isalpha())
    if not letters:
        return ""
    if letters[0] in {"H", "D"}:
        return letters[0]
    if len(letters) >= 2 and letters[:2].upper() in {
        "CL", "BR", "NA", "MG", "ZN", "FE", "MN", "CU", "CO", "NI", "CD", "SE",
    }:
        return letters[:2].upper()
    return letters[0].upper()


def parse_pdb(text: str, pdb_id: str | None = None, source: str = "PDB file") -> ParsedComplex:
    """Parse coordinates, resolution and missing-residue remarks from PDB text."""
    if not text or not text.strip():
        raise ValueError("The PDB content is empty.")
    if len(text) > MAX_PDB_CHARS:
        raise ValueError("The PDB content is too large for this pre-check.")

    atoms: list[Atom] = []
    title_parts: list[str] = []
    method_parts: list[str] = []
    resolution = None
    missing: list[str] = []
    in_model = False
    seen_model = False
    header_id = None

    for raw_line in text.splitlines():
        line = raw_line.rstrip("\n")
        record = line[:6].strip().upper()
        if record == "HEADER":
            header_id = _field(line, 63, 66).strip().upper() or header_id
            continue
        if record == "TITLE":
            title_parts.append(_field(line, 11, 80).strip())
            continue
        if record == "EXPDTA":
            method_parts.append(_field(line, 11, 79).strip() or line[6:].strip())
            continue
        if record == "REMARK":
            remark_num = _field(line, 8, 10).strip()
            if remark_num == "2" and resolution is None:
                match = re.search(
                    r"RESOLUTION\.\s+([0-9]*\.?[0-9]+)\s+ANGSTROMS",
                    line,
                    re.IGNORECASE,
                )
                if match:
                    resolution = float(match.group(1))
            elif remark_num == "465":
                parsed = _parse_missing_residue(line)
                if parsed:
                    missing.append(parsed)
            continue
        if record == "MODEL":
            if seen_model:
                break
            in_model = True
            seen_model = True
            continue
        if record == "ENDMDL":
            if in_model:
                break
            continue
        if record not in {"ATOM", "HETATM"}:
            continue
        if seen_model and not in_model:
            continue

        serial = _parse_int(_field(line, 7, 11)) or (len(atoms) + 1)
        name = _field(line, 13, 16).strip()
        altloc = _field(line, 17, 17).strip()
        resname = _field(line, 18, 20).strip().upper()
        chain = _field(line, 22, 22).strip()
        resseq = _parse_int(_field(line, 23, 26))
        icode = _field(line, 27, 27).strip()
        x = _parse_float(_field(line, 31, 38))
        y = _parse_float(_field(line, 39, 46))
        z = _parse_float(_field(line, 47, 54))
        occupancy = _parse_float(_field(line, 55, 60))
        element = _guess_element(name, _field(line, 77, 78))
        if resseq is None or x is None or y is None or z is None or not resname:
            continue
        atoms.append(Atom(
            record=record,
            serial=serial,
            name=name,
            altloc=altloc,
            resname=resname,
            chain=chain,
            resseq=resseq,
            icode=icode,
            x=x,
            y=y,
            z=z,
            element=element,
            occupancy=occupancy if occupancy is not None else 1.0,
        ))

    if not atoms:
        raise ValueError("No ATOM or HETATM records were found in this PDB file.")

    title = " ".join(part for part in title_parts if part).strip()
    method = " ".join(part for part in method_parts if part).strip() or "Not reported"
    resolved_id = (pdb_id or header_id or "").strip().upper() or None
    return ParsedComplex(
        pdb_id=resolved_id,
        title=title or (f"PDB structure {resolved_id}" if resolved_id else "Uploaded PDB structure"),
        method=method,
        atoms=atoms,
        resolution=resolution,
        missing_residues=missing,
        source=source,
        pdb_text=text,
    )


def _parse_missing_residue(line: str) -> str | None:
    body = line[10:].strip() if len(line) > 10 else line.strip()
    if not body:
        return None
    upper = body.upper()
    skip_tokens = (
        "MISSING RESIDUES",
        "THE FOLLOWING",
        "EXPERIMENT",
        "IDENTIFIER",
        "M RES",
        "SSSEQ",
        "REMARK",
    )
    if any(token in upper for token in skip_tokens):
        return None
    parts = body.split()
    if len(parts) >= 4 and parts[0].isdigit() and len(parts[1]) <= 3:
        model, resname, chain, resseq = parts[0], parts[1], parts[2], parts[3]
        return f"{resname} {chain} {resseq}"
    if len(parts) >= 3 and len(parts[0]) <= 3 and parts[0].isalpha():
        resname, chain, resseq = parts[0], parts[1], parts[2]
        if any(ch.isdigit() for ch in resseq):
            return f"{resname} {chain} {resseq}"
    return None


def _unique_residues(atoms: list[Atom], predicate) -> list[tuple[str, str, int, str]]:
    keys = []
    seen = set()
    for atom in atoms:
        if not predicate(atom):
            continue
        key = atom.residue_key
        if key in seen:
            continue
        seen.add(key)
        keys.append(key)
    return keys


def _polymer_chains(atoms: list[Atom]) -> list[str]:
    chains = []
    seen = set()
    for atom in atoms:
        if not atom.is_polymer:
            continue
        chain = atom.chain or "?"
        if chain in seen:
            continue
        seen.add(chain)
        chains.append(chain)
    return chains


def chain_summaries(atoms: list[Atom]) -> list[dict]:
    grouped: dict[str, set[tuple[str, int, str]]] = {}
    kinds: dict[str, set[str]] = {}
    for atom in _preferred_atoms(atoms):
        if not atom.is_polymer:
            continue
        chain = atom.chain or "?"
        grouped.setdefault(chain, set()).add((atom.resname, atom.resseq, atom.icode))
        kind = "protein" if atom.resname in STANDARD_AA else "nucleic"
        kinds.setdefault(chain, set()).add(kind)
    summaries = []
    for chain, residues in grouped.items():
        kind_set = kinds.get(chain) or {"polymer"}
        summaries.append({
            "chain": chain,
            "residue_count": len(residues),
            "kind": "mixed" if len(kind_set) > 1 else next(iter(kind_set)),
        })
    return summaries


def find_chain_breaks(atoms: list[Atom]) -> list[dict]:
    """Flag residue-number gaps and long CA/P jumps as chain breaks."""
    by_chain: dict[str, dict[tuple[int, str], Atom]] = defaultdict(dict)
    residue_order: dict[str, list[tuple[int, str, str]]] = defaultdict(list)
    seen_res: dict[str, set[tuple[int, str]]] = defaultdict(set)
    for atom in _preferred_atoms(atoms):
        if not atom.is_polymer:
            continue
        chain = atom.chain or "?"
        key = (atom.resseq, atom.icode)
        if key not in seen_res[chain]:
            seen_res[chain].add(key)
            residue_order[chain].append((atom.resseq, atom.icode, atom.resname))
        anchor_names = {"CA"} if atom.resname in STANDARD_AA else {"P", "C4'", "C4*"}
        if atom.name in anchor_names and key not in by_chain[chain]:
            by_chain[chain][key] = atom

    breaks = []
    for chain, residues in residue_order.items():
        for previous, current in zip(residues, residues[1:]):
            prev_key = (previous[0], previous[1])
            curr_key = (current[0], current[1])
            gap = current[0] - previous[0]
            prev_atom = by_chain[chain].get(prev_key)
            curr_atom = by_chain[chain].get(curr_key)
            distance = _distance(prev_atom, curr_atom) if prev_atom and curr_atom else None
            geometric = distance is not None and distance > CHAIN_BREAK_DISTANCE
            if not geometric:
                continue
            reason = [f"the backbone jumps {distance:.1f} Å between neighbouring residues"]
            if gap > 1:
                reason.append(f"residue numbers go from {previous[0]} to {current[0]}")
            breaks.append({
                "chain": chain,
                "after": f"{previous[2]} {chain} {previous[0]}{previous[1]}".strip(),
                "before": f"{current[2]} {chain} {current[0]}{current[1]}".strip(),
                "distance": round(distance, 2) if distance is not None else None,
                "reason": "; ".join(reason),
            })
    return breaks


def water_molecules(atoms: list[Atom]) -> list[dict]:
    grouped: dict[tuple[str, str, int, str], list[Atom]] = defaultdict(list)
    for atom in _preferred_atoms(atoms):
        if atom.resname in WATER_CODES:
            grouped[atom.residue_key].append(atom)
    waters = []
    for (resname, chain, resseq, icode), members in grouped.items():
        oxygen = next((atom for atom in members if not atom.is_hydrogen), members[0])
        waters.append({
            "resname": resname,
            "chain": chain,
            "resseq": resseq,
            "icode": icode,
            "label": f"{resname} {chain} {resseq}{icode}".strip(),
            "x": oxygen.x,
            "y": oxygen.y,
            "z": oxygen.z,
        })
    return waters


def classify_waters(atoms: list[Atom], ligand: LigandInstance | None) -> dict:
    waters = water_molecules(atoms)
    pocket = []
    bulk = []
    ligand_atoms = []
    if ligand:
        ligand_atoms = [atom for atom in ligand.atoms if not atom.is_hydrogen] or ligand.atoms
    for water in waters:
        probe = Atom(
            record="HETATM", serial=0, name="O", altloc="", resname=water["resname"],
            chain=water["chain"], resseq=water["resseq"], icode=water["icode"],
            x=water["x"], y=water["y"], z=water["z"], element="O",
        )
        near_pocket = bool(ligand_atoms) and any(
            _distance(probe, lig) <= POCKET_RADIUS for lig in ligand_atoms
        )
        (pocket if near_pocket else bulk).append(water)
    return {
        "total": len(waters),
        "pocket": pocket,
        "bulk": bulk,
        "pocket_count": len(pocket),
        "bulk_count": len(bulk),
        "radius": POCKET_RADIUS,
    }


def structure_overview(parsed: ParsedComplex) -> dict:
    chains = chain_summaries(parsed.atoms)
    resolution = parsed.resolution
    method = parsed.method
    notes = []
    if resolution is None:
        notes.append("Resolution is not listed, so check the experimental method before you dock.")
    elif resolution > RESOLUTION_FLAG:
        notes.append(
            f"Resolution is {resolution:g} Å. Above {RESOLUTION_FLAG:g} Å, side chains can be fuzzy."
        )
    else:
        notes.append(f"Resolution is {resolution:g} Å, which is fine for a first docking try.")
    if len(chains) > 1:
        labels = ", ".join(f"{item['chain']} ({item['residue_count']} residues)" for item in chains)
        notes.append(f"Chains: {labels}. Choose the chain or pair you actually want to dock.")
    elif chains:
        notes.append(f"There is one protein chain: {chains[0]['chain']}.")
    else:
        notes.append("No standard protein chain was found.")
    method_upper = method.upper()
    suitable = "X-RAY" in method_upper or "ELECTRON" in method_upper or method == "Not reported"
    if "NMR" in method_upper:
        notes.append("NMR files often contain several models. Pick one model before docking.")
        suitable = False
    return {
        "method": method,
        "resolution": resolution,
        "chains": chains,
        "title": parsed.title,
        "suitable_for_first_pass": suitable and (resolution is None or resolution <= RESOLUTION_FLAG),
        "summary": " ".join(notes),
    }


def _preferred_atoms(atoms: list[Atom]) -> list[Atom]:
    """Keep the highest-occupancy altLoc, preferring blank or 'A'."""
    grouped: dict[tuple, list[Atom]] = defaultdict(list)
    for atom in atoms:
        grouped[(atom.record, atom.serial, atom.name, atom.residue_key)].append(atom)
    chosen = []
    for group in grouped.values():
        group.sort(key=lambda atom: (
            0 if atom.altloc in {"", "A"} else 1,
            -atom.occupancy,
            atom.altloc,
        ))
        chosen.append(group[0])
    return chosen


def list_organic_ligands(atoms: list[Atom]) -> list[LigandInstance]:
    grouped: dict[tuple[str, str, int, str], LigandInstance] = {}
    for atom in _preferred_atoms(atoms):
        if atom.record != "HETATM":
            continue
        if atom.resname in WATER_CODES or atom.resname in NON_LIGAND_CODES:
            continue
        if atom.resname in STANDARD_AA or atom.resname in MODIFIED_RESIDUES:
            continue
        key = atom.residue_key
        instance = grouped.get(key)
        if instance is None:
            instance = LigandInstance(
                code=atom.resname,
                chain=atom.chain,
                resseq=atom.resseq,
                icode=atom.icode,
            )
            grouped[key] = instance
        instance.atoms.append(atom)
    ligands = [item for item in grouped.values() if item.heavy_atoms >= 6]
    ligands.sort(key=lambda item: (-item.heavy_atoms, item.code, item.chain, item.resseq))
    return ligands


def select_ligand(
    ligands: list[LigandInstance],
    ligand_code: str | None = None,
    ligand_chain: str | None = None,
    ligand_resseq: int | None = None,
) -> LigandInstance | None:
    if not ligands:
        return None
    matches = ligands
    if ligand_code:
        wanted = ligand_code.strip().upper()
        matches = [item for item in matches if item.code == wanted]
        if not matches:
            raise ValueError(f"Ligand {wanted} was not found in this structure.")
    if ligand_chain:
        chain = ligand_chain.strip()
        chained = [item for item in matches if item.chain == chain]
        if chained:
            matches = chained
    if ligand_resseq is not None:
        numbered = [item for item in matches if item.resseq == int(ligand_resseq)]
        if numbered:
            matches = numbered
    return matches[0]


def _flag(
    check_id: str,
    label: str,
    passed: bool,
    value,
    comparison: str,
    explanation: str,
    details: dict | None = None,
) -> dict:
    payload = {
        "id": check_id,
        "label": label,
        "passed": passed,
        "value": value,
        "comparison": comparison,
        "explanation": explanation,
    }
    if details:
        payload["details"] = details
    return payload


def receptor_flags(parsed: ParsedComplex) -> list[dict]:
    atoms = parsed.atoms
    waters = _unique_residues(atoms, lambda atom: atom.resname in WATER_CODES)
    chains = _polymer_chains(atoms)
    altloc_atoms = [atom for atom in atoms if atom.altloc]
    het_names = sorted({
        atom.resname
        for atom in atoms
        if atom.record == "HETATM"
        and atom.resname not in WATER_CODES
        and atom.resname not in MODIFIED_RESIDUES
    })
    ligands = [name for name in het_names if name not in ION_OR_BUFFER and name not in NON_LIGAND_CODES]
    additives = [name for name in het_names if name in ION_OR_BUFFER or name in NON_LIGAND_CODES]
    hydrogens = sum(1 for atom in atoms if atom.is_hydrogen)
    missing_count = len(parsed.missing_residues)

    water_count = len(waters)
    flags = [
        _flag(
            "crystal_waters",
            "Crystal waters (HOH)",
            water_count == 0,
            water_count,
            f"{water_count} water molecule{'s' if water_count != 1 else ''}",
            (
                "No crystallographic waters were found."
                if water_count == 0
                else "Most docking protocols strip bulk crystal waters before grid generation. "
                "Keep a water only when it is a conserved catalytic or bridging water that the "
                "native ligand actually uses."
            ),
            {"count": water_count},
        ),
        _flag(
            "polymer_chains",
            "Multiple polymer chains",
            len(chains) <= 1,
            len(chains),
            (
                f"{len(chains)} chain{'s' if len(chains) != 1 else ''}"
                + (f": {', '.join(chains)}" if chains else "")
            ),
            (
                "A single polymer chain is present, so chain selection is unambiguous."
                if len(chains) <= 1
                else "This entry contains more than one polymer chain. Choose the biological "
                "target chain or dimer intentionally before docking; extra copies, fusion "
                "partners or symmetry mates can change the pocket or the search box."
            ),
            {"chains": chains},
        ),
        _flag(
            "alternate_conformations",
            "Alternate conformations (altLoc)",
            len(altloc_atoms) == 0,
            len(altloc_atoms),
            f"{len(altloc_atoms)} atom{'s' if len(altloc_atoms) != 1 else ''} with altLoc labels",
            (
                "No alternate atom locations were recorded."
                if not altloc_atoms
                else "Unresolved alternate locations can break receptor preparation, protonation "
                "and grid generation. Choose one conformer, usually the highest-occupancy altLoc, "
                "before docking."
            ),
            {"atom_count": len(altloc_atoms)},
        ),
        _flag(
            "hetero_groups",
            "Co-factors, metals and other HETATMs",
            not het_names,
            len(het_names),
            (
                "none"
                if not het_names
                else (
                    f"ligands: {', '.join(ligands) or 'none'}; "
                    f"ions/buffers: {', '.join(additives) or 'none'}"
                )
            ),
            (
                "No non-water HETATM groups were found."
                if not het_names
                else "Co-crystallised ligands often mark the pocket you intend to dock into and "
                "may need to be extracted as the reference pose. Common ions, metals and "
                "crystallisation buffers such as ZN, MG, SO4, GOL, EDO or DMS are usually "
                "stripped unless the metal is catalytic and part of the site."
            ),
            {"ligands": ligands, "additives": additives, "all": het_names},
        ),
        _resolution_flag(parsed.resolution),
        _flag(
            "missing_residues",
            "Missing residues (REMARK 465)",
            missing_count == 0,
            missing_count,
            (
                "no REMARK 465 missing residues"
                if missing_count == 0
                else f"{missing_count} missing residue{'s' if missing_count != 1 else ''}"
            ),
            (
                "No missing-residue records were listed in REMARK 465."
                if missing_count == 0
                else "Missing residues, especially in loops near the pocket, leave holes in the "
                "receptor. Docking into an incomplete site can invent contacts or miss steric "
                "clashes that the real protein would have."
            ),
            {"residues": parsed.missing_residues[:40], "count": missing_count},
        ),
        _flag(
            "hydrogens",
            "Missing hydrogens",
            hydrogens > 0,
            hydrogens,
            f"{hydrogens} hydrogen atom{'s' if hydrogens != 1 else ''} present",
            (
                "Hydrogen atoms are present in this file. Still confirm polar hydrogens, "
                "protonation and tautomers at pH 7.4 before docking."
                if hydrogens
                else "This PDB file has no hydrogen atoms. Add polar hydrogens, assign "
                "protonation and tautomers at physiological pH 7.4, and check histidine "
                "states before docking."
            ),
            {"hydrogen_count": hydrogens},
        ),
    ]
    return flags


def _resolution_flag(resolution: float | None) -> dict:
    if resolution is None:
        return _flag(
            "resolution",
            "Resolution (REMARK 2)",
            False,
            None,
            "resolution not reported",
            "No REMARK 2 resolution was found. NMR, cryo-EM or incomplete headers need a "
            "separate quality check; low-resolution coordinates make side-chain placement "
            "and pocket shape less reliable for docking.",
            {"resolution": None, "threshold": RESOLUTION_FLAG},
        )
    passed = resolution <= RESOLUTION_FLAG
    return _flag(
        "resolution",
        "Resolution (REMARK 2)",
        passed,
        resolution,
        f"{resolution:g} Å vs ≤ {RESOLUTION_FLAG:g} Å",
        (
            f"The reported resolution is {resolution:g} Å, which is acceptable for a first "
            "docking pass."
            if passed
            else f"The reported resolution is {resolution:g} Å. Above {RESOLUTION_FLAG:g} Å, "
            "side chains and ligand pose are less certain, so pocket contacts from docking "
            "should be treated cautiously."
        ),
        {"resolution": resolution, "threshold": RESOLUTION_FLAG},
    )


def _distance(a: Atom, b: Atom) -> float:
    return math.sqrt((a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2)


def _centroid(atoms: list[Atom]) -> tuple[float, float, float]:
    heavy = [atom for atom in atoms if not atom.is_hydrogen] or atoms
    n = len(heavy)
    return (
        sum(atom.x for atom in heavy) / n,
        sum(atom.y for atom in heavy) / n,
        sum(atom.z for atom in heavy) / n,
    )


def _spans(atoms: list[Atom]) -> dict:
    heavy = [atom for atom in atoms if not atom.is_hydrogen] or atoms
    xs = [atom.x for atom in heavy]
    ys = [atom.y for atom in heavy]
    zs = [atom.z for atom in heavy]
    span_x = max(xs) - min(xs)
    span_y = max(ys) - min(ys)
    span_z = max(zs) - min(zs)
    diameter = 0.0
    for i, left in enumerate(heavy):
        for right in heavy[i + 1:]:
            diameter = max(diameter, _distance(left, right))
    return {
        "span_x": round(span_x, 2),
        "span_y": round(span_y, 2),
        "span_z": round(span_z, 2),
        "max_span": round(max(span_x, span_y, span_z), 2),
        "diameter": round(diameter, 2),
    }


def _box_size(span: float) -> float:
    padded = span + 2 * BOX_PADDING
    size = min(BOX_MAX, max(BOX_MIN, padded))
    if span + 8.0 > size:
        size = span + 8.0
    return round(size, 1)


def _residue_class(resname: str) -> str:
    if resname in POSITIVE:
        return "positively_charged"
    if resname in NEGATIVE:
        return "negatively_charged"
    if resname in POLAR:
        return "polar_uncharged"
    if resname in HYDROPHOBIC:
        return "hydrophobic"
    return "other"


def pocket_summary(parsed: ParsedComplex, ligand: LigandInstance) -> dict:
    atoms = _preferred_atoms(parsed.atoms)
    ligand_atoms = [atom for atom in ligand.atoms if not atom.is_hydrogen] or ligand.atoms
    nearby: dict[tuple[str, str, int, str], list[Atom]] = {}
    for atom in atoms:
        if not atom.is_polymer:
            continue
        if any(_distance(atom, lig) <= POCKET_RADIUS for lig in ligand_atoms):
            nearby.setdefault(atom.residue_key, []).append(atom)

    residues = []
    class_counts = {
        "hydrophobic": 0,
        "polar_uncharged": 0,
        "positively_charged": 0,
        "negatively_charged": 0,
        "other": 0,
    }
    aromatic_count = 0
    for resname, chain, resseq, icode in sorted(nearby, key=lambda key: (key[1], key[2], key[0])):
        klass = _residue_class(resname)
        class_counts[klass] = class_counts.get(klass, 0) + 1
        aromatic = resname in AROMATIC
        if aromatic:
            aromatic_count += 1
        residues.append({
            "resname": resname,
            "chain": chain,
            "resseq": resseq,
            "icode": icode,
            "label": f"{resname} {chain} {resseq}{icode}".strip(),
            "class": klass,
            "aromatic": aromatic,
        })

    total = len(residues) or 1
    composition = {
        key: round(100.0 * class_counts[key] / total, 1)
        for key in ("hydrophobic", "polar_uncharged", "positively_charged", "negatively_charged")
    }
    composition["aromatic"] = round(100.0 * aromatic_count / total, 1)
    composition["counts"] = {**class_counts, "aromatic": aromatic_count, "total": len(residues)}

    cx, cy, cz = _centroid(ligand.atoms)
    spans = _spans(ligand.atoms)
    box = {
        "center_x": round(cx, 3),
        "center_y": round(cy, 3),
        "center_z": round(cz, 3),
        "size_x": _box_size(spans["span_x"]),
        "size_y": _box_size(spans["span_y"]),
        "size_z": _box_size(spans["span_z"]),
        "padding": BOX_PADDING,
    }
    config = (
        f"center_x = {box['center_x']}\n"
        f"center_y = {box['center_y']}\n"
        f"center_z = {box['center_z']}\n"
        f"size_x = {box['size_x']}\n"
        f"size_y = {box['size_y']}\n"
        f"size_z = {box['size_z']}"
    )
    favoured = _pocket_character(composition)
    return {
        "ligand": {
            "code": ligand.code,
            "chain": ligand.chain,
            "resseq": ligand.resseq,
            "icode": ligand.icode,
            "label": ligand.label,
            "key": ligand.key,
            "heavy_atoms": ligand.heavy_atoms,
            "atom_count": len(ligand.atoms),
        },
        "centroid": {"x": box["center_x"], "y": box["center_y"], "z": box["center_z"]},
        "native_span": spans,
        "box": box,
        "vina_config": config,
        "radius": POCKET_RADIUS,
        "residues": residues,
        "composition": composition,
        "character": favoured,
        "note": (
            f"Pocket residues are polymer residues with any atom within {POCKET_RADIUS:g} Å of "
            f"the bound ligand {ligand.label}. Composition is a simple count, not an interaction map."
        ),
    }


def _pocket_character(composition: dict) -> str:
    hydro = composition["hydrophobic"]
    polar = composition["polar_uncharged"]
    charged = composition["positively_charged"] + composition["negatively_charged"]
    aromatic = composition["aromatic"]
    bits = []
    if hydro >= 40:
        bits.append("hydrophobic packing")
    if polar >= 25:
        bits.append("hydrogen bonding")
    if charged >= 20:
        bits.append("salt bridges or charge pairing")
    if aromatic >= 15:
        bits.append("possible pi-stacking")
    if not bits:
        bits.append("mixed packing with no single dominant residue class")
    return "Nearby residues suggest " + ", ".join(bits) + "."


def minimise_candidate(smiles: str) -> dict:
    """Generate a 3D conformer and record whether MMFF or UFF succeeded."""
    molecule = Chem.AddHs(to_mol(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 0xC0FFEE
    status = AllChem.EmbedMolecule(molecule, params)
    if status != 0:
        params.useRandomCoords = True
        status = AllChem.EmbedMolecule(molecule, params)
    if status != 0:
        return {
            "ok": False,
            "method": None,
            "molecule": None,
            "summary": "RDKit could not generate a 3D conformer for this ligand.",
        }
    method = None
    try:
        mmff_status = AllChem.MMFFOptimizeMolecule(molecule, maxIters=400)
    except Exception:
        mmff_status = -1
    if mmff_status == 0:
        method = "MMFF"
    else:
        try:
            uff_status = AllChem.UFFOptimizeMolecule(molecule, maxIters=400)
        except Exception:
            uff_status = -1
        if uff_status == 0:
            method = "UFF"
    if method is None:
        return {
            "ok": False,
            "method": None,
            "molecule": molecule,
            "summary": "A 3D conformer was built, but MMFF/UFF energy minimisation did not converge.",
        }
    return {
        "ok": True,
        "method": method,
        "molecule": molecule,
        "summary": f"RDKit {method} energy minimisation finished for a single 3D conformer.",
    }


def _span_from_molecule(molecule: Chem.Mol) -> dict | None:
    if molecule is None or molecule.GetNumConformers() == 0:
        return None
    conformer = molecule.GetConformer()
    coords = []
    for atom in molecule.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        pos = conformer.GetAtomPosition(atom.GetIdx())
        coords.append((pos.x, pos.y, pos.z))
    if not coords:
        return None
    xs, ys, zs = zip(*coords)
    span_x = max(xs) - min(xs)
    span_y = max(ys) - min(ys)
    span_z = max(zs) - min(zs)
    diameter = 0.0
    for i, left in enumerate(coords):
        for right in coords[i + 1:]:
            diameter = max(diameter, math.dist(left, right))
    return {
        "span_x": round(span_x, 2),
        "span_y": round(span_y, 2),
        "span_z": round(span_z, 2),
        "max_span": round(max(span_x, span_y, span_z), 2),
        "diameter": round(diameter, 2),
    }


def _candidate_span(smiles: str) -> dict | None:
    report = minimise_candidate(smiles)
    molecule = report.get("molecule")
    if molecule is None:
        return None
    return _span_from_molecule(molecule)


def _insight(kind: str, title: str, detail: str) -> dict:
    return {"kind": kind, "title": title, "detail": detail}


def precheck_candidate(
    candidate_query: str,
    pocket: dict,
    candidate_type: str | None = None,
) -> dict:
    """Compare a candidate ligand with the native ligand and pocket heuristics."""
    query = (candidate_query or "").strip()
    if not query:
        raise ValueError("Enter a candidate ligand name, SMILES or PubChem CID.")
    kind = (candidate_type or detect_input_type(query)).strip().lower()
    if kind == "pdb":
        raise ValueError("Enter the candidate as a name, SMILES or PubChem CID, not a PDB ID.")
    ligand, _structure = resolve_ligand(query, kind=kind, interactive=False)
    row = screen(ligand)
    molecule_rings = int(rdMolDescriptors.CalcNumAromaticRings(to_mol(ligand.smiles)))
    native = pocket["ligand"]
    native_span = pocket["native_span"]
    minimisation = minimise_candidate(ligand.smiles)
    candidate_span = _span_from_molecule(minimisation.get("molecule"))
    composition = pocket["composition"]
    insights = []
    prep = {
        "rotatable_bonds": row["rotatable_bonds"],
        "protonation": (
            "Assign protonation and tautomers at physiological pH 7.4 before docking. "
            "Pay extra attention to acids, bases and heterocycles."
        ),
        "minimisation": {
            "ok": bool(minimisation.get("ok")),
            "method": minimisation.get("method"),
            "summary": minimisation.get("summary"),
        },
        "charges": (
            "Vina and Smina need AutoDock atom types and partial charges, for example "
            "Gasteiger charges in a PDBQT file. DockAssist does not assign those charges."
        ),
    }

    heavy_delta = row["heavy_atoms"] - native["heavy_atoms"]
    if heavy_delta >= 8 or row["molecular_weight"] >= 1.4 * max(native["heavy_atoms"] * 13.5, 1):
        insights.append(_insight(
            "flag",
            "Candidate looks bulkier than the native ligand",
            f"The candidate has {row['heavy_atoms']:g} heavy atoms and MW {row['molecular_weight']} Da, "
            f"versus {native['heavy_atoms']} heavy atoms in bound {native['code']}. A much larger "
            "ligand may not fit the same pocket without clashes.",
        ))
    elif native["heavy_atoms"] - row["heavy_atoms"] >= 8:
        insights.append(_insight(
            "flag",
            "Candidate looks much smaller than the native ligand",
            f"The candidate has {row['heavy_atoms']:g} heavy atoms versus {native['heavy_atoms']} in "
            f"bound {native['code']}. A much smaller ligand can still bind, but it may leave the "
            "pocket under-filled and make pose ranking less stable.",
        ))
    else:
        insights.append(_insight(
            "ok",
            "Size is in a similar range to the native ligand",
            f"Candidate heavy atoms {row['heavy_atoms']:g} and MW {row['molecular_weight']} Da versus "
            f"{native['heavy_atoms']} heavy atoms in bound {native['code']}.",
        ))

    if candidate_span:
        span_delta = candidate_span["max_span"] - native_span["max_span"]
        if span_delta >= 3.0:
            insights.append(_insight(
                "flag",
                "Candidate 3D span is longer than the native ligand",
                f"A generated candidate conformer spans about {candidate_span['max_span']} Å versus "
                f"{native_span['max_span']} Å for the crystal ligand. Check whether the suggested "
                "box and pocket can accommodate that length.",
            ))
        elif span_delta <= -3.0:
            insights.append(_insight(
                "note",
                "Candidate 3D span is shorter than the native ligand",
                f"A generated candidate conformer spans about {candidate_span['max_span']} Å versus "
                f"{native_span['max_span']} Å for the crystal ligand.",
            ))
        else:
            insights.append(_insight(
                "ok",
                "3D span is similar to the native ligand",
                f"Candidate span {candidate_span['max_span']} Å versus native {native_span['max_span']} Å.",
            ))

    polar_pocket = composition["polar_uncharged"] + composition["positively_charged"] + composition["negatively_charged"]
    hbond_capacity = row["hbd"] + row["hba"]
    if row["tpsa"] >= 90 and composition["hydrophobic"] >= 50:
        insights.append(_insight(
            "flag",
            "Polar ligand versus a largely hydrophobic pocket",
            f"Candidate TPSA is {row['tpsa']} Å² with {row['hbd']:g} donors and {row['hba']:g} acceptors, "
            f"while {composition['hydrophobic']}% of nearby residues are hydrophobic. Desolvation "
            "may be costly unless the polar atoms meet the few polar pocket residues.",
        ))
    elif hbond_capacity >= 4 and polar_pocket >= 30:
        insights.append(_insight(
            "ok",
            "Hydrogen-bonding capacity matches a polar pocket",
            f"The candidate has {row['hbd']:g} donor{'s' if row['hbd'] != 1 else ''} and "
            f"{row['hba']:g} acceptor{'s' if row['hba'] != 1 else ''}, and {polar_pocket:.0f}% "
            "of nearby residues are polar or charged.",
        ))
    else:
        insights.append(_insight(
            "note",
            "Hydrogen-bond donors, acceptors and TPSA",
            f"Candidate HBD {row['hbd']:g}, HBA {row['hba']:g}, TPSA {row['tpsa']} Å². Nearby pocket "
            f"residues are {composition['polar_uncharged']}% polar uncharged, "
            f"{composition['positively_charged']}% positive and {composition['negatively_charged']}% negative.",
        ))

    if molecule_rings and composition["aromatic"] >= 10:
        insights.append(_insight(
            "ok",
            "Aromatic rings meet aromatic pocket residues",
            f"The candidate has {molecule_rings} aromatic ring{'s' if molecule_rings != 1 else ''} and "
            f"{composition['aromatic']}% of nearby residues are aromatic, so pi-stacking is plausible.",
        ))
    elif molecule_rings and composition["aromatic"] < 10:
        insights.append(_insight(
            "note",
            "Aromatic ligand in a pocket with few aromatic residues",
            f"The candidate has {molecule_rings} aromatic ring{'s' if molecule_rings != 1 else ''}, but "
            f"only {composition['aromatic']}% of nearby residues are aromatic.",
        ))

    if row["rotatable_bonds"] >= 10:
        insights.append(_insight(
            "flag",
            "High rotatable-bond count",
            f"The candidate has {row['rotatable_bonds']:g} rotatable bonds. Flexible ligands need more "
            "pose sampling and are easier to misfit in a first docking run.",
        ))
    else:
        insights.append(_insight(
            "ok",
            "Rotatable-bond flexibility",
            f"The candidate has {row['rotatable_bonds']:g} rotatable bonds.",
        ))

    return {
        "ligand": {
            "name": ligand.name,
            "source": ligand.source,
            "smiles": ligand.smiles,
            "external_id": ligand.external_id,
        },
        "descriptors": {
            "molecular_weight": row["molecular_weight"],
            "logp": row["logp"],
            "tpsa": row["tpsa"],
            "hbd": row["hbd"],
            "hba": row["hba"],
            "rotatable_bonds": row["rotatable_bonds"],
            "heavy_atoms": row["heavy_atoms"],
            "ring_count": row["ring_count"],
            "aromatic_rings": molecule_rings,
        },
        "candidate_span": candidate_span,
        "native_span": native_span,
        "insights": insights,
        "prep": prep,
        "limitation": (
            "This is a fast pre-docking compatibility estimate from descriptors, a generated "
            "conformer span and pocket residue composition. It is not a binding-affinity "
            "prediction or a docking score."
        ),
    }


def cleaned_receptor_pdb(
    pdb_text: str,
    ligand: LigandInstance | None = None,
) -> str:
    """Strip waters and non-selected HETATMs. Polymer atoms are kept as-is."""
    kept = []
    selected = None
    if ligand is not None:
        selected = (ligand.code, ligand.chain, ligand.resseq, ligand.icode)
    for raw_line in pdb_text.splitlines():
        record = raw_line[:6].strip().upper()
        if record in {"ATOM", "HETATM"}:
            resname = _field(raw_line, 18, 20).strip().upper()
            chain = _field(raw_line, 22, 22).strip()
            resseq = _parse_int(_field(raw_line, 23, 26))
            icode = _field(raw_line, 27, 27).strip()
            if resname in WATER_CODES:
                continue
            if record == "HETATM":
                key = (resname, chain, resseq if resseq is not None else -1, icode)
                if selected is None or key != selected:
                    continue
        if record == "ENDMDL":
            kept.append(raw_line)
            break
        kept.append(raw_line)
    if not any(line.startswith("ATOM") for line in kept):
        raise ValueError("No polymer ATOM records remained after cleaning.")
    text = "\n".join(kept).rstrip() + "\n"
    if not text.endswith("END\n"):
        text += "END\n"
    return text


def docking_box(spans: dict, padding: float = BOX_PADDING) -> dict:
    padding = max(4.0, min(float(padding), 16.0))
    def size_for(span: float) -> float:
        padded = span + 2 * padding
        size = min(BOX_MAX, max(BOX_MIN, padded))
        if span + 8.0 > size:
            size = span + 8.0
        return round(size, 1)
    return {
        "padding": padding,
        "size_x": size_for(spans["span_x"]),
        "size_y": size_for(spans["span_y"]),
        "size_z": size_for(spans["span_z"]),
    }


def vina_config_text(box: dict) -> str:
    return (
        f"center_x = {box['center_x']}\n"
        f"center_y = {box['center_y']}\n"
        f"center_z = {box['center_z']}\n"
        f"size_x = {box['size_x']}\n"
        f"size_y = {box['size_y']}\n"
        f"size_z = {box['size_z']}"
    )


def build_checklist(
    parsed: ParsedComplex,
    flags: list[dict],
    overview: dict,
    waters: dict,
    breaks: list[dict],
    pocket: dict | None,
    selected: LigandInstance | None,
    precheck: dict | None,
) -> list[dict]:
    flag_map = {item["id"]: item for item in flags}
    het = flag_map["hetero_groups"]
    hydrogens = flag_map["hydrogens"]
    altloc = flag_map["alternate_conformations"]
    missing = flag_map["missing_residues"]
    defect_count = (
        (0 if missing["passed"] else missing["value"])
        + len(breaks)
        + (0 if altloc["passed"] else 1)
    )
    def badge_for(status: str) -> str:
        return {"pass": "Ready", "flag": "Needs Prep", "info": "Note"}[status]

    items = [
        {
            "step": 1,
            "id": "select_structure",
            "title": "Pick a good structure",
            "status": "pass" if overview["suitable_for_first_pass"] else "flag",
            "summary": overview["summary"],
            "fix_in_prep_tool": False,
        },
        {
            "step": 2,
            "id": "structural_defects",
            "title": "Check for gaps and alternate atoms",
            "status": "pass" if defect_count == 0 else "flag",
            "summary": (
                "No missing residues, chain breaks or alternate atom positions were found."
                if defect_count == 0
                else (
                    f"{missing['value']} missing residue{'s' if missing['value'] != 1 else ''}, "
                    f"{len(breaks)} chain break{'s' if len(breaks) != 1 else ''}, "
                    f"{altloc['value']} atoms with alternate positions. "
                    + PREP_TOOL_NOTE
                )
            ),
            "fix_in_prep_tool": defect_count > 0,
        },
        {
            "step": 3,
            "id": "strip_molecules",
            "title": "Remove extra molecules",
            "status": "pass" if het["passed"] else "flag",
            "summary": (
                "No extra small molecules, ions or buffers were found."
                if het["passed"]
                else (
                    f"{het['comparison']}. Keep the pocket ligand if you want a reference pose. "
                    "Remove buffers and leftover ions unless a metal is part of the site."
                )
            ),
            "fix_in_prep_tool": not het["passed"],
        },
        {
            "step": 4,
            "id": "waters",
            "title": "Decide what to do with waters",
            "status": "pass" if waters["total"] == 0 else "flag",
            "summary": (
                "No crystal waters were found."
                if waters["total"] == 0
                else (
                    f"{waters['total']} waters in total"
                    + (
                        f": {waters['pocket_count']} near the pocket and {waters['bulk_count']} elsewhere. "
                        if selected
                        else ". Choose a bound ligand to see which waters sit in the pocket. "
                    )
                    + "Most docking runs delete bulk waters. Keep a pocket water only if it is part of the site."
                )
            ),
            "fix_in_prep_tool": waters["total"] > 0,
        },
        {
            "step": 5,
            "id": "hydrogens",
            "title": "Add hydrogens",
            "status": "pass" if hydrogens["passed"] else "flag",
            "summary": (
                "Hydrogens are already in the file. Still check charges and shapes at pH 7.4."
                if hydrogens["passed"]
                else "This file has no hydrogens. Add them and set protonation at pH 7.4 in your prep tool."
            ),
            "fix_in_prep_tool": not hydrogens["passed"],
        },
        {
            "step": 6,
            "id": "locate_pocket",
            "title": "Find the binding pocket",
            "status": "pass" if pocket else "flag",
            "summary": (
                f"The bound ligand is {pocket['ligand']['label']}, with {len(pocket['residues'])} nearby residues. "
                + pocket["character"]
                if pocket
                else "Choose a bound ligand so DockAssist can mark the pocket."
            ),
            "fix_in_prep_tool": False,
        },
        {
            "step": 7,
            "id": "box_dimensions",
            "title": "Set the search box",
            "status": "pass" if pocket else "flag",
            "summary": (
                "A starter Vina/Smina box is centred on the bound ligand. You can change the padding and copy the settings."
                if pocket
                else "A bound ligand is needed before a search box can be suggested."
            ),
            "fix_in_prep_tool": False,
        },
        {
            "step": 8,
            "id": "ligand_prep",
            "title": "Check your ligand",
            "status": "info" if not precheck else ("pass" if precheck["prep"]["minimisation"]["ok"] else "flag"),
            "summary": (
                "Optional: type a ligand name or SMILES to see a quick fit check and the prep steps still needed."
                if not precheck
                else (
                    f"{precheck['ligand']['name']}: {precheck['descriptors']['rotatable_bonds']:g} rotatable bonds. "
                    f"{precheck['prep']['minimisation']['summary']}"
                )
            ),
            "fix_in_prep_tool": True,
        },
    ]
    for item in items:
        item["badge"] = badge_for(item["status"])
    return items


def _ligand_choice_payload(ligands: list[LigandInstance]) -> list[dict]:
    return [
        {
            "code": item.code,
            "chain": item.chain,
            "resseq": item.resseq,
            "icode": item.icode,
            "key": item.key,
            "label": item.label,
            "heavy_atoms": item.heavy_atoms,
            "name": item.code,
        }
        for item in ligands
    ]


def validate_complex(
    pdb_text: str,
    *,
    pdb_id: str | None = None,
    source: str = "PDB file",
    ligand_code: str | None = None,
    ligand_chain: str | None = None,
    ligand_resseq: int | None = None,
    candidate: str | None = None,
    candidate_type: str | None = None,
) -> dict:
    parsed = parse_pdb(pdb_text, pdb_id=pdb_id, source=source)
    flags = receptor_flags(parsed)
    overview = structure_overview(parsed)
    breaks = find_chain_breaks(parsed.atoms)
    ligands = list_organic_ligands(parsed.atoms)
    pocket_ligands = [item for item in ligands if item.code not in COFACTOR_OR_SUGAR] or ligands
    selected = None
    needs_choice = False
    if ligand_code:
        selected = select_ligand(ligands, ligand_code, ligand_chain, ligand_resseq)
    elif pocket_ligands:
        unique_codes = {(item.code, item.chain, item.resseq, item.icode) for item in pocket_ligands}
        if len(unique_codes) > 1:
            needs_choice = True
        else:
            selected = pocket_ligands[0]

    pocket = pocket_summary(parsed, selected) if selected else None
    waters = classify_waters(parsed.atoms, selected)
    precheck = None
    if candidate and pocket:
        precheck = precheck_candidate(candidate, pocket, candidate_type)
    elif candidate and not pocket:
        raise ValueError("Load a complex with a bound organic ligand before pre-checking a candidate.")

    cleaned = None
    try:
        cleaned = cleaned_receptor_pdb(parsed.pdb_text, selected)
    except ValueError:
        cleaned = None

    flagged = [item for item in flags if not item["passed"]]
    checklist = build_checklist(
        parsed, flags, overview, waters, breaks, pocket, selected, precheck
    )
    payload = {
        "pdb_id": parsed.pdb_id,
        "title": parsed.title,
        "method": parsed.method,
        "source": parsed.source,
        "resolution": parsed.resolution,
        "atom_count": len(parsed.atoms),
        "structure": overview,
        "chain_breaks": breaks,
        "waters": {
            "total": waters["total"],
            "pocket_count": waters["pocket_count"],
            "bulk_count": waters["bulk_count"],
            "radius": waters["radius"],
            "pocket": [
                {"label": item["label"], "chain": item["chain"], "resseq": item["resseq"]}
                for item in waters["pocket"][:30]
            ],
        },
        "flags": flags,
        "flagged": flagged,
        "flag_count": len(flagged),
        "checklist": checklist,
        "ligands": _ligand_choice_payload(pocket_ligands if not ligand_code else ligands),
        "needs_ligand_choice": needs_choice,
        "selected_ligand": pocket["ligand"] if pocket else None,
        "pocket": pocket,
        "precheck": precheck,
        "cleaned_pdb": cleaned,
        "pdb_text": parsed.pdb_text,
        "examples": EXAMPLE_COMPLEXES,
        "limitation": LIMITATION,
        "viewer": {
            "ligand": pocket["ligand"] if pocket else None,
            "pocket_residues": [
                {"chain": item["chain"], "resseq": item["resseq"], "resname": item["resname"]}
                for item in (pocket["residues"] if pocket else [])
            ],
            "box": pocket["box"] if pocket else None,
        },
    }
    if needs_choice:
        payload["pocket"] = None
        payload["selected_ligand"] = None
        payload["viewer"]["ligand"] = None
        payload["viewer"]["pocket_residues"] = []
        payload["viewer"]["box"] = None
        payload["checklist"] = build_checklist(
            parsed, flags, overview, classify_waters(parsed.atoms, None),
            breaks, None, None, None,
        )
        try:
            payload["cleaned_pdb"] = cleaned_receptor_pdb(parsed.pdb_text, None)
        except ValueError:
            payload["cleaned_pdb"] = None
    return payload


def validate_pdb_id(
    pdb_id: str,
    ligand_code: str | None = None,
    ligand_chain: str | None = None,
    ligand_resseq: int | None = None,
    candidate: str | None = None,
    candidate_type: str | None = None,
) -> dict:
    pdb_id = normalise_pdb_id(pdb_id)
    text = fetch_pdb_text(pdb_id)
    return validate_complex(
        text,
        pdb_id=pdb_id,
        source=f"RCSB PDB {pdb_id}",
        ligand_code=ligand_code,
        ligand_chain=ligand_chain,
        ligand_resseq=ligand_resseq,
        candidate=candidate,
        candidate_type=candidate_type,
    )
