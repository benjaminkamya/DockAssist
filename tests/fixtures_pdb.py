"""Tiny synthetic PDB text used by offline complex-validation tests."""


def pdb_line(
    record: str,
    serial: int,
    name: str,
    resname: str,
    chain: str,
    resseq: int,
    x: float,
    y: float,
    z: float,
    element: str,
    altloc: str = "",
    occupancy: float = 1.0,
) -> str:
    atom_name = f" {name:<3}" if len(name) < 4 else name[:4]
    return (
        f"{record:<6}{serial:5d} {atom_name}{altloc:1}{resname:>3} {chain:1}"
        f"{resseq:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{occupancy:6.2f}{20.0:6.2f}"
        f"          {element:>2}"
    )


def sample_complex_pdb(*, hydrogens: bool = False, resolution: str = "2.80") -> str:
    lines = [
        "HEADER    HYDROLASE                               01-JAN-00   TEST",
        "TITLE     SYNTHETIC DOCKING COMPLEX FOR UNIT TESTS",
        "EXPDTA    X-RAY DIFFRACTION",
        f"REMARK   2 RESOLUTION.    {resolution} ANGSTROMS.",
        "REMARK 465 MISSING RESIDUES",
        "REMARK 465 THE FOLLOWING RESIDUES WERE NOT LOCATED IN THE",
        "REMARK 465 EXPERIMENT.",
        "REMARK 465   M RES C SSSEQI",
        "REMARK 465     GLY A     6",
        pdb_line("ATOM", 1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C"),
        pdb_line("ATOM", 2, "CA", "PHE", "A", 2, 3.8, 0.0, 0.0, "C"),
        pdb_line("ATOM", 3, "CA", "ASP", "A", 3, 7.6, 0.0, 0.0, "C", altloc="A", occupancy=0.6),
        pdb_line("ATOM", 4, "CA", "ASP", "A", 3, 7.7, 0.2, 0.0, "C", altloc="B", occupancy=0.4),
        pdb_line("ATOM", 5, "CA", "LYS", "A", 5, 20.0, 0.0, 0.0, "C"),
        pdb_line("ATOM", 6, "CA", "GLY", "B", 1, 0.0, 20.0, 0.0, "C"),
        pdb_line("HETATM", 20, "C1", "BEN", "A", 101, 1.5, 1.2, 0.4, "C"),
        pdb_line("HETATM", 21, "C2", "BEN", "A", 101, 2.6, 1.4, 0.2, "C"),
        pdb_line("HETATM", 22, "C3", "BEN", "A", 101, 3.4, 0.4, 0.1, "C"),
        pdb_line("HETATM", 23, "C4", "BEN", "A", 101, 3.1, -0.8, 0.3, "C"),
        pdb_line("HETATM", 24, "C5", "BEN", "A", 101, 2.0, -1.1, 0.5, "C"),
        pdb_line("HETATM", 25, "C6", "BEN", "A", 101, 1.2, -0.1, 0.6, "C"),
        pdb_line("HETATM", 26, "O", "HOH", "A", 201, 2.0, 2.4, 0.5, "O"),
        pdb_line("HETATM", 27, "O", "HOH", "A", 202, 30.0, 30.0, 30.0, "O"),
        pdb_line("HETATM", 28, "ZN", "ZN", "A", 301, 18.0, 0.0, 0.0, "ZN"),
        pdb_line("HETATM", 29, "S", "SO4", "A", 302, 22.0, 0.0, 0.0, "S"),
        pdb_line("HETATM", 30, "O1", "SO4", "A", 302, 22.8, 0.6, 0.0, "O"),
        "END",
    ]
    if hydrogens:
        lines.insert(-1, pdb_line("ATOM", 7, "H", "ALA", "A", 1, 0.0, 1.0, 0.0, "H"))
    return "\n".join(lines) + "\n"
