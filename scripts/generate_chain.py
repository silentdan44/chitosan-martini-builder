#!/usr/bin/env python3
"""
Generate MARTINI CG topology and coordinates for chitosan copolymers.
Optimized for generating a single chain to be replicated via gmx insert-molecules.
"""

import random
from typing import Dict, List, Optional, Tuple

import numpy as np
import typer

app = typer.Typer(
    help="Generate MARTINI CG topology and coordinates for chitosan copolymers.",
    add_completion=False,
)

ParamDict = Dict[str, float]
ModelParams = Dict[str, ParamDict]


def create_sequence(
    n_total: int,
    n_glcnac: int,
    distribution: str,
    positions: Optional[List[int]] = None,
) -> List[str]:
    """Create monomer sequence based on distribution pattern."""
    sequence: List[str] = ["Nh3"] * n_total

    if distribution == "custom" and positions is not None:
        for pos in positions:
            if 0 <= pos < n_total:
                sequence[pos] = "Ac"
    elif distribution == "block":
        for i in range(n_glcnac):
            sequence[n_total - n_glcnac + i] = "Ac"
    elif distribution == "uniform":
        spacing = n_total // n_glcnac
        for i in range(n_glcnac):
            pos = (i + 1) * spacing - 1
            sequence[pos] = "Ac"
    elif distribution == "random":
        random_positions = random.sample(range(n_total), n_glcnac)
        for pos in random_positions:
            sequence[pos] = "Ac"

    return sequence


def get_bead_type(monomer_type: str, bead_name: str) -> Tuple[str, float]:
    """Get bead type and charge based on monomer type."""
    if bead_name == "A":
        return "SN6r", 0.0
    elif bead_name == "B":
        return "SP4r", 0.0
    elif bead_name == "C":
        return "SP1r", 0.0
    elif bead_name == "D":
        if monomer_type == "Nh3":
            return "TQ5p", 1.0  # Protonated NH3+
        else:
            return "SP3d", 0.0  # Acetylated (neutral)
    return "XX", 0.0


def get_parameters(monomer_type: str, param_name: str) -> float:
    """Get parameters from Table 1 based on monomer type."""
    params: ModelParams = {
        "Nh3": {  # GlcN+ (protonated)
            "r1": 0.295,
            "r2": 0.378,
            "r3": 0.362,
            "rAD": 0.225,
            "kAD": 21000.0,
            "r14": 0.33,
            "k14": 22000.0,
            "theta_ABA": 139.0,
            "k_ABA": 265.0,
            "theta_BAB": 146.0,
            "k_BAB": 110.0,
            "theta_CAD": 140.0,
            "k_CAD": 450.0,
            "Phi_ABAB": 23.0,
            "k_ABAB": 35.0,
            "Phi_BABA": 210.0,
            "k_BABA": 25.0,
            "phi_DCBA": 4.0,
            "k_DCBA": 320.0,
        },
        "Ac": {  # GlcNAc (acetylated)
            "r1": 0.295,
            "r2": 0.376,
            "r3": 0.362,
            "rAD": 0.342,
            "kAD": 22000.0,
            "r14": 0.33,
            "k14": 22000.0,
            "theta_ABA": 139.0,
            "k_ABA": 465.0,
            "theta_BAB": 146.0,
            "k_BAB": 310.0,
            "theta_CAD": 152.0,
            "k_CAD": 450.0,
            "Phi_ABAB": 23.0,
            "k_ABAB": 70.0,
            "Phi_BABA": 210.0,
            "k_BABA": 50.0,
            "phi_DCBA": 4.0,
            "k_DCBA": 320.0,
        },
    }
    return params[monomer_type][param_name]


def generate_copolymer_topology(sequence: List[str], output_file: str) -> None:
    """Generate topology for chitosan copolymer with constraints in separate section."""
    n_monomers = len(sequence)

    with open(output_file, "w") as f:
        f.write(
            "; =========================================================================\n"
        )
        f.write("; Chitosan copolymer topology (Single Chain)\n")
        f.write(f"; Total monomers: {n_monomers}\n")
        f.write(f"; GlcN+ (Nh3): {sequence.count('Nh3')}\n")
        f.write(f"; GlcNAc (Ac): {sequence.count('Ac')}\n")
        f.write(f"; Total beads: {4 * n_monomers}\n")
        f.write("; MARTINI CG parameters from article\n")
        f.write(
            "; =========================================================================\n\n"
        )

        f.write("[ moleculetype ]\n")
        f.write("; name   nrexcl\n")
        f.write("CHITOSAN     2\n\n")

        f.write("[ atoms ]\n")
        f.write("; id   type   resnr  resname  atom  cgnr   charge   mass\n")

        for i, monomer_type in enumerate(sequence):
            resnr = i + 1
            base_idx = 4 * i
            resname = "CSN"

            for bead_idx, bead_name in enumerate(["A", "B", "C", "D"]):
                bead_type, charge = get_bead_type(monomer_type, bead_name)
                atom_idx = base_idx + bead_idx + 1
                f.write(
                    f"  {atom_idx:4d}   {bead_type:6s}   {resnr:4d}   {resname:4s}  {bead_name:4s}  {atom_idx:4d}   {charge:4.1f}    72.0\n"
                )

        # CONSTRAINTS
        f.write("\n[ constraints ]\n")
        f.write("; i   j   funct   length(nm)\n")
        for i, monomer_type in enumerate(sequence):
            base_idx = 4 * i
            A, B, C = base_idx + 1, base_idx + 2, base_idx + 3
            f.write(
                f"  {A:4d}  {B:4d}     1       {get_parameters(monomer_type, 'r1'):.3f}\n"
            )
            f.write(
                f"  {A:4d}  {C:4d}     1       {get_parameters(monomer_type, 'r2'):.3f}\n"
            )
            f.write(
                f"  {B:4d}  {C:4d}     1       {get_parameters(monomer_type, 'r3'):.3f}\n"
            )

        # BONDS
        f.write("\n[ bonds ]\n")
        f.write("; i   j   funct   length(nm)   force_constant(kJ/mol/nm^2)\n")
        for i, monomer_type in enumerate(sequence):
            base_idx = 4 * i
            A, D = base_idx + 1, base_idx + 4
            f.write(
                f"  {A:4d}  {D:4d}     1       {get_parameters(monomer_type, 'rAD'):.3f}   {get_parameters(monomer_type, 'kAD'):.0f}\n"
            )

        f.write("\n; Inter-monomer bonds (glycosidic linkage)\n")
        for i in range(n_monomers - 1):
            A_i = 4 * i + 1
            B_next = 4 * (i + 1) + 2
            monomer_type = sequence[i]
            f.write(
                f"  {A_i:4d}  {B_next:4d}     1       {get_parameters(monomer_type, 'r14'):.3f}   {get_parameters(monomer_type, 'k14'):.0f}\n"
            )

        # ANGLES
        f.write("\n[ angles ]\n")
        f.write("; i   j   k   funct   angle(deg)   force_constant(kJ/mol)\n")
        for i, monomer_type in enumerate(sequence):
            base_idx = 4 * i
            A, C, D = base_idx + 1, base_idx + 3, base_idx + 4
            f.write(
                f"  {C:4d}  {A:4d}  {D:4d}    10       {get_parameters(monomer_type, 'theta_CAD'):.1f}   {get_parameters(monomer_type, 'k_CAD'):.0f}\n"
            )

        f.write("\n; Inter-monomer angles\n")
        for i in range(n_monomers - 1):
            base_idx_i = 4 * i
            base_idx_next = 4 * (i + 1)
            A_i, B_i = base_idx_i + 1, base_idx_i + 2
            A_next, B_next = base_idx_next + 1, base_idx_next + 2

            f.write(
                f"  {B_i:4d}  {A_i:4d}  {B_next:4d}    10       {get_parameters(sequence[i], 'theta_ABA'):.1f}   {get_parameters(sequence[i], 'k_ABA'):.0f}\n"
            )
            if i < n_monomers - 1:
                f.write(
                    f"  {A_i:4d}  {B_next:4d}  {A_next:4d}    10       {get_parameters(sequence[i + 1], 'theta_BAB'):.1f}   {get_parameters(sequence[i + 1], 'k_BAB'):.0f}\n"
                )

        # DIHEDRALS
        f.write("\n[ dihedrals ]\n")
        f.write(
            "; i   j   k   l   funct   angle(deg)   force_constant(kJ/mol)   multiplicity\n"
        )
        for i, monomer_type in enumerate(sequence):
            base_idx = 4 * i
            A, B, C, D = base_idx + 1, base_idx + 2, base_idx + 3, base_idx + 4
            f.write(
                f"  {D:4d}  {C:4d}  {B:4d}  {A:4d}     2       {get_parameters(monomer_type, 'phi_DCBA'):.1f}   {get_parameters(monomer_type, 'k_DCBA'):.0f}\n"
            )

        f.write("\n; Inter-monomer proper dihedrals\n")
        for i in range(n_monomers - 2):
            base_idx_i = 4 * i
            base_idx_next = 4 * (i + 1)
            base_idx_next2 = 4 * (i + 2)
            A_i, B_i = base_idx_i + 1, base_idx_i + 2
            A_next, B_next = base_idx_next + 1, base_idx_next + 2
            B_next2 = base_idx_next2 + 2

            f.write(
                f"  {A_i:4d}  {B_next:4d}  {A_next:4d}  {B_next2:4d}     1       {get_parameters(sequence[i], 'Phi_ABAB'):.1f}   {get_parameters(sequence[i], 'k_ABAB'):.0f}   1\n"
            )
            f.write(
                f"  {B_i:4d}  {A_i:4d}  {B_next:4d}  {A_next:4d}     1       {get_parameters(sequence[i], 'Phi_BABA'):.1f}   {get_parameters(sequence[i], 'k_BABA'):.0f}   1\n"
            )

    typer.echo(f"✅ Topology saved to: {output_file}")


def generate_gro_coordinates(sequence: List[str], output_file: str) -> None:
    """Generate initial coordinates using random walk, centered in a cubic box."""
    n_monomers = len(sequence)

    # Parameters for geometry
    r1, r2, r3 = 0.295, 0.378, 0.362
    rAD, r14 = 0.225, 0.33
    theta_ABA_rad = np.radians(139.0)
    theta_BAB_rad = np.radians(146.0)
    theta_CAD_rad = np.radians(140.0)

    positions = np.zeros((n_monomers, 4, 3))

    # First monomer
    positions[0, 0] = [0.0, 0.0, 0.0]
    positions[0, 1] = [r1, 0.0, 0.0]
    cos_angle = (r1**2 + r2**2 - r3**2) / (2 * r1 * r2)
    angle = np.arccos(np.clip(cos_angle, -1, 1))
    positions[0, 2] = [r2 * np.cos(angle), r2 * np.sin(angle), 0.0]
    positions[0, 3] = [-rAD * np.cos(theta_CAD_rad), -rAD * np.sin(theta_CAD_rad), 0.0]

    # Random walk
    for i in range(1, n_monomers):
        A_prev, B_prev = positions[i - 1, 0], positions[i - 1, 1]
        vec_AB = B_prev - A_prev
        vec_AB_norm = vec_AB / np.linalg.norm(vec_AB)

        phi = np.random.uniform(0, 2 * np.pi)
        perp = (
            np.cross(vec_AB_norm, [0, 0, 1])
            if abs(vec_AB_norm[2]) < 0.9
            else np.cross(vec_AB_norm, [1, 0, 0])
        )
        perp /= np.linalg.norm(perp)

        cos_theta, sin_theta = (
            np.cos(np.pi - theta_BAB_rad),
            np.sin(np.pi - theta_BAB_rad),
        )
        A_new = B_prev + r14 * (
            cos_theta * vec_AB_norm
            + sin_theta
            * (np.cos(phi) * perp + np.sin(phi) * np.cross(vec_AB_norm, perp))
        )
        positions[i, 0] = A_new

        vec_BA = A_new - B_prev
        vec_BA_norm = vec_BA / np.linalg.norm(vec_BA)
        phi_B = np.random.uniform(0, 2 * np.pi)
        perp_B = (
            np.cross(vec_BA_norm, [0, 0, 1])
            if abs(vec_BA_norm[2]) < 0.9
            else np.cross(vec_BA_norm, [1, 0, 0])
        )
        perp_B /= np.linalg.norm(perp_B)

        cos_theta_B, sin_theta_B = (
            np.cos(np.pi - theta_ABA_rad),
            np.sin(np.pi - theta_ABA_rad),
        )
        B_new = A_new + r1 * (
            cos_theta_B * vec_BA_norm
            + sin_theta_B
            * (np.cos(phi_B) * perp_B + np.sin(phi_B) * np.cross(vec_BA_norm, perp_B))
        )
        positions[i, 1] = B_new

        vec_AB_new = B_new - A_new
        vec_AB_new_norm = vec_AB_new / np.linalg.norm(vec_AB_new)
        cos_angle_C = (r1**2 + r2**2 - r3**2) / (2 * r1 * r2)
        angle_C = np.arccos(np.clip(cos_angle_C, -1, 1))
        phi_C = np.random.uniform(0, 2 * np.pi)
        perp_C = (
            np.cross(vec_AB_new_norm, [0, 0, 1])
            if abs(vec_AB_new_norm[2]) < 0.9
            else np.cross(vec_AB_new_norm, [1, 0, 0])
        )
        perp_C /= np.linalg.norm(perp_C)

        C_new = A_new + r2 * (
            np.cos(angle_C) * vec_AB_new_norm
            + np.sin(angle_C)
            * (
                np.cos(phi_C) * perp_C
                + np.sin(phi_C) * np.cross(vec_AB_new_norm, perp_C)
            )
        )
        positions[i, 2] = C_new

        phi_D = np.random.uniform(0, 2 * np.pi)
        perp_D = (
            np.cross(vec_AB_new_norm, [0, 0, 1])
            if abs(vec_AB_new_norm[2]) < 0.9
            else np.cross(vec_AB_new_norm, [1, 0, 0])
        )
        perp_D /= np.linalg.norm(perp_D)

        D_new = A_new + rAD * (
            np.cos(np.pi - theta_CAD_rad) * vec_AB_new_norm
            + np.sin(np.pi - theta_CAD_rad)
            * (
                np.cos(phi_D) * perp_D
                + np.sin(phi_D) * np.cross(vec_AB_new_norm, perp_D)
            )
        )
        positions[i, 3] = D_new

    # Center the polymer
    center = np.mean(positions.reshape(-1, 3), axis=0)
    positions -= center

    # Calculate cubic box size with generous padding for insert-molecules
    max_dim = float(np.max(np.abs(positions.reshape(-1, 3))))
    box_size = max_dim * 2 + 4.0  # 2.0 nm padding on each side

    with open(output_file, "w") as f:
        f.write("Chitosan copolymer MARTINI CG (single chain)\n")
        f.write(f"{4 * n_monomers:5d}\n")

        for i, monomer_type in enumerate(sequence):
            resnr = i + 1
            base_idx = 4 * i
            for bead_idx, bead_name in enumerate(["A", "B", "C", "D"]):
                atom_idx = base_idx + bead_idx + 1
                x, y, z = positions[i, bead_idx]
                f.write(
                    f"{resnr:5d}{'CSN':<5s}{bead_name:<5s}{atom_idx:5d}{x:8.3f}{y:8.3f}{z:8.3f}\n"
                )

        f.write(f"{box_size:10.5f}{box_size:10.5f}{box_size:10.5f}\n")

    typer.echo(f"✅ Coordinates saved to: {output_file} (Box: {box_size:.2f} nm)")


def print_sequence_info(sequence: List[str]) -> None:
    """Print detailed sequence information."""
    typer.echo("\n=== Monomer Sequence ===")
    typer.echo(f"Total length: {len(sequence)} monomers")
    typer.echo(f"GlcN+ (Nh3): {sequence.count('Nh3')}")
    typer.echo(f"GlcNAc (Ac): {sequence.count('Ac')}")
    typer.echo(
        f"Degree of deacetylation: {100 * sequence.count('Nh3') / len(sequence):.1f}%"
    )

    gnac_positions = [i + 1 for i, m in enumerate(sequence) if m == "Ac"]
    typer.echo(f"\nGlcNAc positions (1-indexed): {gnac_positions}")

    typer.echo("\nSequence (N=GlcN+, A=GlcNAc):")
    seq_str = "".join(["N" if m == "Nh3" else "A" for m in sequence])
    for i in range(0, len(seq_str), 50):
        typer.echo(
            f"  {i + 1:3d}-{min(i + 50, len(seq_str)):3d}: {seq_str[i : i + 50]}"
        )


@app.command()
def generate(
    total: int = typer.Option(86, "--total", "-n", help="Total number of monomers"),
    gnac: int = typer.Option(4, "--gnac", "-g", help="Number of GlcNAc monomers"),
    distribution: str = typer.Option(
        "random",
        "--dist",
        "-d",
        help="Distribution pattern: random, block, uniform, custom",
    ),
    positions: Optional[str] = typer.Option(
        None,
        "--pos",
        "-p",
        help="Comma-separated custom positions for GlcNAc (0-indexed, e.g., '10,30,50')",
    ),
    output: str = typer.Option(
        "chitosan_chain", "--output", "-o", help="Output file prefix"
    ),
    seed: Optional[int] = typer.Option(
        None, "--seed", "-s", help="Random seed for reproducibility"
    ),
) -> None:
    """Generate MARTINI CG topology and coordinates for a single chitosan chain."""
    if seed is not None:
        random.seed(seed)
        np.random.seed(seed)

    pos_list: Optional[List[int]] = None
    if positions:
        try:
            pos_list = [int(x.strip()) for x in positions.split(",")]
        except ValueError:
            typer.echo(
                "❌ Error: Positions must be comma-separated integers.", err=True
            )
            raise typer.Exit(code=1)

    if gnac > total:
        typer.echo("❌ Error: Number of GlcNAc cannot exceed total monomers.", err=True)
        raise typer.Exit(code=1)

    sequence = create_sequence(
        n_total=total,
        n_glcnac=gnac,
        distribution=distribution,
        positions=pos_list,
    )

    print_sequence_info(sequence)

    with open(f"{output}_sequence.txt", "w") as f:
        for monomer_type in sequence:
            f.write(f"{monomer_type}\n")
    typer.echo(f"✅ Sequence saved to: {output}_sequence.txt")

    generate_copolymer_topology(sequence, f"{output}.itp")
    generate_gro_coordinates(sequence, f"{output}.gro")

    typer.echo("\n🎉 Generation complete! Ready for gmx insert-molecules.")


if __name__ == "__main__":
    app()
