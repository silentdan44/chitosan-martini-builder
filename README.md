# MARTINI CG Chitosan Polymer Generator

<div align="center">
  <img src="./assets/cg_b.png" alt="Chitosan Polymer MARTINI CG Representation" width="600"/>
  <p><em>Coarse-grained MARTINI representation of a chitosan copolymer chain (random coil conformation).</em></p>
</div>

Python tool for generating GROMACS topologies and coordinates of chitosan copolymers (GlcN⁺/GlcNAc) using MARTINI coarse-grained parameters.

>Parameters are based on the official MARTINI 3 chitosan model:  
Cambiaso et al., *Biomacromolecules* **2025**, 26(11), 7319-7330.  
DOI: [10.1021/acs.biomac.5c00683](https://pubs.acs.org/doi/10.1021/acs.biomac.5c00683)

### Current Implementation Scope

This generator currently implements MARTINI 3 parameters for the **protonated glucosamine form (GlcN⁺)**, which is the dominant species under **acidic conditions (pH < 6.5, typically pH 4-6)**. This is the most commonly studied form in biological and pharmaceutical applications due to its water solubility and positive charge.

Parameters for the **neutral glucosamine form (GlcN, pH > 6.5)** are available in the original publication (Cambiaso et al., 2025) but are not yet integrated into this tool. Future versions may include support for pH-dependent simulations.

## Dependencies & Installation

[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![GROMACS](https://img.shields.io/badge/GROMACS-2020+-orange.svg)](https://www.gromacs.org/)

To generate the topologies and run the subsequent molecular dynamics workflow, you will need **Python** and **GROMACS**.

### Python Requirements
The generator script requires the following packages:
- `typer`: For the command-line interface.
- `numpy`: For 3D coordinate generation.

```bash
pip install typer numpy
```
>Note: The official **MARTINI 3** force field files must be available in your working directory or specified via the **GMXLIB** environment variable.
## Monomer Distribution Patterns
Chitosan is a copolymer of glucosamine (GlcN⁺) and N-acetylglucosamine (GlcNAc). The spatial distribution of GlcNAc units significantly impacts the polymer's solubility, chain stiffness, and aggregation behavior. The generator supports the following distribution patterns:
### Random Distribution (Default)
Mimics the statistical, random distribution of acetyl groups found in naturally derived or chemically deacetylated chitosan. This is the most realistic model for standard experimental chitosan samples.
```bash
python generate_chain.py --total 100 --gnac 4 --dist random --output chitosan_random --seed 42
```
### Block (Clustered) Distribution
Groups all GlcNAc monomers together in a single contiguous block (by default, at the C-terminus of the chain). This models regions of incomplete deacetylation or intentionally synthesized block copolymers.
```bash
python generate_chain.py --total 100 --gnac 4 --dist block --output chitosan_block
```
### Uniform (Periodic) Distribution
Spaces the GlcNAc monomers as evenly as possible throughout the polymer chain. This represents an idealized, perfectly controlled synthetic copolymer.
```bash
python generate_chain.py --total 100 --gnac 4 --dist uniform --output chitosan_uniform
```
### Terminal (End-Capped) Distribution
Places the GlcNAc monomers strictly at the reducing and/or non-reducing ends of the polymer chain. (Note: Achieved via the custom mode by specifying the first and last indices).
```bash
# Places GlcNAc at positions 0, 1 (start) and 84, 85 (end) [0-indexed]
python generate_chain.py --total 100 --gnac 4 --dist custom --pos "0,1,84,85" --output chitosan_endcapped
```
## Build the Multi-Chain System
Pack 10 chains into an 18 nm box with counterions:
```bash
./pack.sh \
  --chains chitosan_chain.gro \
  --nchains 12 \
  --box 18.0 18.0 18.0 \
  --nwater 0 \
  --na 0 \
  --ncl 0 \
  --seed 42 \
  --output system
```
<div align="center">
  <img src="assets/box_b.png" alt="Packed Chitosan System" width="600"/>
  <p>
    Initial configuration of simulation box containing multiple chains and neutralizing chloride counterions.
  </p>
</div>

## Simulation Parameters
The mdp/ directory contains pre-configured GROMACS parameter files (.mdp) for running molecular dynamics simulations of chitosan in implicit solvent.

```bash
gmx grompp -f mdp/em_impl.mdp -c system.gro -p topol.top -o em.tpr
gmx mdrun -v -deffnm em

gmx grompp -f mdp/nvt_impl.mdp -c em.gro -p topol.top -o nvt.tpr
gmx mdrun -deffnm nvt
```
### ⚠️ Methodological Note: Implicit vs. Explicit Solvent

It is important to note that **these parameters were originally developed and rigorously validated for explicit solvent (MARTINI water) simulations.** 

In this repository, we adapt these parameters for **implicit solvent** simulations by employing:
- Reaction-field electrostatics with a high dielectric constant (`epsilon_r = 80`)
- Langevin dynamics (`integrator = sd`, `bd-fric = 1.0`) to mimic solvent friction.

While this is a common and practical adaptation in the coarse-grained community to significantly speed up simulations of large multi-chain systems, **this specific implicit-solvent setup remains formally unvalidated by the original authors.** 

> **Recommendation:** Users are strongly encouraged to validate the aggregation behavior, chain dimensions (e.g., $R_g$), and structural properties of their specific systems against experimental data (e.g., SAXS) or explicit-solvent benchmarks before drawing definitive physical conclusions.