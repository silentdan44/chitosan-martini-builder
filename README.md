# MARTINI CG Chitosan Polymer Generator

<div align="center">
  <img src="./assets/cg_b.png" alt="Chitosan Polymer MARTINI CG Representation" width="600"/>
  <p><em>Coarse-grained MARTINI representation of a chitosan copolymer chain (random coil conformation).</em></p>
</div>

Python tool for generating GROMACS topologies and coordinates of chitosan copolymers (GlcN⁺/GlcNAc) using MARTINI coarse-grained parameters.

>Parameters are based on the official MARTINI 3 chitosan model:  
Cambiaso et al., *Biomacromolecules* **2025**, 26(11), 7319-7330.  
DOI: [10.1021/acs.biomac.5c00683](https://pubs.acs.org/doi/10.1021/acs.biomac.5c00683)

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
### Randomly Distributed Acetyl Groups
Mimics the statistical, random distribution of acetyl groups found in naturally derived or chemically deacetylated chitosan. This is the most realistic model for standard experimental chitosan samples.
```bash
python generate_chain.py \
  --total 100 \
  --gnac 20 \
  --dist random \
  --seed 42 \
  --output chitosan_random_80DDA
```
**Result**: A 100-mer chain with 20% GlcNAc (Ac) and 80% protonated GlcN+ (Nh3), randomly distributed.
### Block Copolymer Architecture
Groups all GlcNAc monomers together in a single contiguous block (by default, at the C-terminus of the chain). This models regions of incomplete deacetylation or intentionally synthesized block copolymers.
```bash
python generate_chain.py \
  --total 100 \
  --gnac 30 \
  --dist block \
  --seed 42 \
  --output chitosan_block_70DDA
```
**Result**: A chain where all 30 GlcNAc (Ac) monomers are clustered at the end of the chain, creating a distinct hydrophobic block attached to a hydrophilic charged block.
### Uniformly Spaced Acetyl Groups
Spaces the GlcNAc monomers as evenly as possible throughout the polymer chain. This represents an idealized, perfectly controlled synthetic copolymer.
```bash
python generate_chain.py \
  --total 100 \
  --gnac 10 \
  --dist uniform \
  --seed 42 \
  --output chitosan_uniform_90DDA
```
**Result**: The 10 GlcNAc (Ac) monomers are distributed as evenly as possible across the 100-mer backbone.
### Modeling pH Effects: Partial Deprotonation
Chitosan is highly pH-sensitive. At higher pH, the amino groups lose their protons. You can explicitly define the number of neutral GlcN (Nh2) monomers alongside charged GlcN+ (Nh3) and acetylated GlcNAc (Ac).
```bash
python generate_chain.py \
  --total 100 \
  --gnac 20 \
  --nh2 40 \
  --dist random \
  --seed 42 \
  --output chitosan_ph6_partial_deprotonated
```
**Result**: A 100-mer with 20% Ac, 40% neutral GlcN (Nh2), and 40% charged GlcN+ (Nh3). This accurately models the loss of electrostatic repulsion at near-neutral pH.
## Custom Positioning
or advanced studies (e.g., specific binding sites, end-capping, or studying the effect of a single defect), you can define the exact 0-indexed positions of both acetyl and neutral groups.
```bash
python generate_chain.py \
  --total 50 \
  --gnac 2 \
  --nh2 2 \
  --dist custom \
  --pos-ac "0,49" \
  --pos-nh2 "10,20" \
  --output chitosan_custom_defects
```
**Result**: A 50-mer where acetyl groups are strictly placed at the very ends of the chain (indices 0 and 49), and neutral GlcN groups are placed exactly at indices 10 and 20. All other monomers default to charged GlcN+ (Nh3).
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