#!/bin/bash
set -e

# ==============================================================================
#  Chitosan System Builder (Explicit Solvent, Martini 3)
#  Sequentially packs polymer chains, water, and ions into a single system.
# ==============================================================================

# --- Default Values ---
INPUT_CHAIN="chitosan_chain.gro"
N_CHAINS=10
BOX_X=18.0
BOX_Y=18.0
BOX_Z=18.0
N_WATER=0        # Number of Martini water beads (0 = no water)
N_NA=0           # Number of Sodium ions (Na+)
N_CL=0           # Number of Chloride ions (Cl-)
SEED=42          # Base seed for the random number generator
OUTPUT_PREFIX="system"

# --- CLI Argument Parsing ---
while [[ "$#" -gt 0 ]]; do
    case $1 in
        --chains) INPUT_CHAIN="$2"; shift 2 ;;
        --nchains) N_CHAINS="$2"; shift 2 ;;
        --box) BOX_X="$2"; BOX_Y="$3"; BOX_Z="$4"; shift 4 ;;
        --nwater) N_WATER="$2"; shift 2 ;;
        --na) N_NA="$2"; shift 2 ;;
        --ncl) N_CL="$2"; shift 2 ;;
        --seed) SEED="$2"; shift 2 ;;
        --output) OUTPUT_PREFIX="$2"; shift 2 ;;
        -h|--help)
            echo "Usage: $0 [OPTIONS]"
            echo ""
            echo "Options:"
            echo "  --chains FILE    Input .gro file of a single chain (default: chitosan_chain.gro)"
            echo "  --nchains INT    Number of chains to pack (default: 10)"
            echo "  --box X Y Z      Box dimensions in nm (default: 18.0 18.0 18.0)"
            echo "  --nwater INT     Number of Martini water beads (W) to add (default: 0)"
            echo "  --na INT         Number of Sodium ions (NA) to add (default: 0)"
            echo "  --ncl INT        Number of Chloride ions (CL) to add (default: 0)"
            echo "  --seed INT       Base seed for random number generation (default: 42)"
            echo "  --output PREFIX  Output file prefix (default: system)"
            echo "  -h, --help       Show this help message"
            exit 0
            ;;
        *) echo "❌ Error: Unknown parameter: $1"; exit 1 ;;
    esac
done

# --- Validation ---
if [ ! -f "$INPUT_CHAIN" ]; then
    echo "❌ Error: Input chain file '$INPUT_CHAIN' not found."
    exit 1
fi

echo "========================================="
echo "  📦 Chitosan System Builder (Martini 3)"
echo "========================================="
echo "⚙️  Configuration:"
echo "   - Chains          : $N_CHAINS (file: $INPUT_CHAIN)"
echo "   - Water (W)       : $N_WATER molecules"
echo "   - Sodium (Na+)    : $N_NA ions"
echo "   - Chloride (Cl-)  : $N_CL ions"
echo "   - Box dimensions  : ${BOX_X} x ${BOX_Y} x ${BOX_Z} nm"
echo "   - Random Seed     : $SEED"
echo "   - Output prefix   : $OUTPUT_PREFIX"
echo "========================================="
echo "⚠️  Note: Ensure the total system charge is neutral!"
echo "========================================="
echo ""

# --- Create Temporary Single-Molecule .gro Files ---
# Martini 3 Water bead
cat > water.gro << 'EOF'
Martini Water
    1
    1W       W    1   0.000   0.000   0.000
   1.00000   1.00000   1.00000
EOF

# Martini 3 Sodium ion
cat > na_ion.gro << 'EOF'
NA ion
    1
    1NA      NA    1   0.000   0.000   0.000
   1.00000   1.00000   1.00000
EOF

# Martini 3 Chloride ion
cat > cl_ion.gro << 'EOF'
CL ion
    1
    1CL      CL    1   0.000   0.000   0.000
   1.00000   1.00000   1.00000
EOF

# --- Sequential Insertion Pipeline ---
# This is much more robust than merging files via Python!

CURRENT_GRO=""

# Step 1: Pack polymer chains into an empty box
echo "[1/4] Packing $N_CHAINS chains into the box..."
gmx insert-molecules \
    -ci "$INPUT_CHAIN" \
    -nmol "$N_CHAINS" \
    -box "$BOX_X" "$BOX_Y" "$BOX_Z" \
    -o step1_chains.gro \
    -seed "$SEED" \
    > /dev/null 2>&1
CURRENT_GRO="step1_chains.gro"
echo "✅ Chains packed successfully."

# Step 2: Add water (if requested)
if [ "$N_WATER" -gt 0 ]; then
    echo "[2/4] Adding $N_WATER water molecules..."
    gmx insert-molecules \
        -f "$CURRENT_GRO" \
        -ci water.gro \
        -nmol "$N_WATER" \
        -o step2_water.gro \
        -seed $((SEED + 1)) \
        > /dev/null 2>&1
    CURRENT_GRO="step2_water.gro"
    echo "✅ Water added successfully."
else
    echo "[2/4] Skipping water addition (--nwater=0)."
fi

# Step 3: Add Sodium ions (if requested)
if [ "$N_NA" -gt 0 ]; then
    echo "[3/4] Adding $N_NA Sodium (Na+) ions..."
    gmx insert-molecules \
        -f "$CURRENT_GRO" \
        -ci na_ion.gro \
        -nmol "$N_NA" \
        -o step3_na.gro \
        -seed $((SEED + 2)) \
        > /dev/null 2>&1
    CURRENT_GRO="step3_na.gro"
    echo "✅ Sodium ions added successfully."
else
    echo "[3/4] Skipping Sodium addition (--na=0)."
fi

# Step 4: Add Chloride ions (if requested)
if [ "$N_CL" -gt 0 ]; then
    echo "[4/4] Adding $N_CL Chloride (Cl-) ions..."
    gmx insert-molecules \
        -f "$CURRENT_GRO" \
        -ci cl_ion.gro \
        -nmol "$N_CL" \
        -o "${OUTPUT_PREFIX}.gro" \
        -seed $((SEED + 3)) \
        > /dev/null 2>&1
    echo "✅ Chloride ions added successfully."
else
    # If no Cl- is added, the last CURRENT_GRO becomes the final output
    cp "$CURRENT_GRO" "${OUTPUT_PREFIX}.gro"
    echo "[4/4] Skipping Chloride addition (--ncl=0)."
fi

# --- Generate Final Topology File ---
# Extract chain name for itp include (removes .gro extension)
CHAIN_ITP="${INPUT_CHAIN%.gro}.itp"

cat > topol.top << EOF
#include "martini_v3.0.0.itp"
#include "martini_v3.0.0_ions_v1.itp"
#include "martini_v3.0.0_solvents_v1.itp"
#include "$CHAIN_ITP"

[ system ]
Chitosan x${N_CHAINS} + ${N_WATER} W + ${N_NA} NA + ${N_CL} CL

[ molecules ]
CHITOSAN            $N_CHAINS
EOF

# Dynamically append to topology only if count > 0
if [ "$N_WATER" -gt 0 ]; then
    echo "W                   $N_WATER" >> topol.top
fi
if [ "$N_NA" -gt 0 ]; then
    echo "NA                  $N_NA" >> topol.top
fi
if [ "$N_CL" -gt 0 ]; then
    echo "CL                  $N_CL" >> topol.top
fi

echo "✅ Topology generated successfully."

# --- Cleanup Temporary Files ---
rm -f step1_chains.gro step2_water.gro step3_na.gro water.gro na_ion.gro cl_ion.gro

echo ""
echo "========================================="
echo "  🎉 Build Complete!"
echo "========================================="
echo "📄 Coordinates : ${OUTPUT_PREFIX}.gro"
echo "📄 Topology    : topol.top"