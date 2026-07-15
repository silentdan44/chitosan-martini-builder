#!/bin/bash
set -e

# ==============================================================================
#  Chitosan System Builder (Implicit Solvent)
# Packs polymer chains into a box and adds counterions.
# ==============================================================================

# Default values
INPUT_CHAIN="chitosan_chain.gro"
N_CHAINS=10
CHARGE_PER_CHAIN=100
BOX_X=18.0
BOX_Y=18.0
BOX_Z=18.0
OUTPUT_PREFIX="system"

# --- CLI Argument Parsing ---
while [[ "$#" -gt 0 ]]; do
    case $1 in
        --chains) INPUT_CHAIN="$2"; shift ;;
        --nchains) N_CHAINS="$2"; shift ;;
        --charge) CHARGE_PER_CHAIN="$2"; shift ;;
        --box) BOX_X="$2"; BOX_Y="$3"; BOX_Z="$4"; shift 3 ;;
        --output) OUTPUT_PREFIX="$2"; shift ;;
        -h|--help)
            echo "Usage: $0 [OPTIONS]"
            echo ""
            echo "Options:"
            echo "  --chains FILE    Input .gro file of a single chain (default: chitosan_chain.gro)"
            echo "  --nchains INT    Number of chains to pack (default: 10)"
            echo "  --charge INT     Charge per chain (default: 100)"
            echo "  --box X Y Z      Box dimensions in nm (default: 18.0 18.0 18.0)"
            echo "  --output PREFIX  Output file prefix (default: system)"
            echo "  -h, --help       Show this help message"
            exit 0
            ;;
        *) echo "Unknown parameter: $1"; exit 1 ;;
    esac
    shift
done

# --- Validation ---
if [ ! -f "$INPUT_CHAIN" ]; then
    echo "❌ Error: Input chain file '$INPUT_CHAIN' not found."
    exit 1
fi

TOTAL_IONS=$((N_CHAINS * CHARGE_PER_CHAIN))

echo "========================================="
echo "  📦 Chitosan System Builder"
echo "========================================="
echo "️  Configuration:"
echo "   - Input chain   : $INPUT_CHAIN"
echo "   - Number of chains: $N_CHAINS"
echo "   - Charge/chain  : +$CHARGE_PER_CHAIN e"
echo "   - Total ions (Cl-): $TOTAL_IONS"
echo "   - Box size      : ${BOX_X} x ${BOX_Y} x ${BOX_Z} nm"
echo "   - Output prefix : $OUTPUT_PREFIX"
echo "========================================="
echo ""

# --- Step 1: Pack Polymer Chains ---
echo "[1/3] Packing $N_CHAINS chains into the box..."
gmx insert-molecules \
    -ci "$INPUT_CHAIN" \
    -nmol "$N_CHAINS" \
    -box "$BOX_X" "$BOX_Y" "$BOX_Z" \
    -o chains_temp.gro \
    -try 1000 \
    -seed 42 \
    > /dev/null 2>&1

echo "✅ Chains packed successfully."

# --- Step 2: Generate Counterions ---
echo "[2/3] Generating $TOTAL_IONS Cl- counterions..."

# Create a temporary file with a single CL ion
cat > cl_ion.gro << 'EOF'
CL ion
    1
    1CL    CL     1   0.000   0.000   0.000
   1.00000   1.00000   1.00000
EOF

# Pack ions into the same box dimensions
gmx insert-molecules \
    -ci cl_ion.gro \
    -nmol "$TOTAL_IONS" \
    -box "$BOX_X" "$BOX_Y" "$BOX_Z" \
    -o ions_temp.gro \
    -try 1000 \
    -seed 43 \
    > /dev/null 2>&1

echo "✅ Counterions generated."

# --- Step 3: Merge Chains and Ions ---
echo "[3/3] Merging chains and ions..."

python3 << PYEOF
chains_file = "chains_temp.gro"
ions_file = "ions_temp.gro"
output_file = "${OUTPUT_PREFIX}.gro"

with open(chains_file) as f:
    chains_lines = f.readlines()
with open(ions_file) as f:
    ions_lines = f.readlines()

n_chains = int(chains_lines[1].strip())
n_ions = int(ions_lines[1].strip())
box = chains_lines[-1]

with open(output_file, 'w') as out:
    out.write("Chitosan x${N_CHAINS} + ${TOTAL_IONS} CL- (Implicit Solvent)\n")
    out.write(f"{n_chains + n_ions:5d}\n")
    out.writelines(chains_lines[2:-1])
    out.writelines(ions_lines[2:-1])
    out.write(box)
PYEOF

# Generate the final topology file
cat > topol.top << EOF
#include "martini_v3.0.0.itp"
#include "martini_v3.0.0_ions_v1.itp"
#include "${INPUT_CHAIN%.gro}.itp"

[ system ]
Chitosan x${N_CHAINS} + ${TOTAL_IONS} Cl- (Implicit Solvent)

[ molecules ]
CHITOSAN            $N_CHAINS
CL                  $TOTAL_IONS
EOF

echo "✅ System merged and topology generated."

# --- Cleanup ---
rm -f chains_temp.gro ions_temp.gro cl_ion.gro

echo ""
echo "========================================="
echo "  🎉 Build Complete!"
echo "========================================="
echo "📄 Coordinates: ${OUTPUT_PREFIX}.gro"
echo "📄 Topology   : topol.top"