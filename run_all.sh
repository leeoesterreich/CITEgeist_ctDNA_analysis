#!/bin/bash
#
# run_all.sh - Master script to run the full CITEgeist analysis pipeline
#
# This script runs all analysis steps in sequence.
# Each step depends on outputs from the previous step.
#
# Usage:
#   chmod +x run_all.sh
#   ./run_all.sh
#
# For Code Ocean, this is executed automatically by the platform.
#

set -e  # Exit on error

# Get the directory where this script is located
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CODE_DIR="$SCRIPT_DIR/code/analysis"

echo "=============================================="
echo "CITEgeist Analysis Pipeline"
echo "=============================================="
echo "Script directory: $SCRIPT_DIR"
echo "Code directory: $CODE_DIR"
echo ""

# Step 1: Data Loading and CITEgeist Deconvolution
echo "[1/6] Loading data and running CITEgeist deconvolution..."
python "$CODE_DIR/01_data_loading.py"
echo "Step 1 complete."
echo ""

# Step 2: Spatial Distance Analysis
echo "[2/6] Running spatial distance analysis..."
python "$CODE_DIR/02_spatial_distance_analysis.py"
echo "Step 2 complete."
echo ""

# Step 3: COMMOT Signaling Analysis
echo "[3/6] Running COMMOT signaling analysis..."
python "$CODE_DIR/03_commot_signaling.py"
echo "Step 3 complete."
echo ""

# Step 4: Colocalization Analysis
echo "[4/6] Running colocalization analysis..."
python "$CODE_DIR/04_colocalization.py"
echo "Step 4 complete."
echo ""

# Step 5: Immune Secretion Analysis
echo "[5/6] Running immune secretion analysis..."
python "$CODE_DIR/05_immune_secretion.py"
echo "Step 5 complete."
echo ""

# Step 6: Immune Pathway Analysis
echo "[6/6] Running immune pathway analysis..."
python "$CODE_DIR/06_immune_pathways.py"
echo "Step 6 complete."
echo ""

echo "=============================================="
echo "Pipeline complete!"
echo "Results are in: $SCRIPT_DIR/results/"
echo "=============================================="
