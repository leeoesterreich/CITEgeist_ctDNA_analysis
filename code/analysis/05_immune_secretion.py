"""
05_immune_secretion.py - Immune cytokine secretion spatial analysis

This script creates spatial plots of cytokine expression (IL4, IL10, IL13,
TGFB1, TGFB2, TGFB3) in biopsy samples.

Outputs:
    - results/figures/immune_secretion/: Spatial cytokine expression plots
"""

import os
import sys
import pickle
import logging
import psutil
import matplotlib.pyplot as plt
import scanpy as sc
import pandas as pd
import numpy as np
from pathlib import Path

# ============================================================================
# PATH CONFIGURATION
# ============================================================================
SCRIPT_DIR = Path(__file__).resolve().parent
CODE_DIR = SCRIPT_DIR.parent
ROOT_DIR = CODE_DIR.parent

RESULTS_DIR = ROOT_DIR / "results"
DATA_DIR = ROOT_DIR / "data"
CONFIG_DIR = CODE_DIR / "config"
FIGURES_DIR = RESULTS_DIR / "figures"
LOGS_DIR = RESULTS_DIR / "logs"
RESULTS_DATA_DIR = RESULTS_DIR / "data"

# Immune secretion output directory
SECRETION_DIR = FIGURES_DIR / "immune_secretion"

# Create directories
LOGS_DIR.mkdir(parents=True, exist_ok=True)
SECRETION_DIR.mkdir(parents=True, exist_ok=True)

# ============================================================================
# LOGGING SETUP
# ============================================================================
logging.basicConfig(
    level=logging.DEBUG,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler(LOGS_DIR / '05_immune_secretion.log'),
        logging.StreamHandler(sys.stderr)
    ]
)

# Force stdout to flush immediately
sys.stdout.reconfigure(line_buffering=True)

def log_memory_usage():
    """Log current memory usage."""
    process = psutil.Process(os.getpid())
    mem = process.memory_info().rss / 1024 / 1024
    logging.info(f"Memory usage: {mem:.2f} MB")

logging.info("Starting immune secretion analysis script")
log_memory_usage()

# ============================================================================
# LOAD DATA
# ============================================================================
logging.info("Loading biopsy data...")
biopsy_adatas_path = RESULTS_DATA_DIR / 'biopsy_adatas.pkl'
with open(biopsy_adatas_path, 'rb') as f:
    biopsy_adatas = pickle.load(f)

logging.info(f"Loaded {len(biopsy_adatas)} biopsy samples")

# ============================================================================
# CONFIGURATION
# ============================================================================
# Define cytokines of interest
cytokines = ['IL4', 'IL10', 'IL13', 'TGFB1', 'TGFB2', 'TGFB3']
logging.info(f"Looking for cytokines: {cytokines}")

# Macrophage-related keywords to identify relevant layers
macrophage_keywords = ['macrophage', 'Macrophage', 'CD163', 'CD14', 'HLA-DR', 'CD11c']

# ============================================================================
# ANALYSIS FUNCTIONS
# ============================================================================
def find_macrophage_layers(adata):
    """Find layers that contain macrophage-related information"""
    macrophage_layers = []

    # Check layers
    if hasattr(adata, 'layers') and adata.layers:
        for layer_name in adata.layers.keys():
            if any(keyword in layer_name for keyword in macrophage_keywords):
                macrophage_layers.append(layer_name)

    # Check obs columns for cell type annotations
    macrophage_obs = []
    for col in adata.obs.columns:
        if any(keyword in col for keyword in macrophage_keywords):
            macrophage_obs.append(col)

    return macrophage_layers, macrophage_obs


def create_spatial_plot(adata, gene, layer_name=None, sample_name="", output_dir=None):
    """Create and save spatial plot for a specific gene using scanpy"""
    if output_dir is None:
        output_dir = SECRETION_DIR

    try:
        # Check if gene exists
        if gene not in adata.var_names:
            logging.warning(f"Gene {gene} not found in var_names for {sample_name}")
            return False

        # Check if we have spatial coordinates
        if 'spatial' not in adata.obsm:
            logging.warning(f"No spatial coordinates found for {sample_name}")
            return False

        # Determine the plot title and filename
        if layer_name and layer_name in adata.layers:
            plot_title = f"{gene} expression in {layer_name} - {sample_name}"
            filename = f"{sample_name}_{gene}_{layer_name.replace(' ', '_')}_spatial"
            # Temporarily set the layer as the main expression for plotting
            adata_temp = adata.copy()
            adata_temp.X = adata_temp.layers[layer_name]
        else:
            plot_title = f"{gene} expression - {sample_name}"
            filename = f"{sample_name}_{gene}_spatial"
            adata_temp = adata

        # Create spatial plot using scanpy
        sc.pl.spatial(
            adata_temp,
            color=gene,
            title=plot_title,
            save=f"_{filename}.png",
            show=False,
            color_map='viridis'
        )

        # The file is saved by scanpy in the current working directory under 'figures/'
        # Move it to our desired output directory if different
        default_path = Path(f"figures/show_{filename}.png")
        desired_path = Path(output_dir) / f"{filename}.png"

        if default_path.exists() and default_path != desired_path:
            Path(output_dir).mkdir(parents=True, exist_ok=True)
            default_path.rename(desired_path)
            logging.info(f"Saved spatial plot: {desired_path}")
        elif desired_path.exists():
            logging.info(f"Saved spatial plot: {desired_path}")
        else:
            logging.warning(f"Could not find saved plot file for {gene} in {sample_name}")
            return False

        return True

    except Exception as e:
        logging.error(f"Error creating spatial plot for {gene} in {sample_name}: {e}")
        return False


# ============================================================================
# MAIN ANALYSIS
# ============================================================================
logging.info("Processing samples...")

for sample_name, adata in biopsy_adatas.items():
    logging.info(f"\nProcessing sample: {sample_name}")

    # Check which cytokines are present
    missing = [g for g in cytokines if g not in adata.var_names]
    present = [g for g in cytokines if g in adata.var_names]

    logging.info(f"Present cytokines: {present}")
    logging.info(f"Missing cytokines: {missing}")

    if not present:
        logging.warning(f"No cytokines found in {sample_name}, skipping...")
        continue

    # Find macrophage layers
    mac_layers, mac_obs = find_macrophage_layers(adata)
    logging.info(f"Found macrophage layers: {mac_layers}")
    logging.info(f"Found macrophage obs columns: {mac_obs}")

    # Create spatial plots for each present cytokine
    for gene in present:
        logging.info(f"Creating spatial plots for {gene}")

        # Plot from main expression matrix
        success = create_spatial_plot(adata, gene, sample_name=sample_name)

        # Plot from each macrophage layer if available
        for layer in mac_layers:
            success = create_spatial_plot(adata, gene, layer_name=layer, sample_name=sample_name)

    log_memory_usage()

logging.info("Immune secretion analysis complete!")
