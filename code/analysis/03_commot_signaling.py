"""
03_commot_signaling.py - COMMOT ligand-receptor signaling analysis

This script performs cell-cell communication analysis using COMMOT to identify
significant signaling pathways between cell types.

Outputs:
    - results/figures/signaling/: COMMOT signaling plots
    - results/data/commot_results.pkl: Raw COMMOT results
    - results/data/commot_results_by_celltype.pkl: Aggregated results
"""

import os
import sys
import gc
import pickle
import json
import logging
import psutil
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import scipy.stats as stats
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

# Signaling output directories
SIGNALING_DIR = FIGURES_DIR / "signaling"
CELLTYPE_COMP_DIR = SIGNALING_DIR / "celltype_comparisons"
NEIL_AGING_DIR = SIGNALING_DIR / "neil_aging_paper_summary"
MACRO_IL_TGF_DIR = SIGNALING_DIR / "macrophage_il_tgf_analysis"

# Create directories
LOGS_DIR.mkdir(parents=True, exist_ok=True)
SIGNALING_DIR.mkdir(parents=True, exist_ok=True)
CELLTYPE_COMP_DIR.mkdir(parents=True, exist_ok=True)
NEIL_AGING_DIR.mkdir(parents=True, exist_ok=True)
MACRO_IL_TGF_DIR.mkdir(parents=True, exist_ok=True)

# Add code directory to path
sys.path.insert(0, str(CODE_DIR))

from model.analysis_functions import expand_prop_gex_adata
from analysis.utils import (
    process_commot_analysis,
    standardize_adata,
    standardize_cell_profiles,
    standardize_layer_name,
    log_memory_usage,
    find_significant_pathways,
    find_significant_pathways_by_comparison,
    plot_significant_results_by_celltype,
    create_comparison_plot,
    create_pathway_bar_plots,
    create_split_signal_plots,
    create_patient_specific_comparison,
    plot_single_group_pathway,
    plot_filtered_pathway_analysis
)

# ============================================================================
# LOGGING SETUP
# ============================================================================
logging.basicConfig(
    level=logging.DEBUG,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler(LOGS_DIR / '03_commot_signaling.log'),
        logging.StreamHandler(sys.stderr)
    ]
)

sys.stdout.reconfigure(line_buffering=True)

logging.info("Starting COMMOT analysis script")
log_memory_usage()

# ============================================================================
# CONFIGURATION
# ============================================================================
# Set to True to re-run COMMOT analysis from scratch
# Set to False to load pre-computed results
RUN_COMMOT = False

# ============================================================================
# LOAD DATA
# ============================================================================
logging.info("Loading processed data...")
with open(RESULTS_DATA_DIR / 'biopsy_adatas.pkl', 'rb') as f:
    biopsy_adatas = pickle.load(f)
with open(RESULTS_DATA_DIR / 'surg_adatas.pkl', 'rb') as f:
    surg_adatas = pickle.load(f)
with open(CONFIG_DIR / 'cell_profiles.json', 'r') as f:
    cell_profiles = json.load(f)

# ============================================================================
# RUN COMMOT ANALYSIS (if needed)
# ============================================================================
if RUN_COMMOT:
    # Standardize cell profile keys to match the standardized layer names
    standardized_cell_profiles = standardize_cell_profiles(cell_profiles)

    # Create a mapping between standardized and original cell type names
    reverse_name_mapping = {}
    for original_name in cell_profiles.keys():
        std_name = standardize_layer_name(original_name)
        reverse_name_mapping[std_name] = original_name

    # COMMOT analysis using our utility function - process one sample at a time
    logging.info("Running COMMOT analysis...")
    commot_results = {}
    all_adata_dicts = [biopsy_adatas, surg_adatas]

    for adata_dict in all_adata_dicts:
        for sample_name, adata in adata_dict.items():
            logging.info(f"Processing COMMOT for {sample_name}...")
            try:
                # Standardize the AnnData object
                adata_copy = adata.copy()
                adata_copy, _ = standardize_adata(adata_copy, cell_profiles)

                # Expand data with standardized names
                expanded_adata = expand_prop_gex_adata(adata_copy, celltype_profile_dict=standardized_cell_profiles)

                # Clear copy
                del adata_copy
                gc.collect()

                commot_results[sample_name] = process_commot_analysis(expanded_adata, standardized_cell_profiles)
                del expanded_adata
                gc.collect()
                log_memory_usage()
            except Exception as e:
                logging.error(f"Error running COMMOT on {sample_name}: {e}")
                continue

    # Save processed COMMOT results
    logging.info("Saving COMMOT results...")
    with open(RESULTS_DATA_DIR / 'commot_results.pkl', 'wb') as f:
        pickle.dump(commot_results, f)

# ============================================================================
# LOAD COMMOT RESULTS
# ============================================================================
logging.info("Loading saved COMMOT results for cross-comparison analysis...")
with open(RESULTS_DATA_DIR / 'commot_results.pkl', 'rb') as f:
    commot_results = pickle.load(f)

# ============================================================================
# DEFINE COMPARISONS AND CATEGORIES
# ============================================================================
comparisons = [
    ('non_progressing_biopsy', 'non_progressing_surgical', 'Non-progressing Biopsy vs Surgical', 'np_biopsy_vs_surgical'),
    ('progressing_biopsy', 'progressing_surgical', 'Progressing Biopsy vs Surgical', 'p_biopsy_vs_surgical'),
    ('non_progressing_biopsy', 'progressing_biopsy', 'Non-progressing vs Progressing Biopsy', 'np_vs_p_biopsy'),
    ('non_progressing_surgical', 'progressing_surgical', 'Non-progressing vs Progressing Surgical', 'np_vs_p_surgical')
]

# Separate samples into different categories for analysis
sample_categories = {
    'non_progressing_biopsy': {k: v for k, v in commot_results.items()
                              if not any(x in k for x in ['P1', 'P4']) and 'S1' in k},
    'non_progressing_surgical': {k: v for k, v in commot_results.items()
                                if not any(x in k for x in ['P1', 'P4']) and 'S2' in k},
    'progressing_biopsy': {k: v for k, v in commot_results.items()
                          if any(x in k for x in ['P1', 'P4']) and 'S1' in k},
    'progressing_surgical': {k: v for k, v in commot_results.items()
                           if any(x in k for x in ['P1', 'P4']) and 'S2' in k}
}

logging.info(f"Sample categories: {list(sample_categories.keys())}")
for cat, samples in sample_categories.items():
    logging.info(f"  {cat}: {len(samples)} samples")

# ============================================================================
# COMPARISON ANALYSIS
# ============================================================================
logging.info("Running comparison analyses...")

for comparison in comparisons:
    significant_results = find_significant_pathways_by_comparison(sample_categories, comparison)
    plot_significant_results_by_celltype(
        significant_results,
        comparison,
        output_dir=str(CELLTYPE_COMP_DIR)
    )
    logging.info(f"Completed comparison: {comparison[2]}")

# ============================================================================
# NEIL AGING PAPER - BIOPSY SAMPLES SUMMARY
# ============================================================================
logging.info("Generating plots for biopsy samples summary...")
biopsy_results = plot_single_group_pathway(
    commot_results_all_samples=commot_results,
    group_identifier_keyword="S1",  # "S1" indicates biopsy samples
    group_display_name="Biopsy Samples",
    top_n=10,
    output_dir=str(NEIL_AGING_DIR)
)

if biopsy_results:
    sender_results = biopsy_results.get('top_sender_pathways_by_celltype', {})
    receiver_results = biopsy_results.get('top_receiver_pathways_by_celltype', {})

    logging.info(f"Generated per-cell type plots for {len(sender_results)} cell types (sender signals)")
    logging.info(f"Generated per-cell type plots for {len(receiver_results)} cell types (receiver signals)")

    for celltype, pathways in list(sender_results.items())[:3]:
        if pathways:
            logging.info(f"Top sender pathways for {celltype}: {pathways[:3]}...")

    for celltype, pathways in list(receiver_results.items())[:3]:
        if pathways:
            logging.info(f"Top receiver pathways for {celltype}: {pathways[:3]}...")
else:
    logging.warning("No results were returned from the plot_single_group_pathway function")

# ============================================================================
# MACROPHAGE IL/TGF PATHWAY ANALYSIS
# ============================================================================
logging.info("Generating macrophage IL/TGF pathway analysis...")
macrophage_il_tgf_results = plot_filtered_pathway_analysis(
    commot_results_all_samples=commot_results,
    celltype_filter_keywords=["macrophage"],
    pathway_filter_keywords=["IL", "TGF"],
    group_display_name="Macrophage IL/TGF Signaling",
    output_dir=str(MACRO_IL_TGF_DIR)
)

if macrophage_il_tgf_results:
    sender_results = macrophage_il_tgf_results.get('all_sender_pathways_by_celltype', {})
    receiver_results = macrophage_il_tgf_results.get('all_receiver_pathways_by_celltype', {})
    filtered_pathways = macrophage_il_tgf_results.get('filtered_pathways', [])
    filtered_celltypes = macrophage_il_tgf_results.get('filtered_celltypes', [])

    logging.info(f"Macrophage IL/TGF Analysis Results:")
    logging.info(f"- Found {len(filtered_celltypes)} macrophage cell types: {filtered_celltypes}")
    logging.info(f"- Found {len(filtered_pathways)} IL/TGF pathways: {filtered_pathways}")
    logging.info(f"- Generated plots for {len(sender_results)} cell types (sender signals)")
    logging.info(f"- Generated plots for {len(receiver_results)} cell types (receiver signals)")

    for celltype in filtered_celltypes:
        sender_pathways = sender_results.get(celltype, [])
        receiver_pathways = receiver_results.get(celltype, [])
        if sender_pathways:
            logging.info(f"All IL/TGF sender pathways for {celltype}: {sender_pathways}")
        if receiver_pathways:
            logging.info(f"All IL/TGF receiver pathways for {celltype}: {receiver_pathways}")
else:
    logging.warning("No results were returned from the macrophage IL/TGF pathway analysis")

# ============================================================================
# SAVE RESULTS BY CELLTYPE
# ============================================================================
logging.info("Processing COMMOT results by cell type...")

results_by_celltype = {}
for sample_name, results in commot_results.items():
    try:
        def extract_celltype(index_name):
            if '_genes_pass1' in index_name:
                index_name = index_name.replace('_genes_pass1', '')
            if '_' in index_name:
                index_name = index_name.split('_', 1)[1]
            return index_name

        sender_celltype = results['sender_signal'].index.map(extract_celltype)
        receiver_celltype = results['receiver_signal'].index.map(extract_celltype)

        sender_by_celltype = results['sender_signal'].groupby(sender_celltype).mean()
        receiver_by_celltype = results['receiver_signal'].groupby(receiver_celltype).mean()

        results_by_celltype[sample_name] = {
            'sender': sender_by_celltype,
            'receiver': receiver_by_celltype
        }
        gc.collect()

        sender_pathways = set(col.replace('s-', '') for col in results['sender_signal'].columns)
        receiver_pathways = set(col.replace('r-', '') for col in results['receiver_signal'].columns)
        logging.info(f"Sample {sample_name}: {len(sender_pathways)} sender, {len(receiver_pathways)} receiver pathways")

    except Exception as e:
        logging.error(f"Error processing COMMOT results for {sample_name}: {e}")
        continue

# Save results by celltype
logging.info("Saving COMMOT results by celltype...")
with open(RESULTS_DATA_DIR / 'commot_results_by_celltype.pkl', 'wb') as f:
    pickle.dump(results_by_celltype, f)

logging.info("COMMOT analysis complete!")
