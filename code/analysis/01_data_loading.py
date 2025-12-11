"""
01_data_loading.py - Load and process spatial transcriptomics data

This script loads Visium spatial transcriptomics data and processes it through
the CITEgeist pipeline for cell type deconvolution.

Outputs:
    - results/data/biopsy_adatas.pkl: Processed biopsy samples
    - results/data/surg_adatas.pkl: Processed surgical samples
    - results/data/cell_profiles.json: Cell type profiles used
"""

import squidpy as sq
import os
import sys
import scanpy as sc
import gc
import numpy as np
import pandas as pd
import anndata as ad
import psutil
import logging
import json
from datetime import datetime
from pathlib import Path
import pickle

# ============================================================================
# PATH CONFIGURATION - All paths relative to project root
# ============================================================================
SCRIPT_DIR = Path(__file__).resolve().parent
CODE_DIR = SCRIPT_DIR.parent
ROOT_DIR = CODE_DIR.parent  # CITEgeist_CodeOcean/

# Directory paths
RESULTS_DIR = ROOT_DIR / "results"
DATA_DIR = ROOT_DIR / "data"
CONFIG_DIR = CODE_DIR / "config"
FIGURES_DIR = RESULTS_DIR / "figures"
LOGS_DIR = RESULTS_DIR / "logs"
RESULTS_DATA_DIR = RESULTS_DIR / "data"

# Create necessary directories
LOGS_DIR.mkdir(parents=True, exist_ok=True)
RESULTS_DATA_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

# Add code directory to path for imports
sys.path.insert(0, str(CODE_DIR))

from model.analysis_functions import expand_prop_gex_adata
from model.citegeist_model import CitegeistModel
from analysis.utils import process_celltype_data

# ============================================================================
# LOGGING SETUP
# ============================================================================
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler(LOGS_DIR / '01_data_loading.log'),
        logging.StreamHandler(sys.stderr)
    ]
)

def log_memory_usage():
    process = psutil.Process(os.getpid())
    mem = process.memory_info().rss / 1024 / 1024
    logging.info(f"Memory usage: {mem:.2f} MB")

# Force stdout to flush immediately
sys.stdout.reconfigure(line_buffering=True)

logging.info("Starting data loading script")
logging.info(f"Project root: {ROOT_DIR}")
logging.info(f"Data directory: {DATA_DIR}")
logging.info(f"Results directory: {RESULTS_DIR}")
log_memory_usage()

# ============================================================================
# USER CONFIGURATION - Modify these paths for your system
# ============================================================================
# Gurobi license file path
LICENSE_FILE = os.environ.get(
    "GRB_LICENSE_FILE",
    "/ihome/crc/install/gurobi/gurobi1102/linux64/lic/gurobi.lic"
)

# Input data folder containing Visium samples
# For Code Ocean: data is in /data mount
# For local: modify this path to your data location
DATA_FOLDER = DATA_DIR

# Check if we're on Code Ocean (data mounted at /data)
if Path("/data").exists() and (Path("/data") / "HCC22-088-P1-S1").exists():
    DATA_FOLDER = Path("/data")
    logging.info("Detected Code Ocean environment, using /data mount")

# ============================================================================
# LOAD CELL PROFILES
# ============================================================================
logging.info("Loading cell profiles from JSON...")
cell_profiles_path = CONFIG_DIR / 'cell_profiles.json'
with open(cell_profiles_path, 'r') as f:
    cell_profiles = json.load(f)
logging.info(f"Loaded {len(cell_profiles)} cell type profiles")

# ============================================================================
# SAMPLE PATHS - Core Biopsies and Surgical Specimens
# ============================================================================
biopsy_sample_names = [
    "HCC22-088-P1-S1",
    "HCC22-088-P2-S1",
    "HCC22-088-P3-S1_A",
    "HCC22-088-P4-S1",
    "HCC22-088-P5-S1",
    "HCC22-088-P6-S1"
]

surg_sample_names = [
    "HCC22-088-P1-S2",
    "HCC22-088-P2-S2",
    "HCC22-088-P3-S2",
    "HCC22-088-P4-S2_1i_rep",
    "HCC22-088-P5-S2_F_rep",
    "HCC22-088-P6-S2_D"
]

# Build full paths
biopsy_responding_paths = [DATA_FOLDER / sample / "outs" for sample in biopsy_sample_names]
surg_responding_paths = [DATA_FOLDER / sample / "outs" for sample in surg_sample_names]

# Output folder for intermediate CITEgeist results
output_folder = RESULTS_DATA_DIR / 'citegeist_output'
output_folder.mkdir(parents=True, exist_ok=True)

# ============================================================================
# PROCESS BIOPSY SAMPLES
# ============================================================================
logging.info("Loading and processing biopsy data...")
log_memory_usage()

biopsy_adatas = {}
for path in biopsy_responding_paths:
    path = Path(path)
    logging.info(f"Processing {path}...")

    if not path.exists():
        logging.warning(f"Path does not exist: {path}, skipping...")
        continue

    try:
        adata = sq.read.visium(str(path), counts_file='filtered_feature_bc_matrix.h5',
                               load_images=True, gex_only=False)
        sample_name = path.parent.name
        log_memory_usage()

        processed_adata = process_celltype_data(
            {str(path): adata},
            cell_profiles,
            str(output_folder),
            LICENSE_FILE
        )
        biopsy_adatas.update(processed_adata)

        del adata, processed_adata
        gc.collect()
        log_memory_usage()

    except Exception as e:
        logging.error(f"Error processing {path}: {e}")
        continue

# ============================================================================
# PROCESS SURGICAL SAMPLES
# ============================================================================
logging.info("\nLoading and processing surgical data...")
log_memory_usage()

surg_adatas = {}
for path in surg_responding_paths:
    path = Path(path)
    logging.info(f"Processing {path}...")

    if not path.exists():
        logging.warning(f"Path does not exist: {path}, skipping...")
        continue

    try:
        adata = sq.read.visium(str(path), counts_file='filtered_feature_bc_matrix.h5',
                               load_images=True, gex_only=False)
        sample_name = path.parent.name
        log_memory_usage()

        processed_adata = process_celltype_data(
            {str(path): adata},
            cell_profiles,
            str(output_folder),
            LICENSE_FILE
        )
        surg_adatas.update(processed_adata)

        del adata, processed_adata
        gc.collect()
        log_memory_usage()

    except Exception as e:
        logging.error(f"Error processing {path}: {e}")
        continue

# ============================================================================
# SAVE PROCESSED DATA
# ============================================================================
logging.info("Saving processed data...")

biopsy_output = RESULTS_DATA_DIR / 'biopsy_adatas.pkl'
surg_output = RESULTS_DATA_DIR / 'surg_adatas.pkl'
profiles_output = RESULTS_DATA_DIR / 'cell_profiles.json'

with open(biopsy_output, 'wb') as f:
    pickle.dump(biopsy_adatas, f)
logging.info(f"Saved biopsy data to {biopsy_output}")

with open(surg_output, 'wb') as f:
    pickle.dump(surg_adatas, f)
logging.info(f"Saved surgical data to {surg_output}")

with open(profiles_output, 'w') as f:
    json.dump(cell_profiles, f, indent=4)
logging.info(f"Saved cell profiles to {profiles_output}")

logging.info("Data loading and processing complete!")
logging.info(f"Processed {len(biopsy_adatas)} biopsy samples and {len(surg_adatas)} surgical samples")
