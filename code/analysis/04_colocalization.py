"""
04_colocalization.py - Cell type colocalization analysis

This script calculates cell type colocalization using cosine similarity
of cell type proportions across spatial spots.

Outputs:
    - results/figures/colocalization_analysis/: Colocalization heatmaps
"""

import os
import sys
import gc
import json
import pickle
import logging
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from sklearn.metrics.pairwise import cosine_similarity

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

# Colocalization output directory
COLOC_DIR = FIGURES_DIR / "colocalization_analysis"

# Create directories
LOGS_DIR.mkdir(parents=True, exist_ok=True)
COLOC_DIR.mkdir(parents=True, exist_ok=True)

# Add code directory to path
sys.path.insert(0, str(CODE_DIR))

from analysis.utils import standardize_adata

# ============================================================================
# LOGGING SETUP
# ============================================================================
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler(LOGS_DIR / '04_colocalization.log'),
        logging.StreamHandler(sys.stderr)
    ]
)

logging.info("Starting colocalization analysis script")

# ============================================================================
# CONFIGURATION
# ============================================================================
# Define standardized cell type names (based on cell_profiles.json)
standardized_celltypes = [
    'Cancer_Cells',
    'Immunosuppressive_Macrophages_CD163plus',
    'Inflammatory_Macrophages_CD14plusHLA_minusDRplus',
    'T_Cell–Interacting_Macrophages_CD11cplus',
    'CD4_T_Cells',
    'CD8_T_Cells',
    'B_Cells',
    'Endothelial_Cells',
    'Fibroblasts'
]

# ============================================================================
# LOAD DATA
# ============================================================================
logging.info("Loading cell profiles from JSON...")
cell_profiles_path = CONFIG_DIR / 'cell_profiles.json'
try:
    with open(cell_profiles_path, 'r') as f:
        cell_profiles = json.load(f)
    logging.info(f"Successfully loaded cell profiles from {cell_profiles_path}")
except FileNotFoundError:
    logging.error(f"Error: {cell_profiles_path} not found. Please ensure the file exists.")
    sys.exit(1)
except json.JSONDecodeError:
    logging.error(f"Error: Could not decode JSON from {cell_profiles_path}.")
    sys.exit(1)

# Load biopsy data from pickle file
logging.info("Loading biopsy data...")
biopsy_adatas_path = RESULTS_DATA_DIR / 'biopsy_adatas.pkl'
try:
    with open(biopsy_adatas_path, 'rb') as f:
        biopsy_adatas = pickle.load(f)
    logging.info(f"Successfully loaded {len(biopsy_adatas)} biopsy samples from {biopsy_adatas_path}")
except FileNotFoundError:
    logging.error(f"Error: {biopsy_adatas_path} not found. Please ensure the file exists.")
    sys.exit(1)
except Exception as e:
    logging.error(f"Error loading pickle file: {e}")
    sys.exit(1)

# ============================================================================
# ANALYSIS FUNCTIONS
# ============================================================================
def calculate_colocalization_matrix(biopsy_adatas, cell_profiles, celltypes_list, output_name):
    """Calculate colocalization matrix for given cell types."""
    all_sample_coloc_matrices = []

    logging.info(f"Starting colocalization analysis for {output_name}...")
    for sample_name, adata in biopsy_adatas.items():
        # Skip specific sample types if needed
        if 'TNBC' in sample_name or 'NN165' in sample_name:
            logging.info(f"Skipping sample: {sample_name}")
            continue

        logging.info(f"Processing sample: {sample_name}")

        try:
            # Standardize adata.obs labels
            adata, name_mapping = standardize_adata(adata, cell_profiles)
            logging.info(f"Standardized AnnData for {sample_name}")

            # Filter celltypes_list to those present in this sample's adata.obs
            present_celltypes_in_sample = [ct for ct in celltypes_list if ct in adata.obs.columns]

            if len(present_celltypes_in_sample) < 2:
                logging.warning(f"Sample {sample_name} has fewer than 2 cell types with proportion data. Skipping colocalization calculation for this sample.")
                sample_coloc_df_reindexed = pd.DataFrame(np.nan, index=celltypes_list, columns=celltypes_list)
            else:
                # Extract the cell type proportions for present cell types
                proportions_df = adata.obs[present_celltypes_in_sample]

                # Calculate pairwise cosine similarity between cell types (columns)
                similarity_values = cosine_similarity(proportions_df.T)

                # Create a DataFrame with proper labels
                sample_coloc_df = pd.DataFrame(similarity_values, index=present_celltypes_in_sample, columns=present_celltypes_in_sample)

                # Reindex to ensure all celltypes_list are present, filling with NaN
                sample_coloc_df_reindexed = sample_coloc_df.reindex(index=celltypes_list, columns=celltypes_list)

            all_sample_coloc_matrices.append(sample_coloc_df_reindexed)
            logging.info(f"Calculated colocalization matrix for {sample_name}")

        except Exception as e:
            logging.error(f"Error processing sample {sample_name}: {e}")
            nan_matrix = pd.DataFrame(np.nan, index=celltypes_list, columns=celltypes_list)
            all_sample_coloc_matrices.append(nan_matrix)
        finally:
            gc.collect()

    logging.info("Finished processing all samples.")

    # --- Aggregate Colocalization Scores ---
    if not all_sample_coloc_matrices:
        logging.warning("No colocalization matrices were generated. Cannot create a mean heatmap.")
        mean_coloc_matrix = pd.DataFrame(np.nan, index=celltypes_list, columns=celltypes_list)
    else:
        logging.info(f"Aggregating {len(all_sample_coloc_matrices)} colocalization matrices...")

        valid_matrices = [m for m in all_sample_coloc_matrices if not m.isnull().all().all()]

        if not valid_matrices:
            logging.warning("All generated colocalization matrices are empty or NaN. Cannot compute mean.")
            mean_coloc_matrix = pd.DataFrame(np.nan, index=celltypes_list, columns=celltypes_list)
        else:
            stacked_matrices = np.array([df.to_numpy() for df in valid_matrices])
            mean_coloc_values = np.nanmean(stacked_matrices, axis=0)
            mean_coloc_matrix = pd.DataFrame(mean_coloc_values, index=celltypes_list, columns=celltypes_list)
            logging.info("Successfully aggregated colocalization scores.")

    return mean_coloc_matrix


def plot_colocalization_heatmap(mean_coloc_matrix, title, filename):
    """Generate and save colocalization heatmap."""
    logging.info(f"Generating {title}...")
    plt.figure(figsize=(12, 10))
    try:
        # Replace underscores with spaces in axis labels for better readability
        display_matrix = mean_coloc_matrix.copy()
        display_matrix.index = display_matrix.index.str.replace('_', ' ')
        display_matrix.columns = display_matrix.columns.str.replace('_', ' ')

        # Create a mask for the upper triangle to avoid redundant display
        mask = np.triu(np.ones_like(display_matrix, dtype=bool), k=1)

        sns.heatmap(display_matrix, mask=mask, annot=True, cmap="viridis", fmt=".2f", vmin=0, vmax=1,
                    linewidths=.5, cbar_kws={'label': 'Mean Cosine Similarity'})
        plt.title(title, fontsize=16)
        plt.xticks(rotation=45, ha='right', fontsize=10)
        plt.yticks(rotation=0, fontsize=10)
        plt.tight_layout()

        output_plot_path = COLOC_DIR / filename
        plt.savefig(output_plot_path, dpi=300)
        logging.info(f"Colocalization heatmap saved to {output_plot_path}")
    except Exception as e:
        logging.error(f"Error generating or saving heatmap: {e}")
    finally:
        plt.close()


# ============================================================================
# ORIGINAL ANALYSIS
# ============================================================================
logging.info("Running original cell type colocalization analysis...")
original_coloc_matrix = calculate_colocalization_matrix(
    biopsy_adatas, cell_profiles, standardized_celltypes, "original cell types"
)

plot_colocalization_heatmap(
    original_coloc_matrix,
    'Mean Cell Type Colocalization Across Biopsy Samples',
    'mean_colocalization_heatmap_original.png'
)

# ============================================================================
# COMBINED MACROPHAGE ANALYSIS
# ============================================================================
logging.info("Starting combined macrophage analysis...")

all_sample_coloc_matrices_combined = []

for sample_name, adata in biopsy_adatas.items():
    # Skip specific sample types if needed
    if 'TNBC' in sample_name or 'NN165' in sample_name:
        logging.info(f"Skipping sample: {sample_name}")
        continue

    logging.info(f"Processing sample with combined macrophages: {sample_name}")

    try:
        # Standardize adata.obs labels
        adata, name_mapping = standardize_adata(adata, cell_profiles)

        # Create a modified observation dataframe with combined macrophages
        adata_obs_combined = adata.obs.copy()

        # Combine the two macrophage types into "Immune Stimulating Macrophages"
        inflammatory_col = 'Inflammatory_Macrophages_CD14plusHLA_minusDRplus'
        cd11c_col = 'T_Cell–Interacting_Macrophages_CD11cplus'
        combined_col = 'Immune_Stimulating_Macrophages'

        if inflammatory_col in adata_obs_combined.columns and cd11c_col in adata_obs_combined.columns:
            adata_obs_combined[combined_col] = adata_obs_combined[[inflammatory_col, cd11c_col]].sum(axis=1)
            adata_obs_combined = adata_obs_combined.drop(columns=[inflammatory_col, cd11c_col])
            logging.info(f"Combined {inflammatory_col} and {cd11c_col} into {combined_col}")
        elif inflammatory_col in adata_obs_combined.columns:
            adata_obs_combined[combined_col] = adata_obs_combined[inflammatory_col]
            adata_obs_combined = adata_obs_combined.drop(columns=[inflammatory_col])
        elif cd11c_col in adata_obs_combined.columns:
            adata_obs_combined[combined_col] = adata_obs_combined[cd11c_col]
            adata_obs_combined = adata_obs_combined.drop(columns=[cd11c_col])
        else:
            adata_obs_combined[combined_col] = 0.0

        # Define combined cell types list
        combined_celltypes = [
            'Cancer_Cells',
            'Immunosuppressive_Macrophages_CD163plus',
            'Immune_Stimulating_Macrophages',
            'CD4_T_Cells',
            'CD8_T_Cells',
            'B_Cells',
            'Endothelial_Cells',
            'Fibroblasts'
        ]

        present_celltypes_in_sample = [ct for ct in combined_celltypes if ct in adata_obs_combined.columns]

        if len(present_celltypes_in_sample) < 2:
            logging.warning(f"Sample {sample_name} has fewer than 2 combined cell types with proportion data. Skipping colocalization calculation for this sample.")
            sample_coloc_df_reindexed = pd.DataFrame(np.nan, index=combined_celltypes, columns=combined_celltypes)
        else:
            proportions_df = adata_obs_combined[present_celltypes_in_sample]
            similarity_values = cosine_similarity(proportions_df.T)
            sample_coloc_df = pd.DataFrame(similarity_values, index=present_celltypes_in_sample, columns=present_celltypes_in_sample)
            sample_coloc_df_reindexed = sample_coloc_df.reindex(index=combined_celltypes, columns=combined_celltypes)

        all_sample_coloc_matrices_combined.append(sample_coloc_df_reindexed)
        logging.info(f"Calculated combined colocalization matrix for {sample_name}")

    except Exception as e:
        logging.error(f"Error processing sample {sample_name} with combined macrophages: {e}")
        nan_matrix = pd.DataFrame(np.nan, index=combined_celltypes, columns=combined_celltypes)
        all_sample_coloc_matrices_combined.append(nan_matrix)
    finally:
        gc.collect()

# --- Aggregate Combined Colocalization Scores ---
if not all_sample_coloc_matrices_combined:
    logging.warning("No combined colocalization matrices were generated. Cannot create a mean heatmap.")
    mean_coloc_matrix_combined = pd.DataFrame(np.nan, index=combined_celltypes, columns=combined_celltypes)
else:
    logging.info(f"Aggregating {len(all_sample_coloc_matrices_combined)} combined colocalization matrices...")

    valid_matrices_combined = [m for m in all_sample_coloc_matrices_combined if not m.isnull().all().all()]

    if not valid_matrices_combined:
        logging.warning("All generated combined colocalization matrices are empty or NaN. Cannot compute mean.")
        mean_coloc_matrix_combined = pd.DataFrame(np.nan, index=combined_celltypes, columns=combined_celltypes)
    else:
        stacked_matrices_combined = np.array([df.to_numpy() for df in valid_matrices_combined])
        mean_coloc_values_combined = np.nanmean(stacked_matrices_combined, axis=0)
        mean_coloc_matrix_combined = pd.DataFrame(mean_coloc_values_combined, index=combined_celltypes, columns=combined_celltypes)
        logging.info("Successfully aggregated combined colocalization scores.")

# Generate combined heatmap
plot_colocalization_heatmap(
    mean_coloc_matrix_combined,
    'Mean Cell Type Colocalization Across Biopsy Samples',
    'mean_colocalization_heatmap_combined_macrophages.png'
)

logging.info("Colocalization analysis complete!")
