"""
02_spatial_distance_analysis.py - Spatial visualization and distance analysis

This script generates spatial plots of cell type proportions and calculates
distances between immune cell types and cancer cells.

Outputs:
    - results/figures/immune_props/: Spatial proportion plots
    - results/figures/distance_plots/: Distance analysis plots
    - results/data/distance_analysis_results.csv: Distance statistics
"""

import os
import sys
import scanpy as sc
import matplotlib.pyplot as plt
import gc
import pickle
import json
import logging
import psutil
import scipy.stats as stats
import seaborn as sns
import pandas as pd
from matplotlib import font_manager
import squidpy as sq
import numpy as np
import xlsxwriter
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

# Output directories for this script
IMMUNE_PROPS_DIR = FIGURES_DIR / "immune_props"
DISTANCE_PLOTS_DIR = FIGURES_DIR / "distance_plots"

# Create directories
LOGS_DIR.mkdir(parents=True, exist_ok=True)
IMMUNE_PROPS_DIR.mkdir(parents=True, exist_ok=True)
DISTANCE_PLOTS_DIR.mkdir(parents=True, exist_ok=True)

# ============================================================================
# LOGGING SETUP
# ============================================================================
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler(LOGS_DIR / '02_spatial_analysis.log'),
        logging.StreamHandler(sys.stderr)
    ]
)

def log_memory_usage():
    process = psutil.Process(os.getpid())
    mem = process.memory_info().rss / 1024 / 1024
    logging.info(f"Memory usage: {mem:.2f} MB")

sys.stdout.reconfigure(line_buffering=True)

logging.info("Starting spatial analysis script")
log_memory_usage()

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

celltypes_of_interest = cell_profiles.keys()
all_adata_dicts = [biopsy_adatas, surg_adatas]

# ============================================================================
# FONT CONFIGURATION
# ============================================================================
# Try to use Arial font if available, otherwise use default
try:
    # Check common Arial locations
    arial_paths = [
        '/usr/share/fonts/truetype/msttcorefonts/Arial.ttf',
        '/usr/share/fonts/TTF/Arial.ttf',
        str(ROOT_DIR / 'Arial.ttf'),
        str(DATA_DIR / 'Arial.ttf'),
    ]

    arial_found = False
    for font_path in arial_paths:
        if os.path.exists(font_path):
            font_manager.fontManager.addfont(font_path)
            plt.rcParams['font.family'] = 'Arial'
            arial_found = True
            logging.info(f"Using Arial font from {font_path}")
            break

    if not arial_found:
        logging.info("Arial font not found, using default font")
        plt.rcParams['font.family'] = 'DejaVu Sans'

except Exception as e:
    logging.warning(f"Could not set Arial font: {e}")
    plt.rcParams['font.family'] = 'DejaVu Sans'

# Set font sizes
plt.rcParams['font.size'] = 22
plt.rcParams['axes.labelsize'] = 22
plt.rcParams['axes.titlesize'] = 24
plt.rcParams['xtick.labelsize'] = 18
plt.rcParams['ytick.labelsize'] = 18
plt.rcParams['legend.fontsize'] = 16

# ============================================================================
# GENERATE SPATIAL PLOTS
# ============================================================================
logging.info("Generating spatial plots...")
log_memory_usage()

for adata_dict in all_adata_dicts:
    for sample_name, adata in adata_dict.items():
        try:
            logging.info(f"Processing spatial plot for {sample_name}")
            sc.pl.spatial(adata, color=celltypes_of_interest, vmin=0, vmax=0.6,
                         ncols=4, color_map='bwr')

            plt.savefig(IMMUNE_PROPS_DIR / f'{sample_name}_immune_cell_proportions.svg')
            plt.savefig(IMMUNE_PROPS_DIR / f'{sample_name}_immune_cell_proportions.png')
            plt.close()
            log_memory_usage()
        except Exception as e:
            logging.error(f"Error generating spatial plot for {sample_name}: {e}")
            continue

logging.info("Spatial analysis complete!")

# ============================================================================
# DISTANCE ANALYSIS
# ============================================================================
logging.info("Starting distance analysis between cell types and cancer cells")
log_memory_usage()

# Separate samples into responders and progressors
biopsy_responders = {}
surgery_responders = {}
biopsy_progressors = {}
surgery_progressors = {}

for sample_name, adata in biopsy_adatas.items():
    if "P1" in sample_name or "P4" in sample_name:
        biopsy_progressors[sample_name] = adata
    else:
        biopsy_responders[sample_name] = adata

for sample_name, adata in surg_adatas.items():
    if "P1" in sample_name or "P4" in sample_name:
        surgery_progressors[sample_name] = adata
    else:
        surgery_responders[sample_name] = adata

logging.info(f"Biopsy responders: {len(biopsy_responders)}")
logging.info(f"Surgery responders: {len(surgery_responders)}")
logging.info(f"Biopsy progressors: {len(biopsy_progressors)}")
logging.info(f"Surgery progressors: {len(surgery_progressors)}")

all_cell_types = list(cell_profiles.keys())
logging.info(f"Found {len(all_cell_types)} unique cell types from cell_profiles")

CELL_PRESENCE_CUTOFF = 0.2
logging.info(f"Using cell presence cutoff of {CELL_PRESENCE_CUTOFF}")

# Calculate distances
results = []

for group_name, adata_dict in [
    ("Biopsy Responders", biopsy_responders),
    ("Surgery Responders", surgery_responders),
    ("Biopsy Progressors", biopsy_progressors),
    ("Surgery Progressors", surgery_progressors)
]:
    logging.info(f"Processing {group_name}")

    for cell_type in all_cell_types:
        if cell_type == "Cancer Cells":
            continue

        cell_type_distances = []
        weighted_distances = {}

        for sample_name, adata in adata_dict.items():
            logging.info(f"  Processing {sample_name} for {cell_type}")

            if cell_type not in adata.obs.columns or "Cancer Cells" not in adata.obs.columns:
                logging.info(f"  {cell_type} or Cancer Cells not found in {sample_name} .obs columns, skipping")
                continue

            if not any(adata.obs["Cancer Cells"] > CELL_PRESENCE_CUTOFF):
                logging.info(f"  Not enough spots with Cancer Cells in {sample_name}, skipping")
                continue

            logging.info(f"  Found {sum(adata.obs['Cancer Cells'] > CELL_PRESENCE_CUTOFF)} spots with Cancer Cells")
            logging.info(f"  Data shape: {adata.shape}, spatial key exists: {'spatial' in adata.obsm}")

            if 'spatial' not in adata.obsm:
                logging.error(f"  No spatial coordinates found in {sample_name}, skipping")
                continue

            try:
                cancer_spots = adata.obs["Cancer Cells"] > CELL_PRESENCE_CUTOFF
                if not any(cancer_spots):
                    logging.warning(f"  No spots with sufficient cancer cells in {sample_name}, skipping")
                    continue

                adata.obs['temp_cancer_spots'] = 'No'
                adata.obs.loc[cancer_spots, 'temp_cancer_spots'] = 'Yes'

                sq.tl.var_by_distance(
                    adata=adata,
                    groups='Yes',
                    cluster_key='temp_cancer_spots',
                    spatial_key='spatial'
                )

                del adata.obs['temp_cancer_spots']

                if "design_matrix" not in adata.obsm:
                    logging.warning(f"  No design matrix generated for {sample_name}, skipping")
                    continue

                if "Yes_raw" not in adata.obsm["design_matrix"]:
                    logging.warning(f"  No 'Yes_raw' key in design matrix for {sample_name}, skipping")
                    continue

                distances = adata.obsm["design_matrix"]["Yes_raw"] * adata.obs[cell_type]
                weighted_distances[sample_name] = distances

                if len(distances) == 0:
                    logging.warning(f"  No valid distances found for {cell_type} in {sample_name}, skipping")
                    continue

                mean_distance = np.sum(distances) / np.sum(adata.obs[cell_type])
                cell_type_distances.append(mean_distance)
                logging.info(f"  Mean distance for {cell_type} to Cancer Cells in {sample_name}: {mean_distance:.4f}")

            except Exception as e:
                logging.error(f"  Error calculating distance for {cell_type} in {sample_name}: {e}")
                continue

        # Save weighted distances
        weighted_distances_df = pd.DataFrame(weighted_distances)
        safe_cell_type = cell_type.replace(' ', '_').replace('/', '_')
        weighted_distances_df.to_csv(RESULTS_DATA_DIR / f'weighted_distances_{safe_cell_type}.csv')

        if cell_type_distances:
            results.append({
                'Group': group_name,
                'Cell Type': cell_type,
                'Mean Distance': np.mean(cell_type_distances),
                'SEM': stats.sem(cell_type_distances) if len(cell_type_distances) > 1 else 0,
                'N': len(cell_type_distances)
            })
            logging.info(f"  Added results for {cell_type} in {group_name}: mean={np.mean(cell_type_distances):.4f}, n={len(cell_type_distances)}")
        else:
            logging.warning(f"  No valid distances calculated for {cell_type} in {group_name}")

# Save results
results_df = pd.DataFrame(results)
results_df.to_csv(RESULTS_DATA_DIR / 'distance_analysis_results.csv')

# ============================================================================
# GENERATE DISTANCE PLOTS
# ============================================================================
if len(results_df) == 0:
    logging.error("No distance results were calculated. Check your data and criteria.")
    plt.figure(figsize=(10, 6))
    plt.title('No Distance Results Available')
    plt.text(0.5, 0.5, 'No valid distance measurements could be calculated.\nCheck logs for details.',
             ha='center', va='center', transform=plt.gca().transAxes)
    plt.tight_layout()
    plt.savefig(DISTANCE_PLOTS_DIR / "no_results_available.svg", format='svg')
    plt.savefig(DISTANCE_PLOTS_DIR / "no_results_available.png", format='png', dpi=300)
    plt.close()
else:
    logging.info(f"Generated distance results for {len(results_df)} group-cell type combinations")

    def add_stat_bars(ax, data, y1, y2, x1, x2, h, p_value):
        """Add statistical comparison bars and stars"""
        star = ''
        if p_value < 0.001:
            star = '***'
        elif p_value < 0.01:
            star = '**'
        elif p_value < 0.05:
            star = '*'

        if star:
            bar_h = h
            ax.plot([x1, x1, x2, x2], [y1, y1 + bar_h, y1 + bar_h, y2],
                   color='black', linewidth=1)
            ax.text((x1 + x2) / 2, y1 + bar_h, star, ha='center', va='bottom')

    # Create individual cell type plots
    for cell_type in all_cell_types:
        if cell_type == "Cancer Cells":
            continue

        cell_type_data = results_df[results_df['Cell Type'] == cell_type]

        if len(cell_type_data) == 0:
            logging.info(f"No data for {cell_type}, skipping plot")
            continue

        plt.figure(figsize=(12, 8))

        order = ['Biopsy Responders', 'Surgery Responders', 'Biopsy Progressors', 'Surgery Progressors']
        order = [group for group in order if group in cell_type_data['Group'].values]

        ax = sns.barplot(
            x='Group',
            y='Mean Distance',
            data=cell_type_data,
            palette="Set2",
            capsize=0.1,
            errwidth=1.5,
            errorbar='se',
            order=order,
            width=0.6
        )

        for i, row in cell_type_data.iterrows():
            group_idx = order.index(row['Group']) if row['Group'] in order else -1
            if group_idx >= 0:
                ax.errorbar(
                    group_idx, row['Mean Distance'],
                    yerr=row['SEM'],
                    fmt='none',
                    color='black',
                    capsize=5,
                    capthick=1,
                    elinewidth=1
                )

        ax.set_ylim(0, 900)
        ax.grid(axis='y', linestyle='--', alpha=0.3)

        # Statistical comparisons for Responders
        responder_data = cell_type_data[cell_type_data['Group'].isin(['Biopsy Responders', 'Surgery Responders'])]
        if len(responder_data) == 2:
            biopsy_resp = responder_data[responder_data['Group'] == 'Biopsy Responders'].iloc[0]
            surgery_resp = responder_data[responder_data['Group'] == 'Surgery Responders'].iloc[0]

            t_stat = (biopsy_resp['Mean Distance'] - surgery_resp['Mean Distance']) / \
                    np.sqrt(biopsy_resp['SEM']**2 + surgery_resp['SEM']**2)
            p_value = 2 * (1 - stats.t.cdf(abs(t_stat), df=biopsy_resp['N'] + surgery_resp['N'] - 2))

            biopsy_resp_idx = order.index('Biopsy Responders') if 'Biopsy Responders' in order else -1
            surgery_resp_idx = order.index('Surgery Responders') if 'Surgery Responders' in order else -1

            if biopsy_resp_idx >= 0 and surgery_resp_idx >= 0:
                max_height = max(biopsy_resp['Mean Distance'], surgery_resp['Mean Distance'])
                add_stat_bars(ax, cell_type_data,
                            max_height + 2*max(biopsy_resp['SEM'], surgery_resp['SEM']),
                            max_height + 2*max(biopsy_resp['SEM'], surgery_resp['SEM']),
                            biopsy_resp_idx, surgery_resp_idx, 0.1 * 900, p_value)

        # Statistical comparisons for Progressors
        progressor_data = cell_type_data[cell_type_data['Group'].isin(['Biopsy Progressors', 'Surgery Progressors'])]
        if len(progressor_data) == 2:
            biopsy_prog = progressor_data[progressor_data['Group'] == 'Biopsy Progressors'].iloc[0]
            surgery_prog = progressor_data[progressor_data['Group'] == 'Surgery Progressors'].iloc[0]

            t_stat = (biopsy_prog['Mean Distance'] - surgery_prog['Mean Distance']) / \
                    np.sqrt(biopsy_prog['SEM']**2 + surgery_prog['SEM']**2)
            p_value = 2 * (1 - stats.t.cdf(abs(t_stat), df=biopsy_prog['N'] + surgery_prog['N'] - 2))

            biopsy_prog_idx = order.index('Biopsy Progressors') if 'Biopsy Progressors' in order else -1
            surgery_prog_idx = order.index('Surgery Progressors') if 'Surgery Progressors' in order else -1

            if biopsy_prog_idx >= 0 and surgery_prog_idx >= 0:
                max_height = max(biopsy_prog['Mean Distance'], surgery_prog['Mean Distance'])
                add_stat_bars(ax, cell_type_data,
                            max_height + 2*max(biopsy_prog['SEM'], surgery_prog['SEM']),
                            max_height + 2*max(biopsy_prog['SEM'], surgery_prog['SEM']),
                            biopsy_prog_idx, surgery_prog_idx, 0.1 * 900, p_value)

        # Add sample size annotation
        for i, group in enumerate(order):
            group_data = cell_type_data[cell_type_data['Group'] == group]
            if not group_data.empty:
                row = group_data.iloc[0]
                ax.text(
                    i,
                    row['Mean Distance'] + row['SEM'] + 0.02 * 900,
                    f"n={row['N']}",
                    ha='center',
                    va='bottom',
                    fontsize=16
                )

        plt.title(f'Distance between {cell_type} and Cancer Cells')
        plt.xlabel('Group')
        plt.ylabel('Mean Distance (um)')
        plt.xticks(rotation=45, ha='right')

        legend_text = '* p<0.05, ** p<0.01, *** p<0.001'
        plt.figtext(0.99, 0.01, legend_text, ha='right', va='bottom', fontsize=12, style='italic')

        plt.tight_layout()

        safe_cell_type = cell_type.replace(' ', '_').replace('/', '_')
        plt.savefig(DISTANCE_PLOTS_DIR / f"{safe_cell_type}_cancer_distance.svg", format='svg', bbox_inches='tight')
        plt.savefig(DISTANCE_PLOTS_DIR / f"{safe_cell_type}_cancer_distance.png", format='png', dpi=300, bbox_inches='tight')
        plt.close()

        logging.info(f"Created plot for {cell_type}")

    # Create summary plot
    if len(results_df['Cell Type'].unique()) > 1:
        plt.figure(figsize=(14, 8))
        pivot_df = results_df.pivot(index='Cell Type', columns='Group', values='Mean Distance')
        ax = pivot_df.plot(kind='bar', figsize=(14, 8), fontsize=18)
        ax.set_ylim(0, 900)

        num_groups = len(pivot_df.columns)
        width = 0.8 / num_groups

        for i, cell_type in enumerate(pivot_df.index):
            for j, group in enumerate(pivot_df.columns):
                cell_data = results_df[(results_df['Cell Type'] == cell_type) & (results_df['Group'] == group)]
                if not cell_data.empty:
                    sem = cell_data['SEM'].values[0]
                    x_pos = i - 0.4 + (j + 0.5) * width
                    ax.errorbar(x_pos, pivot_df.loc[cell_type, group], yerr=sem, fmt='none',
                               color='black', capsize=3, capthick=1)

        plt.title('Distance to Cancer Cells by Cell Type and Group')
        plt.xlabel('Cell Type')
        plt.ylabel('Mean Distance (um)')
        plt.xticks(rotation=45, ha='right')
        plt.legend(title='Group')

        legend_text = '* p<0.05, ** p<0.01, *** p<0.001'
        plt.figtext(0.99, 0.01, legend_text, ha='right', va='bottom', fontsize=12, style='italic')

        plt.tight_layout()

        plt.savefig(DISTANCE_PLOTS_DIR / "all_celltypes_cancer_distance.svg", format='svg', bbox_inches='tight')
        plt.savefig(DISTANCE_PLOTS_DIR / "all_celltypes_cancer_distance.png", format='png', dpi=300, bbox_inches='tight')
        plt.close()

# Export raw spot-level data to Excel
logging.info("Exporting raw spot-level distance data to Excel...")
excel_output_path = RESULTS_DATA_DIR / 'distance_analysis_raw_spot_data.xlsx'

with pd.ExcelWriter(excel_output_path, engine='xlsxwriter') as writer:
    exported_sheets = {}
    all_adatas = {**biopsy_adatas, **surg_adatas}

    for sample_name, adata in all_adatas.items():
        logging.info(f"  Exporting spot data for {sample_name}")

        if "design_matrix" in adata.obsm and "Yes_raw" in adata.obsm["design_matrix"]:
            df_export = adata.obs.copy()
            raw_distances = adata.obsm["design_matrix"]["Yes_raw"]
            df_export['distance_to_cancer'] = raw_distances

            for cell_type in all_cell_types:
                if cell_type in df_export.columns and cell_type != "Cancer Cells":
                    weighted_col_name = f"{cell_type.replace(' ', '_').replace('/', '_')}_weighted_dist"
                    df_export[weighted_col_name] = df_export[cell_type] * raw_distances

            safe_sheet_name = ''.join(c for c in sample_name if c.isalnum() or c in (' ', '_', '-'))
            safe_sheet_name = safe_sheet_name[:31]

            if safe_sheet_name in exported_sheets:
                exported_sheets[safe_sheet_name] += 1
                suffix = f"_{exported_sheets[safe_sheet_name]}"
                safe_sheet_name = safe_sheet_name[:31 - len(suffix)] + suffix
            else:
                exported_sheets[safe_sheet_name] = 0

            df_export.to_excel(writer, sheet_name=safe_sheet_name)
            logging.info(f"    Exported data for {sample_name} to sheet '{safe_sheet_name}'")
        else:
            logging.warning(f"  No distance data found for {sample_name}, skipping export.")

logging.info(f"Finished exporting raw spot-level data to {excel_output_path}")
logging.info("Distance analysis complete!")
log_memory_usage()
