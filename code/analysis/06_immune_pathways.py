"""
06_immune_pathways.py - Immune pathway enrichment analysis

This script performs pathway enrichment analysis for macrophage cell types,
focusing on IL and TGF signaling pathways.

Outputs:
    - results/figures/immune_pathways/enrichment/: Enrichment bar plots
    - results/figures/immune_pathways/prerank/: GSEA prerank plots
    - results/figures/immune_pathways/dotplots/: Summary dot plots
    - results/figures/immune_pathways/*.pkl: Results data
    - results/figures/immune_pathways/analysis_summary.csv: Summary table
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
import gseapy as gp
import seaborn as sns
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

# Immune pathways output directories
PATHWAYS_DIR = FIGURES_DIR / "immune_pathways"
ENRICHMENT_DIR = PATHWAYS_DIR / "enrichment"
PRERANK_DIR = PATHWAYS_DIR / "prerank"
DOTPLOTS_DIR = PATHWAYS_DIR / "dotplots"

# Create directories
LOGS_DIR.mkdir(parents=True, exist_ok=True)
PATHWAYS_DIR.mkdir(parents=True, exist_ok=True)
ENRICHMENT_DIR.mkdir(parents=True, exist_ok=True)
PRERANK_DIR.mkdir(parents=True, exist_ok=True)
DOTPLOTS_DIR.mkdir(parents=True, exist_ok=True)

# ============================================================================
# LOGGING SETUP
# ============================================================================
logging.basicConfig(
    level=logging.DEBUG,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler(LOGS_DIR / '06_immune_pathways.log'),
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

logging.info("Starting immune pathways analysis script")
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
# Define gene sets for pathway analysis
gene_sets = ['MSigDB_Hallmark_2020', 'KEGG_2021_Human', 'Reactome_2022']

# Macrophage-related keywords to identify relevant cell types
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

    # Check obsm keys
    if hasattr(adata, 'obsm') and adata.obsm:
        for obsm_key in adata.obsm.keys():
            if any(keyword in obsm_key for keyword in macrophage_keywords):
                macrophage_layers.append(obsm_key)

    return macrophage_layers


def filter_il_tgf_pathways(results_df):
    """Filter pathways containing IL or TGF in the name"""
    if results_df is None or results_df.empty:
        return results_df

    # Create boolean mask for pathways containing IL or TGF
    tgf_mask = results_df['Term'].str.contains('TGF', case=False, na=False)
    interleukin_mask = results_df['Term'].str.contains('interleukin', case=False, na=False)

    combined_mask = tgf_mask | interleukin_mask

    filtered_df = results_df[combined_mask].copy()

    logging.info(f"Found {len(filtered_df)} pathways containing IL/TGF/interleukin terms out of {len(results_df)} total pathways")

    return filtered_df


def run_enrichment_analysis(gene_list, gene_set, sample_name, celltype, direction='up'):
    """Run enrichment analysis and create plots"""
    if len(gene_list) < 10:
        logging.warning(f"Too few genes ({len(gene_list)}) for enrichment analysis in {sample_name} {celltype}")
        return None

    try:
        # Run enrichment analysis
        enr = gp.enrichr(gene_list=gene_list,
                        gene_sets=gene_set,
                        organism='Human',
                        outdir=None,  # Don't save intermediate files
                        cutoff=0.05)

        if enr.results.empty:
            logging.warning(f"No significant pathways found for {sample_name} {celltype} {gene_set}")
            return None

        # Filter for IL/TGF pathways
        filtered_results = filter_il_tgf_pathways(enr.results)

        if filtered_results.empty:
            logging.info(f"No IL/TGF pathways found for {sample_name} {celltype} {gene_set}")
            return None

        # Create enrichment barplot
        if len(filtered_results) > 0:
            fig, ax = plt.subplots(figsize=(10, 6))

            # Select top 10 pathways by significance
            top_pathways = filtered_results.head(10)

            # Create barplot
            y_pos = np.arange(len(top_pathways))
            bars = ax.barh(y_pos, -np.log10(top_pathways['Adjusted P-value']),
                          color='steelblue', alpha=0.7)

            ax.set_yticks(y_pos)
            ax.set_yticklabels([term[:50] + '...' if len(term) > 50 else term
                               for term in top_pathways['Term']], fontsize=8)
            ax.set_xlabel('-log10(Adjusted P-value)')
            ax.set_title(f'{sample_name} {celltype}\n{gene_set} IL/TGF Pathways ({direction}regulated)')

            # Add significance line
            ax.axvline(-np.log10(0.05), color='red', linestyle='--', alpha=0.7)

            plt.tight_layout()

            # Save plot
            output_path = ENRICHMENT_DIR / f"{sample_name}_{celltype}_{gene_set}_{direction}_enrichment.png"
            plt.savefig(output_path, dpi=300, bbox_inches='tight')
            plt.close()

            logging.info(f"Saved enrichment plot: {output_path}")

        return filtered_results

    except Exception as e:
        logging.error(f"Error in enrichment analysis for {sample_name} {celltype}: {e}")
        return None


def run_prerank_analysis(gene_scores, gene_set, sample_name, celltype):
    """Run GSEA prerank analysis"""
    try:
        # Prepare ranked gene list
        ranked_genes = gene_scores.sort_values(ascending=False)

        # Run prerank analysis
        pre_res = gp.prerank(rnk=ranked_genes,
                            gene_sets=gene_set,
                            threads=4,
                            min_size=5,
                            max_size=1000,
                            permutation_num=1000,
                            outdir=None,
                            seed=42,
                            verbose=False)

        if pre_res.res2d.empty:
            logging.warning(f"No significant pathways in prerank for {sample_name} {celltype}")
            return None

        # Filter for IL/TGF pathways
        filtered_results = filter_il_tgf_pathways(pre_res.res2d)

        if filtered_results.empty:
            logging.info(f"No IL/TGF pathways in prerank for {sample_name} {celltype}")
            return None

        # Create prerank plot for top pathway using the prerank object's plot method
        if len(filtered_results) > 0:
            top_pathway = filtered_results.iloc[0]['Term']

            try:
                # Use the prerank object's plotting method
                axes = pre_res.plot(terms=[top_pathway],
                                   figsize=(10, 6),
                                   show_ranking=True)

                plt.suptitle(f'{sample_name} {celltype}\nGSEA: {top_pathway}', fontsize=12)

                # Save plot
                output_path = PRERANK_DIR / f"{sample_name}_{celltype}_{gene_set}_prerank.png"
                plt.savefig(output_path, dpi=300, bbox_inches='tight')
                plt.close()

                logging.info(f"Saved prerank plot: {output_path}")

            except Exception as plot_error:
                logging.warning(f"Could not create prerank plot for {sample_name} {celltype}: {plot_error}")

        return filtered_results

    except Exception as e:
        logging.error(f"Error in prerank analysis for {sample_name} {celltype}: {e}")
        return None


def create_pathway_dotplot(all_results, output_path):
    """Create dot plot showing pathway activity across samples"""
    if not all_results:
        logging.warning("No results to plot in dotplot")
        return

    # Combine all results
    combined_df = []
    for (sample, celltype, gene_set), results in all_results.items():
        if results is not None and not results.empty:
            df = results.copy()
            df['Sample'] = sample
            df['Celltype'] = celltype
            df['Gene_set'] = gene_set
            combined_df.append(df)

    if not combined_df:
        logging.warning("No data to combine for dotplot")
        return

    full_df = pd.concat(combined_df, ignore_index=True)

    # Check what columns are available and find p-value column
    logging.info(f"Available columns in results: {list(full_df.columns)}")

    # Determine which p-value column to use
    p_value_col = None
    possible_pval_cols = ['Adjusted P-value', 'FDR q-val', 'pval', 'qval', 'Adjusted p-value', 'adj_pval']

    for col in possible_pval_cols:
        if col in full_df.columns:
            p_value_col = col
            logging.info(f"Using p-value column: {p_value_col}")
            break

    if p_value_col is None:
        logging.error(f"No recognized p-value column found. Available columns: {list(full_df.columns)}")
        return

    # Create pivot table for dot plot
    pivot_df = full_df.pivot_table(
        index='Term',
        columns=['Sample', 'Celltype'],
        values=p_value_col,
        aggfunc='min'
    )

    # Filter for top pathways (those appearing in multiple samples)
    pathway_counts = full_df['Term'].value_counts()
    top_pathways = pathway_counts[pathway_counts >= 2].index[:15]  # Top 15 pathways

    if len(top_pathways) == 0:
        logging.warning("No recurring pathways found for dotplot")
        return

    plot_df = pivot_df.loc[top_pathways]

    # Group columns by macrophage type
    macrophage_types = ['CD163plus', 'CD14plusHLA minusDRplus', 'CD11cplus']
    macrophage_colors = ['#ff7f7f', '#7fbfff', '#7fff7f']  # Light red, blue, green

    # Sort columns to group by macrophage type
    sorted_columns = []
    macrophage_groups = {}

    for mac_type in macrophage_types:
        mac_columns = [col for col in plot_df.columns if mac_type in col[1]]
        if mac_columns:
            sorted_columns.extend(mac_columns)
            macrophage_groups[mac_type] = len(mac_columns)

    # Reorder the dataframe
    if sorted_columns:
        plot_df = plot_df[sorted_columns]

    # Create dot plot
    fig, ax = plt.subplots(figsize=(15, 10))

    # Create heatmap with dot sizes
    heatmap = sns.heatmap(-np.log10(plot_df.fillna(1)),
                         cmap='Reds',
                         cbar_kws={'label': '-log10(Adj P-value)'},
                         ax=ax,
                         linewidths=0.5,
                         linecolor='white')

    # Add colored lines before each macrophage type group
    current_pos = 0
    for i, (mac_type, num_cols) in enumerate(macrophage_groups.items()):
        if num_cols > 0:
            # Add vertical line before the group
            ax.axvline(x=current_pos - 0.02,
                      color=macrophage_colors[i],
                      linewidth=4,
                      alpha=0.8,
                      ymin=-0.05, ymax=1.02)

            # Add text label for the group
            ax.text(current_pos + num_cols/2, -0.7,
                   mac_type.replace('plus', '+').replace('minus', '-'),
                   ha='center', va='top',
                   fontsize=10, fontweight='bold',
                   color=macrophage_colors[i])

            current_pos += num_cols

    ax.set_title('IL/TGF Pathway Activity Across Samples and Macrophage Types', fontsize=14, pad=40)
    ax.set_xlabel('Sample_Celltype', fontsize=12)
    ax.set_ylabel('Pathway', fontsize=12)

    # Customize x-axis labels
    x_labels = [f"{col[0]}\n{col[1].replace('plus', '+').replace('minus', '-')}"
                for col in plot_df.columns]
    ax.set_xticklabels(x_labels, rotation=45, ha='right', fontsize=9)

    # Customize y-axis labels
    y_labels = [label[:60] + '...' if len(label) > 60 else label
                for label in plot_df.index]
    ax.set_yticklabels(y_labels, rotation=0, fontsize=9)

    plt.tight_layout()

    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    svg_path = str(output_path).replace('.png', '.svg')
    plt.savefig(svg_path, dpi=300, bbox_inches='tight')
    plt.close()

    logging.info(f"Saved pathway dotplot: {output_path}")


# ============================================================================
# MAIN ANALYSIS
# ============================================================================
logging.info("Starting pathway analysis for macrophages...")

all_enrichment_results = {}
all_prerank_results = {}

for sample_name, adata in biopsy_adatas.items():
    logging.info(f"Processing sample: {sample_name}")

    # Find macrophage layers
    macrophage_layers = find_macrophage_layers(adata)

    if not macrophage_layers:
        logging.warning(f"No macrophage layers found in {sample_name}")
        continue

    logging.info(f"Found macrophage layers: {macrophage_layers}")

    # Process each macrophage layer/celltype
    for layer in macrophage_layers:
        celltype_name = layer.replace('_genes_pass1', '').replace('_', ' ')

        logging.info(f"Analyzing {celltype_name} in {sample_name}")

        # Extract gene expression data for this celltype
        if layer in adata.layers:
            expression_data = adata.layers[layer]
        elif layer in adata.obsm:
            expression_data = adata.obsm[layer]
        else:
            continue

        # Convert to DataFrame if needed
        if hasattr(expression_data, 'toarray'):
            expression_data = expression_data.toarray()

        # Calculate mean expression per gene
        mean_expression = np.mean(expression_data, axis=0)
        gene_scores = pd.Series(mean_expression, index=adata.var_names)

        # Remove zero/negative values and sort
        gene_scores = gene_scores[gene_scores > 0].sort_values(ascending=False)

        if len(gene_scores) < 100:
            logging.warning(f"Too few expressed genes ({len(gene_scores)}) in {celltype_name}")
            continue

        # Get top upregulated genes for enrichment analysis
        top_genes = gene_scores.head(200).index.tolist()

        # Run analysis for each gene set
        for gene_set in gene_sets:
            logging.info(f"Running analysis with {gene_set}")

            # Enrichment analysis
            enr_results = run_enrichment_analysis(
                top_genes, gene_set, sample_name, celltype_name, 'up'
            )

            if enr_results is not None:
                all_enrichment_results[(sample_name, celltype_name, gene_set)] = enr_results

            # Prerank analysis
            prerank_results = run_prerank_analysis(
                gene_scores, gene_set, sample_name, celltype_name
            )

            if prerank_results is not None:
                all_prerank_results[(sample_name, celltype_name, gene_set)] = prerank_results

# ============================================================================
# CREATE SUMMARY PLOTS
# ============================================================================
logging.info("Creating summary dot plots...")

# Create enrichment dotplot
if all_enrichment_results:
    create_pathway_dotplot(
        all_enrichment_results,
        DOTPLOTS_DIR / 'enrichment_summary_dotplot.png'
    )
else:
    logging.warning("No enrichment results to plot")

# Create prerank dotplot only if there are results
if all_prerank_results:
    create_pathway_dotplot(
        all_prerank_results,
        DOTPLOTS_DIR / 'prerank_summary_dotplot.png'
    )
else:
    logging.warning("No prerank results to plot")

# ============================================================================
# SAVE RESULTS
# ============================================================================
logging.info("Saving results...")

# Save enrichment results
with open(PATHWAYS_DIR / 'enrichment_results.pkl', 'wb') as f:
    pickle.dump(all_enrichment_results, f)

# Save prerank results
with open(PATHWAYS_DIR / 'prerank_results.pkl', 'wb') as f:
    pickle.dump(all_prerank_results, f)

# Create summary report
summary_data = []
for (sample, celltype, gene_set), results in all_enrichment_results.items():
    if results is not None and not results.empty:
        summary_data.append({
            'Sample': sample,
            'Celltype': celltype,
            'Gene_set': gene_set,
            'Num_pathways': len(results),
            'Top_pathway': results.iloc[0]['Term'] if len(results) > 0 else 'None',
            'Top_pvalue': results.iloc[0]['Adjusted P-value'] if len(results) > 0 else 1.0
        })

summary_df = pd.DataFrame(summary_data)
summary_df.to_csv(PATHWAYS_DIR / 'analysis_summary.csv', index=False)

logging.info("Analysis complete!")
logging.info(f"Results saved to {PATHWAYS_DIR}")
log_memory_usage()
