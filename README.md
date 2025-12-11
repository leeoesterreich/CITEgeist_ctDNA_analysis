# CITEgeist Analysis Pipeline - Code Ocean Module

This repository contains the analysis code for reproducing the figures in the CITEgeist spatial transcriptomics paper.

## Overview

CITEgeist performs cell type deconvolution of Visium spatial transcriptomics data using CITE-seq reference profiles. This pipeline includes:

1. **Data Loading & Deconvolution** - Load Visium data and run CITEgeist cell proportion estimation
2. **Spatial Distance Analysis** - Analyze spatial relationships between immune cells and cancer cells
3. **COMMOT Signaling Analysis** - Cell-cell communication analysis using ligand-receptor databases
4. **Colocalization Analysis** - Calculate cell type colocalization using cosine similarity
5. **Immune Secretion Analysis** - Visualize cytokine expression patterns
6. **Immune Pathway Analysis** - GSEA enrichment analysis for macrophage populations

## Directory Structure

```
CITEgeist_CodeOcean/
├── README.md                # This file
├── environment.yml          # Conda environment specification
├── run_all.sh              # Master script to run full pipeline
├── code/
│   ├── model/              # CITEgeist core model
│   │   ├── citegeist_model.py
│   │   ├── gurobi_impl.py
│   │   ├── utils.py
│   │   ├── checkpoints.py
│   │   └── analysis_functions.py
│   ├── analysis/           # Analysis scripts
│   │   ├── 01_data_loading.py
│   │   ├── 02_spatial_distance_analysis.py
│   │   ├── 03_commot_signaling.py
│   │   ├── 04_colocalization.py
│   │   ├── 05_immune_secretion.py
│   │   ├── 06_immune_pathways.py
│   │   └── utils.py
│   └── config/
│       └── cell_profiles.json
├── data/                   # Input data (user provides)
└── results/                # Output directory (created by pipeline)
    ├── figures/
    │   ├── immune_props/
    │   ├── distance_plots/
    │   ├── signaling/
    │   ├── colocalization_analysis/
    │   ├── immune_secretion/
    │   └── immune_pathways/
    ├── data/               # Intermediate data files
    └── logs/               # Execution logs
```

## Requirements

### Software Dependencies

- Python 3.10+
- Gurobi Optimizer (requires academic or commercial license)
- All Python packages specified in `environment.yml`

### Gurobi License

CITEgeist uses the Gurobi optimizer for constrained optimization. You must obtain a license:

1. **Academic License**: Free for academic use - register at https://www.gurobi.com/academia/academic-program-and-licenses/
2. **Commercial License**: Contact Gurobi for commercial licensing

Set your license file path via the `GRB_LICENSE_FILE` environment variable:
```bash
export GRB_LICENSE_FILE=/path/to/gurobi.lic
```

## Data Requirements

### Code Ocean

On Code Ocean, data is automatically mounted in the `/data` directory. No additional setup is required.

### Local Execution

For local execution, download data from GEO:

1. **GEO Accession**: GSExxxxxx (to be added upon publication)
2. Place Visium sample folders in the `data/` directory with structure:
   ```
   data/
   ├── HCC22-088-P1-S1/
   │   └── outs/
   │       ├── filtered_feature_bc_matrix.h5
   │       └── spatial/
   ├── HCC22-088-P1-S2/
   │   └── outs/
   │       ├── ...
   ```

## Installation

### Option 1: Code Ocean (Recommended)

Simply run the capsule - all dependencies are pre-configured.

### Option 2: Local Installation

```bash
# Clone the repository
git clone https://github.com/your-org/CITEgeist_CodeOcean.git
cd CITEgeist_CodeOcean

# Create conda environment
conda env create -f environment.yml
conda activate citegeist_codeocean

# Install the package in development mode
pip install -e .

# Set Gurobi license path
export GRB_LICENSE_FILE=/path/to/gurobi.lic

# Run the pipeline
./run_all.sh
```

## Running the Analysis

### Full Pipeline

Run all analysis steps in sequence:

```bash
./run_all.sh
```

### Individual Steps

Run specific analysis steps:

```bash
# Step 1: Data loading and deconvolution
python code/analysis/01_data_loading.py

# Step 2: Spatial distance analysis
python code/analysis/02_spatial_distance_analysis.py

# Step 3: COMMOT signaling
python code/analysis/03_commot_signaling.py

# Step 4: Colocalization
python code/analysis/04_colocalization.py

# Step 5: Immune secretion
python code/analysis/05_immune_secretion.py

# Step 6: Immune pathways
python code/analysis/06_immune_pathways.py
```

## Expected Outputs

After running the pipeline, outputs will be in `results/`:

| Directory | Contents |
|-----------|----------|
| `results/figures/immune_props/` | Cell type proportion visualizations |
| `results/figures/distance_plots/` | Spatial distance analysis plots |
| `results/figures/signaling/` | COMMOT signaling pathway plots |
| `results/figures/colocalization_analysis/` | Colocalization heatmaps |
| `results/figures/immune_secretion/` | Cytokine spatial plots |
| `results/figures/immune_pathways/` | Pathway enrichment plots |
| `results/data/` | Processed data files (pkl format) |
| `results/logs/` | Execution logs for debugging |

## Cell Type Profiles

The analysis uses 9 cell type profiles defined in `code/config/cell_profiles.json`:

- Cancer Cells
- Immunosuppressive Macrophages (CD163+)
- Inflammatory Macrophages (CD14+ HLA-DR+)
- T Cell-Interacting Macrophages (CD11c+)
- CD4 T Cells
- CD8 T Cells
- B Cells
- Endothelial Cells
- Fibroblasts

## Citation

If you use this code, please cite:

```
[Citation to be added upon publication]
```

## License

This code is released under the MIT License. See LICENSE file for details.

## Contact

For questions about the code or analysis, please open an issue on GitHub or contact the authors.
