# Data Directory

This directory should contain the Visium spatial transcriptomics data.

## For Code Ocean

On Code Ocean, data is automatically mounted at `/data`. The scripts will detect this and use the mounted data.

## For Local Execution

Download data from GEO and place here:

### Expected Directory Structure

```
data/
├── HCC22-088-P1-S1/
│   └── outs/
│       ├── filtered_feature_bc_matrix.h5
│       └── spatial/
│           ├── tissue_positions_list.csv
│           └── scalefactors_json.json
├── HCC22-088-P1-S2/
│   └── outs/
│       └── ...
├── HCC22-088-P2-S1/
│   └── outs/
│       └── ...
... (additional samples)
```

### Sample List

**Biopsy Samples (S1):**
- HCC22-088-P1-S1
- HCC22-088-P2-S1
- HCC22-088-P3-S1_A
- HCC22-088-P4-S1
- HCC22-088-P5-S1
- HCC22-088-P6-S1

**Surgical Samples (S2):**
- HCC22-088-P1-S2
- HCC22-088-P2-S2
- HCC22-088-P3-S2
- HCC22-088-P4-S2_1i_rep
- HCC22-088-P5-S2_F_rep
- HCC22-088-P6-S2_D

### Download from GEO

GEO Accession: GSExxxxxx (to be added upon publication)

```bash
# Example download commands (update with actual accession)
wget ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSEnnn/GSExxxxxx/suppl/GSExxxxxx_RAW.tar
tar -xvf GSExxxxxx_RAW.tar
```
