# Spatial Signaling Score (S<sup>3</sup>)
Script to calculate S<sup>3</sup> and differential S<sup>3</sup>

**Spatial Signaling Score (S<sup>3</sup>)**: Metric to evaluate the spatial enrichment of ligand-receptor interactions across cell type pairs using imputed gene expression values

## Software requirements:
### python 
This software has been tested on the following versions of software packages:
1. Python 3.6.5
2. numpy: 1.19.1
3. pandas: 1.0.3
4. matplotlib: 3.3.2
5. scikit-image: 0.16.2
6. PIL： 8.0.1
7. opencv-python: 4.4.0.44
 
### R
1. patchwork: 1.1.1
2. Rmisc: 1.5
3. reticulate: 1.22
4. data.table: 1.14.2
5. readxl: 1.3.1
6. reshape2: 1.4.4
7. pheatmap: 1.0.12
8. Seurat: 4.0.2

## Demo
## 1. Cell-cell contact graph
Run **create_spatial_network_for_touched_cells.py**

## 2. Differential spatial signaling score
Run **Spatialsignalingscore_main.R** step by step.

## Functions introduction
1. **AnalysisSpatialNetworks.R** 
    - Load cell-cell contact graph
    - Calculate proportion of interacting receiver cells per celltype pair
2. **CalculateSpatialSignalingScore.R**
    - calculate spatial signaling score for each dataset
3.  **FindDifferentialSpatialSignalingScore.R**
    - Measure case-control difference for spatial signaling score
    - Assess significance in normalized mean difference for case and control using Two-tailed Welch’s T-test
    - For each cell type pair, p-values from all ligand-receptor interactions were used as input to fdrtool to re-estimate p-values
4.  **Dotplot.R**
    - Visualize differential spatial signaling score using Dotplot
5. **LoadAllMetrics.R**
    - Load the scaled spatial signaling score per celltype pair per ligand-receptor for all dataset
    - Calculate the mean scaled spatial signaling score per celltype pair per ligand-receptor within diagnosis
