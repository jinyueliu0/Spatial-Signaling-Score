# Spatial Signaling Score (S<sup>3</sup>)
Script to calculate S<sup>3</sup> and differential S<sup>3</sup>

**Spatial Signaling Score (S<sup>3</sup>)**: Metric to evaluate the spatial enrichment of ligand-receptor interactions across cell identity pairs using imputed gene expression values

**Differential S<sup>3</sup>**: Metric to evaluate the difference in S<sup>3</sup> between case and control for each cell identity pair for each ligand-receptor pair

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
    - calculate S<sup>3</sup> for each dataset
3.  **FindDifferentialSpatialSignalingScore.R**
    - Calculate differential S<sup>3</sup>
    - Assess significance in differential S<sup>3</sup> using Wilcoxon test
    - For each cell type pair, p-values from all ligand-receptor interactions were used as input to fdrtool for p-value adjustment
4.  **VisualizeS3Dotplot.R**
    - Visualize differential S<sup>3</sup> using Dotplot
5. **LoadAllMetrics.R**
    - Load the scaled S<sup>3</sup> per cell identity pair per ligand-receptor pair for all datasets
    - Calculate the mean scaled S<sup>3</sup> per cell identity pair per ligand-receptor pair within diagnosis
