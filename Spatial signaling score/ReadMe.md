# Spatial signaling score
Script to calculate spatial signaling score and differential spatial signaling score

**Spatial signaling score**: Metric to evaluate the spatial enrichment of ligand-receptor interactions across cell type pairs using imputed gene expression values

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
4.  **ttestDotplot.R**
    - Visualize differential spatial signaling score using Dotplot
5. **LoadAllMetrics.R**
    - Load the scaled spatial signaling score per celltype pair per ligand-receptor for all dataset
    - Calculate the mean scaled spatial signaling score per celltype pair per ligand-receptor within diagnosis
