# Spatial signaling score
metric to evaluate the spatial enrichment of ligand-receptor interactions across cell type pairs using imputed gene expression values

## 1. Cell-cell contact graph
Run "create_spatial_network_for_touched_cells.py"  

## 2. Spatial signaling score
Details of how to load data and call functions in "Spatialsignalingscore_main.R".

Run "Spatialsignalingscore_main.R" step by step.

## functions
1. "AnalysisSpatialNetworks.R" 
    - Load cell-cell contact graph
    - Calculate proportion of interacting receiver cells per celltype pair
2. "CalculateSpatialSignalingScore.R"
    - calculate spatial signaling score
3.  "FindDifferentialSpatialSignalingScore.R"
    - Measure case-control difference for spatial signaling score
    - Two-tailed Welch’s T-test Assess significance in normalized mean difference for case and control
    - For each cell type pair, p-values from all ligand-receptor interactions were used as input to fdrtool to re-estimate p-values
4.  "ttestDotplot.R"
    - Visualize differential spatial signaling score using Dotplot
