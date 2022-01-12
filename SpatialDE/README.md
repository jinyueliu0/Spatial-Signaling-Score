# SpatialDE
Script to run SpatialDE and AEH and plot results
# Prerequisites
## System requirements:
A computer that can run Python, with at least 16 GB of RAM. No non-standard hardware is required.

## Software requirements:
This software has been tested on the following versions of software packages:
1. Python 3.7.1
2. numpy: 1.21.0
3. pandas: 1.2.5
4. matplotlib: 3.3.2
5. SpatialDE: 1.1.3
6. scikit-image: 0.14.1
7. scikit-learn: 0.20.1
8. scipy: 1.1.0
9. opencv-python: 4.4.0.44
10. json: 2.0.9
11. mpmath: 1.1.0
12. seaborn: 0.9.0

## This repo contains:
1. **SpatialDE_AEH_pipline.ipynb** 
   - Main pipeline notebook.
   - Run step by step to implement spatialDE and AEH
2. Functions: **base.py, utils.py, plot_utils.py** 
   - Utils scripts for running spatialDE and plotting.
3. Results: **membership_XX_14groups.txt** 
   - Sample cluster membership txt file generated from AEH.
4. **getcoords.ijm** 
   - Macro script for extracting coordinates of ROI from Template Maching Folder result in ImageJ.
5. **TemplateMatching.ipynb** 
   - Ytility notebook for Template Matching. 
### inside input/
1. **coords_smfish_merged_B4_XX.hdf5** 
   - Raw input files of merfish data.
2. **B4_spaDE_Author_XX.csv** 
   - Saved SpatialDE results in csv on 150 X 150 pixel binned gene counts of merfish data.
