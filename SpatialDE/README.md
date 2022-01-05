# SpatialDE
Script to run SpatialDE and AEH and ploting results
## This repo contains:
1. **SpatialDE_AEH_pipline.ipynb** 
   - Main pipeline notebook.
   - Run step by step to implemente spatialDE and AEH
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
