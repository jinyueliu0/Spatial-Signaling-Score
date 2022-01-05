# Spot assignment
Script to run spot assignment
 
1. **segment_unsegmented_cell.py**
   - Create unsegmented mask for failed segmented cells
2. **filtering_spots_in_unsegmented_mask.py**
   - Filtering spots located in unsegmented mask
3. **tiling_segmentation_mask.py**
   - Tiling segmentation mask into 3x3 tiled images
4. **spot_assignment_main.py**
   - Main pipeline for spot assignment: assign spots into cells
   - Functions:
     - **processTiles_test.py**
     - **functions_create_GC.py**
5. **EDT_computeCellArea.py**
   - Count the cell area

