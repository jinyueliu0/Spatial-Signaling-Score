# Spot assignment
Script to run spot assignment
# Prerequisites
## System requirements:
A computer that can run Python, with at least 16 GB of RAM. No non-standard hardware is required.

## Software requirements:
This software has been tested on the following versions of software packages:
1. Python 3.6.5
2. numpy: 1.19.1
3. pandas: 1.0.3
4. matplotlib: 3.3.2
5. seaborn: 0.10.0
6. scikit-image: 0.16.2
7. scikit-learn: 0.22.1
8. scipy: 1.5.2
9. opencv-python: 4.4.0.44
10. h5py: 2.10.0
11. PIL： 8.0.1
12. tiffile: 2020.6.3

## Demo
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
   - Count the cell area using Euclidean Distance transform (EDT)
6. **spot_assignment_flowchart.png**
   - Schematic of Spot assigment using binary search method
   - ![Spot assigment schematic](https://github.com/jinyueliu0/brnorg_manuscript/blob/main/Spot%20assigment/spot_assignment_flowchart.png)
7. **spot_assignment_flowchart_EDT.png**
   - Schematic of Spot assigment using EDT
   - ![Spot assigment schematic](https://github.com/jinyueliu0/brnorg_manuscript/blob/main/Spot%20assigment/spot_assignment_flowchart_EDT.png)


# Citations


# Authors
