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
1. **Generate_mask_non-segmented.py**
   - Create mask from non-segmented regions of each DAPI image.
2. **Filter_spots.py**
   - Filter out spots located in non-segmented regions.
3. **EDT_spot_assignment_main.py**
   - Main script: assign RNA spots to segmented cells by EDT (Euclidean Distance transform).
4. **EDT_computeCellArea.py**
   - Count the cell area using EDT.
5. **spot_assignment_flowchart_EDT.png**
   - Schematic of spot assigment using EDT
   - ![Spot assigment schematic](https://github.com/jinyueliu0/brnorg_manuscript/blob/main/Spot%20assigment/spot_assignment_flowchart_EDT.png)


# Authors
