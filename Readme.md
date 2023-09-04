This github contains analysis pipelines for multiplexed RNA imaging data on brain organoid tissue sections.

## 1. Spot assignment
1. Assign RNA spots to cells using Euclidean distance transform
2. Dilate each segmented nucleus to obtain cell mask using Euclidean distance transform

## 2. Spatial signaling score
Create cell-cell contact graph and calculate spatial signaling score and differential spatial signaling score
