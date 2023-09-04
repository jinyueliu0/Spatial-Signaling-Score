This github contains analysis pipelines for multiplexed RNA imaging data from brain organoid tissue sections.

## 1. Spot assignment
1. The pipeline to assignment RNA spots into cells using binary search algorithm
2. EDT(Euclidean distance transfrom) was used to dilate each segmented nucleus by 2.2um to obtain cell mask

## 2. Spatial signaling score
The pipeline of creating cell-cell contact graph and calculating spatial signaling score, differential spatial signalinf score
