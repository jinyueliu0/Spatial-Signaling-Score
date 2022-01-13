#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Feb  4 14:29:25 2020

@author: vipulsinghal

20200310
update by linli 

In this script, we count the spots assigned to cells. 

Input: 3x3 image tiles of segmentation mask
       tiling coordinates
       spots coordinates
Output: 
"""

#%% Specify critical global information
# ASSUMPTIONS FOR THIS CODE: 
# 1. The tiles are (regular) grid like. Not any other form. i.e., where are nxm tiles, arranged in a regular grid. 
# 2. Furthermore, we assume the counting of the spot coordinates and the pixels starts at 0. (in the global frame)



import os
import pandas as pd
import processTiles_test as pt

if __name__ == "__main__":
    #%% load input data and create output saving folder
    # get the root path of all datasets
    root_path = os.getcwd()
    dir_path = os.path.dirname(root_path) + '/final_output_nov20/panel1'
    # get the folder name of all datasets
    dir_files=os.listdir(dir_path) 
    
    # processing one by one in for loop
    for file_name in dir_files:
        #path of one dataset
        file_path = dir_path + '/'+ file_name
        if os.path.isdir(dir_path+'/'+file_name):
            print('File path is: ',file_path)
        else:
            print('No ',file_path)
            continue
    
        # get all name in the folder
        files_name = os.listdir(file_path)
        
        #get spots coordinates file
        spotsdatafile = []
        for file in files_name:
            if file.endswith('.hdf5') and file.startswith('coords'):
                spotsdatafile = file_path + '/' + file
                break
        if not spotsdatafile:
            print("There is not coordinates file in this folder")
            continue
        
        # align spots coordinates with segmentation mask
        # as our spots coordinates and segmentation mask aligned perfect, no need shift
        # the x and y shift of the spots coordinates with respect to the segmentation mask:
        xshift = 0 # pixels--> crop the right xshift pixels of the segmentation mask. 
        yshift = 0 # pixels--> crop  the top yshift pixels of the segmentation image
    
        # load tiling coordinates
        # tile coordinates (row, col), xstart, ystart, xend, yend
        frame_path = file_path +'/frame_tifffiles/'    
        fname_const = 'frame_'
        tileInfo = pd.read_csv(frame_path + 'tiling_coordinates.txt',delimiter='\t')
    
        # create directory to save the output
        result_path = os.path.dirname(root_path) + '/spot_assignment/panel1/'+file_name
        if not os.path.exists(result_path):
            os.makedirs(result_path)
    
        #%% alignment spot coordinate and segmentation mask
        filtered_gene_coords, tileInfo = pt.alignSegToSpots(result_path, frame_path, spotsdatafile, tileInfo, xshift, yshift)
        #run the spot assignment code.
        processed_tiles_dict, grouped_df, sum_df_ordered = pt.GCMAndCoords(result_path,frame_path, file_path, tileInfo, filtered_gene_coords)
    
