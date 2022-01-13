#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jun 24 11:25:04 2020

@author: linl

In this script, we tile the image into 3x3 tiled images, 

Input: Image of segmentation mask

Output: 3x3 tiled images of segmentation mask
        tiling coordinates
"""

import tifffile
from PIL import Image
import os
import pandas as pd
from skimage import io

Image.MAX_IMAGE_PIXELS = 3689461405

if __name__ == "__main__":
    #%% load input data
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
        # get all files name in this folder
        files_name = os.listdir(file_path)
        
        # get the file name of segmentation mask, as our segmentation mask name ends with "55.tif"
        seg_file_name = []
        for file in files_name:
            if file.endswith('55.tif'):
                seg_file_name = file_path + '/' + file
                break
        if not seg_file_name:
            print("There is not segmentation mask in this folder")
            continue
        
        # read segmenation mask
        try:
            seg_file = io.imread(seg_file_name)
        except Exception as e:
            print('Error:',e)
            print('If error is integer overflow in ysize, please update Pillow: python3 -m pip install --upgrade Pillow')
            continue
        
    #%% tiling image and saving
        # creat the directory to save the tiled image of segmentation mask
        frame_path =  file_path +'/frame_tifffiles/'
        if not os.path.exists(frame_path):
            os.makedirs(frame_path)
        fname_const = 'frame_'
        
        # width and height are 1/3 of original size
        print(seg_file.shape)
        width = seg_file.shape[1]//3
        height = seg_file.shape[0]//3
        
        # generate the tileing coordinates and save 
        tiling_coordinates = pd.DataFrame({
                'Tile Row':[1,1,1,2,2,2,3,3,3],
                'Tile Col':[1,2,3,1,2,3,1,2,3],
                'xstart':[0,width,width*2,0,width,width*2,0,width,width*2],
                'ystart':[0,0,0,height,height,height,height*2,height*2,height*2],
                'xend':[width,width*2,seg_file.shape[1],width,width*2,seg_file.shape[1],width,width*2,seg_file.shape[1]],
                'yend':[height,height,height,height*2,height*2,height*2,seg_file.shape[0],seg_file.shape[0],seg_file.shape[0]]})
        tiling_coordinates.to_csv(frame_path+'tiling_coordinates.txt',sep='\t',index =False)
        
        # crop each tiles and save tiled image
        for i in range(3):
            for j in range(3):
                num = j+3*i
                frame2top = tiling_coordinates['ystart'][num]
                frame2left = tiling_coordinates['xstart'][num]
                frame2h = tiling_coordinates['yend'][num] - tiling_coordinates['ystart'][num]
                frame2w = tiling_coordinates['xend'][num] - tiling_coordinates['xstart'][num]
                frame = seg_file[frame2top:(frame2top+frame2h), frame2left:(frame2left+frame2w)]
                tifffile.imsave( frame_path+'frame1_{}{}.tif'.format(i+1,j+1), frame)
