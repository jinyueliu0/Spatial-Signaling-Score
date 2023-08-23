#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Sep 10 16:47:02 2021

@author: linli
"""

import tifffile
from PIL import Image
import os
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import cv2
import copy
import time
from skimage import io
import h5py

Image.MAX_IMAGE_PIXELS = 3689461405
root_path = os.getcwd()
lib = 'panel1'
dir_path = os.path.dirname(root_path) + lib
dir_files = os.listdir(dir_path) 

for file_path in dir_files:
    print(file_path)
    start = time.time()
    if os.path.isdir(dir_path+'/'+file_path):
        # specify the directory
        coord_path = dir_path + '/'+ file_path
        frame_path = dir_path + '/'+ file_path +'/frame_tifffiles/'
        result_path = os.path.dirname(root_path) + '/unseg_cell_mask/' + lib +'/'+file_path + '/'
        if not os.path.exists(result_path):
            print(result_path)
            os.makedirs(result_path)

        #load dapi image
        try:
            dapi = plt.imread(coord_path+'/Stitched_dapi.tiff')
        except:
            dapi = plt.imread(coord_path+'/Stitched_dapi.tif')
            
        # generate the mask from non-segmented regions
        # Binarize mask of Dapi signal
        dapi_mask = np.ones(dapi.shape)
        dapi_mask[np.where(dapi<=10000)] = 0
        plt.imsave(result_path+'dapi_mask.png',dapi_mask)

        # load segmented nuclei mask
        files_name = os.listdir(coord_path)
        spotsdatafile = [] 
        for file in files_name:
            if file.endswith('0.55.tif'):# and file.startswith('coords'):
                spotsdatafile = coord_path + '/' + file
                break
        if not spotsdatafile:
            print("There is not coordinates file in this folder")
            continue
        seg_mask = io.imread(spotsdatafile)

        # Binarize mask of segmented nuclei
        seg_mask[np.where(seg_mask!=0)] = 1
        
        # Generate binarized mask of non-segmented region
        unseg_cells_mask = dapi_mask-seg_mask
        unseg_cells_mask[np.where(unseg_cells_mask==-1)] = 0
        cv2.imwrite(result_path+'unseg_cell_mask.png',unseg_cells_mask)

        # Dilation
        kernel_size = 30
        kernel_mask = cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(kernel_size,kernel_size))
        mask_erosion = cv2.erode(unseg_cells_mask,kernel_mask,1)
        cv2.imwrite(result_path+'unseg_cell_mask_erode_{}.png'.format(kernel_size), mask_erosion)
        kernel_size = 20
        kernel_mask = cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(kernel_size,kernel_size))
        mask_dilation = cv2.dilate(mask_erosion,kernel_mask,1)
        cv2.imwrite(result_path+'unseg_cell_mask_dilate_{}.png'.format(kernel_size), mask_dilation)




