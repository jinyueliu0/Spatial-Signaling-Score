# -*- coding: utf-8 -*-
"""
Created on Tue Oct 12 11:48:19 2021

@author: linli
"""

from PIL import Image
import os
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import cv2
import copy
import time
from skimage import io

Image.MAX_IMAGE_PIXELS = 3689461405
start = time.time()

root_path = os.getcwd()
lib = 'B4'
dir_path = os.path.dirname(root_path) + '/final_output_nov20/' + lib #+ '/ready'

dir_files = os.listdir(dir_path) 
#print(dir_files)
#quit( )
for file_path in dir_files[4:5]:
    print(file_path)
    start = time.time()
    if file_path =='ready':
        continue
    if os.path.isdir(dir_path+'/'+file_path):

        coord_path = dir_path + '/'+ file_path
        frame_path = dir_path + '/'+ file_path +'/frame_tifffiles/'
        result_path = os.path.dirname(root_path) + '/spot_assignment_filtered/' + lib +'/'+file_path + '/'

        cell_loc = pd.read_csv(result_path+'centres_bud_alltiles.csv',delimiter=',')
        seg_file_dilation = io.imread(result_path+'labels_sofar.tiff')
        
        cell_id = cell_loc['Cell Label']
        
        # create a mask to crop each cell
        mask_one = np.zeros((300,300)).astype(np.uint8)
        
        networks_all = pd.DataFrame(columns=['from','to','sdimx_begin','sdimy_begin','sdimx_end','sdimy_end'])
        
        #expand the image 150 wider for all direction
        width = seg_file_dilation.shape[1]
        height = seg_file_dilation.shape[0]
        patches = np.zeros((150,width))
        seg_file_dilation = np.concatenate((patches,seg_file_dilation,patches),axis=0)
        patches = np.zeros((150*2+height,150))
        seg_file_dilation = np.concatenate((patches,seg_file_dilation,patches),axis=1)
        mask_select = np.zeros(seg_file_dilation.shape).astype(np.uint8)
        kernel_size = 3
        kernel_mask = cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(kernel_size,kernel_size))
        for one_cell in cell_id:
            one_cell = int(one_cell)
            x = int(cell_loc[cell_loc['Cell Label'] == one_cell]['X'])
            y = int(cell_loc[cell_loc['Cell Label'] == one_cell]['Y'])

            mask_all = copy.deepcopy(seg_file_dilation[y:y+300,x:x+300])
            index = np.where(seg_file_dilation[y:y+300,x:x+300] == one_cell)             
            mask_one[index] = 1
            mask_dilation = cv2.dilate(mask_one,kernel_mask,1)
            mask_dilation = mask_dilation-mask_one
            mask_all = mask_dilation*mask_all
            touched_cell = np.unique(mask_all)[1:].astype(int)
            num = len(touched_cell)
            if num>=1:
                to_cells = cell_loc[cell_loc['Cell Label'].isin(touched_cell)]
                networks_one = pd.DataFrame(data={'from':one_cell,'to':to_cells['Cell Label'],\
                                                  'sdimx_begin':x,'sdimy_begin':y,\
                                                  'sdimx_end':to_cells['X'],'sdimy_end':to_cells['Y']})
                networks_all = networks_all.merge(networks_one,how='outer')
    
            del mask_all,mask_dilation,touched_cell
            mask_one *= 0
            
        networks_all.to_csv(result_path+'touched_cell_networks_new.csv',index=False)
            
            
