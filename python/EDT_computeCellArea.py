#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Sep 28 18:23:35 2020

Nigel’ method :EDT(Euclidean distance transform)
@author: linl

In this script, we count the nuclei area and cell area,

EDT is used to expand boundary fastly and accurately

Input: segmentation mask
       dilation radius
       
Output: cell area 
        nuclei area
"""

from PIL import Image
import os
import numpy as np
import pandas as pd

import time
from skimage import io

from scipy import ndimage
from scipy.ndimage import binary_fill_holes

from skimage.measure import regionprops

#%%
def expand_image(img:np.ndarray, pad:int, dtype = bool):
    """
    add zero-padding of <pad> pixels to an image
    """
    expanded = np.zeros(np.array(img.shape) + 2 * pad, 
                        dtype = dtype)
    expanded[pad:-pad, pad:-pad] = img
    
    return expanded

#%%
def expand_boundaries(label_image:np.ndarray,
                      pad:int = 30,
                      distance_upper_limit:float = np.inf,
                      edt_on_inside:bool = False,
                      store_crops:bool = True,
                      verbose:bool = True,
                     )->tuple:
    """
    expand boundaries of cells up to <pad> distance from the borders
    pixels are assigned to closest cell if cells are close together
    """
    
    # initialize the 2 (image-sized) arrays for updating
    # --------------------------------------------------
    
    expanded_array_shape = np.array(label_image.shape) + 2 * pad

    # array storing smallest distances to any cell (to be updated as we process more cells)
    min_distance_sofar =  np.full(expanded_array_shape, 
                                  distance_upper_limit, 
                                  dtype = np.float64)

    # array storing region labels (to be updated as we process more cells)
    labels_sofar =  np.zeros(expanded_array_shape, dtype = np.uint32)

    if verbose:
        print(f"initialized minimum distance array...\n" + "-" * 40 + "\n" 
              f"shape: {min_distance_sofar.shape}, "
              f"dtype = {min_distance_sofar.dtype}\n\n"
              f"initialized labels array...\n" + "-" * 40 + "\n" 
              f"shape: {labels_sofar.shape}, "
              f"dtype = {labels_sofar.dtype}\n")

    if store_crops:
        region_dict = {}
    else:
        region_dict = None

    for region_num, region in enumerate(regionprops(label_image)):
        
        # expand the cropped region
        # -------------------------

        minr, minc, maxr, maxc = region.bbox

        maxr += 2 * pad
        maxc += 2 * pad
        
        #cell_label = int(label_image[int(region.centroid[0]),int(region.centroid[1])])
        cell_label = int(label_image[region.coords[0,0],region.coords[0,1]])
        crop = binary_fill_holes(region.image)
        expanded_crop = expand_image(crop, pad, dtype = bool)
            
        # euclidean distance transform
        # ----------------------------

        edt_crop = ndimage.distance_transform_edt(~expanded_crop)
        
        # only need to do this if there are overlaps
        if edt_on_inside:
            edt_crop -= ndimage.distance_transform_edt(expanded_crop)
            
        edt_crop[ edt_crop > pad ] = distance_upper_limit
        
        if verbose:
            print(f"___ region {region_num + 1} ___\n"
                  f"expanded shape: {expanded_crop.shape}, "
                  f"dtype = {expanded_crop.dtype}\n"
                  f"Crop region: {minr, minc, maxr, maxc}\n")
        
        # update labels and minimum distances
        # -----------------------------------
        
        min_distance_crop = min_distance_sofar[minr:maxr, minc:maxc]
        labels_crop = labels_sofar[minr:maxr, minc:maxc]
        
        update_mask = edt_crop < min_distance_crop
        
        min_distance_crop[update_mask] = edt_crop[update_mask]
        labels_crop[update_mask] = cell_label

        if store_crops:
            region_dict[region_num] = ((minr, minc, maxr, maxc), edt_crop)
        
    labels_sofar = labels_sofar[pad_amount:-pad_amount,pad_amount:-pad_amount]
    return labels_sofar#, min_distance_sofar, region_dict

#%% load the 
Image.MAX_IMAGE_PIXELS = 3689461405

if __name__ == "__main__":
    
    # get the root path of all datasets
    root_path = os.getcwd()
    dir_path = os.path.dirname(root_path) + '/final_output_nov20/B4' 
    
    # get the folder name of all datasets
    dir_files=os.listdir(dir_path) 
    for file_name in dir_files:
        start = time.time()
        #path of one dataset
        file_path = dir_path + '/'+ file_name
        if os.path.isdir(dir_path+'/'+file_name):
            print('File path is: ',file_path)
        else:
            print('No ',file_path)
            continue
    
        frame_path = file_path +'/frame_tifffiles/'
        result_path = os.path.dirname(root_path) + '/spot_assignment/B4' +'/'+file_name + '/'

        #load cell coordinates
        cell_loc = pd.read_csv(result_path+'centres_bud_alltiles.csv',delimiter=',')
        
        # align spots coordinates with segmentation mask
        # as our spots coordinates and segmentation mask aligned perfect, no need shift
        # the x and y shift of the spots coordinates with respect to the segmentation image:
        xshift = 0#alignment['xshift'][0] # pixels--> crop +xshift the right side of the segmentation image. 
        yshift = 0#alignment['yshift'][0] # pixels--> crop the top yshift pixels of the seg image
        shift = list((xshift, yshift))
        if not os.path.exists(frame_path):
            print("No such folder!")
            continue
        if not os.path.exists(result_path):
            os.mkdir(result_path)
        
        files_name = os.listdir(file_path)
        seg_file_name = []
        for file in files_name:
            if file.endswith('55.tif'):
                seg_file_name = file_path + '/' + file
                break

        if not seg_file_name:
            print("There is not segmentation file in this folder")
            continue
        try:
            seg_file = io.imread(seg_file_name)
        except Exception as e:
            print('Error:',e)
            print('If error is integer overflow in ysize, please update Pillow: python3 -m pip install --upgrade Pillow')
            continue
        
        print('shape:',seg_file.shape)
        #align the image to the location coordinates
        if xshift>0: 
            seg_file = seg_file[:, xshift:] 
        elif xshift<0:     
            seg_file = seg_file[:, :xshift]
        if yshift>0:
            seg_file = seg_file[yshift:, :]
        elif yshift<0:
            seg_file = seg_file[:yshift, :]  
        print('shape after alignment:',seg_file.shape)
        
        #TODO: dilation radius, the same as "drad" in spot assignment
        pad_amount = 22

        width = seg_file.shape[1]
        height = seg_file.shape[0]

        #%% expand bounaries    
        labels_sofar = expand_boundaries(
                    seg_file,
                    pad = pad_amount,
                    edt_on_inside = True,
                    store_crops = True,
                    verbose = False,
                )
        
        del seg_file
        #%% count the area
        width = labels_sofar.shape[1]
        height = labels_sofar.shape[0]
        patches = np.zeros((150,width))
        labels_sofar = np.concatenate((patches,labels_sofar,patches),axis=0)
        seg_file = np.concatenate((patches,seg_file,patches),axis=0)
        patches = np.zeros((150*2+height,150))
        labels_sofar = np.concatenate((patches,labels_sofar,patches),axis=1)
        seg_file = np.concatenate((patches,seg_file,patches),axis=1)
        del patches
        
        print('counting the cell area...')
        cell_size_dict = {}
        nuclei_size_dict = {}
        #done cell by cell
        for cell_label in cell_loc['Cell Label']: 
            x = int(cell_loc[cell_loc['Cell Label']==cell_label]['X'])
            y = int(cell_loc[cell_loc['Cell Label']==cell_label]['Y'])
            mask = labels_sofar[y:y+300,x:x+300]

            cell_size_dict[cell_label] = len(np.where(mask==cell_label)[0])
            mask = seg_file[y:y+300,x:x+300]
            nuclei_size_dict[cell_label] = len(np.where(mask==cell_label)[0])
        # save the cell area and nuclei area
        df = pd.DataFrame({'cell_ID':list(cell_size_dict.keys()),'cell_area':list(cell_size_dict.values())})
        df1= df.sort_index(axis=1)
        df1.to_csv(result_path+ "cell_area_EDT_{}.csv".format(pad_amount), index=False)
        
        df2 = pd.DataFrame({'cell_ID':list(nuclei_size_dict.keys()),'cell_area':list(nuclei_size_dict.values())})
        df3 = df2.sort_index(axis=1)
        df3.to_csv(result_path+ "nuclei_area.csv", index=False)

        del seg_file
        print(time.time()-start)
        
