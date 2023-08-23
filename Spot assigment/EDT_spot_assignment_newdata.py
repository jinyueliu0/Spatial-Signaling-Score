# -*- coding: utf-8 -*-
"""
Created on Mon Sep 26 17:42:37 2022

@author: linli
"""

import numpy as np
from matplotlib import pyplot as plt
import os
import time
import cv2
import h5py
import numpy.ma as ma
import scipy.ndimage as ndimage
import warnings
from PIL import Image
import pandas as pd
import copy # do a deepcopy of nested dictionaries. 
from scipy.ndimage import binary_fill_holes
from skimage.measure import label, regionprops
from skimage.color import label2rgb
import tifffile

Image.MAX_IMAGE_PIXELS = 1000000000 

#EDT function from Nigel
def expand_image(img:np.ndarray, pad:int, dtype = bool):
    """
    add zero-padding of <pad> pixels to an image
    """
    expanded = np.zeros(np.array(img.shape) + 2 * pad, 
                        dtype = dtype)
    expanded[pad:-pad, pad:-pad] = img
    
    return expanded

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
        
    cell_location = pd.DataFrame(columns=["Y","X","Cell Label"])
    index = 0
    for region_num, region in enumerate(regionprops(label_image)):
        
        # expand the cropped region
        # -------------------------

        minr, minc, maxr, maxc = region.bbox
        y0, x0 = region.centroid
        cell_location.at[index,"Y"] = y0
        cell_location.at[index,"X"] = x0
        maxr += 2 * pad
        maxc += 2 * pad
        
        #cell_label = int(label_image[int(region.centroid[0]),int(region.centroid[1])])
        cell_label = int(label_image[region.coords[0,0],region.coords[0,1]])
        cell_location.at[index,"Cell Label"] = cell_label
        index += 1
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
        
    labels_sofar = labels_sofar[pad:-pad,pad:-pad]
    return labels_sofar,cell_location, min_distance_sofar, region_dict

dir_path = '/home/ubuntu/newB4/'

dir_files=os.listdir(dir_path)
print(dir_files)
#quit()
qc_plot = False
assign_spot = True
dilation = True
cal_area = True
filter_spots_unseg_cell = True
dialated_px = 21

for file_path in dir_files[18:19]:
    dir_path2 =  dir_path+'/'+file_path
    print(file_path)
    if os.path.isdir(dir_path2):
        dir_files=os.listdir(dir_path2)
        #print(dir_files)
        #quit()
        for file_path in dir_files:
            if os.path.isdir(dir_path2+'/'+file_path):
                start_time = time.time()
                print("processing dataset ", file_path)
                print("load seg mask...")
                try:
                    seg_mask = plt.imread(dir_path2 +'/'+file_path +'/Stitched_dapi_cp_masks.tif')
                except:
                    seg_mask = plt.imread(dir_path2 +'/'+file_path +'/Stitched_dapi_5z_cp_masks.tif')
                print(f"image shape is {seg_mask.shape[0]}x{seg_mask.shape[1]}")
                x_max = 0
                y_max = 0
                spotsdatafile = dir_path2 +'/'+file_path + '/coords_smfishmerfish_merged.hdf5'
                
                gene_coords = {}
                gene_coords_out = {}
                num_genes_all = 0
                
                print("load RNA spot location...")
                with h5py.File(spotsdatafile, 'r') as f:
                    for gene in f:
                        gene_coords[gene] = f[gene][:,:]
                        x_max = max(x_max,max(gene_coords[gene][:,2]))
                        y_max = max(y_max,max(gene_coords[gene][:,1]))
                        num_genes_all += len(gene_coords[gene])
                
                print(f"x coord max is {x_max}")
                print(f"y coord max is {y_max}")
                
                seg_mask_unique = np.zeros(seg_mask.shape)
                seg_mask_unique[np.where(seg_mask!=0)] = 1
                print("load dapi...")
                try:
                    dapi  = plt.imread(dir_path2 +'/'+file_path + "/Stitched_dapi.tiff")
                except:
                    dapi  = plt.imread(dir_path2 +'/'+file_path + "/Stitched_dapi_5z.tiff")
                
                threshold = np.median(dapi[np.where(seg_mask_unique>0)])
                print("threshold for cell is ",threshold)
                if False:
                    dapi_overlap = np.zeros((dapi.shape[0],dapi.shape[1],3))
                    dapi_overlap[...,0] = dapi/np.max(dapi)/2+seg_mask_unique/2
                    dapi_overlap[...,1] = dapi/np.max(dapi)/2
                    dapi_overlap[...,2] = dapi/np.max(dapi)/2
                        
                    #plot RNA spots
                    print("plot RNA spots into dapi and seg mask...")
                    for gene in gene_coords.keys():
                        y_coords = np.array(gene_coords[gene][:,1]).astype(np.int64)
                        x_coords = np.array(gene_coords[gene][:,2]).astype(np.int64)
                        dapi_overlap[y_coords,x_coords,1] = 1
                        dapi_overlap[y_coords-1,x_coords,1] = 1
                        dapi_overlap[y_coords+1,x_coords,1] = 1
                        dapi_overlap[y_coords,x_coords-1,1] = 1
                        dapi_overlap[y_coords,x_coords+1,1] = 1
                    print("saving plot...")
                    plt.imsave(dir_path2 +'/'+file_path +'/qc_dapi_segmask_overlap.png',dapi_overlap)#[11000:12000,5000:6000])
                    del dapi_overlap
                    
                if dilation:
                    print(f"run EDT with dilation {dialated_px} pixels...")
                    # EDT to dilate the cell seg mask
                    labels_sofar,cell_location, min_distance_sofar, region_dict = expand_boundaries(
                                seg_mask,
                                pad = dialated_px,
                                edt_on_inside = True,
                                store_crops = False,
                                verbose = False,
                            )
                    #plot minimum distances
                    #----------------------
                   
                    fig, ax = plt.subplots(figsize=(min_distance_sofar.shape[1]/1000, min_distance_sofar.shape[0]/1000))
                    ax.imshow(min_distance_sofar, cmap = "viridis")
                    plt.savefig(dir_path2 +'/'+file_path+'/min_distance_sofar.png',dpi=300)
                   
                    #plot labels
                    #-----------  
                    tifffile.imsave(dir_path2 +'/'+file_path +'/labels_sofar.tiff',labels_sofar)   
                    
                    
                    #save cell_locations
                    cell_location.to_csv(dir_path2 +'/'+file_path +'/cell_location.csv')
                print(f"EDT taking {time.time()-start_time} s")   
                start_time = time.time()
                num_genes_filter = 0   
                if filter_spots_unseg_cell:
                    if os.path.isfile(dir_path2 +'/'+file_path +'/unseg_cell_mask.png'):
                       unseg_cells_mask = cv2.imread(dir_path2 +'/'+file_path +'/unseg_cell_mask.png',0)
                    else:
                        print("filter spots in unseg cell...")
                        
                        dapi_mask = np.ones(dapi.shape)
                        dapi_mask[np.where(dapi<=threshold)] = 0
                        dapi_overlap = np.zeros((dapi.shape[0],dapi.shape[1],3))
                        '''
                        dapi_overlap[...,0] = dapi/np.max(dapi)/2
                        dapi_overlap[...,1] = dapi/np.max(dapi)/2+dapi_mask/2
                        dapi_overlap[...,2] = dapi/np.max(dapi)/2
                        plt.imsave(dir_path2 +'/'+file_path +'/dapi_mask.png',dapi_overlap)
                        '''
                        unseg_cells_mask = dapi_mask - seg_mask_unique
                        unseg_cells_mask[np.where(unseg_cells_mask==-1)] = 0
                        del dapi_mask
                        # dapi_overlap *=0
                        # dapi_overlap[...,0] = dapi/np.max(dapi)/2+unseg_cells_mask/2
                        # dapi_overlap[...,1] = dapi/np.max(dapi)/2
                        # dapi_overlap[...,2] = dapi/np.max(dapi)/2
                        '''
                        # plt.imsave(dir_path2 +'/'+file_path +'/unseg_cell_mask.png',dapi_overlap)
                        kernel_size = 30
                        kernel_mask = cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(kernel_size,kernel_size))
                    
                        unseg_cells_mask = cv2.erode(unseg_cells_mask,kernel_mask,1)
                        # dapi_overlap *= 0
                        # dapi_overlap[...,0] = dapi/np.max(dapi)/2+mask_erosion/2
                        # dapi_overlap[...,1] = dapi/np.max(dapi)/2
                        # dapi_overlap[...,2] = dapi/np.max(dapi)/2
                        # plt.imsave(dir_path2 +'/'+file_path +'/unseg_cell_mask_erode_{}.png'.format(kernel_size), dapi_overlap)
                        kernel_size = 20
                        kernel_mask = cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(kernel_size,kernel_size))
                        unseg_cells_mask = cv2.dilate(unseg_cells_mask,kernel_mask,1)
                        '''
                        dapi_overlap *= 0
                        dapi_overlap[...,0] = dapi/np.max(dapi)/2+seg_mask_unique/2
                        dapi_overlap[...,1] = dapi/np.max(dapi)/2+unseg_cells_mask/2
                        dapi_overlap[...,2] = dapi/np.max(dapi)/2
                        plt.imsave(dir_path2 +'/'+file_path +'/seg_and_unseg_cell_mask.png', dapi_overlap)
                        del dapi_overlap
                        cv2.imwrite(dir_path2 +'/'+file_path +'/unseg_cell_mask.png', unseg_cells_mask)
        
                    print(f"filtering unseg cells spots taking {time.time()-start_time} s")   
                    start_time = time.time()
                if assign_spot:
                    if qc_plot:
                        print("plot RNA spots into dapi and dilated seg mask...")
                        labels_sofar_unique = np.zeros(labels_sofar.shape)
                        labels_sofar_unique[np.where(labels_sofar!=0)] = 1
                        dapi_overlap = np.zeros((dapi.shape[0],dapi.shape[1],3))
                        dapi_overlap[...,0] = dapi/np.max(dapi)/2+seg_mask_unique/2
                        dapi_overlap[...,1] = dapi/np.max(dapi)/2+unseg_cells_mask/2
                        dapi_overlap[...,2] = dapi/np.max(dapi)/2+labels_sofar_unique/2-seg_mask_unique/2
                    print("spot assignment...")
                    num_directly_assigned = 0
                    num_near_assigned = 0
                    num_un_assigned = 0
                    gcm = pd.DataFrame(data=0,index=gene_coords.keys(),columns=np.unique(seg_mask)[1:].astype(np.int64))#
                    gene_nuclei_matrix = pd.DataFrame(data=0,index=gene_coords.keys(),columns=np.unique(seg_mask)[1:].astype(np.int64))#
                    for gene in gene_coords.keys():
                        y_coords = np.array(gene_coords[gene][:,1]).astype(np.int64)
                        x_coords = np.array(gene_coords[gene][:,2]).astype(np.int64)
                        if filter_spots_unseg_cell:
                            filtered = np.where(unseg_cells_mask[y_coords,x_coords]>0)[0]
                            num_genes_filter += len(filtered)
                            
                        directly_assigned = np.where(seg_mask[y_coords,x_coords]>0)[0]
                        all_assigned = np.where(labels_sofar[y_coords,x_coords]>0)[0]
                        un_assigned = np.where(labels_sofar[y_coords,x_coords]==0)[0]
                        near_assigned = np.setdiff1d(all_assigned, directly_assigned)
                        if filter_spots_unseg_cell:
                            directly_assigned = np.setdiff1d(directly_assigned, filtered)
                            all_assigned = np.setdiff1d(all_assigned, filtered)
                            un_assigned = np.setdiff1d(un_assigned, filtered)
                            near_assigned = np.setdiff1d(all_assigned, directly_assigned)
                        
                        num_directly_assigned += len(directly_assigned)
                        num_near_assigned += len(near_assigned)
                        num_un_assigned += len(un_assigned)
                        
                        assigned_label, assigned_counts = np.unique(labels_sofar[y_coords,x_coords],return_counts=True)
                        assigned_label = assigned_label[1:].astype(np.int64)
                        assigned_counts = assigned_counts[1:]
                        gcm.loc[gene,assigned_label] = gcm.loc[gene,assigned_label] + assigned_counts
                        
                        assigned_label_2, assigned_counts_2 = np.unique(seg_mask[y_coords,x_coords],return_counts=True)
                        assigned_label_2 = assigned_label_2[1:].astype(np.int64)
                        assigned_counts_2 = assigned_counts_2[1:]
                        gene_nuclei_matrix.loc[gene,assigned_label_2] = gene_nuclei_matrix.loc[gene,assigned_label_2] + assigned_counts_2
                        if qc_plot:
                            #plot RNA spots
                            dapi_overlap[y_coords[directly_assigned],x_coords[directly_assigned],1] = 1
                            dapi_overlap[y_coords[directly_assigned]-1,x_coords[directly_assigned],1] = 1
                            dapi_overlap[y_coords[directly_assigned]+1,x_coords[directly_assigned],1] = 1
                            dapi_overlap[y_coords[directly_assigned],x_coords[directly_assigned]-1,1] = 1
                            dapi_overlap[y_coords[directly_assigned],x_coords[directly_assigned]+1,1] = 1
                            
                            dapi_overlap[y_coords[near_assigned],x_coords[near_assigned],1] = 1
                            dapi_overlap[y_coords[near_assigned]-1,x_coords[near_assigned],1] = 1
                            dapi_overlap[y_coords[near_assigned]+1,x_coords[near_assigned],1] = 1
                            dapi_overlap[y_coords[near_assigned],x_coords[near_assigned]-1,1] = 1
                            dapi_overlap[y_coords[near_assigned],x_coords[near_assigned]+1,1] = 1
                            
                            dapi_overlap[y_coords[un_assigned],x_coords[un_assigned],0] = 1
                            dapi_overlap[y_coords[un_assigned]-1,x_coords[un_assigned],0] = 1
                            dapi_overlap[y_coords[un_assigned]+1,x_coords[un_assigned],0] = 1
                            dapi_overlap[y_coords[un_assigned],x_coords[un_assigned]-1,0] = 1
                            dapi_overlap[y_coords[un_assigned],x_coords[un_assigned]+1,0] = 1
                            if filter_spots_unseg_cell:
                                dapi_overlap[y_coords[filtered],x_coords[filtered],0] = 1
                                dapi_overlap[y_coords[filtered]-1,x_coords[filtered],0] = 1
                                dapi_overlap[y_coords[filtered]+1,x_coords[filtered],0] = 1
                                dapi_overlap[y_coords[filtered],x_coords[filtered]-1,0] = 1
                                dapi_overlap[y_coords[filtered],x_coords[filtered]+1,0] = 1
                            
                    gcm.columns = list(map(lambda i:"Cell_"+str(i),np.unique(seg_mask)[1:]))
                    gcm.to_csv(dir_path2 +'/'+file_path +'/gcm.csv')
                    
                    gene_nuclei_matrix.columns = list(map(lambda i:"Cell_"+str(i),np.unique(seg_mask)[1:]))
                    gene_nuclei_matrix.to_csv(dir_path2 +'/'+file_path +'/gene_nuclei_matrix.csv')
                    
                    num_save = pd.DataFrame(index=["filtered","directly_assigned","near_assigned","unassigned"],columns=["num"])
                    num_save.at["filtered","num"] = num_genes_filter
                    num_save.at["directly_assigned","num"] = num_directly_assigned
                    num_save.at["near_assigned","num"] = num_near_assigned
                    num_save.at["unassigned","num"] = num_un_assigned
                    num_save.at["all","num"] = num_genes_filter+num_directly_assigned+num_near_assigned+num_un_assigned
                    num_save.to_csv(dir_path2 +'/'+file_path +'/num_save.csv')
                    
                    print(f"directly assigned gene percentage is: {num_directly_assigned/(num_near_assigned+num_directly_assigned+num_un_assigned+num_genes_filter)}")
                    print(f"all assigned gene percentage is: {(num_near_assigned+num_directly_assigned)/(num_near_assigned+num_directly_assigned+num_un_assigned+num_genes_filter)}")
                    if qc_plot:
                        print("saving plot...")
                        plt.imsave(dir_path2 +'/'+file_path +'/qc_dapi_dilated segmask_overlap.png',dapi_overlap)
                        del dapi_overlap
                    print(f"assign spots taking {time.time()-start_time} s")   
                    start_time = time.time()    
                if cal_area:  
                    width = labels_sofar.shape[1]
                    height = labels_sofar.shape[0]
                    patches = np.zeros((150,width))
                    labels_sofar = np.concatenate((patches,labels_sofar,patches),axis=0)
                    seg_mask = np.concatenate((patches,seg_mask,patches),axis=0)
                    patches = np.zeros((150*2+height,150))
                    labels_sofar = np.concatenate((patches,labels_sofar,patches),axis=1)
                    seg_mask = np.concatenate((patches,seg_mask,patches),axis=1)
                    del patches
                    
                    print('counting the cell area...')
                    cell_size_dict = {}
                    nuclei_size_dict = {}
                    for cell_label in cell_location['Cell Label']: 
                        x = int(cell_location[cell_location['Cell Label']==cell_label]['X'])
                        y = int(cell_location[cell_location['Cell Label']==cell_label]['Y'])
                        mask = labels_sofar[y:y+300,x:x+300]
        
                        cell_size_dict[cell_label] = len(np.where(mask==cell_label)[0])
                        mask = seg_mask[y:y+300,x:x+300]
                        nuclei_size_dict[cell_label] = len(np.where(mask==cell_label)[0])
                    df = pd.DataFrame({'cell_ID':list(cell_size_dict.keys()),'cell_area':list(cell_size_dict.values())})
                    df1= df.sort_index(axis=1)
                    df1.to_csv(dir_path2 +'/'+file_path + "/cell_area_EDT_{}.csv".format(dialated_px), index=False)
                    
                    df2 = pd.DataFrame({'cell_ID':list(nuclei_size_dict.keys()),'cell_area':list(nuclei_size_dict.values())})
                    df3 = df2.sort_index(axis=1)
                    df3.to_csv(dir_path2 +'/'+file_path + "/nuclei_area.csv", index=False)
                    
                    seg_mask = seg_mask[150:-150,150:-150]
                    labels_sofar = labels_sofar[150:-150,150:-150]
                    print(f"calculate cell area taking {time.time()-start_time} s")   
                print("finish...")
                
                    
        
