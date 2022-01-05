# -*- coding: utf-8 -*-
"""
Created on Wed Jul  7 13:43:09 2021

@author: linli
"""
import cv2
import pandas as pd
import numpy as np
import os
import re
from scipy import ndimage,stats
from skimage.measure import regionprops
from scipy.ndimage import binary_fill_holes
from matplotlib import pyplot as plt
import seaborn as sns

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
def draw_polygon(polygon,mask2,label):
        num = polygon.shape[0]
    
        x_left = polygon[:,0].min()
        x_right = polygon[:,0].max()
        y_bottom = polygon[:,1].min()
        y_top = polygon[:,1].max()
    
        for ix in range(x_left,x_right+1):   
            cross_point = []         
            for i in range (num):
                if (ix>=polygon[i,0] and ix<polygon[(i+1)%num,0]) or (ix<polygon[i,0] and ix>=polygon[(i+1)%num,0]):                                
                    point = (ix-polygon[(i+1)%num,0])*(polygon[i,1]-polygon[(i+1)%num,1])\
                            /(polygon[i,0]-polygon[(i+1)%num,0])+polygon[(i+1)%num,1]
                    cross_point.append(point)
                elif ix==polygon[i,0] and ix==polygon[(i+1)%num,0]:
                    for j in range(min(polygon[i,1],polygon[(i+1)%num,1]),max(polygon[i,1],polygon[(i+1)%num,1])+1):
                        mask2[j,ix] = label

            for jy in range(y_bottom,y_top+1):       
            #get the intersection between one line cross point and each side
                left = 0
                right = 0
                flag = 0
                for i in range (len(cross_point)):
                    if cross_point[i]==jy:    #on the boundary, inside                    
                        mask2[jy,ix] = label
                        flag = 1
                        break
                    elif cross_point[i]<jy:
                        left += 1
                    else:
                        right += 1
                if flag == 0 :
                    if left%2==1:    #if the number of intersections located on the left of the point is odd, inside
                       mask2[jy,ix] = label
        return mask2
#%%
def EDT(label_image:np.ndarray,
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
        
    labels_sofar = labels_sofar[pad:-pad,pad:-pad]
    min_distance_sofar = min_distance_sofar[pad:-pad,pad:-pad]
    return labels_sofar, min_distance_sofar, region_dict
    
if __name__ == "__main__":
    #%% load input data and create output saving folder
    # get the root path of all datasets
    root_path = os.getcwd()
    dir_path = os.path.dirname(root_path)
    ctrl_name =['20200219_WK_T1_B4_220','20200221_WK_T1_B4_40','20200225_WK_T1_B4_69',
              '20200309_WK_T1_B4_220','20200627_WK_T1_B4_40']
    case_name = ['20200219_WK_T1_B4_230','20200221_WK_T1_B4_12','20200225_WK_T1_B4_53','20200306_WK_T1_B4_218',
              '20200306_WK_T1_B4_219','20200309_WK_T1_B4_230','20200623_WK_T1_B4_218']
    data_names = ['20200219_WK_T1_B4_220','20200221_WK_T1_B4_40','20200225_WK_T1_B4_69',
              '20200309_WK_T1_B4_220','20200627_WK_T1_B4_40','20200219_WK_T1_B4_230',
              '20200221_WK_T1_B4_12','20200225_WK_T1_B4_53','20200306_WK_T1_B4_218',
              '20200306_WK_T1_B4_219','20200309_WK_T1_B4_230','20200623_WK_T1_B4_218']
    data_select = ['20200221_WK_T1_B4_40','20200221_WK_T1_B4_12']
    #%% normalize the distance for each bud and save as txt.file
    if True:
        for data in data_names:
            print("procssing dataset: " + data)
            #load the cell location and its transfered labels
            cell_location = pd.read_csv(root_path+'/'+data+'/'+data+'-cell_location_new.txt',index_col='Unnamed: 0')
            #load the annotation(1/20 of original x and y)
            annotation = pd.read_csv(root_path+'/'+data+'/'+data+'-via_region_data.csv')
            #load the image(1/20 of original x and y)
            image = cv2.imread(root_path+'/'+data+'/'+data+'-cell_location_celltype.png')
            shape = image.shape[:2]
            #generate the mask of progenitor
            mask = np.zeros((shape)).astype(np.uint8)
            label = 0 
            for file in annotation['region_shape_attributes']:
                label += 1
                polygon = np.array(re.findall('(\d+)',file) ).astype(int)
                polygon = np.transpose(np.reshape(polygon,(2,int(len(polygon)/2))))
            
                mask = draw_polygon(polygon,mask,label)
                
            cv2.imwrite(root_path+'/'+data+'/'+data+'-progenitor-mask_label.png',mask)
            
            #get the cells in one cell group
    
            labels_sofar, min_distance_sofar, region_dict = EDT(
                        mask,
                        pad = 110,
                        edt_on_inside = True,
                        store_crops = True,
                        verbose = False,
                    )
            #plt.imsave(root_path+'/'+data+'/'+data+'-bud_mask.png',labels_sofar)
            cv2.imwrite(root_path+'/'+data+'/'+data+'-min_distance_mask.png',min_distance_sofar)
            
            # get the rectangle mask---------------------
            annotation_rectangle = pd.read_csv(root_path+'/'+data+'/'+data+'-selected_rectangle.csv')
            #generate the rectangle mask
            mask_rectangle_N = np.zeros((shape)).astype(np.uint8)
            label = 0
            for file in annotation_rectangle['region_shape_attributes']:
                label += 1
                polygon = np.array(re.findall('(\d+)',file) ).astype(int)
                polygon = np.transpose(np.reshape(polygon,(2,int(len(polygon)/2))))
            
                mask_rectangle_N = draw_polygon(polygon,mask_rectangle_N,label)
                
            
            # get the mask in P---------------------
            annotation_rectangle = pd.read_csv(root_path+'/'+data+'/'+data+'-selected_P.csv')
            #generate the rectangle mask
            mask_rectangle_P = np.zeros((shape)).astype(np.uint8)
            label = 0
            for file in annotation_rectangle['region_shape_attributes']:
                label += 1
                polygon = np.array(re.findall('(\d+)',file) ).astype(int)
                polygon = np.transpose(np.reshape(polygon,(2,int(len(polygon)/2))))
            
                mask_rectangle_P = draw_polygon(polygon,mask_rectangle_P,label)
                
            #plot minimum distances
            #----------------------
            
            fig, ax = plt.subplots(figsize=(10, 6))
            ax.imshow(min_distance_sofar, cmap = "viridis")
            plt.savefig(root_path+'/'+data+'/'+data+'-min_distance_visualization.png',dpi=300)
            cell_location['bud_label'] = [0]*len(cell_location)
            cell_location['distance'] = [0]*len(cell_location)
            cell_location['selected_mask_N'] = [0]*len(cell_location)
            cell_location['selected_mask_P'] = [0]*len(cell_location)


            for idx in cell_location.index:
                x = int(cell_location.loc[idx,'sdimx']//20)
                y = int(cell_location.loc[idx,'sdimy']//20)
                cell_location.loc[idx,'bud_label'] = labels_sofar[y,x]
                cell_location.loc[idx,'distance'] = min_distance_sofar[y,x]*20
                cell_location.loc[idx,'selected_mask_N'] = mask_rectangle_N[y,x]
                cell_location.loc[idx,'selected_mask_P'] = mask_rectangle_P[y,x]

    
            cell_location.to_csv(root_path+'/'+data+'/'+data+'-cell_bud_label&distance_before_normalize.txt') 
            
            #subset the bud and cells in the selected mask (rectangle) and distance > 0
            bud_list = np.loadtxt(root_path+'/'+data+'/bud_list.txt').astype(np.uint8)

            cell_location_sub = cell_location[cell_location['bud_label'].isin(bud_list)]
            cell_location_sub = cell_location_sub[cell_location_sub['distance']!=np.inf]
            cell_location_sub = cell_location_sub[cell_location_sub['selected_mask_N']!=0]
            cell_location_sub = cell_location_sub[cell_location_sub['distance']>=0]
            # Normalize distance            
            #loop each bud            
            for label in bud_list:
                cell_location_one_bud = cell_location_sub[cell_location_sub['bud_label']==label]
                #loop each rectangle, normalize the cells in the rectangle
                for rectangle_label in np.unique(cell_location_one_bud['selected_mask_N']):
                    cell_location_one_rectangle = cell_location_one_bud[cell_location_one_bud['selected_mask_N']==rectangle_label]
                    max_dist = max(cell_location_one_rectangle['distance'])
                    index = (cell_location_sub['bud_label']==label) & (cell_location_sub['selected_mask_N']==rectangle_label)
                    cell_location_sub.loc[index,'distance'] = list(cell_location_sub.loc[index,'distance']/max_dist)
                    #cell_location_one_rectangle = list(cell_location_one_rectangle['distance']/max_dist)
            
            cell_location_sub = cell_location_sub[cell_location_sub['distance']<=1]

            cell_location_sub.to_csv(root_path+'/'+data+'/'+data+'-cell_bud_label&distance_after_normalize_N.txt') 
            
            #subset the bud and cells in the all mask and distance < 0 
            cell_location_sub = cell_location[cell_location['distance']!=np.inf]
            cell_location_sub = cell_location_sub[cell_location_sub['selected_mask_P']!=0]
            cell_location_sub = cell_location_sub[cell_location_sub['distance']<0]
            # Normalize distance 
            
            for label in np.unique(cell_location_sub['bud_label']):
                cell_location_one_bud = cell_location_sub[cell_location_sub['bud_label']==label]
                for rectangle_label in np.unique(cell_location_one_bud['selected_mask_P']):
                    cell_location_one_rectangle = cell_location_one_bud[cell_location_one_bud['selected_mask_P']==rectangle_label]
                    min_dist = min(cell_location_one_rectangle['distance'])
                    index = (cell_location_sub['bud_label']==label)& (cell_location_sub['selected_mask_P']==rectangle_label) 
                    cell_location_sub.loc[index,'distance'] = list(cell_location_sub.loc[index,'distance']/np.abs(min_dist))

            cell_location_sub.to_csv(root_path+'/'+data+'/'+data+'-cell_bud_label&distance_after_normalize_P.txt') 
    

    #%%calculate the purity for ExN-deep and ExN-diff
    colorlist = ( '#000000','#cb00f5', '#e50000','#e78ea5','#f97306','#ffdf22','#7b5804',
                 '#15b01a', '#0f4026','#98f6b0','#0343df','#738595')
    bins_num = 5#
    bins_range = np.arange(0,1.1,1/bins_num)
    bins_center = np.arange(0,1,1/bins_num)+0.5/bins_num#
    tick_label = ['0:0.2','0.2:0.4','0.4:0.6','0.6:0.8','0.8:1']
    clusters = "celltype.rpca.merge"#celltype

    if True:
        num_cell_all = pd.DataFrame(columns = ('ExN-diff','ExN_newborn-ii','ExN-deep','dataset','bud_label'))
        for data in data_names:
            print("loading dataset: " + data) 
            
            #cellgroups.rpca
            bud_list = np.loadtxt(root_path+'/'+data+'/bud_list.txt').astype(np.uint8)

            cell_location_sub = pd.read_csv(root_path+'/'+data+'/'+data+'-cell_bud_label&distance_after_normalize_N.txt',index_col='Unnamed: 0')

            ratio_all = np.zeros((bins_num,100))

            #loop each bud   
            num = 0
            num_cell = pd.DataFrame(columns = ('ExN-diff','ExN-deep'),index = np.unique(cell_location_sub['bud_label']))
            for label in bud_list:
                #loop each rectangle         
                cell_location_one_bud = cell_location_sub[cell_location_sub['bud_label']==label]
                # count the # for white and orange
                group = 'ExN-diff'
                cell_location_one_bud_sub = cell_location_one_bud[cell_location_one_bud[clusters]==group]
                num_diff = len(cell_location_one_bud_sub)
                num_cell.loc[label,group] = len(cell_location_one_bud_sub)
                counts, bins = np.histogram(cell_location_one_bud_sub['distance'], bins=bins_range)

                group = 'ExN-deep'
                cell_location_one_bud_sub = cell_location_one_bud[cell_location_one_bud[clusters]==group]
                num_deep = len(cell_location_one_bud_sub)
                num_cell.loc[label,group] = len(cell_location_one_bud_sub)
                counts_2, bins_2 = np.histogram(cell_location_one_bud_sub['distance'], bins=bins_range)
                
           
                if (num_diff+num_deep)<30:
                    continue
                #calculate the ratio
                ratio_all[:,num] = (counts-counts_2)/(counts+counts_2)


                num += 1
                    #cell_location_one_bud = cell_location_sub[cell_location_sub['bud_label']==label]
            num_cell['dataset'] = data
            num_cell['bud_label'] = num_cell.index
            num_cell_all = num_cell_all.merge(num_cell,how='outer')

            num_cell.to_csv(root_path+'/'+data+'/'+data+'-'+"-cell_number_in_rectangle_{}.csv".format(clusters))
            np.save(root_path+'/ratio_npy_bud_N/'+data+'-'+"-ratio_only_diff-bins_num{}_{}.npy".format(bins_num,clusters),ratio_all[:,:num])

        num_cell_all.to_csv(root_path+'/'+"All_cell_number_in_rectangle_{}.csv".format(clusters),index=False)
        
    #%%calculate the purity for RG
    bins_num = 5#
    bins_range_2 = np.arange(-1,0.1,1/bins_num)#
    bins_center_2 = np.arange(-1,0,1/bins_num)+0.5/bins_num#
    tick_label_2 = ['-1:-0.8','-0.8:-0.6','-0.6:-0.4','-0.4:-0.2','-0.2:0']
    # ratio of blue/all
    if True:

        num_cell_all = pd.DataFrame(columns = ('IP_ExN-newborn','RG','dataset','bud_label'))
        for data in data_names:
            print("loading dataset: " + data) 
            
            #cellgroups.rpca
            #bud_list = np.loadtxt(root_path+'/'+data+'/bud_list.txt').astype(np.uint8)

            cell_location_sub = pd.read_csv(root_path+'/'+data+'/'+data+'-cell_bud_label&distance_after_normalize_P.txt',index_col='Unnamed: 0')
            
            ratio_all = np.zeros((bins_num,100))
            ratio_all_5 = np.zeros((bins_num,100))
            ratio_all_2 = np.zeros((bins_num,100))
            ratio_all_3 = np.zeros((bins_num,100))
            ratio_all_4 = np.zeros((bins_num,100))

            #loop each bud   
            num = 0

            num_cell = pd.DataFrame(columns = ('mitotic-RG','RG'),index = np.unique(cell_location_sub['bud_label']))
            for label in np.unique(cell_location_sub['bud_label']):
                cell_location_one_bud = cell_location_sub[cell_location_sub['bud_label']==label]

                group = 'RG'
                cell_location_one_bud_sub = cell_location_one_bud[cell_location_one_bud[clusters]==group]
                num_deep = len(cell_location_one_bud_sub)
                num_cell.loc[label,group] = len(cell_location_one_bud_sub)
                counts_2, bins_2 = np.histogram(cell_location_one_bud_sub['distance'], bins=bins_range_2)
                
                counts_3, bins_3 = np.histogram(cell_location_one_bud['distance'], bins=bins_range_2)
                group = 'mitotic-RG'
                cell_location_one_bud_sub = cell_location_one_bud[cell_location_one_bud[clusters]==group]
                counts_4, bins_4 = np.histogram(cell_location_one_bud_sub['distance'], bins=bins_range_2)
                
                if (num_diff+num_deep)<30:
                    continue
                #calculate the ratio
               
                ratio_all_5[:,num] = (counts_4-counts_2)/counts_3

                num += 1
                    #cell_location_one_bud = cell_location_sub[cell_location_sub['bud_label']==label]
            num_cell['dataset'] = data
            num_cell['bud_label'] = num_cell.index
            num_cell_all = num_cell_all.merge(num_cell,how='outer')

            num_cell.to_csv(root_path+'/'+data+'/'+data+'-'+"-cell_number_in_rectangle_{}_P.csv".format(clusters))
            np.save(root_path+'/ratio_npy_bud_P/'+data+'-'+"-ratio_(green-magenta)-bins_num{}_{}.npy".format(bins_num,clusters),ratio_all_5[:,:num])

        num_cell_all.to_csv(root_path+'/'+"All_cell_number_in_rectangle_{}_P.csv".format(clusters),index=False)
