#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Feb  4 15:29:19 2020

@author: vipulsinghal

20200310
update by linli 

functions of spot assignment
"""


import numpy as np
import tiffile
import h5py
import math
import matplotlib.pyplot as plt
import scipy.ndimage as ndimage
import warnings
from PIL import Image
import pandas as pd
import functions_create_GC as fcgc
import copy 
from skimage import io


Image.MAX_IMAGE_PIXELS = 3689461405
#%%
def alignSegToSpots(result_path, WD, spotsdatafile, tileInfo, xshift, yshift):
    """
    This function is to align spots coordinate and segmentation mask
    
    Input: result_path: saving path
           WD: path of tiled images 
           spotsdatafile:spots coordinates,
           tileInfo: tiling coordinates
           xshift, yshift: shift parameters, 
           
    
    Output: 
        tiff files that are adjusted saved in result path
        filtered_gene_coords: spot coordinates that are adjusted
        tileInfo: the tileInfo dataframe that is adjusted. 
    """
    xfinal = np.max(tileInfo['xend'])
    yfinal = np.max(tileInfo['yend'])
    # get the spot coordinates
    gene_coords = {}
    num_genes = 0
    gene_index_dict = {}
    with h5py.File(spotsdatafile, 'r') as f:
        for gene in f:
            gene_coords[gene] = f[gene][:,1:3] 
    
    num_genes = 0
    max_coords = np.array((0., 0.))
    with h5py.File(spotsdatafile, 'r') as f:
        for gene in f:
            try:
                gene_index_dict[gene] = f[gene].attrs["index"]
            except:
                warnings.warn("Gene-index attribute not found in hdf5 file. "
                              "Creating arbitary index to match gene-names.")
                gene_index_dict[gene] = num_genes
            print(f" Gene {gene} has shape: {f[gene].shape}")
            if f[gene].ndim == 2:
                max_temp = f[gene][:, 1:3].max(axis=0)
                max_coords = np.maximum(max_coords, max_temp)
                print(f"{gene} max coord: {max_temp}")
            else:
                print(f"{gene} has no spots.")
            num_genes += 1  
            
    filtered_gene_coords = copy.deepcopy(gene_coords)
    if xshift != 0 or yshift != 0:
        # adjust spot coordinates
        xix = 1
        yix = 0
        if xshift > 0:
            xcutupper = xfinal - xshift
            xcutlower = 0
            for gene, coords in filtered_gene_coords.items():
                coords_temp = np.copy(coords)
                coords_temp = coords_temp[coords_temp[:, xix]>xcutlower, :]
                coords_temp = coords_temp[coords_temp[:, xix]<xcutupper, :]
                filtered_gene_coords[gene] = coords_temp
        else:
            xcutupper = xfinal + xshift #(because now xshift is NEGATIVE)
            xcutlower = 0
            for gene, coords in filtered_gene_coords.items():
                coords_temp = np.copy(coords)
                coords_temp[:, xix] = coords[:,xix] + xshift
                coords_temp = coords_temp[coords_temp[:, xix]>xcutlower, :]
                coords_temp = coords_temp[coords_temp[:, xix]<xcutupper, :]
                filtered_gene_coords[gene] = coords_temp
        if yshift > 0:
            ycutupper = yfinal - yshift
            ycutlower = 0
            for gene, coords in filtered_gene_coords.items():
                coords_temp = np.copy(coords)
                coords_temp = coords_temp[coords_temp[:, yix]>ycutlower, :]
                coords_temp = coords_temp[coords_temp[:, yix]<ycutupper, :]
                filtered_gene_coords[gene] = coords_temp
        else:
            ycutupper = yfinal + yshift
            ycutlower = 0
            for gene, coords in filtered_gene_coords.items():
                coords_temp = np.copy(coords)
                coords_temp[:, yix] = coords[:,yix] + yshift
                coords_temp = coords_temp[coords_temp[:, yix]>ycutlower, :]
                coords_temp = coords_temp[coords_temp[:, yix]<ycutupper, :]
                filtered_gene_coords[gene] = coords_temp
        
        #adjust the tiled segmentation mask
        Image.MAX_IMAGE_PIXELS = 3689461405
    
        for tile in tileInfo.values:
            
            # load the tile as seg, 
            seg_file_name = "frame1_{rowid}{colid}.tif".format(rowid=tile[0], colid=tile[1])
            seg = plt.imread(WD+seg_file_name)
            if xshift>0: 
                # crop the left of the seg image
                # i.e., crop the 
                # i.e., if the whole image was an array, seg, then: 
                # seg = seg[:, xshift:] # removes exactly |xshift| columns on the left from seg. 
                if tile[1] == np.min(tileInfo["Tile Col"]):
                    seg = seg[:, xshift:] 
            elif xshift<0:    
                # crop the right of the image. 
                # i.e., seg = seg[:, :xshift] 
                # removes exactly |xshift| columns on the right from seg. 
                if np.max(tileInfo["Tile Col"]) == tile[1]:
                    seg = seg[:, :xshift]
            if yshift>0:
                # crop top of the image
                # seg = seg[yshift:, :]
                if np.min(tileInfo["Tile Row"]) == tile[0]:
                    seg = seg[yshift:, :]
            elif yshift<0:
                # crop the bottom of the image: seg = seg[:yshift, :]
                if np.max(tileInfo["Tile Row"]) == tile[0]:
                    seg = seg[:yshift, :]   
            
            # now save seg. This is the image we will use. 
            tiffile.imsave(WD+
                           "cropped_frame1_{rowid}{colid}.tif".format(rowid=tile[0], 
                                                          colid=tile[1]), 
                                                          seg)
        #adjust  tiling coordinates
        if xshift>0: 
            tileInfo[['xstart', 'xend']] = tileInfo[['xstart', 'xend']]-xshift
            tileInfo[tileInfo<0] = 0  
        elif xshift<0: 
            # here a right-strip gets removed, so just reduce the coords of xfinal for the last tile. 
            tileInfo.loc[tileInfo['Tile Col']==np.max(tileInfo['Tile Col']), 'xend'] = tileInfo[tileInfo['Tile Col']==np.max(tileInfo['Tile Col'])]['xend']+xshift
        if yshift>0:
            tileInfo[['ystart', 'yend']] = tileInfo[['ystart', 'yend']]-yshift
            tileInfo[tileInfo<0] = 0  
        elif yshift<0:
            tileInfo.loc[tileInfo['Tile Row']==np.max(tileInfo['Tile Row']), 'yend'] = tileInfo[tileInfo['Tile Row']== np.max(tileInfo['Tile Row'])]['yend']+yshift
               
    return filtered_gene_coords, tileInfo
#%%
def GCMAndCoords(result_path, WD, file_path, tileInfo, filtered_gene_coords):
    """
    This function is to take the unique label lists and the assignement dictionaries, and return the gene-cell matrix. 
    
    Input: result_path: saving path
           WD: path of tiled images 
           file_path : file path
           tileInfo: tiling coordinates
           filtered_gene_coords: spots coordinates,
           
    
    Output: 
        processed_tiles_dict: 
        grouped_df: cell coordinates
        sum_df_ordered: gene cell matrix
    """
    numTiles = len(tileInfo)
    save_directory = result_path
    processed_tiles_dict = {}
    
    for tileID in np.arange(0, numTiles):
        #processing each tile
        tile = tileInfo.iloc[tileID]
        #tiled image path
        tiff_segmentation_file = WD+"frame1_{rowid}{colid}.tif".format(rowid=tile[0], #change
                                                                   colid=tile[1])
        print(tiff_segmentation_file)
        
        # dilation radius
        #TODO: can change the dilation radius according to your dataset
        drad = 22
    
        # process current tile
        df_dict, unique_labels, df_centers, gene_assignment_coord,nearestcell_assign_distance = processCurrentTile(save_directory, 
                           tiff_segmentation_file,
                           filtered_gene_coords, 
                           tile[2], 
                           tile[3], 
                           tile[4], 
                           tile[5], 
                           drad)
        
        # save the spot coordinates of each kind: directly assigned, nearest assigned or unassigned
        processed_tiles_dict[tileID] = {'assignment_dictionaries': df_dict, 
                            'tile_labels':  unique_labels, 
                            'cell_centers': df_centers}
        with h5py.File(WD+'/gene_assign_{rowid}{colid}.hdf5'.format(rowid=tile[0], colid=tile[1]), 'w') as f:
            for gene in  gene_assignment_coord['assign'].keys():    
                f[gene] = gene_assignment_coord['assign'][gene]['coords']
        f.close()
        
        with h5py.File(WD+'/gene_nearestcell_assign_{rowid}{colid}.hdf5'.format(rowid=tile[0], colid=tile[1]), 'w') as f:
            for gene in gene_assignment_coord['nearestcell_assign'].keys():    
                f[gene] = gene_assignment_coord['nearestcell_assign'][gene]['coords']
        f.close()
        
        with h5py.File(WD+'/gene_unassign_{rowid}{colid}.hdf5'.format(rowid=tile[0], colid=tile[1]), 'w') as f:
            for gene in gene_assignment_coord['unassign'].keys():    
                f[gene] = gene_assignment_coord['unassign'][gene]['coords']
        f.close()
        
        with h5py.File(WD+'/gene_edgecaseunassigned_{rowid}{colid}.hdf5'.format(rowid=tile[0], colid=tile[1]), 'w') as f:
            for gene in gene_assignment_coord['edgecaseunassigned'].keys():    
                f[gene] = gene_assignment_coord['edgecaseunassigned'][gene]['coords']
        f.close()
        
        with h5py.File(WD+'/nearestcell_assign_distance_{rowid}{colid}.hdf5'.format(rowid=tile[0], colid=tile[1]), 'w') as f:
            for gene in nearestcell_assign_distance.keys():    
                f[gene] = nearestcell_assign_distance[gene]['dist']
        f.close()
        

    # save the spot assignment condition: directly assigned, nearest assigned or unassigned
    for tileID in np.arange(0, numTiles):
        tile = tileInfo.iloc[tileID]
        curr_assignment = processed_tiles_dict[tileID]['assignment_dictionaries']
        assignment_nearest = curr_assignment['assigned_and_nearest']
        fn = WD+"/assigned_and_nearest_frame1_{rowid}{colid}.csv".format(rowid=tile[0], colid=tile[1])
        assignment_nearest.to_csv(fn, sep=' ') #
    
        nearest = curr_assignment['nearest_only']
        fn = WD+"/nearest_frame1_{rowid}{colid}.csv".format(rowid=tile[0], colid=tile[1])
        nearest.to_csv(fn, sep=' ') # 
        
        dir_assign = curr_assignment['directly_assigned']
        fn = WD+"/directly_assigned_frame1_{rowid}{colid}.csv".format(rowid=tile[0], colid=tile[1])
        dir_assign.to_csv(fn, sep=' ') #   
        
        np.savetxt(WD+'unique_labels_frame1_{rowid}{colid}.csv'.format(rowid=tile[0], colid=tile[1]), 
                   processed_tiles_dict[tileID]['tile_labels'], delimiter=' ')
        
        # finally the df centers
        processed_tiles_dict[tileID]['cell_centers'].to_csv(WD+
                            "/centres_bud_frame1_{rowid}{colid}.csv".format(rowid=tile[0], 
                                                 colid=tile[1]), index=False)
        
    # similarly, rename the column names from the cell id to the cell label.
    # compute cell coordinates for each tile
    adjusted_centers = {}    
    assnearest_df = {}
    for tileID in np.arange(0, numTiles):       
        
        tile = tileInfo.iloc[tileID]
        df1 = pd.DataFrame.copy(processed_tiles_dict[tileID]['assignment_dictionaries']['assigned_and_nearest'], 
                                deep = True)
        df11 = pd.DataFrame.copy(df1, deep = True)
        cellLabels = {}
        tiff_segmentation_file = WD+"frame1_{rowid}{colid}.tif".format(rowid=tile[0], 
                                                                   colid=tile[1])
        seg = io.imread(tiff_segmentation_file)  
        #call function to compute the cell center
        df_centers = computeLocalCellCenters(seg, tileID)   
        df_centers['X'] = df_centers['X'] + tile['xstart']
        df_centers['Y'] = df_centers['Y'] + tile['ystart']
        adjusted_centers[tileID] = pd.DataFrame.copy(df_centers)
        for i, cols in enumerate(df1.columns):
            cellID = int(float(list(df1.columns)[i].split('_')[1]))
            cellLabels[i] = df_centers['Cell Label'][i]
    
            df11.rename(columns={list(df11.columns)[i]: 'cell_'+str(cellLabels[i])}, 
                                inplace=True)
        assnearest_df[tileID] = pd.DataFrame.copy(df11)
    
    sum_df = pd.DataFrame.copy(assnearest_df[0])
    for tileID in np.arange(1, numTiles):
        tile = tileInfo.iloc[tileID]
        df = pd.DataFrame.copy(assnearest_df[tileID])
        af1, af2 = sum_df.align(df, fill_value=0)
        sum_df = af1+af2
    
    # merge the cell coordinate lists. 
    testdf = pd.DataFrame.copy(pd.concat(list(adjusted_centers.values()), 
                                         axis=0, 
                                         ignore_index=True))
    grouped_df = testdf.groupby('Cell Label', 
                                as_index=False)['X', 'Y'].mean()
    grouped_df['Field of View'] = 0
    grouped_df = grouped_df[['Field of View', 'Cell Label', 'X', 'Y']]
    #save the cell coordinates
    grouped_df.to_csv(save_directory+"/centres_bud_alltiles.csv", index=False)
    
    # The order of the cells in the coordinate positions and the GCM matrix need 
    # to be exactly the same. 
    cellLabColList = [int(float(item.split('_')[1])) for item in list(sum_df.columns)]
    cellLabPosList = list(grouped_df['Cell Label'])
    import collections
    collections.Counter(cellLabColList) == collections.Counter(cellLabPosList)
    cellLabPosList_inColIDForm = ["cell_{:d}".format(int(item)) for item in cellLabPosList]
    
    new_df_cols = ['cell_{:d}'.format(int(float(item.split('_')[1]))) for item in list(sum_df.columns)]
    old_df_cols = list(sum_df.columns)
    sum_df.rename(columns=dict(zip(old_df_cols, new_df_cols)), inplace=True)
    sum_df_ordered = pd.DataFrame.copy(sum_df)
    sum_df_ordered = sum_df_ordered[cellLabPosList_inColIDForm]
    # save the gene cell matrix
    sum_df_ordered.to_csv(save_directory+"/gcm_alltiles.csv", sep=' ')
      
    return processed_tiles_dict, grouped_df, sum_df_ordered 
    #%%
def computeLocalCellCenters(seg, tileID):
    """
    This function is to compute cell center coordinates 
    
    Input: seg: tiled image
           tileID: tiles ID
    
    Output: 
          df_centers: dataframe of cell center coordinates
    """
    unique_labels = np.unique(np.matrix.flatten(seg))
    unique_labels = unique_labels[unique_labels!=0]
    
    seg_binary = np.copy(seg)
    seg_binary[seg_binary>0] = 1
    centers = ndimage.measurements.center_of_mass(seg_binary, 
                                                  seg, 
                                                  unique_labels)
    numCells = unique_labels.shape[0]
    cellcenters = np.zeros((numCells, 5))
    for j, center in enumerate(centers):
        cellLabel = unique_labels[j]
        cellcenters[j, 0] = tileID
        cellcenters[j, 1] = j+1
        cellcenters[j, 3] = np.floor(center[0])
        cellcenters[j, 2] = np.floor(center[1])
        cellcenters[j, 4] = cellLabel
    df_centers = pd.DataFrame(cellcenters) # gcm is a numpy 2d array
    df_centers.rename(columns={0:'Field of View', 
                               1: 'Cell ID', 
                               2: 'X', 
                               3: 'Y', 
                               4: 'Cell Label'}, inplace=True)
    return df_centers
#%%    
def processCurrentTile(save_directory, 
                       tiff_segmentation_file, 
                       filtered_gene_coords, 
                       xstart = 0, 
                       ystart = 0, 
                       xend = 1000, 
                       yend= 1000, 
                       drad = 30, tileID = 0, 
                       ):
    
    """
    This function is to take the coordinates of a single tile, and generate the GC matrices and (local) centroid coords
    
    INPUTS: 
    save_directory: directory to save things in
    tiff_segmentation_file: tiled segmentation mask filename. This has already been cropped/shifted/aligned to spots. 
    filtered_gene_coords: spots dict for all genes. Aligned to the segmentation file. 
    xstart, xend, ystart, yend: pixel coordinates of the image in segfile relative to the full segmentation image
                                i.e., these are GLOBAL coords of the start and end of this field. 
    drad: dilation radius. assign a spot it it is within drad pixels of a cell. leave unassigned otherwise. 

    OUTPUTS: 
        gc_dict: a dictionary of dictionaries, where the inner dictionaries are
                 those that contain spots that are assigned directly, assigned via the 
                 nearest neighbour algorithm, and those that remain unassigned. 
        unique label list: label of cells
        df_centers：cell coordinates
        
        #% output for validation the spots assignment
        gene_assignment_coord: spots coordinates with assignment condition: directly assigned, nearest assigned or unassigned
        nearestcell_assign_distance: distance of nearest assigned spot to cell boundary
        
    CURRENT LIMITATIONS: 
        - the centroid are not true centroids: they are the midpoints of the bounding boxes. 
        good enough for now, but long run want to move to centroids if the computational speed is fast enough. 
        - when a spot falls within drad pixels of a tile edge, it is ignored. Can do better 
        once the edge specification has been figured out. 
        - when a cell gets cut by the tile edge, when we do the naive spot assignment. 
        again, not exactly correct, but good enough for a first pass. 
    """
    
    # set initial parameters

    # get segmentation file
    seg = io.imread(tiff_segmentation_file)  
    
    # get just the spots in this frame
    gene_coords_currframe = {}
    for i, gene in enumerate(list(filtered_gene_coords.keys())):
        xcoords_GOI = filtered_gene_coords[gene][:,1] # columns of the matrix--I.E., the x coordinates. 
        ycoords_GOI = filtered_gene_coords[gene][:,0] # rows of the matrix--I.E., the y coordinates. 
        valid_ix_GOI=(xcoords_GOI>=xstart)&(xcoords_GOI<=xend)&(ycoords_GOI>=ystart)&(ycoords_GOI<=yend)
        xcoords_GOI = []
        ycoords_GOI = []
        gene_coords_currframe[gene] = filtered_gene_coords[gene][valid_ix_GOI, :]
    
    # Now get the unique labels 
    unique_labels = np.unique(np.matrix.flatten(seg))
    # REMOVE ZERO
    unique_labels = unique_labels[unique_labels!=0]

    # %% Actual spot counting code. 
    numCells = unique_labels.shape[0]
    
    gcm = np.zeros((len(gene_coords_currframe), numCells)) # len(gene_coords_currframe) genes
    gene_assignment_dict = {}
    gene_assignment_coord = {}
    gene_assignment_coord['assign'] = {}
    gene_assignment_coord['edgecaseunassigned'] = {}  
    gene_assignment_coord['nearestcell_assign'] = {}
    gene_assignment_coord['unassign'] = {}
    drad = drad # dilation radius, in pixels
    #spot directly assigned
    for i, gene in enumerate(list(gene_coords_currframe.keys())):
        # Do the following for each gene. 
        assigned_spot_dict = {}    
        currspots = np.floor(np.copy(gene_coords_currframe[gene][:, :2]))

        currspots[:, 0] = currspots[:, 0]-ystart-1 
        
        currspots[:, 1] = currspots[:, 1]-xstart-1 
        unassigned_edgecase_dict = {}
        unassigned_spot_dict = {}
        gene_assignment_coord['assign'][gene] = {}
        gene_assignment_coord['assign'][gene]['coords'] = []
        gene_assignment_coord['edgecaseunassigned'][gene] = {}
        gene_assignment_coord['edgecaseunassigned'][gene]['coords'] = []
        # load the whole image and loop over all the spots
        
        for j, spot in enumerate(currspots):
            label_val = seg[tuple(spot.astype(int))]
            spot_coords= tuple(spot.astype(int))
            spot_dict = {'coords': spot_coords,
                         'label': label_val}
            if spot_dict['label'] == 0:
                h = seg.shape[0] 
                w = seg.shape[1] 
                if (spot_coords[0] < drad+1 or h - spot_coords[0] < drad+1 or 
                    spot_coords[1] < drad+1 or w - spot_coords[1] < drad+1):
                #                
                    unassigned_edgecase_dict[j]= spot_dict 
                    gene_assignment_coord['edgecaseunassigned'][gene]['coords'].append(spot_dict['coords'])
                else: # spot does not fall on a segmentation label, and is not in the drad edge strips. 
                    spot_dict['spot_crop'] = seg[(spot_coords[0]-drad):(spot_coords[0]+drad+1), 
                             (spot_coords[1]-drad):(spot_coords[1]+drad+1)]
                    unassigned_spot_dict[j]= spot_dict
                
            else:
                assigned_spot_dict[j] = spot_dict
                gene_assignment_coord['assign'][gene]['coords'].append(spot_dict['coords'])
        gene_assignment_dict[gene] = {'assigned': assigned_spot_dict, 
                            'unassigned': unassigned_spot_dict, 
                            'edgecaseunassigned': unassigned_edgecase_dict}
        
           
    # spots nearest assigned and unassigned
    gene_assignment_dict_nearestcell = {}
    nearestcell_assign_distance = {}
    for gene, dictionaries in gene_assignment_dict.items():
        nearestcell_assigned_dict = {}
        
        gene_assignment_coord['nearestcell_assign'][gene] = {}
        gene_assignment_coord['nearestcell_assign'][gene]['coords'] = []
        gene_assignment_coord['unassign'][gene] = {}
        gene_assignment_coord['unassign'][gene]['coords'] = []
        
        nearestcell_assign_distance[gene]={}
        nearestcell_assign_distance[gene]['dist']=[]
        if dictionaries['unassigned']: 
            for spotID, single_unassigned_spot_dict in dictionaries['unassigned'].items():      
                currdict = copy.deepcopy(single_unassigned_spot_dict)
                spot_crop = currdict['spot_crop']
                label, spot_dist = fcgc.computeLabel(spot_crop)

                if isinstance(label, str):
                    label_parts = label.split('_')
                    if label_parts[0] == 'EMPTY':
                        label_val = float('nan')
                    elif label_parts[0] == 'TIE':
                        label_val = 'TIE'
                    currdict['label'] = label_val
                    gene_assignment_coord['unassign'][gene]['coords'].append(currdict['coords'])
                elif not math.isnan(label) and (isinstance(label,  (int, float))):
                    label_val = label
                    currdict['label'] = label_val
                    nearestcell_assigned_dict[spotID] = copy.deepcopy(currdict)
                    gene_assignment_coord['nearestcell_assign'][gene]['coords'].append(currdict['coords'])

                    nearestcell_assign_distance[gene]['dist'].append(spot_dist)
                elif math.isnan(label):
                    label_val = float('nan')
                    currdict['label'] = label_val
                    gene_assignment_coord['unassign'][gene]['coords'].append(currdict['coords'])
                else:
                    print(label)
                    raise Exception('Label must either be a string, or an integer')
        gene_assignment_dict_nearestcell[gene] = nearestcell_assigned_dict
  
    #%%    
    cID2cL = {} # a dictionary mapping the cell ID to the cell label. 
    for cellID, cellLabel in enumerate(unique_labels):
        cID2cL[cellID] = cellLabel

    GCM_assigned = np.copy(gcm)
    GCM_nearestcell = np.copy(gcm)
    # which gene belong to which cell
    for geneID, gene in enumerate(gene_assignment_dict.keys()):
        dictionaries = gene_assignment_dict[gene]
        if dictionaries['assigned']:
            assigned_dict = copy.deepcopy(dictionaries['assigned'])
            for spotID, single_assigned_spot_dict in assigned_dict.items():
                cellLabel = single_assigned_spot_dict['label']
                cellID = list(cID2cL.keys())[list(cID2cL.values()).index(cellLabel)]
                GCM_assigned[geneID, cellID] = GCM_assigned[geneID, cellID] + 1
    
    for geneID, gene in enumerate(gene_assignment_dict_nearestcell.keys()):
        dictionaries = gene_assignment_dict_nearestcell[gene]
        if dictionaries:
            nearestcell_assigned_dict = copy.deepcopy(dictionaries)
            for spotID, single_assigned_spot_dict in nearestcell_assigned_dict.items():
                cellLabel = single_assigned_spot_dict['label']
                
                cellID = list(cID2cL.keys())[list(cID2cL.values()).index(cellLabel)] 
                # .index() returns the position of cellLabel in the list list(cID2cL.values())
                
                GCM_nearestcell[geneID, cellID] = GCM_nearestcell[geneID, cellID] + 1   
                
    #%%get the gene cell matrix(gcm)
    df = pd.DataFrame(GCM_nearestcell+GCM_assigned) # gcm is a numpy 2d array
    df.astype(int)
    
    for i in range(0, len(df.columns)):
        df.rename(columns={i: 'cell_'+str(list(cID2cL.values())[i]+1)}, inplace=True) # 'Cell_'+str(i+1)
    for i, gene in enumerate(list(gene_coords_currframe.keys())):
        df.rename(index={i:gene}, inplace=True)
    
    assigned_and_nearest_df = pd.DataFrame.copy(df)

    #%
    df = pd.DataFrame(GCM_nearestcell) # gcm is a numpy 2d array
    df.astype(int)
    
    for i in range(0, len(df.columns)):
        df.rename(columns={i: 'cell_'+str(list(cID2cL.values())[i]+1)}, inplace=True) # 'Cell_'+str(i+1)
    for i, gene in enumerate(list(gene_coords_currframe.keys())):
        df.rename(index={i:gene}, inplace=True)
    nearest_only_df = pd.DataFrame.copy(df)
    
    df = pd.DataFrame(GCM_assigned) # gcm is a numpy 2d array
    df.astype(int)
    
    for i in range(0, len(df.columns)):
        df.rename(columns={i: 'cell_'+str(list(cID2cL.values())[i]+1)}, inplace=True) # 'Cell_'+str(i+1)
    for i, gene in enumerate(list(gene_coords_currframe.keys())):
        df.rename(index={i:gene}, inplace=True)
    directly_assigned_only_df = pd.DataFrame.copy(df)
    
    df_dict = {'assigned_and_nearest': assigned_and_nearest_df, 
               'nearest_only': nearest_only_df, 
               'directly_assigned': directly_assigned_only_df}
    
    #%% compute cell locations, and map them to the cell labels, and the cell IDs. 
    seg_binary = np.copy(seg)
    seg_binary[seg_binary>0] = 1
    centers = ndimage.measurements.center_of_mass(seg_binary, 
                                                  seg, 
                                                  unique_labels)
    cellcenters = np.zeros((numCells, 5))
    for j, center in enumerate(centers):
        cellLabel = unique_labels[j] # alternatively: cID2cL[j] also works. 
        cellcenters[j, 0] = tileID
        cellcenters[j, 1] = j+1
        cellcenters[j, 3] = np.floor(center[0])
        cellcenters[j, 2] = np.floor(center[1])
        cellcenters[j, 4] = cellLabel
    df_centers = pd.DataFrame(cellcenters) # gcm is a numpy 2d array
    df_centers.rename(columns={0:'Field of View', 
                               1: 'Cell ID', 
                               2: 'X', 
                               3: 'Y', 
                               4: 'Cell Label'}, inplace=True)
#        
        
    #%% return results. 
    return df_dict, unique_labels, df_centers, gene_assignment_coord, nearestcell_assign_distance