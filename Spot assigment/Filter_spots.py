# -*- coding: utf-8 -*-
"""
Created on Fri Sep 10 21:33:20 2021

@author: linli
"""


import numpy as np
from matplotlib import pyplot as plt
import os
import time
import cv2
import h5py
import math
import numpy.ma as ma
import scipy.ndimage as ndimage
import warnings
from PIL import Image
import pandas as pd
import functions_create_GC as fcgc
import copy # do a deepcopy of nested dictionaries. 
import processTiles_test as pt

from skimage import io

root_path = os.getcwd()
lib = 'panel1'
dir_path = os.path.dirname(root_path) + '/final_output_nov20/' + lib #+ '/ready'

dir_files=os.listdir(dir_path)
f1 = open(dir_path+'/number of spots per dataset in {}.txt'.format(lib),'w')
f1.write('dataset\tnumber')
for file_path in dir_files:
    if os.path.isdir(dir_path+'/'+file_path):

        coord_path = dir_path + '/'+ file_path
        #print('dataset is: ',file_path)
        # the directory where the tiled segmentation image is kept
        frame_path = dir_path + '/'+ file_path +'/frame_tifffiles/'
        
        fname_const = 'frame_'
        # the spots dataset
        files_name = os.listdir(coord_path)
        spotsdatafile = []
        
        for file in files_name:
            if file.endswith('.hdf5') and file.startswith('coords'):
                spotsdatafile = coord_path + '/' + file
                break
        if not spotsdatafile:
            print("There is not coordinates file in this folder")
            continue
        mask_path = os.path.dirname(root_path) + '/unseg_cell_mask/' + lib +'/'+file_path + '/'
        unseg_mask = io.imread(mask_path +'/unseg_cell_mask_dilate_20.png')
        
        gene_coords = {}
        gene_coords_out = {}
        num_genes_all = 0
        with h5py.File(spotsdatafile, 'r') as f:
            for gene in f:
                gene_coords[gene] = f[gene][:,:]
                num_genes_all += len(gene_coords[gene])
        f1.write("\n{}\t{}".format(file_path, num_genes_all))
        
        print(file_path, "\t", num_genes_all)
        '''
        num_genes_filter = 0
        
        out= h5py.File(mask_path+'filtered_spots_coords.hdf5','w')
        for gene in gene_coords.keys():
            coords_out = []
            coords = gene_coords[gene]
            for i in range(len(coords)):
                if (unseg_mask[int(coords[i][1]),int(coords[i][2])]==1):
                    num_genes_filter += 1
                else:
                    coords_out.append(coords[i][:])
            out[gene] = np.array(coords_out)

        out.close()
        print("filtered gene spots proportion: ", num_genes_filter/num_genes_all)
        '''
f1.close()
