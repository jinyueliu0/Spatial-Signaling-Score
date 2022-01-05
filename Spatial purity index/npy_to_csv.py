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

    if not os.path.exists(root_path+'/ratio_bud_N'):
        os.makedirs(root_path+'/ratio_bud_N')
        
    if not os.path.exists(root_path+'/ratio_bud_P'):
        os.makedirs(root_path+'/ratio_bud_P')

    colorlist = ( '#000000','#cb00f5', '#e50000','#e78ea5','#f97306','#ffdf22','#7b5804',
                 '#15b01a', '#0f4026','#98f6b0','#0343df','#738595')
    bins_num = 5
    bins_range = np.arange(0,1.1,1/bins_num)#
    bins_center = np.arange(0,1,1/bins_num)+0.5/bins_num
    tick_label = ['0:0.2','0.2:0.4','0.4:0.6','0.6:0.8','0.8:1']
    bins_range_2 = np.arange(-1,0.1,1/bins_num)
    bins_center_2 = np.arange(-1,0,1/bins_num)+0.5/bins_num
    tick_label_2 = ['-1:-0.8','-0.8:-0.6','-0.6:-0.4','-0.4:-0.2','-0.2:0']
    
    #TODO: change the clusters for different labels

    ratio_method = "only_diff"

    for clusters in ["celltype.rpca.merge","celltype"]:
        for data in data_names:
            ratio_all = np.load(root_path+'/ratio_npy_bud_N/'+data+"--ratio_{}-bins_num{}_{}.npy".format(ratio_method,bins_num,clusters))
            ratio_df = pd.DataFrame(ratio_all)
            ratio_df.index = tick_label
            ratio_df.to_csv(root_path+'/ratio_csv_bud_N/'+data+"--ratio-N--{}-bins_num{}_{}.csv".format(ratio_method,bins_num,clusters))
    
    ratio_method = "green-magenta"
    for clusters in ["celltype.rpca.merge","celltype"]:
        for data in data_names:               
            ratio_all = np.load(root_path+'/ratio_npy_bud_P/'+data+"--ratio_{}-bins_num{}_{}.npy".format(ratio_method,bins_num,clusters))
            ratio_df = pd.DataFrame(ratio_all)
            ratio_df.index = tick_label_2
            ratio_df.to_csv(root_path+'/ratio_csv_bud_P/'+data+"--ratio-{}-bins_num{}_{}.csv".format(ratio_method,bins_num,clusters))
            
