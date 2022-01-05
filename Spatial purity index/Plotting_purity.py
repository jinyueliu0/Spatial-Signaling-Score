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
    #label transfer:"cellgroups.rpcaA". Denovo clustering:"cellgroupsA"
    clusters = "celltype.rpca.merge"
    # ratio_method is 2, dont need to change
    ratio_method = "only_diff"

    if True:
        # for N: ExN-deep and ExN-diff
        #visualize the ratio for ctrl and case separately
        plt.figure()
        i=-1
        for data in ctrl_name:
            i+=1
            ratio_all = np.load(root_path+'/ratio_npy_bud_N/'+data+"--ratio_{}-bins_num{}_{}.npy".format(ratio_method,bins_num,clusters))
            ratio = np.nanmean(ratio_all,axis=1)
            ratio_std = np.nanstd(ratio_all,axis=1)/np.sqrt(ratio_all.shape[1]-1)
            plt.errorbar(bins_center,ratio,ratio_std,alpha=0.5,fmt='o--',color =colorlist[i])
        plt.ylim(-1,1)     
        plt.xticks(bins_center,tick_label)
        plt.legend(ctrl_name,bbox_to_anchor=(1.02,1), loc=2, borderaxespad=0.)
        plt.axhline(y=0, color='k', linestyle='-')
        plt.xlabel('distance')
        plt.ylabel('ratio')
        plt.savefig(root_path+'/ratio_bud_N/bud_ratio_{}_ctrl_{}.png'.format(ratio_method,clusters),dpi=100,bbox_inches='tight')
        
        plt.figure()
        for data in case_name:
            i+=1
            ratio_all = np.load(root_path+'/ratio_npy_bud_N/'+data+"--ratio_{}-bins_num{}_{}.npy".format(ratio_method,bins_num,clusters))
            ratio = np.nanmean(ratio_all,axis=1)
            ratio_std = np.nanstd(ratio_all,axis=1)/np.sqrt(ratio_all.shape[1]-1)
            plt.errorbar(bins_center,ratio,ratio_std,alpha=0.5,fmt='o--',color =colorlist[i])
        plt.ylim(-1,1)  
        plt.xticks(bins_center,tick_label)
        plt.legend(case_name,bbox_to_anchor=(1.02,1), loc=2, borderaxespad=0.)
        plt.axhline(y=0, color='k', linestyle='-')
        plt.xlabel('distance')
        plt.ylabel('ratio')
        plt.savefig(root_path+'/ratio_bud_N/bud_ratio_{}_case_{}.png'.format(ratio_method,clusters),dpi=100, bbox_inches='tight')
        
        #visualize the ratio of ctrl and case mean and standard deviation
        plt.figure()
        pvalues = pd.DataFrame(index = ['pvalue'], columns = np.arange(bins_num))
        ratio_df = pd.DataFrame(index = np.arange(bins_num), columns = ["ctrl_mean","ctrl_ste","case_mean","case_ste","p.value"])

        
        ratio_all = np.load(root_path+'/ratio_npy_bud_N/'+case_name[0]+"--ratio_{}-bins_num{}_{}.npy".format(ratio_method,bins_num,clusters))
        ratio_mean_all_case = np.nanmean(ratio_all,axis=1)
        
        for data in case_name[1:]:
            ratio_all = np.load(root_path+'/ratio_npy_bud_N/'+data+"--ratio_{}-bins_num{}_{}.npy".format(ratio_method,bins_num,clusters))
            ratio_mean_all_case = np.vstack((ratio_mean_all_case,np.nanmean(ratio_all,axis=1)))        
        ratio = np.nanmean(ratio_mean_all_case,axis=0)
        ratio_std = np.nanstd(ratio_mean_all_case,axis=0)/np.sqrt(ratio_mean_all_case.shape[0]-1)
        ratio_df['case_mean'] = ratio
        ratio_df['case_ste'] = ratio_std
        plt.errorbar(bins_center,ratio,ratio_std,alpha=0.5,fmt='o--')

        ratio_all = np.load(root_path+'/ratio_npy_bud_N/'+ctrl_name[0]+"--ratio_{}-bins_num{}_{}.npy".format(ratio_method,bins_num,clusters))
        ratio_mean_all_ctrl = np.nanmean(ratio_all,axis=1)
        for data in ctrl_name[1:]:
            ratio_all = np.load(root_path+'/ratio_npy_bud_N/'+data+"--ratio_{}-bins_num{}_{}.npy".format(ratio_method,bins_num,clusters))
            ratio_mean_all_ctrl = np.vstack((ratio_mean_all_ctrl,np.nanmean(ratio_all,axis=1)))
        ratio = np.nanmean(ratio_mean_all_ctrl,axis=0)
        ratio_std = np.nanstd(ratio_mean_all_ctrl,axis=0)/np.sqrt(ratio_mean_all_ctrl.shape[0]-1)
        ratio_df['ctrl_mean'] = ratio
        ratio_df['ctrl_ste'] = ratio_std
        plt.errorbar(bins_center,ratio,ratio_std,alpha=0.5,fmt='o--')
        
        plt.legend(['case','ctrl'])
        plt.xlim(0,1)
        plt.xticks(bins_center,tick_label)
        plt.axhline(y=0, color='k', linestyle='-')

        plt.xlabel('distance')
        plt.ylabel('ratio')   
        plt.savefig(root_path+'/ratio_bud_N/bud_ratio_{}_case_vs_ctrl_{}.png'.format(ratio_method,clusters),dpi=100)
        
        
        for i in range(bins_num):
            ttest = stats.ttest_ind(ratio_mean_all_ctrl[:,i],ratio_mean_all_case[:,i],equal_var=False)
            pvalues.loc['pvalue',i] = ttest.pvalue
            ratio_df.loc[i,'p.value'] = ttest.pvalue
        pvalues.to_csv(root_path+'/ratio_bud_N/bud_ratio_{}_p_value_case_vs_ctrl_{}.csv'.format(ratio_method,clusters))
        ratio_df.index = tick_label

        ratio_df.to_csv(root_path+'/ratio_csv_bud_N/Summary_bud_ratio_N-{}_p_value_case_vs_ctrl_{}.csv'.format(ratio_method,clusters))

    #--------------------------- RG-------
    #visualize the ratio for ctrl and case separately
    ratio_method = "green-magenta"
    if True:
        plt.figure()
        i=-1
        for data in ctrl_name:
            i+=1
            ratio_all = np.load(root_path+'/ratio_npy_bud_P/'+data+"--ratio_{}-bins_num{}_{}.npy".format(ratio_method,bins_num,clusters))
            ratio = np.nanmean(ratio_all,axis=1)
            ratio_std = np.nanstd(ratio_all,axis=1)/np.sqrt(ratio_all.shape[1]-1)
            plt.errorbar(bins_center_2,ratio,ratio_std,alpha=0.5,fmt='o--',color =colorlist[i])
        plt.ylim(-1,1)    
        plt.xticks(bins_center_2,tick_label_2)
        plt.legend(ctrl_name,bbox_to_anchor=(1.02,1), loc=2, borderaxespad=0.)
        plt.axhline(y=0, color='k', linestyle='-')
        plt.xlabel('distance')
        plt.ylabel('ratio')
        plt.savefig(root_path+'/ratio_bud_P/bud_ratio_{}_ctrl_{}_P.png'.format(ratio_method,clusters),dpi=100,bbox_inches='tight')
        
        plt.figure()
        for data in case_name:
            i+=1
            ratio_all = np.load(root_path+'/ratio_npy_bud_P/'+data+"--ratio_{}-bins_num{}_{}.npy".format(ratio_method,bins_num,clusters))
            ratio = np.nanmean(ratio_all,axis=1)
            ratio_std = np.nanstd(ratio_all,axis=1)/np.sqrt(ratio_all.shape[1]-1)
            plt.errorbar(bins_center_2,ratio,ratio_std,alpha=0.5,fmt='o--',color =colorlist[i])
        plt.ylim(-1,1)    
        plt.xticks(bins_center_2,tick_label_2)
        plt.legend(case_name,bbox_to_anchor=(1.02,1), loc=2, borderaxespad=0.)
        plt.axhline(y=0, color='k', linestyle='-')
        plt.xlabel('distance')
        plt.ylabel('ratio')
        plt.savefig(root_path+'/ratio_bud_P/bud_ratio_{}_case_{}_P.png'.format(ratio_method,clusters),dpi=100, bbox_inches='tight')
        #visualize the ratio of ctrl and case mean and standard deviation

        plt.figure()
        pvalues = pd.DataFrame(index = ['pvalue'], columns = np.arange(bins_num))
        ratio_df = pd.DataFrame(index = np.arange(bins_num), columns = ["ctrl_mean","ctrl_ste","case_mean","case_ste","p.value"])

        ratio_all = np.load(root_path+'/ratio_npy_bud_P/'+case_name[0]+"--ratio_{}-bins_num{}_{}.npy".format(ratio_method,bins_num,clusters))
        ratio_mean_all_case = np.nanmean(ratio_all,axis=1)

        for data in case_name[1:]:
            ratio_all = np.load(root_path+'/ratio_npy_bud_P/'+data+"--ratio_{}-bins_num{}_{}.npy".format(ratio_method,bins_num,clusters))
            ratio_mean_all_case = np.vstack((ratio_mean_all_case,np.nanmean(ratio_all,axis=1)))        
        ratio = np.nanmean(ratio_mean_all_case,axis=0)
        ratio_std = np.nanstd(ratio_mean_all_case,axis=0)/np.sqrt(ratio_mean_all_case.shape[0]-1)
        ratio_df['case_mean'] = ratio
        ratio_df['case_ste'] = ratio_std
        plt.errorbar(bins_center_2,ratio,ratio_std,alpha=0.5,fmt='o--')

        ratio_all = np.load(root_path+'/ratio_npy_bud_P/'+ctrl_name[0]+"--ratio_{}-bins_num{}_{}.npy".format(ratio_method,bins_num,clusters))
        ratio_mean_all_ctrl = np.nanmean(ratio_all,axis=1)
        for data in ctrl_name[1:]:
            ratio_all = np.load(root_path+'/ratio_npy_bud_P/'+data+"--ratio_{}-bins_num{}_{}.npy".format(ratio_method,bins_num,clusters))
            ratio_mean_all_ctrl = np.vstack((ratio_mean_all_ctrl,np.nanmean(ratio_all,axis=1)))
        ratio = np.nanmean(ratio_mean_all_ctrl,axis=0)
        ratio_std = np.nanstd(ratio_mean_all_ctrl,axis=0)/np.sqrt(ratio_mean_all_ctrl.shape[0]-1)
        ratio_df['ctrl_mean'] = ratio
        ratio_df['ctrl_ste'] = ratio_std
        plt.errorbar(bins_center_2,ratio,ratio_std,alpha=0.5,fmt='o--')
        
        plt.legend(['case','ctrl'])
        plt.xticks(bins_center_2,tick_label_2)
        plt.ylim(-1,1)    
        plt.axhline(y=0, color='k', linestyle='-')

        plt.xlabel('distance')
        plt.ylabel('ratio')   
        plt.savefig(root_path+'/ratio_bud_P/bud_ratio_{}_case_vs_ctrl_{}_P.png'.format(ratio_method,clusters),dpi=100)

        for i in range(bins_num):
            ttest = stats.ttest_ind(ratio_mean_all_ctrl[:,i],ratio_mean_all_case[:,i],equal_var=False)
            pvalues.loc['pvalue',i] = ttest.pvalue
            ratio_df.loc[i,'p.value'] = ttest.pvalue

        pvalues.to_csv(root_path+'/ratio_bud_P/bud_ratio_{}_p_value_case_vs_ctrl_{}.csv'.format(ratio_method,clusters))
        ratio_df.index = tick_label_2

        ratio_df.to_csv(root_path+'/ratio_csv_bud_P/Summary_bud_ratio_{}_p_value_case_vs_ctrl_{}.csv'.format(ratio_method,clusters))
