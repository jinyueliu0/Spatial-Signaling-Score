# function to find differential spatial signaling scores
# input: mFISH seurat object, with celltypes columns, assay, slots, networks, data directors
#        case and control dataset name
#        shortlist celltype pairs and ligand-receptor pairs
# output:ligand-receptor celltype pairs with all specificity and it's mean control and mean case
#        and the adjust P value of ttest and normalized mean difference

FindDifferentialSpatialSignalingScore<-function(case_name=NULL,
                                      ctrl_name=NULL,
                                      selected_pairs = NULL, # shortlist ligand-receptor pairs
                                      cluster_column = NULL,
                                      selected_cluster_pairs = NULL, # shortlist celltype pairs
                                      spatial_network_name = NULL,
                                      data_dir = NULL,
                                      save.id = 2,
                                      assay=NULL){
  library(fdrtool)
  # get all combination of celltype pairs
  combn_DT <- transpose(as.data.frame(strsplit(selected_cluster_pairs, split = "--")))
  
  colnames(combn_DT) = c('sender','receiver')
  combn_DT$LR_cell_comb = paste0(combn_DT$sender,'--',combn_DT$receiver)
  # spatial interaction scores------------------------------
  # create a data.frame saving spatial interaction scores and t-test results, each row is per lig-rep per celltype pair
  score_all_dataset = as.data.frame(expand.grid(combn_DT$LR_cell_comb,selected_pairs$LR_comb))
  colnames(score_all_dataset) = c("LR_cell_comb","LR_comb")
  score_all_dataset$LR_cell_comb = as.character(score_all_dataset$LR_cell_comb)
  score_all_dataset$LR_comb = as.character(score_all_dataset$LR_comb)
  score_all_dataset$LR_CC = paste0(score_all_dataset$LR_comb,'---',score_all_dataset$LR_cell_comb)
  # read all spatial interaction scores from 12 datasets
  for(dataset in c(ctrl_name,case_name)){
    data_folders = paste0(data_dir,dataset,'/')
    bo_test<-readRDS(paste0(data_folders,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name,"_assay_",assay,".rds"))
    spatial_all_scores<-bo_test@graphs[[spatial_network_name]][['SpatialSignalingScore']][[cluster_column]]
    spatial_all_scores<-spatial_all_scores[spatial_all_scores$LR_cell_comb %in% combn_DT$LR_cell_comb,]
    spatial_all_scores$LR_CC <- paste0(spatial_all_scores$LR_comb,'---',spatial_all_scores$LR_cell_comb)
    
    #initialize all being NA
    score_all_dataset[[dataset]]=NA
    # choose the rows (lig-rep-- celltype pair) which have spatial interaction scores in this dataset
    index = score_all_dataset$LR_CC %in% spatial_all_scores$LR_CC
    score_all_dataset_in = score_all_dataset[index,]
    score_all_dataset_not = score_all_dataset[!index,]
    #save the spatial interaction scores of this dataset into data.frame
    data.table::setorder(spatial_all_scores, LR_CC)
    data.table::setorder(score_all_dataset_in, LR_CC)
    score_all_dataset_in[[dataset]] = spatial_all_scores$SpatialSignalingScore
    #combine data with or wo the specificity
    score_all_dataset = rbind(score_all_dataset_in,score_all_dataset_not)
  }
  # mean of case -mean of ctrl=mean difference
  score_all_dataset$mean_ctrl = rowMeans(score_all_dataset[,colnames(score_all_dataset) %in% ctrl_name],na.rm=TRUE)
  score_all_dataset$std_ctrl = apply(score_all_dataset[,colnames(score_all_dataset) %in% ctrl_name],1,sd,na.rm=TRUE)
  score_all_dataset$mean_case = rowMeans(score_all_dataset[,colnames(score_all_dataset) %in% case_name],na.rm=TRUE)
  score_all_dataset$std_case = apply(score_all_dataset[,colnames(score_all_dataset) %in% case_name],1,sd,na.rm=TRUE)
  score_all_dataset$mean_diff = score_all_dataset$mean_case-score_all_dataset$mean_ctrl
  score_all_dataset = score_all_dataset[score_all_dataset$mean_ctrl!=0.0|score_all_dataset$mean_case!=0.0,]
  #remove the row only have one or zero expressed
  score_all_dataset = score_all_dataset[!is.na(score_all_dataset$std_ctrl),]
  score_all_dataset = score_all_dataset[!is.na(score_all_dataset$std_case),]
  #initialize
  score_all_dataset$t = score_all_dataset$p.value = 
    score_all_dataset$df = score_all_dataset$p.adjust = score_all_dataset$p.adjust.BH = NA
  
  score_all_dataset$mean_diff_normalized = NA
  # normalize mean difference specific for each ligand receptor pair
  for (lig.rep in unique(score_all_dataset$LR_comb)){
    temp = score_all_dataset[score_all_dataset$LR_comb==lig.rep,]
    sum_mean_ctrl = sum(temp$mean_ctrl)
    sum_mean_case = sum(temp$mean_case)
    sum_mean = (sum_mean_case+sum_mean_ctrl)/2
    score_all_dataset$mean_diff_normalized[score_all_dataset$LR_comb==lig.rep] = score_all_dataset$mean_diff[score_all_dataset$LR_comb==lig.rep]/sum_mean
  }
  
  # do t-test on each row (per lig-rep per celltype pair)
  for (row in 1:nrow(score_all_dataset)) {
    ttest=t.test(score_all_dataset[row,colnames(score_all_dataset) %in% ctrl_name],score_all_dataset[row,colnames(score_all_dataset) %in% case_name],na.action=na.omit)
    score_all_dataset$t[row] = ttest$statistic[['t']]
    score_all_dataset$p.value[row] = ttest$p.value
    score_all_dataset$df[row] = ttest$parameter[['df']]
  }
  #adjust p value
  for (celltype_pairs in unique(score_all_dataset$LR_cell_comb)){
    # adjust p value use fdrtool
    corrected <- fdrtool(score_all_dataset$p.value[score_all_dataset$LR_cell_comb==celltype_pairs], statistic= "pvalue", plot = T)
    score_all_dataset$p.adjust[score_all_dataset$LR_cell_comb==celltype_pairs] = corrected$pval
    # adjust p value use BH method
    score_all_dataset$p.adjust.BH[score_all_dataset$LR_cell_comb==celltype_pairs] = p.adjust( score_all_dataset$p.value[score_all_dataset$LR_cell_comb==celltype_pairs], method='BH')
    
  }
  
  return (score_all_dataset)
  
}