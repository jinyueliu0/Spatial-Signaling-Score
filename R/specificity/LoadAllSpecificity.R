# function to load specificity for all dataset and calculate the mean specificity for case and control
# input: mFISH seurat object, with celltypes columns, assay, slots, networks, data directors
#        case and control dataset name
#        shortlist celltype pairs and ligand-receptor pairs
# output:ligand-receptor celltype pairs with all specificity and it's mean control and mean case

LoadAllSpecificity<-function(case_name=NULL,
                             ctrl_name=NULL,
                             selected_pairs = NULL, # shortlist ligand-receptor pairs
                             cluster_column = NULL,
                             selected_cluster_pairs = NULL, # shortlist celltype pairs
                             spatial_network_name = NULL,
                             data_dir = NULL,
                             save.id = NULL,
                             assay=NULL){
  # function to load specificity for all dataset and calculate the mean specificity for case and control
  
  library(fdrtool)
  # get all combination of celltype pairs
  combn_DT <- transpose(as.data.frame(strsplit(selected_cluster_pairs, split = "--")))
  
  colnames(combn_DT) = c('sender','receiver')
  combn_DT$LR_cell_comb = paste0(combn_DT$sender,'--',combn_DT$receiver)
  # specificities------------------------------
  # create a data.frame saving specificities and t-test results, each row is per lig-rep per celltype pair
  specificity_all_dataset = as.data.frame(expand.grid(combn_DT$LR_cell_comb,selected_pairs$LR_comb))
  colnames(specificity_all_dataset) = c("LR_cell_comb","LR_comb")
  specificity_all_dataset$LR_cell_comb = as.character(specificity_all_dataset$LR_cell_comb)
  specificity_all_dataset$LR_comb = as.character(specificity_all_dataset$LR_comb)
  specificity_all_dataset$LR_CC = paste0(specificity_all_dataset$LR_comb,'---',specificity_all_dataset$LR_cell_comb)
  # read all specificities from 12 datasets
  for(dataset in c(ctrl_name,case_name)){
    data_folders = paste0(data_dir,dataset,'/')
    bo_test<-readRDS(paste0(data_folders,save.id,"_Seurat_object_specificity",spatial_network_name,"_assay_",assay,".rds"))
    spatial_all_scores<-bo_test@graphs[[spatial_network_name]][['specificity']][[cluster_column]]
    spatial_all_scores<-spatial_all_scores[spatial_all_scores$LR_cell_comb %in% combn_DT$LR_cell_comb,]
    spatial_all_scores$LR_CC <- paste0(spatial_all_scores$LR_comb,'---',spatial_all_scores$LR_cell_comb)
    
    #initialize all being NA
    specificity_all_dataset[[dataset]]=NA
    # choose the rows (lig-rep-- celltype pair) which have specificities in this dataset
    index = specificity_all_dataset$LR_CC %in% spatial_all_scores$LR_CC
    specificity_all_dataset_in = specificity_all_dataset[index,]
    specificity_all_dataset_not = specificity_all_dataset[!index,]
    #save the specificities of this dataset into data.frame
    data.table::setorder(spatial_all_scores, LR_CC)
    data.table::setorder(specificity_all_dataset_in, LR_CC)
    specificity_all_dataset_in[[dataset]] = spatial_all_scores$LR_specificity
    #combine data with or wo the specificity
    specificity_all_dataset = rbind(specificity_all_dataset_in,specificity_all_dataset_not)
  }
  # mean of ctrl-mean of case=mean difference
  specificity_all_dataset$mean_ctrl = rowMeans(specificity_all_dataset[,colnames(specificity_all_dataset) %in% ctrl_name],na.rm=TRUE)
  specificity_all_dataset$std_ctrl = apply(specificity_all_dataset[,colnames(specificity_all_dataset) %in% ctrl_name],1,sd,na.rm=TRUE)
  specificity_all_dataset$mean_case = rowMeans(specificity_all_dataset[,colnames(specificity_all_dataset) %in% case_name],na.rm=TRUE)
  specificity_all_dataset$std_case = apply(specificity_all_dataset[,colnames(specificity_all_dataset) %in% case_name],1,sd,na.rm=TRUE)
  specificity_all_dataset$mean_diff = specificity_all_dataset$mean_case-specificity_all_dataset$mean_ctrl
  specificity_all_dataset = specificity_all_dataset[specificity_all_dataset$mean_ctrl!=0.0|specificity_all_dataset$mean_case!=0.0,]
  #remove the row only have one or zero expressed
  specificity_all_dataset = specificity_all_dataset[!is.na(specificity_all_dataset$std_ctrl),]
  specificity_all_dataset = specificity_all_dataset[!is.na(specificity_all_dataset$std_case),]
  return (specificity_all_dataset)
  
}