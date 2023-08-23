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
                                                assay=NULL,
                                                LRname = LRname){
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
  # read all spatial interaction scores from all datasets
  print("collet the S3 from each dataset...")
  for(dataset in c(ctrl_name,case_name)){
    data_folders = paste0(data_dir,dataset,'/')
    print(dataset)
    bo_test<-readRDS(paste0(data_folders,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name,"_assay_",assay,LRname,".rds"))
    spatial_all_scores<-bo_test@graphs[[spatial_network_name]][['SpatialSignalingScore']][[cluster_column]]
    spatial_all_scores<-spatial_all_scores[spatial_all_scores$LR_cell_comb %in% combn_DT$LR_cell_comb,]
    spatial_all_scores$LR_CC <- paste0(spatial_all_scores$LR_comb,'---',spatial_all_scores$LR_cell_comb)
    
    #initialize all being NA
    score_all_dataset[[dataset]]=NA
    score_all_dataset[[dataset]][match( spatial_all_scores$LR_CC,score_all_dataset$LR_CC)] = spatial_all_scores$SpatialSignalingScore
  }
  print("calculate mean_case, mean_ctrl, mean_diff...")
  # mean of case -mean of ctrl=mean difference
  score_all_dataset$mean_ctrl = rowMeans(score_all_dataset[,colnames(score_all_dataset) %in% ctrl_name],na.rm=TRUE)
  score_all_dataset$std_ctrl = apply(score_all_dataset[,colnames(score_all_dataset) %in% ctrl_name],1,sd,na.rm=TRUE)
  score_all_dataset$mean_case = rowMeans(score_all_dataset[,colnames(score_all_dataset) %in% case_name],na.rm=TRUE)
  score_all_dataset$std_case = apply(score_all_dataset[,colnames(score_all_dataset) %in% case_name],1,sd,na.rm=TRUE)
  score_all_dataset$mean_diff = score_all_dataset$mean_case-score_all_dataset$mean_ctrl
  score_all_dataset = score_all_dataset[score_all_dataset$mean_ctrl!=0.0|score_all_dataset$mean_case!=0.0,]
  score_all_dataset = score_all_dataset[!is.na(score_all_dataset$std_ctrl),]
  score_all_dataset = score_all_dataset[!is.na(score_all_dataset$std_case),]
  
  # png(paste0(data_dir_ttest,assay,"_hist of mean_ctrl.png"),height=1000,width=1000)
  # hist(score_all_dataset$mean_ctrl,breaks=10000,xlim=c(0,100))
  # dev.off()
  # png(paste0(data_dir_ttest,assay,"_hist of mean_case.png"),height=1000,width=1000)
  # hist(score_all_dataset$mean_case,breaks=10000,xlim=c(0,100))
  # dev.off()
  # png(paste0(data_dir_ttest,assay,"_hist of mean_ctrl_0-10.png"),height=1000,width=1000)
  # hist(score_all_dataset$mean_ctrl,breaks=100000,xlim=c(0,10))
  # dev.off()
  # png(paste0(data_dir_ttest,assay,"_hist of mean_case_0-10.png"),height=1000,width=1000)
  # hist(score_all_dataset$mean_case,breaks=100000,xlim=c(0,10))
  # dev.off()
  # png(paste0(data_dir_ttest,assay,"_hist of mean_diff.png"),height=1000,width=1000)
  # hist(score_all_dataset$mean_diff,breaks=10000,xlim=c(-5,5))
  # dev.off()
  # 
  # lr=t(as.data.frame(strsplit(score_all_dataset$LR_comb,'--')))
  # 
  # score_all_dataset = score_all_dataset[! lr[,1] %in%gene.list,]
  # score_all_dataset = score_all_dataset[! lr[,2] %in%gene.list,]
  # png(paste0(data_dir_ttest,assay,"_hist of mean_diff_rest gene.png"),height=1000,width=1000)
  # hist(score_all_dataset$mean_diff,breaks=5000,xlim=c(-5,5))
  # dev.off()
  score_all_dataset$W = score_all_dataset$p.value = 
     score_all_dataset$p.adjust = score_all_dataset$p.adjust.BH = NA
  
  score_all_dataset$mean_diff_normalized = NA
  #saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_AllSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
  #score_all_dataset<-readRDS(paste0(root_dir,'ttest/',save.id,'_AllSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
  #remove the row only have one or zero expressed
  
  library(foreach)
  library(doParallel)
  print("normalize mean_diff...")
  
  #setup parallel backend to use many processors
  cores=detectCores()
  cl <- makeCluster(cores[1]-1) #not to overload your computer
  registerDoParallel(cl)
  
   # normalize mean difference S4 for each ligand receptor pair
  lig.rep = unique(score_all_dataset$LR_comb)
  score_all_dataset <- foreach(i=1:length(lig.rep), .combine=rbind) %dopar% {
    tempMatrix = score_all_dataset[score_all_dataset$LR_comb==lig.rep[i],]
    sum_mean_ctrl = sum(tempMatrix$mean_ctrl)
    sum_mean_case = sum(tempMatrix$mean_case)
    sum_mean = (sum_mean_case+sum_mean_ctrl)/2
    tempMatrix$mean_diff_normalized = tempMatrix$mean_diff/sum_mean
    tempMatrix
  }
  stopCluster(cl)
  # 
  # png(paste0(data_dir_ttest,assay,"_hist of NMD.png"),height=1000,width=1000)
  # hist(score_all_dataset$mean_diff_normalized,breaks=10000,xlim=c(-0.01,0.01))
  # dev.off()
  
  #score_all_dataset = score_all_dataset[abs(score_all_dataset$mean_diff_normalized)>0.001,]
  
  print("calculate pvalue...")
  cores=detectCores()
  cl <- makeCluster(cores[1]-1) #not to overload your computer
  registerDoParallel(cl)
  
  #start<- Sys.time()
  print(nrow(score_all_dataset))
  iter = floor(nrow(score_all_dataset)/1000)
  temp <- foreach(i=1:iter, .combine=rbind) %dopar% {
    tempMatrix = score_all_dataset[(1000*(i-1)+1):(1000*i),]
    for (j in c(1:nrow(tempMatrix))){
    # do wilcox.test on each row (per lig-rep per celltype pair)
    test=wilcox.test(as.numeric(tempMatrix[j,colnames(tempMatrix) %in% ctrl_name]),as.numeric(tempMatrix[j,colnames(tempMatrix) %in% case_name]),na.action=na.omit)
    tempMatrix[j,'W']  = test$statistic[['W']]
    tempMatrix[j,'p.value'] = test$p.value
    }
    tempMatrix 
  }
  #print( Sys.time() - start )
  #stop cluster
  stopCluster(cl)
  if (nrow(score_all_dataset)>(1000*iter+1)){
  tempMatrix = score_all_dataset[(1000*iter+1):nrow(score_all_dataset),]
  for (j in c(1:nrow(tempMatrix))){
    # do wilcox.test on each row (per lig-rep per celltype pair)
    test=wilcox.test(as.numeric(tempMatrix[j,colnames(tempMatrix) %in% ctrl_name]),as.numeric(tempMatrix[j,colnames(tempMatrix) %in% case_name]),na.action=na.omit)
    tempMatrix[j,'W']  = test$statistic[['W']]
    tempMatrix[j,'p.value'] = test$p.value
  }
  score_all_dataset = rbind(temp,tempMatrix )
  }else score_all_dataset = temp
  
  celltype_pairs = unique(score_all_dataset$LR_cell_comb)
  temp = c()
for (i in 1:length(celltype_pairs)){
    tempMatrix = score_all_dataset[score_all_dataset$LR_cell_comb==celltype_pairs[i],]
    print(celltype_pairs[i])
    # adjust p value use fdrtool
    corrected <- fdrtool(tempMatrix$p.value, statistic= "pvalue", plot = T)
    tempMatrix$p.adjust= corrected$qval
    # adjust p value use BH method
    tempMatrix$p.adjust.BH= p.adjust( tempMatrix$p.value, method='BH')
    
    temp = rbind(temp,tempMatrix )
  }
  #stop cluster
  #saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
  #score_all_dataset<-readRDS(paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_8_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
  score_all_dataset=temp
  return (score_all_dataset)
  
}