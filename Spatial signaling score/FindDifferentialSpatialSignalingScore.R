# function to find differential spatial signaling scores (differential S3)
# input: mFISH seurat object, with cell identity columns, assay, slots, networks, data directories, case and control dataset name, shortlist cell identity pairs and ligand-receptor pairs
# output: for all ligand-receptors and all cell identity pairs, S3 for each dataset and its differential S3 and normalized differential S3 with the adjusted P value from wilcoxon test 

FindDifferentialSpatialSignalingScore<-function(case_name=NULL,
                                                ctrl_name=NULL,
                                                selected_pairs = NULL, # shortlist ligand-receptor pairs
                                                cluster_column = NULL,
                                                selected_cluster_pairs = NULL, # shortlist cell identity pairs
                                                spatial_network_name = NULL,
                                                data_dir = NULL,
                                                save.id = 2,
                                                assay=NULL,
                                                LRname = LRname){
  library(fdrtool)
  
  #--- get all combination of cell identity pairs ---
  combn_DT <- transpose(as.data.frame(strsplit(selected_cluster_pairs, split = "--")))
  colnames(combn_DT) = c('sender','receiver')
  combn_DT$LR_cell_comb = paste0(combn_DT$sender,'--',combn_DT$receiver)
  
  #--- create a dataframe to save S3 and wilcoxon test results. each row is per ligand-receptor pair per cell identity pair ---
  score_all_dataset = as.data.frame(expand.grid(combn_DT$LR_cell_comb,selected_pairs$LR_comb))
  colnames(score_all_dataset) = c("LR_cell_comb","LR_comb")
  score_all_dataset$LR_cell_comb = as.character(score_all_dataset$LR_cell_comb)
  score_all_dataset$LR_comb = as.character(score_all_dataset$LR_comb)
  score_all_dataset$LR_CC = paste0(score_all_dataset$LR_comb,'---',score_all_dataset$LR_cell_comb)
  
  #--- retrieve S3 from all datasets ---
  print("collet the S3 from each dataset...")
  for(dataset in c(ctrl_name,case_name)){
    data_folders = paste0(data_dir,dataset,'/')
    print(dataset)
    bo_test<-readRDS(paste0(data_folders,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name,"_assay_",assay,LRname,".rds"))
    spatial_all_scores<-bo_test@graphs[[spatial_network_name]][['SpatialSignalingScore']][[cluster_column]]
    spatial_all_scores<-spatial_all_scores[spatial_all_scores$LR_cell_comb %in% combn_DT$LR_cell_comb,]
    spatial_all_scores$LR_CC <- paste0(spatial_all_scores$LR_comb,'---',spatial_all_scores$LR_cell_comb)
    
    score_all_dataset[[dataset]]=NA
    score_all_dataset[[dataset]][match( spatial_all_scores$LR_CC,score_all_dataset$LR_CC)] = spatial_all_scores$SpatialSignalingScore
  }
  print("calculate mean case, mean ctrl, differential_S3...")
  
  #--- mean of case - mean of ctrl = differential_S3 ---
  score_all_dataset$mean_ctrl = rowMeans(score_all_dataset[,colnames(score_all_dataset) %in% ctrl_name],na.rm=TRUE)
  score_all_dataset$std_ctrl = apply(score_all_dataset[,colnames(score_all_dataset) %in% ctrl_name],1,sd,na.rm=TRUE)
  score_all_dataset$mean_case = rowMeans(score_all_dataset[,colnames(score_all_dataset) %in% case_name],na.rm=TRUE)
  score_all_dataset$std_case = apply(score_all_dataset[,colnames(score_all_dataset) %in% case_name],1,sd,na.rm=TRUE)
  score_all_dataset$differential_S3 = score_all_dataset$mean_case-score_all_dataset$mean_ctrl
  score_all_dataset = score_all_dataset[score_all_dataset$mean_ctrl!=0.0|score_all_dataset$mean_case!=0.0,]
  score_all_dataset = score_all_dataset[!is.na(score_all_dataset$std_ctrl),]
  score_all_dataset = score_all_dataset[!is.na(score_all_dataset$std_case),]
    

  library(foreach)
  library(doParallel)
  print("calculate differential S3 ...")
  
  #--- setup parallel backend to use multiple processors ---
  cores=detectCores()
  cl <- makeCluster(cores[1]-1) # not to overload your computer
  registerDoParallel(cl)
  
  #--- normalize differential_S3 for each ligand receptor pair and get normalized differential S3 ---
  score_all_dataset$differential_S3_normalized  = NA 
  lig.rep = unique(score_all_dataset$LR_comb)
  score_all_dataset <- foreach(i=1:length(lig.rep), .combine=rbind) %dopar% {
    tempMatrix = score_all_dataset[score_all_dataset$LR_comb==lig.rep[i],]
    sum_mean_ctrl = sum(tempMatrix$mean_ctrl)
    sum_mean_case = sum(tempMatrix$mean_case)
    sum_mean = (sum_mean_case+sum_mean_ctrl)/2
    tempMatrix$differential_S3_normalized  = tempMatrix$differential_S3/sum_mean
    tempMatrix
  }
  stopCluster(cl)

  
  print("do wilcox.test and calculate pvalue...")
  score_all_dataset$W = score_all_dataset$p.value =score_all_dataset$p.adjust = NA
  
  #--- setup parallel backend to use many processors ---
  cores=detectCores()
  cl <- makeCluster(cores[1]-1) # not to overload your computer
  registerDoParallel(cl)
  
  print(nrow(score_all_dataset))
  iter = floor(nrow(score_all_dataset)/1000)
  temp <- foreach(i=1:iter, .combine=rbind) %dopar% {
    tempMatrix = score_all_dataset[(1000*(i-1)+1):(1000*i),]
    for (j in c(1:nrow(tempMatrix))){
    # do wilcox.test on each row (per ligand-receptor pair per cell identity pair)
    test=wilcox.test(as.numeric(tempMatrix[j,colnames(tempMatrix) %in% ctrl_name]),as.numeric(tempMatrix[j,colnames(tempMatrix) %in% case_name]),na.action=na.omit)
    tempMatrix[j,'W']  = test$statistic[['W']]
    tempMatrix[j,'p.value'] = test$p.value
    }
    tempMatrix 
  }

  stopCluster(cl)
  if (nrow(score_all_dataset)>(1000*iter+1)){
  tempMatrix = score_all_dataset[(1000*iter+1):nrow(score_all_dataset),]
  for (j in c(1:nrow(tempMatrix))){
    #--- do wilcoxon test on each row (per ligand-receptor per cell identity pair) ---
    test=wilcox.test(as.numeric(tempMatrix[j,colnames(tempMatrix) %in% ctrl_name]),as.numeric(tempMatrix[j,colnames(tempMatrix) %in% case_name]),na.action=na.omit)
    tempMatrix[j,'W']  = test$statistic[['W']]
    tempMatrix[j,'p.value'] = test$p.value
  }
  score_all_dataset = rbind(temp,tempMatrix )
  }else score_all_dataset = temp

  print("adjust pvalue using fdrtool...")
  cell_identity_pairs = unique(score_all_dataset$LR_cell_comb)
  temp = c()

for (i in 1:length(cell_identity_pairs)){
    tempMatrix = score_all_dataset[score_all_dataset$LR_cell_comb==cell_identity_pairs[i],]
    print(cell_identity_pairs[i])
    #--- adjust p value use fdrtool ---
    corrected <- fdrtool(tempMatrix$p.value, statistic= "pvalue", plot = T)
    tempMatrix$p.adjust= corrected$qval
    temp = rbind(temp,tempMatrix )
  }
  score_all_dataset=temp
  return (score_all_dataset)
  
}
