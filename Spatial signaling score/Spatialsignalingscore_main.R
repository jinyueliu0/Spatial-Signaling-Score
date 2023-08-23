# The main script of spatial ligand-receptor interaction

# load the required library
library(patchwork)#1.1.1
library(Rmisc)#1.5
library(reticulate)#1.22
library(data.table)#1.14.2
library(readxl)#1.3.1
library(reshape2)#1.4.4
library(pheatmap)#1.0.12
library(Seurat)#4.0.2
library(ggplot2)
#load our own function
source("/home/ubuntu/SpatialSignalingScore/DistToDataframe.R")
source("/home/ubuntu/SpatialSignalingScore/AnalysisSpatialNetworks.R")
source("/home/ubuntu/SpatialSignalingScore/GenerateSpatialNetwork.R")
source("/home/ubuntu/SpatialSignalingScore/CalculateSpatialSignalingScore.R")
source("/home/ubuntu/SpatialSignalingScore/FindDifferentialSpatialSignalingScore.R")
source("/home/ubuntu/SpatialSignalingScore/VisualizeS3Dotplot.R")
source("/home/ubuntu/SpatialSignalingScore/LoadAllMetrics.R")

#-----------------------------initialze all paremeters and path, must run every times-------------------------------
lib='B4'
step4_option = read.table(paste0('/home/ubuntu/preprocessed_results_filtered/',lib,'/QC_step4_option_',lib,'.txt'),header = TRUE)
#all dataset name in this library
data_name = as.character(step4_option[,1])

#get selected ligand-receptor pairs
selected_pairs = read.csv(file='/home/ubuntu/ligand-receptor_old/selected_ligand-receptor_pairs_latest2020_threshold-1_20210923.txt')
selected_pairs = selected_pairs[,-1]
selected_pairs$LR_comb = paste0(selected_pairs$ligand,'--',selected_pairs$receptor)
#format of selected ligand-receptor pairs
#   "ligand"  "receptor"  "ligand.location" "LR_comb" 
# 1 ...
# 2 ...
# ...
#choose assay 'SCT': measured expression,'SCTpred': imputed expression, all use 'counts' slot
assay = 'SCTpred'
#choose method of Spatial Signaling Score 1:demoninator being # of interacted receiver cells,
#                                         2:demoninator being # of all receiver cells,
save.id = 2 # defualt is 2
# directory of results for all dataset
root_dir = '/home/ubuntu/ligand-receptor-new/'
data_dir = '/home/ubuntu/ligand-receptor-new/B4/'
rename = read.csv(paste0(root_dir,"rename_dataset.csv"))
rename = rename$new_name[1:12]
# directory of results for t-test
data_dir_ttest = '/home/ubuntu/ligand-receptor-new/B4/ttest/'
# choose the clusters to be processed 
# predicted labels from label transfer: 'celltype.rpca1': fine clusters
# de novo clustering labels: 'celltype': fine clusters
cluster_column = "celltype.rpca1"
# choose the spatial network, 'SN_2median':physical distance < 2*median are connected
#                             'SN_touched':two cells are touched, juxtacrine signalling 
spatial_network_name = 'SN_touched'
#subset dataset name by diagnosis
ctrl_name = c('20200219_WK_T1_B4_220','20200221_WK_T1_B4_40','20200225_WK_T1_B4_69',
              '20200309_WK_T1_B4_220','20200627_WK_T1_B4_40')
case_name = c('20200219_WK_T1_B4_230','20200221_WK_T1_B4_12','20200225_WK_T1_B4_53','20200306_WK_T1_B4_218',
              '20200306_WK_T1_B4_219','20200309_WK_T1_B4_230','20200623_WK_T1_B4_218')
# thresold of proportion of interacting receiver cells
prop_thrd = 0.2
# load the SFARI genes list
sfari.gene = read.csv('/home/ubuntu/ligand-receptor/sfari_gene/SFARI-Gene_genes_09-02-2021release_09-14-2021export.csv')
#-----------------------------note---------------
##all steps will saved intermediate results
##once run the steps for the first time, steps behind will directly load the saved results
#-----------------------------check lig-rep in sfari--------------------
count = 0
selected_pairs_sfari = NULL
# subset lig-rep pairs of which ligand and/or receptor in SFARI genes 
for (i in 1:nrow(selected_pairs)){
  if ( selected_pairs$ligand[i] %in% sfari.gene$gene.symbol | selected_pairs$receptor[i] %in% sfari.gene$gene.symbol){
    
    count = count + 1
    selected_pairs_sfari=rbind(selected_pairs_sfari,selected_pairs[i,])
  }
}
write.csv(selected_pairs_sfari,file='/home/ubuntu/ligand-receptor/sfari_ligand-receptor_pairs_latest2020_20210923.txt')

#-----------------------------load all MerFISH data and merge clusters------------------------------------
# load MerFISH data
merged.all = readRDS(file = paste0('/home/ubuntu/merged_set1.rds'))
# calculate the match between predicted label from label transfer and denovo clusters
table(as.character(merged.all$celltype)==as.character(merged.all$celltype.rpca1))[2]/length(merged.all$celltype.rpca1)
#TRUE 
# 0.7074864 

#-----------------------------subset single MerFISH dataset----------------
# for loop to subset all dataset
gene.list = unique(c(rownames(merged.all@assays$SCT),selected_pairs$ligand,selected_pairs$receptor))
MerFISH_all2 <- subset(merged.all, features = gene.list)
#result saving folder 
results_folder = paste0(root_dir,'merfish_ligand-receptor/')
if (!dir.exists(results_folder)){
  dir.create(results_folder)
}
saveRDS(MerFISH_all2,paste0(results_folder,"merged_trans-imputed_lig-rep-SCT-anchor-SCT-imputed-separately.rds"))

for (dataset in c(8:19)){# change dataset from 1 to length(data_name[dataset])11,15
  #dataset=8
  #------------------------load merfish data------
  Mer.subset = subset(MerFISH_all2, subset = orig.ident==data_name[dataset])
  data_folders = paste0('/home/ubuntu/preprocessed_results/',lib,'/',data_name[dataset])
  #  rm(MerFISH)
  cell_id = names(Idents(Mer.subset))
  cell_id = substr(cell_id,7+nchar(data_name[dataset]),16+nchar(data_name[dataset]))#*2-12
  Idents(Mer.subset) = cell_id
  Mer.subset<-RenameCells(Mer.subset, new.names =as.character(Idents(Mer.subset)))  
  saveRDS(Mer.subset,paste0(results_folder,data_name[dataset],"_Seurat_object.rds"))
  loc = data.frame(row.names = Idents(Mer.subset))
  
  loc$X = Mer.subset$X
  loc$Y = Mer.subset$Y
  width  = max(Mer.subset$X)/1000
  height = max(Mer.subset$Y)/1000
  location_save = data.frame(row.names = seq(1,length(Idents(Mer.subset))))
  location_save$sdimx = Mer.subset$X
  location_save$sdimy = Mer.subset$Y
  location_save$cell_ID = Idents(Mer.subset)
  location_save$celltype = Mer.subset$celltype
  
  location_save$celltype.rpca = Mer.subset$celltype.rpca
  location_save$celltype.rpca1 = Mer.subset$celltype.rpca1
  
  write.csv(location_save,paste0(root_dir,"cell_location/",data_name[dataset],'-cell_location.txt'))
}
#-----------------------------chech the mean expression per cell per sample--------------------------------------
merged.all<-readRDS(paste0(results_folder,"merged_trans-imputed-each-diagnosis_12092genes_030322_lig-rep.rds"))
median(merged.all@meta.data[["nCount_SCT"]])  
# 44
median(merged.all@meta.data[["nCount_SCTpred"]])  
# 6525
gene.list = intersect(rownames(merged.all@assays$SCT),rownames(merged.all@assays$SCTpred))
mean.exprs = data.frame()
for (dataset in c(8:19)){# change dataset from 1 to length(data_name[dataset])11,15
  #dataset=8
  #------------------------load merfish data------
  MerFISH = readRDS(paste0(root_dir,"merfish_ligand-receptor/",data_name[dataset],"_Seurat_object.rds"))
  counts = MerFISH@assays$SCTpred@counts/MerFISH@meta.data[["nCount_SCTpred"]]*scale.factor
  counts2 = MerFISH@assays$SCT@counts/MerFISH@meta.data[["nCount_SCT"]]*scale.factor
  temp = data.frame(row.names = gene.list)
  temp$mean.measured = rowMeans(counts2[gene.list,])
  temp$mean.imputed = rowMeans(counts[gene.list,])
  temp$dataset = data_name[dataset]
  mean.exprs = rbind(mean.exprs,temp)
}
ggplot(data=mean.exprs,aes(x=mean.measured,y=mean.imputed,color=dataset))+geom_point()
ggsave(paste0(results_folder, "/Scale.factor.1000-Normalized-mean-exprs-measured-vs-imputed-all.png"),height=10,width=15)

ggplot(data=mean.exprs,aes(x=log2(mean.measured),y=log2(mean.imputed),color=dataset))+geom_point()
ggsave(paste0(results_folder, "/Scale.factor.1000-Normalized-mean-exprs-measured-vs-imputed-all-log.png"),height=10,width=15)

mean.exprs1 = data.frame(row.names = gene.list)
mean.measured = data.frame(row.names = gene.list)
mean.imputed = data.frame(row.names = gene.list)
for (dataset in c(ctrl_name)){# change dataset from 1 to length(data_name[dataset])11,15
  #dataset=8
  #------------------------load merfish data------
  MerFISH = readRDS(paste0(root_dir,"merfish_ligand-receptor/",dataset,"_Seurat_object.rds"))
  counts2 = MerFISH@assays$SCT@counts/MerFISH@meta.data[["nCount_SCT"]]*scale.factor
  mean.measured[[dataset]] = rowMeans(counts2[gene.list,])
  counts = MerFISH@assays$SCTpred@counts/MerFISH@meta.data[["nCount_SCTpred"]]*scale.factor
  mean.imputed[[dataset]] = rowMeans(counts[gene.list,])
}
mean.exprs1$mean.measured = rowMeans(mean.measured)
mean.exprs1$mean.imputed = rowMeans(mean.imputed)
mean.exprs1$dataset='ctrl'

mean.exprs2 = data.frame(row.names = gene.list)
mean.measured = data.frame(row.names = gene.list)
mean.imputed = data.frame(row.names = gene.list)
for (dataset in c(case_name)){# change dataset from 1 to length(data_name[dataset])11,15
  #dataset=8
  #------------------------load merfish data------
  MerFISH = readRDS(paste0(root_dir,"merfish_ligand-receptor/",dataset,"_Seurat_object.rds"))
  counts2 = MerFISH@assays$SCT@counts/MerFISH@meta.data[["nCount_SCT"]]*scale.factor
  mean.measured[[dataset]] = rowMeans(counts2[gene.list,])
  counts = MerFISH@assays$SCTpred@counts/MerFISH@meta.data[["nCount_SCTpred"]]*scale.factor
  mean.imputed[[dataset]] = rowMeans(counts[gene.list,])
  }
mean.exprs2$mean.measured = rowMeans(mean.measured)
mean.exprs2$mean.imputed = rowMeans(mean.imputed)
mean.exprs2$dataset='case'

mean.exprs = rbind(mean.exprs1,mean.exprs2)

ggplot(data=mean.exprs,aes(x=log2(mean.measured),y=log2(mean.imputed),color=dataset))+geom_point()
ggsave(paste0(results_folder, "/Scale.factor.1000-Normalized-mean-exprs-measured-vs-imputed-all-log-case-vs-ctrl.png"),height=10,width=15)

#cor(mean.exprs$mean.measured,mean.exprs$mean.imputed)
#-----------------------------generate spatial network, calculate proportion of interacting receiver cells---------------

for (dataset in c(8:19)){
  results_folder = paste0(root_dir,lib,'/',data_name[dataset],'/')
  if (!dir.exists(results_folder)){
    dir.create(results_folder)
  }
  # load single merfish dataset
  bo_test = readRDS(paste0(root_dir,"merfish_ligand-receptor/",data_name[dataset],"_Seurat_object.rds"))
  mer.loc <- data.frame(row.names = Idents(bo_test))
  mer.loc$X = bo_test$X
  mer.loc$Y = bo_test$Y
  actual_height = max(bo_test$Y) - min(bo_test$Y)
  actual_width = max(bo_test$X) - min(bo_test$X)
  height = actual_height/1000 # plot height
  width = actual_width/1000 
  size = width/100
  
  # generate spatial network 
  if (spatial_network_name == 'SN_touched'){
    # cell-cell contact network/graph generated on python, directly load here
    annot_network = read.csv(paste0('/home/ubuntu/spot_assignment_filtered/',lib,'/',data_name[dataset],'/touched_cell_networks_new.csv'))
    annot_network = annot_network[annot_network$from %in% Idents(bo_test) &annot_network$to %in% Idents(bo_test),]
    annot_network$from = factor(annot_network$from)
    annot_network$to = factor(annot_network$to)
    annot_network$distance = sqrt((annot_network$sdimx_begin-annot_network$sdimx_end)**2+(annot_network$sdimy_begin-annot_network$sdimy_end)**2)
    
    print(paste0(data_name[dataset], ":median of cell cell distance is ", median(annot_network$distance)))
    
    bo_test@graphs[[spatial_network_name]] = list(name = spatial_network_name, method = 'touched',networkDT = annot_network)
  }else if (  spatial_network_name == 'SN_2median'){
    
    #find median of nearest neighbor
    nn_spatial <- dbscan::kNN(loc , k=1)
    median_neighbors = median(nn_spatial[["dist"]])
    print(paste0(data_name[dataset],': median of nearest neighbor is ',median_neighbors))
    # spatial networks, distance < 2* median
    bo_test<-GenerateSpatialNetwork(bo_test, threshold=median_neighbors*2,
                                    name = spatial_network_name,full_network = FALSE)
  }

  # visualize the cellgroups and edges on tissue map
  if(!dir.exists(paste0(results_folder,'2_spatial_network/'))){
    dir.create(paste0(results_folder,'2_spatial_network/'))
  }
  idents = Idents(bo_test)
  Idents(bo_test) <- bo_test$celltype.rpca1
  
  # cells.select1 <- WhichCells(bo_test, idents =c("deep-layer ExN"))
  # mer.loc.select1 <- mer.loc[row.names(mer.loc) %in% cells.select1, ]
  # 
  # cells.select2 <- WhichCells(bo_test, idents =c("immature ExN"))
  # mer.loc.select2 <- mer.loc[row.names(mer.loc) %in% cells.select2, ]
  # 
  # cells.select3 <- WhichCells(bo_test, idents =c("IP/newborn ExN"))
  # mer.loc.select3 <- mer.loc[row.names(mer.loc) %in% cells.select3, ]
  # 
  # cells.select4 <- WhichCells(bo_test, idents =c("newborn ExN"))
  # mer.loc.select4 <- mer.loc[row.names(mer.loc) %in% cells.select4, ]
  # 
  # cells.select5 <- WhichCells(bo_test, idents =c("oRG"))
  # mer.loc.select5 <- mer.loc[row.names(mer.loc) %in% cells.select5, ]
  # 
  # cells.select6 <- WhichCells(bo_test, idents =c("pioneer ExN"))
  # mer.loc.select6 <- mer.loc[row.names(mer.loc) %in% cells.select6, ]
  # 
  # cells.select7 <- WhichCells(bo_test, idents =c("vRG"))
  # mer.loc.select7 <- mer.loc[row.names(mer.loc) %in% cells.select7, ]
  # 
  # cells.select8 <- WhichCells(bo_test, idents =c("mitotic RG"))
  # mer.loc.select8 <- mer.loc[row.names(mer.loc) %in% cells.select8, ]
  # 
  # cells.select9 <- WhichCells(bo_test, idents =c("cycling RG"))
  # mer.loc.select9 <- mer.loc[row.names(mer.loc) %in% cells.select9, ]
  # Idents(bo_test) <- idents
  # 
  # ggplot(data=mer.loc, aes(x = X, y = Y)) +  DarkTheme() + geom_point(colour = 'grey', size = size)+
  #   geom_point(data = mer.loc.select1, color = "orange", size = size) +
  #   geom_point(data = mer.loc.select2, color = "white", size = size) +
  #   geom_point(data = mer.loc.select3, color = "blue", size = size) +
  #   geom_point(data = mer.loc.select4, color = "magenta", size = size) +
  #   geom_point(data = mer.loc.select5, color = "springgreen", size = size)+
  #   geom_point(data = mer.loc.select6, color = "darkgreen", size = size) +
  #   geom_point(data = mer.loc.select7, color = "purple", size = size) +
  #   geom_point(data = mer.loc.select8, color = "yellow", size = size) +
  #   geom_point(data = mer.loc.select9, color = "red", size = size)+
  #   geom_segment(data = bo_test@graphs[[spatial_network_name]][["networkDT"]],
  #                aes(x = sdimx_begin, y = sdimy_begin, xend = sdimx_end,yend = sdimy_end),
  #                color='cyan', size = 0.1,alpha = 1)
  # ggsave(paste0(results_folder,'2_spatial_network/Networks_',spatial_network_name,'_',cluster_column,'.png'),width = width,height=height,units = 'cm')

  #-----------------------------calculate proportion of interacting receiver cell #-----------
  # we did for 4 kinds of clusters
  # select the celltypes we are interested
  #proportion save under: bo_test@graphs[[spatial_network_name]][['proportion']][[cluster_column]]
  
  selected_clusters = c("deep-layer ExN","immature ExN","newborn ExN","oRG","IP/newborn ExN",
                        "vRG","mitotic RG", "pioneer ExN","cycling RG" )
  bo_test<-AnalysisSpatialNetworks(object=bo_test,
                                   cluster_column = 'celltype.rpca1',
                                   selected_clusters = selected_clusters,
                                   slot = 'counts',
                                   selected_pairs = selected_pairs,
                                   networks = spatial_network_name)
  bo_test<-AnalysisSpatialNetworks(object=bo_test,
                                   cluster_column = 'celltype',
                                   selected_clusters = selected_clusters,
                                   slot = 'counts',
                                   selected_pairs = selected_pairs,
                                   networks = spatial_network_name)

  saveRDS(bo_test,paste0(results_folder,"Seurat_object_",spatial_network_name,".rds"))
}

#-----------------------------filter proportion of interacting receiver cell-----------
# load proportion for all datasets
cluster_column = 'celltype'#'celltype.rpca
proportion_all = NULL
for(dataset in c(ctrl_name,case_name)){
  data_folders = paste0(data_dir,dataset,'/')
  bo_test<-readRDS(paste0(data_folders,"Seurat_object_",spatial_network_name,".rds"))
  spatial_all_scores<-bo_test@graphs[[spatial_network_name]][['proportion']][[cluster_column]]
  spatial_all_scores$data = dataset
  proportion_all = rbind(proportion_all,spatial_all_scores)
}

write.csv(proportion_all,paste0(data_dir,'proportion/proportion_all_',cluster_column,'_',spatial_network_name,'.csv'))
# if saved proportion for all datasets, can directly load
#proportion_all = read.csv (paste0(data_dir,'proportion/proportion_all_',cluster_column,'_',spatial_network_name,'.csv'))
png(paste0(data_dir,'proportion/hist_proportion_all_',cluster_column,'_',spatial_network_name,'.png'))
hist(proportion_all$proportion,breaks=100)
dev.off()
# calculate the mean proportion within diagnosis
proportion_mean = data.frame(row.names = unique(proportion_all$LR_cell_comb))
for (cell_type_pairs in unique(proportion_all$LR_cell_comb)){
  # control
  temp =proportion_all[proportion_all$LR_cell_comb %in%cell_type_pairs &proportion_all$data %in% ctrl_name,]
  proportion_mean[cell_type_pairs,'mean_ctrl'] = mean(temp$proportion)
  proportion_mean[cell_type_pairs,'standard_error_ctrl'] = sd(temp$proportion)/sqrt(nrow(temp)-1)
  # case
  temp =proportion_all[proportion_all$LR_cell_comb %in%cell_type_pairs &proportion_all$data %in% case_name,]
  proportion_mean[cell_type_pairs,'mean_case'] = mean(temp$proportion)
  proportion_mean[cell_type_pairs,'standard_error_case'] = sd(temp$proportion)/sqrt(nrow(temp)-1)
}
proportion_mean = proportion_mean[!is.na(proportion_mean$standard_error_ctrl) &!is.na(proportion_mean$standard_error_case),]
proportion_mean$LR_cell_comb = rownames(proportion_mean)
write.csv(proportion_mean,paste0(data_dir,'proportion/proportion_mean_',cluster_column,'_',spatial_network_name,'.csv'))
# if saved proportion for all datasets, can directly load
#proportion_mean = read.csv (paste0(data_dir,'proportion/proportion_mean_',cluster_column,'_',spatial_network_name,'.csv'))

#give the celltypes we are interested
selected_clusters = c("deep-layer ExN","immature ExN","newborn ExN","oRG","IP/newborn ExN",
                      "vRG","mitotic RG", "pioneer ExN","cycling RG" )
# all the homotypical celltype pairs A-A and its proportion
same_DT = data.table(V1 = selected_clusters, V2 = selected_clusters)
same_DT$LR_cell_comb =  paste0(same_DT$V1,'--',same_DT$V2)
proportion_all_homo = proportion_mean[proportion_mean$LR_cell_comb %in% same_DT$LR_cell_comb,]
write.csv(proportion_all_homo,paste0(data_dir,'proportion/proportion_mean_homo_',cluster_column,'_',spatial_network_name,'.csv'))
# apply threshold for homotypical celltype pairs
proportion_homo_filtered = proportion_all_homo[proportion_all_homo$mean_ctrl>prop_thrd,]

#heterotypical celltype pairs, two directions separately: A-B, B-A
combn_DT = as.data.table(t(combn(selected_clusters, m = 2)))
# direction 1: A-B
combn_DT$LR_cell_comb_1 = paste0(combn_DT$V1,'--',combn_DT$V2)
# direction 2: B-A
combn_DT$LR_cell_comb_2 = paste0(combn_DT$V2,'--',combn_DT$V1)

combn_DT$proportion_1 =NA
combn_DT$proportion_2=NA
# for any two celltypes, it's proportion for two direction and max proportion of two proportion for two direction
for (i in seq(1,nrow(combn_DT))){
  if (length(proportion_mean[proportion_mean$LR_cell_comb %in% combn_DT$LR_cell_comb_1[i],"mean_ctrl"]!=0)){
  combn_DT$proportion_1[i] = proportion_mean[proportion_mean$LR_cell_comb %in% combn_DT$LR_cell_comb_1[i],"mean_ctrl"]
  }
  if (length(proportion_mean[proportion_mean$LR_cell_comb %in% combn_DT$LR_cell_comb_2[i],"mean_ctrl"]!=0)){
  combn_DT$proportion_2[i]  = proportion_mean[proportion_mean$LR_cell_comb %in% combn_DT$LR_cell_comb_2[i],"mean_ctrl"]
  }
  combn_DT$proportion[i] = max(combn_DT$proportion_1[i],combn_DT$proportion_2[i])
  
}
proportion_hetero_all = combn_DT[!is.na(combn_DT$proportion_1),]
write.csv(proportion_hetero_all,paste0(data_dir,'proportion/proportion_mean_hetero_',cluster_column,'_',spatial_network_name,'.csv'))
# apply threshold for homotypical celltype pairs, max proportion of two proportion for two direction > threshold
proportion_hetero_filtered = proportion_hetero_all[proportion_hetero_all$proportion>prop_thrd,]

# all the celltype pairs after applying filtering
selected_cluster_pairs = c(proportion_hetero_filtered$LR_cell_comb_1,proportion_hetero_filtered$LR_cell_comb_2,rownames(proportion_homo_filtered))
write.csv(selected_cluster_pairs,paste0(data_dir,'proportion/selected_cluster_pairs_proportion_',prop_thrd,'_',cluster_column,'_',spatial_network_name,'.csv'),col.names = NA, row.names = FALSE)

#-----------------------------visualze selected proportion of interacted receiver cell #-----------
# load celltype pairs after applying filtering
selected_cluster_pairs = read.csv(paste0(data_dir,'proportion/selected_cluster_pairs_proportion_0.2_',cluster_column,'_',spatial_network_name,'.csv'))
selected_cluster_pairs = sort(selected_cluster_pairs$x)
# load proportion for all celltype pairs and all dataset
proportion_all = read.csv(paste0(data_dir,'proportion/proportion_all_',cluster_column,'_',spatial_network_name,'.csv'))
#reshape
selDT = as.data.table(proportion_all)
selDT_d = data.table::dcast.data.table(selDT, data~LR_cell_comb, value.var = 'proportion', fill = 0)
dataname = c(ctrl_name,case_name)
rownames = selDT_d$data
selDT_d = selDT_d[,-1]
selDT_d = as.matrix(selDT_d)
rownames(selDT_d) = rownames
selDT_g = selDT_d[dataname,]
# do ttest on case and control, and find the celltype pairs with significant difference between case and control, p.value<0.05
sign_cluster_pairs = NULL
for (col in 1:ncol(selDT_g)) {
  #col 4:8 are ctrl, 9:15 are cases
  ttest=t.test(selDT_g[1:5,col],selDT_g[6:12,col],na.action=na.omit)
  print(paste0(colnames(selDT_g)[col]," proportion p.value: ",ttest$p.value))
  if (ttest$p.value<=0.05)  sign_cluster_pairs = c(sign_cluster_pairs,colnames(selDT_g)[col])
}
sign_cluster_pairs = intersect(sign_cluster_pairs,selected_cluster_pairs)
#mean case vs mean ctrl
proportion_case = data.frame(row.names = selected_cluster_pairs )
proportion_sub = proportion_all[proportion_all$data %in% case_name,]
for (cell_type_pairs in selected_cluster_pairs ){
  temp =proportion_sub[proportion_sub$LR_cell_comb %in%cell_type_pairs,]
  proportion_case[cell_type_pairs,'mean'] = mean(temp$proportion)
  proportion_case[cell_type_pairs,'standard_error'] = sd(temp$proportion)/sqrt(nrow(temp)-1)
}
proportion_case$diagnosis = 'Case'
proportion_case$celltype_pairs = rownames(proportion_case)

proportion_ctrl = data.frame(row.names = selected_cluster_pairs)
proportion_sub = proportion_all[proportion_all$data %in% ctrl_name,]

for (cell_type_pairs in selected_cluster_pairs ){
  temp =proportion_sub[proportion_sub$LR_cell_comb %in%cell_type_pairs,]
  proportion_ctrl[cell_type_pairs,'mean'] = mean(temp$proportion)
  proportion_ctrl[cell_type_pairs,'standard_error'] = sd(temp$proportion)/sqrt(nrow(temp)-1)
}
proportion_ctrl$diagnosis = 'Control'
proportion_ctrl$celltype_pairs = rownames(proportion_ctrl)

proportion_mean = rbind(proportion_case,proportion_ctrl)
# visualization
x.text <- transpose(as.data.frame(strsplit(sort(unique(proportion_mean$celltype_pairs)), split = "--")))
colnames(x.text) = c('sender', 'receiver')
x.text$sender.receiver = paste0(x.text$sender,'--',x.text$receiver)
x.text$color = 'black'
x.text$color[x.text$sender.receiver %in% sign_cluster_pairs] = 'red'

ggplot(data = proportion_mean,aes(x=mean,y=celltype_pairs,color=diagnosis))+geom_point(alpha=0.5)+#position = position_dodge(width = 1)
  geom_errorbar(aes(xmin = mean-standard_error,xmax = mean+standard_error,color=diagnosis),alpha=0.5) +
  theme_bw() + scale_color_manual(values = c('orange','black'))+
  #coord_flip()+
  theme(axis.text.x = element_text(angle = 0, vjust = 0.5, hjust=0.5,size=16),
        legend.title = element_text(size=16), #change legend title font size
        legend.text = element_text(size=15))+
  annotate(geom = "text", y=c(nrow(x.text)+1), x = -0.5, label = c('receiver'), size = 7,hjust = 0,fontface="bold")+
  annotate(geom = "text", y=c(nrow(x.text)+1), x = -0.55, label = c('sender'), size = 7, hjust = 1,fontface="bold")+
  annotate(geom = "text", y=c(nrow(x.text)+1), x = -0.525, label = c('-'), size = 7, hjust = 0.5,fontface="bold")+
  
  annotate(geom = "text", y = seq_len(nrow(x.text)), x = -0.5, label = x.text$receiver, size = 6,colour = x.text$color,hjust = 0)+
  annotate(geom = "text", y = seq_len(nrow(x.text)), x = -0.55, label = x.text$sender, size = 6,colour = x.text$color,hjust = 1)+
  annotate(geom = "text", y = seq_len(nrow(x.text)), x = -0.525, label = '-', size = 6,colour = x.text$color,hjust = 0.5)+

    coord_cartesian(xlim=c(0,1),ylim=c(0.5,nrow(x.text)+0.5),expand = FALSE, clip = "off")+
  theme(plot.margin=unit(c(2,1,1,20),'lines'),axis.text.y = element_blank(),axis.title = element_blank())
ggsave(paste0(data_dir,'proportion/',cluster_column,'_proportion_',prop_thrd,'_case_vs_ctrl_',spatial_network_name,'.png'),
       width = 9.3,height=16,units = 'in')

#-----------------------------evaluate LARB cutoff------------------------
assay='SCT'
data_folders = paste0(data_dir,data_name[8],'/')
# load the merfish dataset with the spatial networks
bo_test<-readRDS(paste0(data_folders,"Seurat_object_",spatial_network_name,".rds"))
cell_metadata = bo_test@meta.data

# the annotation of spatial network
annot_network_directional = bo_test@graphs[[spatial_network_name]][["networkDT"]]

# get the expression 
expr_select = GetAssayData(object = bo_test, assay = assay, slot = 'counts')
expr_select = expr_select/bo_test@meta.data[[paste0("nCount_",assay)]]*scale.factor

colnames(expr_select) = colnames(bo_test)#Idents(object)
# check if ligand or receptor existing in the expression
selected_pairs_sub = selected_pairs[selected_pairs$ligand %in% rownames(expr_select),]
selected_pairs_sub = selected_pairs_sub[selected_pairs_sub$receptor %in% rownames(expr_select),]
# only keep the ligand-receptor pairs for ligand and receptor existing in the expression
select_ligands = as.character(selected_pairs_sub$ligand)
select_receptors = as.character(selected_pairs_sub$receptor)

# the product of the ligand expression for cell_1 and receptor expression for cell 2 for all edges: cell1->cell2
sender.expr = as.matrix(expr_select[select_ligands,as.character(annot_network_directional$from)])
receiver.expr = as.matrix(expr_select[select_receptors,as.character(annot_network_directional$to)])
#edge weight in cell-cell contact graph
LARB_expr = sender.expr*receiver.expr
png(paste0(data_dir_ttest,assay,"_hist of LARBexpr_0-200.png"),height=1000,width=1000)
hist(LARB_expr,breaks=round(max(LARB_expr)),xlim=c(0,200))
dev.off()
hist = hist(LARB_expr,breaks=round(max(LARB_expr))*10)
pct <- hist$density / sum(hist$density) * 100
d1<-which(cumsum(pct) > 90 & pct < 5)[1]
d2<-sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
pc.dims <- min(d1, d2)

LARB_cutoff = 1
scale.factor=1000
    
#-----------------------------calculate spatial signaling score-----------

for (dataset in c(8:19)){
  #result saving folder 
  print(data_name[dataset])
  results_folder = paste0('/home/ubuntu/ligand-receptor-new/',lib,'/',data_name[dataset],'/')
  if (!dir.exists(results_folder)){
    dir.create(results_folder)
  }
  data_folders = paste0(data_dir,data_name[dataset],'/')
  # load the merfish dataset with the spatial networks
  bo_test<-readRDS(paste0(data_folders,"Seurat_object_",spatial_network_name,".rds"))
  
  #part 3: cell neighborhood: ligand-receptor cell-cell communication------------------------------------
  # LR expression
  # LR activity changes
  if(!dir.exists(paste0(results_folder,'3_lig-rec_cell-cell_communication'))){
    dir.create(paste0(results_folder,'3_lig-rec_cell-cell_communication'))
  }
  # only run for the celltype pairs shortlist
  selected_cluster_pairs = read.csv(paste0(data_dir,'proportion/selected_cluster_pairs_proportion_',prop_thrd,'_celltype.rpca1_',spatial_network_name,'.csv'))
  selected_cluster_pairs = sort(selected_cluster_pairs$x)
  bo_test<-CalculateSpatialSignalingScore(object=bo_test,
                               cluster_column = 'celltype.rpca1',
                               selected_cluster_pairs = selected_cluster_pairs,
                               normalization = TRUE,
                               scale.factor = scale.factor,
                               LARB_cutoff = LARB_cutoff,
                               assay = assay,
                               slot = 'counts',
                               selected_pairs = selected_pairs,
                               networks = spatial_network_name,
                               save.id = save.id)
  selected_cluster_pairs = read.csv(paste0(data_dir,'proportion/selected_cluster_pairs_proportion_',prop_thrd,'_celltype_',spatial_network_name,'.csv'))
  selected_cluster_pairs = sort(selected_cluster_pairs$x)
  bo_test<-CalculateSpatialSignalingScore(object=bo_test,
                               cluster_column = "celltype",
                               selected_cluster_pairs = selected_cluster_pairs,
                               normalization = TRUE,
                               scale.factor = scale.factor,
                               LARB_cutoff = LARB_cutoff,
                               assay = assay,
                               slot = 'counts',
                               selected_pairs = selected_pairs,
                               networks = spatial_network_name,
                               save.id = save.id)
  #save the Seurat object into .rds
  saveRDS(bo_test,paste0(results_folder,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name, "_assay_",assay,".rds"))#"_LARB_",LARB_cutoff,"_scale.factor_",scale.factor,
}

#-----------------------------load some metrics all dataset------------
# get shortlist celltype pairs
selected_cluster_pairs = read.csv(paste0(data_dir,'proportion/selected_cluster_pairs_proportion_',prop_thrd,'_',cluster_column,'_',spatial_network_name,'.csv'))
selected_cluster_pairs = sort(selected_cluster_pairs$x)
# function to load all SpatialSignalingScore or ScaledSpatialSignalingScore
metric = "ScaledSpatialSignalingScore"
SpatialSignalingScore_all_dataset = LoadAllMetrics(case_name=case_name, ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                         cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                         spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                         assay = assay,metric = metric)

saveRDS(SpatialSignalingScore_all_dataset,paste0(data_dir,'ttest/',save.id,'_all_',metric,'_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))

# function to load all mean ligand expression in sender cell
meanlig_all_dataset = LoadAllMetrics(case_name=case_name, ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                         cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                         spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                         assay = assay,metric = "lig_expr")

saveRDS(meanlig_all_dataset,paste0(data_dir,'ttest/',save.id,'_all_meanlig_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
# function to load all mean receptor expression in receiver cell
meanrec_all_dataset = LoadAllMetrics(case_name=case_name, ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                     cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                     spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                     assay = assay,metric = "rec_expr")

saveRDS(meanrec_all_dataset,paste0(data_dir,'ttest/',save.id,'_all_meanrec_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))

# function to load all mean receptor expression in receiver cell
LR_expr_all_dataset = LoadAllMetrics(case_name=case_name, ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                     cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                     spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                     assay = assay,metric = "LR_expr")

saveRDS(LR_expr_all_dataset,paste0(data_dir,'ttest/',save.id,'_all_LARB_expr_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))

png(paste0(data_dir_ttest,save.id,'_SpatialSignalingScore_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(SpatialSignalingScore_all_dataset$mean_all,breaks=300)
dev.off()
png(paste0(data_dir_ttest,save.id,'_meanlig_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(meanlig_all_dataset$mean_all,breaks=300)
dev.off()
png(paste0(data_dir_ttest,save.id,'_meanrep_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(meanrec_all_dataset$mean_all,breaks=300)
dev.off()
png(paste0(data_dir_ttest,save.id,'_LR_expr_all_0-200',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(LR_expr_all_dataset$mean_all,xlim=c(0,200),breaks=10000)
dev.off()

png(paste0(data_dir_ttest,save.id,'_meanlig_0-5_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
h1<-hist(meanlig_all_dataset$mean_all,xlim=c(0,5),breaks=700)
dev.off()
png(paste0(data_dir_ttest,save.id,'_meanrep_0-2_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
h2<-hist(meanrec_all_dataset$mean_all,xlim=c(0,2),breaks=700)
dev.off()

#-----------------------------do t-test on spatial signalling score------------
# get shortlist celltype pairs
assay='SCT'
cluster_column = 'celltype'
selected_cluster_pairs = read.csv(paste0(data_dir,'proportion/selected_cluster_pairs_proportion_0.2_',cluster_column,'_',spatial_network_name,'.csv'))
selected_cluster_pairs = sort(selected_cluster_pairs$x)
# call function run case and ctrl t-test on spatial signalling scores 
score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=case_name, ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                                     cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                     spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                     assay = assay)

saveRDS(score_all_dataset,paste0(data_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))

#-----------------------------visualize t-test results-----------
assay='SCTpred'
cluster_column = 'celltype.rpca1'
score = readRDS(paste0(data_dir_ttest,save.id,'_DifferentialSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))

#scorepred = readRDS(paste0(data_dir_ttest,save.id,'_DifferentialSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
#scorepred = scorepred[scorepred$LR_CC %in% score$LR_CC,]
selected_pairs_sfari = read.csv(file='/home/ubuntu/ligand-receptor/sfari_ligand-receptor_pairs_latest2020_20210923.txt')
selected_pairs_nosfari = selected_pairs[!selected_pairs$LR_comb %in% selected_pairs_sfari$LR_comb,]
# set the parameter
size = "p.adjust"
color = "mean_diff_normalized"
metrics = "score"
thr.pvalue = NULL
filtering = TRUE
thr.diff = 0.06
thr.padjust = 0.05
thr.padjust.BH = NULL
orderby = size
top_num_per_pair = NULL#3L
top_num_all = NULL
sfari = "_sfari"
highlight = sfari.gene$gene.symbol
cluster_on = "mean_diff_normalized"
max_diff=NULL
p.circle = 0.05
meanlig_thr = NULL
meanrec_thr = NULL

selected_clusters = c("pioneer ExN","deep-layer ExN","immature ExN","newborn ExN","IP/newborn ExN","oRG",
                      "vRG", "cycling RG","mitotic RG")
pair_order = expand.grid(selected_clusters,selected_clusters)
pair_order$sender.receiver = paste0(pair_order$Var2,'--',pair_order$Var1)

# plot the ttest results
lig.rep_order = VisualizeS3Dotplot(metric_score=score, size=size,color=color,metrics = metrics,thr.padjust.BH = thr.padjust.BH,
             filtering = filtering,thr.pvalue = thr.pvalue,thr.diff = thr.diff,thr.padjust = thr.padjust,
             orderby = orderby,top_num_per_pair = top_num_per_pair,top_num_all=top_num_all,
             cluster_on =cluster_on, max_diff=max_diff,results_folder=data_dir_ttest,
             cluster_column=cluster_column,spatial_network_name=spatial_network_name,assay = assay,
             selected_pairs=selected_pairs_sfari,sfari = sfari,
             highlight = highlight,
             clustering='col',cluster_order_row = pair_order$sender.receiver,#cluster_order_col = cluster_order_col,
             p.circle=p.circle,save.id=save.id,w.adjust = 5.5,h.adjust =5.5, saving_name = '_orderbysender')
write.csv(lig.rep_order,paste0(data_dir_ttest,save.id,sfari,"_lig-rep_id_top",top_num_all,
                               "_padj",thr.padjust,"_absNMD",thr.diff,".csv"))
# plot the ttest results again given the order of ligand receptor
cluster_order_col = read.csv(paste0(data_dir_ttest,save.id,sfari,"_lig-rep_id_top",top_num_all,
                                    "_padj",thr.padjust,"_absNMD",thr.diff,"_orderbyreceptor_jy2.csv"))
cluster_order_col = paste0(cluster_order_col$ligand.receptor,"--",cluster_order_col$location)
lig.rep_order = VisualizeS3Dotplot(metric_score=score, size=size,color=color,metrics = metrics,thr.padjust.BH = thr.padjust.BH,
                             filtering = filtering,thr.pvalue = thr.pvalue,thr.diff = thr.diff,thr.padjust = thr.padjust,
                             orderby = orderby,top_num_per_pair = top_num_per_pair,top_num_all=top_num_all,
                             cluster_on =cluster_on, max_diff=max_diff,results_folder=data_dir_ttest,
                             cluster_column=cluster_column,spatial_network_name=spatial_network_name,assay = assay,
                             selected_pairs=selected_pairs,#_nosfari,sfari = sfari,
                             highlight = highlight,fontsize = 5,
                             clustering='none',cluster_order_row = pair_order$sender.receiver,cluster_order_col = cluster_order_col,
                             p.circle=p.circle,save.id=save.id,w.adjust = 5,h.adjust =5, saving_name = '_orderbysender_receptor_jy2')


#score_sub = score[score$LR_comb %in% c("DLL3--NOTCH3","DLL3--NOTCH1","NLGN1--NRXN2","NLGN1--NRXN1","NLGN2--NRXN1","NLGN4X--NRXN1"),]
score_sub = score_sub[score_sub$p.adjust<thr.padjust &abs(score_sub$mean_diff_normalized)>0.01,]
score_sub$abs_NMD = abs(score_sub$mean_diff_normalized)
View(score_sub)
# visualze the normalized mean diff distribution
png(paste0(data_dir_ttest,save.id,'_NMD_SpatialSignalingScore_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score$mean_diff_normalized,breaks=100)
dev.off()
png(paste0(data_dir_ttest,save.id,'_NMD_-0.1_0.1_SpatialSignalingScore_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score$mean_diff_normalized,breaks=3000,xlim=c(-0.1,0.1))
dev.off()

png(paste0(data_dir_ttest,save.id,'_MD_SpatialSignalingScore_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score$mean_diff,breaks=100)
dev.off()

# png(paste0(data_dir_ttest,save.id,'_NMD_SpatialSignalingScore_measuredgene_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
# hist(scorepred$mean_diff_normalized,breaks=50)
# dev.off()
# png(paste0(data_dir_ttest,save.id,'_NMD_-0.1_0.1_SpatialSignalingScore_measuredgene_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
# hist(scorepred$mean_diff_normalized,breaks=1000,xlim=c(-0.1,0.1))
# dev.off()

score_sub = score[score$p.adjust<=0.05,]
score_sub = score_sub[abs(score_sub$mean_diff_normalized)>0.02,]
score_sub = score_sub[score_sub$LR_comb %in% selected_pairs_sfari$LR_comb,]
png(paste0(data_dir_ttest,save.id,'_NMD_SpatialSignalingScore_p.adj0.05_absmeandiff0.02_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score_sub$mean_diff_normalized,breaks=100)
dev.off()
png(paste0(data_dir_ttest,save.id,'_NMD_-0.05_0.05_SpatialSignalingScore_p.adj0.05_absmeandiff0_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score_sub$mean_diff_normalized,breaks=200,xlim=c(-0.05,0.05))
dev.off()

#-----------------------------visualize of positive control lig-rep---------------------------------------------------
# lig-rep pairs from literature
lig_rep_positive =  read.csv(file='/home/ubuntu/ligand-receptor-new/B4/positive_ctrl/lig-rec-shortlist_161121.txt')
lig_rep_positive_1 = transpose(as.data.frame(strsplit(lig_rep_positive$LR_comb, split = "-")))
lig_rep_positive_1$LR_comb = paste0(lig_rep_positive_1$V1,'--',lig_rep_positive_1$V2)
# shortlist celltype pairs
celltype_select_1 = expand.grid(selected_clusters,selected_clusters)
colnames(celltype_select_1) = c('sender','receiver')
celltype_select_1$sender.receiver = paste0(celltype_select_1$sender,'--',celltype_select_1$receiver)

celltype_select =  read.csv(file='/home/ubuntu/ligand-receptor-new/B4/positive_ctrl/selected celltype pairs.csv')[,-1]
celltype_select_1 = transpose(as.data.frame(strsplit(celltype_select, split = "--")))
colnames(celltype_select_1) = c('sender','receiver')
celltype_select_1$sender.receiver = paste0(celltype_select_1$sender,'--',celltype_select_1$receiver)
sign_celltype_pairs = c("cycling RG--mitotic RG","mitotic RG--mitotic RG","IP/newborn ExN--oRG","IP/newborn ExN--vRG",
                       "IP/newborn ExN--cycling RG","oRG--oRG" ,"immature ExN--IP/newborn ExN","immature ExN--newborn ExN" ,
                       "deep-layer ExN--newborn ExN" ,"deep-layer ExN--IP/newborn ExN","deep-layer ExN--deep-layer ExN",
                       "deep-layer ExN--immature ExN")

#get the ScaledSpatialSignalingScore for all dataset all lig-rep pairs
ScaledSpatialSignalingScore = readRDS(paste0(data_dir_ttest,save.id,'_all_ScaledSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
celltype_select_1 = celltype_select_1[celltype_select_1$sender.receiver %in% unique(ScaledSpatialSignalingScore$LR_cell_comb),]
celltype_select_1 = celltype_select_1[celltype_select_1$sender.receiver %in% sign_celltype_pairs,]

#subset control and positive selected lig-rep
ScaledSpatialSignalingScore = ScaledSpatialSignalingScore[ScaledSpatialSignalingScore$LR_comb %in% lig_rep_positive_1$LR_comb,]
#subset selected celltype pairs
ScaledSpatialSignalingScore = ScaledSpatialSignalingScore[ScaledSpatialSignalingScore$LR_cell_comb %in% celltype_select_1$sender.receiver,]
cluster_on = "mean_ctrl"
ScaledSpatialSignalingScore_temp = expand.grid(celltype_select_1$sender.receiver,lig_rep_positive_1$LR_comb)
colnames(ScaledSpatialSignalingScore_temp) = c("LR_cell_comb","LR_comb"  )
ScaledSpatialSignalingScore_temp$LR_CC = paste0(ScaledSpatialSignalingScore_temp$LR_comb,'---',ScaledSpatialSignalingScore_temp$LR_cell_comb)
ScaledSpatialSignalingScore_temp$mean_ctrl = 0
# get the mean ScaledSpatialSignalingScore across all controls
ScaledSpatialSignalingScore = rbind(ScaledSpatialSignalingScore[,c("LR_cell_comb","LR_comb","LR_CC" ,"mean_ctrl" )],
                                    ScaledSpatialSignalingScore_temp[!ScaledSpatialSignalingScore_temp$LR_CC%in%ScaledSpatialSignalingScore$LR_CC,])

selDT = as.data.table(ScaledSpatialSignalingScore)
#reshape
selDT_d = data.table::dcast.data.table(selDT, LR_cell_comb ~LR_comb, value.var = cluster_on, fill = 0)
rownames = as.character(selDT_d[[1]])
#selDT_d = selDT_d[,-1]
#rownames(selDT_d) = rownames
write.csv(selDT_d,file=paste0(data_dir,"positive_ctrl/","pos-ctrl-ScaledSpatialSignalingScore"))
#png(paste0(data_dir_ttest,save.id,'_',cluster_column,'_mean_SpatialSignalingScore_of_positive_lig-rep_on_ctrl_dataset_',spatial_network_name,'.png'),
#    width = 800,height=600)
#pheatmap(selDT_d,scale='column',cluster_cols = FALSE,cluster_rows = FALSE)
#dev.off()
# change the row order
clus_sort_names_row = celltype_select_1$sender.receiver
write.csv(clus_sort_names_row,paste0(data_dir,"positive_ctrl/","all celltype pairs.csv"))
y.text <- transpose(as.data.frame(strsplit(clus_sort_names_row, split = "--")))
colnames(y.text ) = c('sender', 'receiver')
y.text$sender.receiver = paste0(y.text$sender,"--",y.text$receiver)
y.text$color = 'black'
y.text$symble = "-"
#y.text$color[y.text$sender.receiver %in% sign_celltype_pairs] = 'red'
selDT[, `:=`(LR_cell_comb, factor(LR_cell_comb, clus_sort_names_row))]
# change the col order
clus_sort_names_col = lig_rep_positive_1$LR_comb
x.text <- transpose(as.data.frame(strsplit(clus_sort_names_col, split = "--")))
colnames(x.text) = c('ligand', 'receptor')
selDT[, `:=`(LR_comb, factor(LR_comb, clus_sort_names_col))]

# set the max of the color scale
selDT$mean_ctrl[selDT$mean_ctrl>0.4]=0.4
max = max(selDT$mean_ctrl)
median = median(selDT$mean_ctrl)
mean = mean(selDT$mean_ctrl)
min= min(selDT$mean_ctrl)
ggplot()+ geom_tile(data = selDT, aes_string(x = "LR_comb", y = "LR_cell_comb", fill = "mean_ctrl")) +
  theme_classic() + 
  labs(fill='mean\ncontrol\nScaledSpatialSignalingScore')+
  annotate(geom = "text", x=c(0), y = -3.5, label = c('receptor'), size = 3.5, angle=90,hjust = 0,fontface="bold")+
  annotate(geom = "text", x=c(0), y = -4, label = c('ligand'), size = 3.5, angle=90,hjust = 1,fontface="bold")+
  annotate(geom = "text", y =c(nrow(y.text)+1), x = -7.5, label = c('sender'), size = 3.5,hjust = 1,fontface="bold")+
  annotate(geom = "text", y = c(nrow(y.text)+1), x = -7, label = c('receiver'), size = 3.5,hjust = 0,fontface="bold")+
  annotate(geom = "text", y = c(nrow(y.text)+1), x = -7.25, label = c('-'), size = 3.5,hjust = 0.5,fontface="bold")+
  annotate(geom = "text", x = seq_len(nrow(x.text)), y = -3.5, label = x.text$receptor, size = 2.7, angle=90,hjust = 0)+
  annotate(geom = "text", x = seq_len(nrow(x.text)), y = -4, label = x.text$ligand, size = 2.7, angle=90,hjust = 1)+
  annotate(geom = "text", y = seq_len(nrow(y.text)), x = -7.5, label = y.text$sender, colour=y.text$color,size = 2.7,hjust = 1)+
  annotate(geom = "text", y = seq_len(nrow(y.text)), x = -7.25, label = y.text$symble, colour=y.text$color,size = 2.7,hjust = 0.5)+
  annotate(geom = "text", y = seq_len(nrow(y.text)), x = -7, label = y.text$receiver, colour=y.text$color,size = 2.7,hjust = 0)+
  coord_cartesian(ylim = c(0.5, nrow(y.text)+0.5),xlim=c(0.5,nrow(x.text)+0.5),expand = FALSE, clip = "off")+
  theme(plot.margin=unit(c(1.5,1,6,11),'lines'),axis.text = element_blank(),axis.title = element_blank())+
  scale_fill_gradient2(low='blue',high='red',mid='yellow',midpoint =(min+max)/2)
ggsave(paste0(data_dir,"positive_ctrl/",save.id,'_',cluster_column,'_mean_ScaledSpatialSignalingScore_of_positive_lig-rep_on_ctrl_dataset_',spatial_network_name,'.png'),
       width = 7.6,height=3.2,units = 'in')

#-----------------------------plot hist of ScaledSpatialSignalingScore score---------------------
ScaledSpatialSignalingScore = readRDS(paste0(data_dir_ttest,save.id,'_ScaledSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
ScaledSpatialSignalingScore_sub = ScaledSpatialSignalingScore[ScaledSpatialSignalingScore$p.adjust<=0.05,]
ScaledSpatialSignalingScore_sub = ScaledSpatialSignalingScore_sub[abs(ScaledSpatialSignalingScore_sub$mean_diff)>0.0,]
png(paste0(data_dir_ttest,'hist_mean_ctrl_ScaledSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(ScaledSpatialSignalingScore$mean_ctrl,breaks=100)
dev.off()
png(paste0(data_dir_ttest,'hist_mean_ctrl_ScaledSpatialSignalingScore_padj0.05_absmeandiff0',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(ScaledSpatialSignalingScore_sub$mean_ctrl,breaks=100)
dev.off()

score = readRDS(paste0(data_dir_ttest,save.id,'_DifferentialSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
score_sub = score[score$p.adjust<=0.05,]
score_sub = score_sub[abs(score_sub$mean_diff)>0.05,]
png(paste0(data_dir_ttest,'hist_mean_ctrl_SpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score$mean_ctrl,breaks=100)
dev.off()
png(paste0(data_dir_ttest,'hist_mean_ctrl_SpatialSignalingScore_padj0.05_absmeandiff0_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score_sub$mean_ctrl,breaks=100)
dev.off()

png(paste0(data_dir_ttest,'hist_mean_ctrl_SpatialSignalingScore_0_20_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score$mean_ctrl,breaks=1000,xlim=c(0,20))
dev.off()
#-----------------------------compare ScaledSpatialSignalingScore calculated by measured and imputed expression-----------------------
# need to run spatial LR cell cell interaction on SCT assay first
assay = 'SCT'
cluster_column = 'celltype.rpca1'
ScaledSpatialSignalingScore_measured = readRDS(paste0(data_dir_ttest,save.id,'_all_ScaledSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
#SpatialSignalingScore_measured = readRDS(paste0(data_dir_ttest,save.id,'_all_SpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
png(paste0(data_dir,"measured_imputed/hist_ScaledSpatialSignalingScore_measured_all.png"),height=1000,width=1000)
hist(ScaledSpatialSignalingScore_measured$mean_all,breaks=100)
dev.off()
assay = 'SCTpred'
cluster_column = 'celltype.rpca1'

ScaledSpatialSignalingScore_imputed = readRDS(paste0(data_dir_ttest,save.id,'_all_ScaledSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
#SpatialSignalingScore_imputed = readRDS(paste0(data_dir_ttest,save.id,'_all_SpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
png(paste0(data_dir,"measured_imputed/hist_ScaledSpatialSignalingScore_imputed_all.png"),height=1000,width=1000)
hist(ScaledSpatialSignalingScore_imputed$mean_all,breaks=100)
dev.off()

lig_rec = unique(ScaledSpatialSignalingScore_measured$LR_comb)
max_LR_expr = data.frame(row.names = paste(lig_rec))
max_LR_expr_pred = data.frame(row.names = paste(lig_rec))
assay = 'SCTpred'
for (dataset in c(8:19)){# change dataset from 1 to length(data_name[dataset])11,15
  results_folder = paste0(data_dir,'/',data_name[dataset],'/')
  bo_test = readRDS(paste0(results_folder,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name, "_assay_",assay,".rds"))
  spatial_all_scores<-bo_test@graphs[[spatial_network_name]]$SpatialSignalingScore[[cluster_column]]
  # cast the lig_expr into a separate celltypes interaction
  LR_expr = spatial_all_scores[,c('LR_comb','LR_cell_comb','LR_expr')]
  colnames(LR_expr)[3] = 'Value'
  LR_expr = dcast(LR_expr,LR_comb~LR_cell_comb)
  rownames(LR_expr) = LR_expr$LR_comb
  LR_expr = LR_expr[lig_rec,]
  LR_expr = LR_expr[,-1]
  #max lig_expr across all interaction for each lig-rep
  max_LR_expr_pred[[paste(data_name[dataset])]] = apply(LR_expr,1,max)#[lig_rec]
}
assay = 'SCT'
for (dataset in c(8:19)){# change dataset from 1 to length(data_name[dataset])11,15
  results_folder = paste0(data_dir,'/',data_name[dataset],'/')
  bo_test = readRDS(paste0(results_folder,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name, "_assay_",assay,".rds"))
  spatial_all_scores<-bo_test@graphs[[spatial_network_name]]$SpatialSignalingScore[[cluster_column]]
  # cast the lig_expr into a separate celltypes interaction
  LR_expr = spatial_all_scores[,c('LR_comb','LR_cell_comb','LR_expr')]
  colnames(LR_expr)[3] = 'Value'
  LR_expr = dcast(LR_expr,LR_comb~LR_cell_comb)
  rownames(LR_expr) = LR_expr$LR_comb
  LR_expr = LR_expr[lig_rec,]
  LR_expr = LR_expr[,-1]
  #max lig_expr across all interaction for each lig-rep
  max_LR_expr[[paste(data_name[dataset])]] = apply(LR_expr,1,max)#[lig_rec]
}
max_LR_expr$LR = rownames(max_LR_expr)
max_LR_expr_pred$LR = rownames(max_LR_expr_pred)
max_LR_expr_1 = melt(max_LR_expr,id.vars =c("LR"))
colnames(max_LR_expr_1)[3] = 'measured'
max_LR_expr_pred_1 =  melt(max_LR_expr_pred,id.vars =c("LR"))
colnames(max_LR_expr_pred_1)[3] = 'imputed'
max_LR_expr_all = max_LR_expr_1
max_LR_expr_all$imputed = max_LR_expr_pred_1$imputed

ggplot(max_LR_expr_all,aes(x=measured,y=imputed))+geom_point(color='red',shape=1)+ggtitle('max_LR_expr_all')
ggsave(paste0(data_dir,'/measured_imputed/imputed-measured.png'),height=10,width=10)
cutoff = 0
max_LR_expr_all_select = max_LR_expr_all[max_LR_expr_all$imputed>cutoff & !is.na(max_LR_expr_all$measured)&max_LR_expr_all$measured>cutoff,]

#draw scatter plot
all_scores = NULL
for (dataset in c(8:19)){
  
  results_folder = paste0(data_dir,'/',data_name[dataset],'/')
  if (!dir.exists(results_folder)){
    dir.create(results_folder)}
  
  LR_comb_select = lig_rec#max_LR_expr_all_select$LR[max_LR_expr_all_select$variable %in% data_name[dataset] ]
  if (length(LR_comb_select)!=0){
    assay = 'SCTpred'
    bo_test = readRDS(paste0(results_folder,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name, "_assay_",assay,".rds"))
    spatial_all_scores<-bo_test@graphs[[spatial_network_name]]$SpatialSignalingScore[[cluster_column]]
    spatial_all_scores_pred = spatial_all_scores[spatial_all_scores$LR_comb %in% LR_comb_select,c('LR_comb',"LR_cell_comb","ScaledSpatialSignalingScore")]
    assay = 'SCT'
    bo_test = readRDS(paste0(results_folder,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name, "_assay_",assay,".rds"))
    spatial_all_scores<-bo_test@graphs[[spatial_network_name]]$SpatialSignalingScore[[cluster_column]]
    spatial_all_scores = spatial_all_scores[spatial_all_scores$LR_comb %in% LR_comb_select,c('LR_comb',"LR_cell_comb","ScaledSpatialSignalingScore")]
    colnames(spatial_all_scores)[3] = c("ScaledSpatialSignalingScore_measured")
    spatial_all_scores$ScaledSpatialSignalingScore_imputed = spatial_all_scores_pred$ScaledSpatialSignalingScore
    spatial_all_scores$old_name = data_name[dataset]
    spatial_all_scores$dataset = substr(rename[dataset-7],1,17)
    all_scores = rbind(all_scores,spatial_all_scores)
  }
}
saveRDS(all_scores,paste0(data_dir,"measured_imputed/ScaledSpatialSignalingScore_measured_vs_imputed_common_LR.rds"))
all_scores<-readRDS(paste0(data_dir,"measured_imputed/ScaledSpatialSignalingScore_measured_vs_imputed_common_LR.rds"))

png(paste0(data_dir,"measured_imputed/hist_ScaledSpatialSignalingScore_measured_common_LRCC.png"),height=1000,width=1000)
hist(all_scores$ScaledSpatialSignalingScore_measured,breaks=100)
dev.off()
cutoff = 0
all_scores_subset = all_scores[all_scores$ScaledSpatialSignalingScore_measured>cutoff & all_scores$ScaledSpatialSignalingScore_imputed>cutoff,]
ggplot(data = all_scores_subset,aes(x=log2(ScaledSpatialSignalingScore_imputed),
                                   y=log2(ScaledSpatialSignalingScore_measured)))+geom_point(aes(color=dataset))+
  geom_abline(slope=1,intercept = 0)+theme_bw()+
  #geom_smooth(method = "lm", se = FALSE)+
    theme(title=element_text(size=20),axis.title= element_text(size=20),legend.text= element_text(size=20),axis.text = element_text(size=15) )

ggsave(paste0(data_dir,"measured_imputed/log2_ScaledSpatialSignalingScore_measured_vs_imputed_color_data_cutoff_",cutoff,".png"),width = 11,height=7,units = 'in')

#print the correlation
cor(all_scores_subset$ScaledSpatialSignalingScore_measured,all_scores_subset$ScaledSpatialSignalingScore_imputed)
#-------------
all_scores = NULL
for (dataset in c(8:19)){
  
  results_folder = paste0(data_dir,data_name[dataset],'/')
  if (!dir.exists(results_folder)){
    dir.create(results_folder)}
  
  LR_comb_select = lig_rec#max_LR_expr_all_select$LR[max_LR_expr_all_select$variable %in% data_name[dataset] ]
  if (length(LR_comb_select)!=0){
    assay = 'SCTpred'
    bo_test = readRDS(paste0(results_folder,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name, "_assay_",assay,".rds"))
    spatial_all_scores<-bo_test@graphs[[spatial_network_name]]$SpatialSignalingScore[[cluster_column]]
    spatial_all_scores_pred = spatial_all_scores[spatial_all_scores$LR_comb %in% LR_comb_select,c('LR_comb',"LR_cell_comb","SpatialSignalingScore")]
    assay = 'SCT'
    bo_test = readRDS(paste0(results_folder,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name, "_assay_",assay,".rds"))
    spatial_all_scores<-bo_test@graphs[[spatial_network_name]]$SpatialSignalingScore[[cluster_column]]
    spatial_all_scores = spatial_all_scores[spatial_all_scores$LR_comb %in% LR_comb_select,c('LR_comb',"LR_cell_comb","SpatialSignalingScore")]
    colnames(spatial_all_scores)[3] = c("SpatialSignalingScore_measured")
    spatial_all_scores$SpatialSignalingScore_imputed = spatial_all_scores_pred$SpatialSignalingScore
    spatial_all_scores$old_name = data_name[dataset]
    spatial_all_scores$dataset = substr(rename[dataset-7],1,17)
    all_scores = rbind(all_scores,spatial_all_scores)
  }
}
saveRDS(all_scores,paste0(data_dir,"measured_imputed/SpatialSignalingScore_measured_vs_imputed_common_LR.rds"))
all_scores<-readRDS(paste0(data_dir,"measured_imputed/SpatialSignalingScore_measured_vs_imputed_common_LR.rds"))

cutoff = 0
all_scores_subset = all_scores[all_scores$SpatialSignalingScore_measured>cutoff & all_scores$SpatialSignalingScore_imputed>cutoff,]
ggplot(data = all_scores_subset,aes(x=log2(SpatialSignalingScore_imputed),
                                    y=log2(SpatialSignalingScore_measured)))+geom_point(aes(color=dataset))+
  geom_abline(slope=1,intercept = 0)+
  #geom_smooth(method = "lm", se = FALSE)+
  theme(title=element_text(size=20),axis.title= element_text(size=20),legend.text= element_text(size=20),axis.text = element_text(size=15) )

ggsave(paste0(data_dir,"measured_imputed/log2_SpatialSignalingScore_measured_vs_imputed_color_data_cutoff_",cutoff,".png"),width = 14,height=10,units = 'in')

#print the correlation
cor(all_scores_subset$SpatialSignalingScore_measured,all_scores_subset$SpatialSignalingScore_imputed)

