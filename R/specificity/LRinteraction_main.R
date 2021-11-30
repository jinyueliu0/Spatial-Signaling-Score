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
#load our own function
source("/home/ubuntu/specificity/DistToDataframe.R")
source("/home/ubuntu/specificity/GenerateSpatialNetwork.R")
source("/home/ubuntu/specificity/CalculateSpecificty.R")
source("/home/ubuntu/specificity/LoadAllSpecificity.R")
source("/home/ubuntu/specificity/FindDifferentialInteractionScore.R")
source("/home/ubuntu/specificity/ttestDotplot.R")
source("/home/ubuntu/script/ExprsinAllDataset.R")
source("/home/ubuntu/specificity/AnalysisSpatialNetworks.R")


#-----------------------------initialze all paremeters and path, must run every times-------------------------------
lib='B4'
step4_option = read.table(paste0('/home/ubuntu/preprocessed_results_filtered/',lib,'/QC_step4_option_',lib,'.txt'),header = TRUE)
#all dataset name in this library
data_name = as.character(step4_option[,1])
#get selected ligand-receptor pairs
selected_pairs = read.csv(file='/home/ubuntu/ligand-receptor/selected_ligand-receptor_pairs_latest2020_threshold-1_20210923.txt')
selected_pairs = selected_pairs[,-1]
selected_pairs$LR_comb = paste0(selected_pairs$ligand,'--',selected_pairs$receptor)
#format of selected ligand-receptor pairs
#   "ligand"  "receptor"  "ligand.location" "LR_comb" 
# 1 ...
# 2 ...
# ...
#choose assay 'SCT': measured expression,'SCTpred': imputed expression, all use 'counts' slot
assay = 'SCTpred'
#choose method of specificity 1:demoninator being # of interacted receiver cells,
#                             2:demoninator being # of all receiver cells,
save.id = 2
# directory of specificity for all dataset
data_dir = '/home/ubuntu/ligand-receptor/B4/'
# directory of specificity for test
data_dir_ttest = '/home/ubuntu/ligand-receptor/B4/ttest/'
# choose the clusters to be processed 
# predicted labels from label transfer: 'celltype.rpca.merge': fine clusters, 'cellgroups.rpcaA':course clusters
# de novo clustering labels: 'celltype': fine clusters, 'cellgroupsA':course clusters
cluster_column = "celltype.rpca.merge"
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
#-----------------------------note---------------
##all steps will saved intermediate results
##once run the steps for the first time, steps behind will directly load the saved results
#-----------------------------check lig-rep in sfari--------------------
# load the SFARI genes list
sfari.gene = read.csv('/home/ubuntu/ligand-receptor/sfari_gene/SFARI-Gene_genes_09-02-2021release_09-14-2021export.csv')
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
MerFISH_all = readRDS(file = paste0('/home/ubuntu/5_labeltransfer_140921/merged2_trans-imputed_rec-lig-mfish-genes_281021.rds'))

#add cell metadata
# course clusters from label transfer: 'cellgroups.rpcaA' exclude IEG subtype
cellgroups.rpca = as.character(MerFISH_all$celltype.rpca)
cellgroups.rpca[cellgroups.rpca=='ExN-deep-i' |cellgroups.rpca=='ExN-deep-ii' |cellgroups.rpca=='ExN-pioneer'] = 'ExN-deep'
cellgroups.rpca[cellgroups.rpca=='ExN-newborn-ii' |cellgroups.rpca=='ExN-diff'] = 'ExN-newborn_diff'
cellgroups.rpca[cellgroups.rpca=='IP' |cellgroups.rpca=='IP-cycling'|cellgroups.rpca=='IP-G2M'|
                  cellgroups.rpca=='ExN-newborn-i'] = 'IP_ExN-newborn'
cellgroups.rpca[cellgroups.rpca=='RG-G2M'] = 'mitotic-RG'
cellgroups.rpca[cellgroups.rpca=='oRG'|cellgroups.rpca=='vRG'|cellgroups.rpca=='RG-cycling'] = 'RG'
MerFISH_all <- AddMetaData(object = MerFISH_all, metadata = cellgroups.rpca,col.name = 'cellgroups.rpcaA')

# fine clusters from label transfer: 'celltype.rpca.merge'
cellgroups.rpca = as.character(MerFISH_all$celltype.rpca)
cellgroups.rpca[cellgroups.rpca=='ExN-deep-i' |cellgroups.rpca=='ExN-deep-ii' ] = 'ExN-deep'
cellgroups.rpca[cellgroups.rpca=='IP' |cellgroups.rpca=='IP-cycling'|cellgroups.rpca=='IP-G2M'|
                  cellgroups.rpca=='ExN-newborn-i'] = 'IP_ExN-newborn-i'
MerFISH_all <- AddMetaData(object = MerFISH_all, metadata = cellgroups.rpca,col.name = 'celltype.rpca.merge')

# coarse clusters from de novo clustering:'cellgroupsA', exclude IEG subtype
cellgroups = as.character(MerFISH_all$celltype)
cellgroups[cellgroups=='ExN-deep' |cellgroups=='ExN-pioneer'] = 'ExN-deep'
cellgroups[cellgroups=='ExN-newborn-ii' |cellgroups=='ExN-diff'] = 'ExN-newborn_diff'
cellgroups[cellgroups=='IP_ExN-newborn-i'] = 'IP_ExN-newborn'
cellgroups[cellgroups=='RG-G2M'] = 'mitotic-RG'
cellgroups[cellgroups=='oRG'|cellgroups=='vRG'|cellgroups=='RG-cycling'] = 'RG'
MerFISH_all <- AddMetaData(object = MerFISH_all, metadata = cellgroups,col.name = 'cellgroupsA')

# coarse clusters from label transfer:'cellgroups.rpcaB' include IEG subtype
cellgroups.rpca = as.character(MerFISH_all$celltype.rpca)
cellgroups.rpca[cellgroups.rpca=='ExN-deep-i' |cellgroups.rpca=='ExN-deep-ii' |cellgroups.rpca=='ExN-pioneer'] = 'ExN-deep'
cellgroups.rpca[cellgroups.rpca=='ExN-newborn-ii' |cellgroups.rpca=='ExN-diff'|cellgroups.rpca=='ExN-IEG'] = 'ExN-newborn_diff'
cellgroups.rpca[cellgroups.rpca=='IP' |cellgroups.rpca=='IP-cycling'|cellgroups.rpca=='IP-G2M'|
                  cellgroups.rpca=='ExN-newborn-i'] = 'IP_ExN-newborn'
cellgroups.rpca[cellgroups.rpca=='RG-G2M'] = 'mitotic-RG'
cellgroups.rpca[cellgroups.rpca=='oRG'|cellgroups.rpca=='vRG'|cellgroups.rpca=='RG-cycling'|cellgroups.rpca=='RG-IEG'] = 'RG'
MerFISH_all <- AddMetaData(object = MerFISH_all, metadata = cellgroups.rpca,col.name = 'cellgroups.rpcaB')

# coarse clusters from de novo clustering:'cellgroupsB' include IEG subtype
cellgroups = as.character(MerFISH_all$celltype)
cellgroups[cellgroups=='ExN-deep' |cellgroups=='ExN-pioneer'] = 'ExN-deep'
cellgroups[cellgroups=='ExN-newborn-ii' |cellgroups=='ExN-diff'|cellgroups=='ExN-IEG'] = 'ExN-newborn_diff'
cellgroups[cellgroups=='IP_ExN-newborn-i'] = 'IP_ExN-newborn'
cellgroups[cellgroups=='RG-G2M'] = 'mitotic-RG'
cellgroups[cellgroups=='oRG'|cellgroups=='vRG'|cellgroups=='RG-cycling'|cellgroups=='RG-IEG'] = 'RG'
MerFISH_all <- AddMetaData(object = MerFISH_all, metadata = cellgroups,col.name = 'cellgroupsB')

# calculate the match between predicted label from label transfer and denovo clusters
table(as.character(MerFISH_all$celltype)==as.character(MerFISH_all$celltype.rpca.merge))[2]/length(MerFISH_all$celltype.rpca.merge)
table(MerFISH_all$cellgroups.rpcaA==MerFISH_all$cellgroupsA)[2]/length(MerFISH_all$celltype.rpca)

#-----------------------------subset single MerFISH dataset----------------
# for loop to subset all dataset
for (dataset in c(8:19)){# 
  #result saving folder 
  results_folder = paste0('/home/ubuntu/ligand-receptor/merfish_ligand-receptor/')
  if (!dir.exists(results_folder)){
    dir.create(results_folder)
  }
  
  #------------------------subset merfish data------
  Mer.subset = subset(MerFISH_all, subset = orig.ident==data_name[dataset])
  data_folders = paste0('/home/ubuntu/preprocessed_results/',lib,'/',data_name[dataset])

  # rename the cell_id from dataset_name_cell_xxxxxx to xxxxxx
  cell_id = names(Idents(Mer.subset))
  cell_id = substr(cell_id,7+nchar(data_name[dataset]),16+nchar(data_name[dataset]))
  Idents(Mer.subset) = cell_id
  Mer.subset<-RenameCells(Mer.subset, new.names =as.character(Idents(Mer.subset))) 
  # save the MerFISH data for single dataset as Seurat object
  saveRDS(Mer.subset,paste0(results_folder,data_name[dataset],"_Seurat_object.rds"))
  
  # get the cells location, celltypes... saved saparately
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
  location_save$cellgroupsA = Mer.subset$cellgroupsA
  location_save$cellgroupsB = Mer.subset$cellgroupsB
  
  location_save$celltype.rpca = Mer.subset$celltype.rpca
  location_save$cellgroups.rpcaA = Mer.subset$cellgroups.rpcaA
  location_save$cellgroups.rpcaB = Mer.subset$cellgroups.rpcaB
  
  write.csv(location_save,paste0("/home/ubuntu/ligand-receptor/cell_location/",data_name[dataset],'-cell_location_new.txt'))
}


#-----------------------------visualize cell group on tissue map--------------------------------------
for (dataset in c(8:19)){
  results_folder = paste0('/home/ubuntu/ligand-receptor/merfish_ligand-receptor/')
  
  if (!dir.exists(results_folder)){
    dir.create(results_folder)
  }
  
  #------------------------load one merfish data------
  MerFISH = readRDS(paste0("/home/ubuntu/ligand-receptor/merfish_ligand-receptor/",data_name[dataset],"_Seurat_object.rds"))
  # get cell location
  mer.loc <- data.frame(row.names = Idents(MerFISH))
  mer.loc$X = MerFISH$X
  mer.loc$Y = MerFISH$Y
  actual_height = max(MerFISH$Y) - min(MerFISH$Y)
  actual_width = max(MerFISH$X) - min(MerFISH$X)
  height = actual_height/1000 # plot height
  width = actual_width/1000 # plot width
  size = width/50 # dot size
  stroke = size/2 # stroke thickness
  
  Idents(MerFISH) <- MerFISH$cellgroups
  # subset cells from each group
  cells.select1 <- WhichCells(MerFISH, idents =c("ExN-deep_pioneer"))
  mer.loc.select1 <- mer.loc[row.names(mer.loc) %in% cells.select1, ]
  
  cells.select2 <- WhichCells(MerFISH, idents =c("ExN-diff_newborn-ii"))
  mer.loc.select2 <- mer.loc[row.names(mer.loc) %in% cells.select2, ]
  
  cells.select3 <- WhichCells(MerFISH, idents =c("IP_ExN-newborn-i"))
  mer.loc.select3 <- mer.loc[row.names(mer.loc) %in% cells.select3, ]
  
  cells.select4 <- WhichCells(MerFISH, idents =c("RG"))
  mer.loc.select4 <- mer.loc[row.names(mer.loc) %in% cells.select4, ]
  
  cells.select5 <- WhichCells(MerFISH, idents =c("RG-mitotic"))
  mer.loc.select5 <- mer.loc[row.names(mer.loc) %in% cells.select5, ]
  # plot
  ggplot(data=mer.loc, aes(x = X, y = Y)) + geom_point(colour = 'grey', size = size)+ DarkTheme() + 
    geom_point(data = mer.loc.select1, color = "orange", size = size) +
    geom_point(data = mer.loc.select2, color = "white", size = size) +
    geom_point(data = mer.loc.select3, color = "blue", size = size) +
    geom_point(data = mer.loc.select4, color = "magenta", size = size) +
    geom_point(data = mer.loc.select5, color = "springgreen", size = size) 
  ggsave(last_plot(), file=paste0("/home/ubuntu/5_labeltransfer_310821/tissue_map/combi-", data_name[dataset], "-denovo.tiff"), width = width, height = height, units = "cm", type = "cairo")
  
}


#-----------------------------generate spatial network, calculate proportion of interacting receiver cells---------------

for (dataset in c(8:19)){
  results_folder = paste0('/home/ubuntu/ligand-receptor/',lib,'/',data_name[dataset],'/')
  if (!dir.exists(results_folder)){
    dir.create(results_folder)
  }
  # load single merfish dataset
  bo_test = readRDS(paste0("/home/ubuntu/ligand-receptor/merfish_ligand-receptor/",data_name[dataset],"_Seurat_object.rds"))
  loc <- data.frame(row.names = Idents(bo_test))
  loc$X = bo_test$X
  loc$Y = bo_test$Y
  actual_height = max(bo_test$Y) - min(bo_test$Y)
  actual_width = max(bo_test$X) - min(bo_test$X)
  height = actual_height/1000 # plot height
  width = actual_width/1000 
  size = width/50
  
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
  Idents(bo_test) <- bo_test$cellgroups.rpcaA
  
  cells.select1 <- WhichCells(bo_test, idents =c("ExN-deep"))
  mer.loc.select1 <- loc[row.names(loc) %in% cells.select1, ]
  
  cells.select2 <- WhichCells(bo_test, idents =c("ExN-newborn_diff"))
  mer.loc.select2 <- loc[row.names(loc) %in% cells.select2, ]
  
  cells.select3 <- WhichCells(bo_test, idents =c("IP_ExN-newborn"))
  mer.loc.select3 <- loc[row.names(loc) %in% cells.select3, ]
  
  cells.select4 <- WhichCells(bo_test, idents =c("RG"))
  mer.loc.select4 <- loc[row.names(loc) %in% cells.select4, ]
  
  cells.select5 <- WhichCells(bo_test, idents =c("mitotic-RG"))
  mer.loc.select5 <- loc[row.names(loc) %in% cells.select5, ]
  Idents(bo_test) <- idents

  pl <- ggplot(data=loc,aes(x=X,y=Y))+theme_bw()+geom_point(colour = 'grey', size = size)+DarkTheme() + 
    geom_point(data = mer.loc.select1, color = "orange", size = size) +
    geom_point(data = mer.loc.select2, color = "white", size = size) +
    geom_point(data = mer.loc.select3, color = "blue", size = size) +
    geom_point(data = mer.loc.select4, color = "magenta", size = size) +
    geom_point(data = mer.loc.select5, color = "springgreen", size = size)+
    geom_segment(data = bo_test@graphs[[spatial_network_name]][["networkDT"]],
                 aes(x = sdimx_begin, y = sdimy_begin, xend = sdimx_end,yend = sdimy_end),
                 color='red', size = 0.1,alpha = 1)
  ggsave(paste0(results_folder,'2_spatial_network/Networks_',spatial_network_name,'_',cluster_column,'.png'),width = width,height=height,units = 'in')
 
  #-----------------------------calculate proportion of interacting receiver cell #-----------
  # we did for 4 kinds of clusters
  # select the celltypes we are interested
  selected_clusters = c( "ExN-deep" ,"ExN-newborn_diff","RG","IP_ExN-newborn" ,"mitotic-RG"  )
  bo_test<-AnalysisSpatialNetworks(object=bo_test,
                                   cluster_column = 'cellgroups.rpcaA',
                                   selected_clusters = selected_clusters,
                                   slot = 'counts',
                                   selected_pairs = selected_pairs,
                                   networks = spatial_network_name)
  #proportion save under: bo_test@graphs[[spatial_network_name]][['proportion']][[cluster_column]]
  
  bo_test<-AnalysisSpatialNetworks(object=bo_test,
                                   cluster_column = 'cellgroupsA',
                                   selected_clusters = selected_clusters,
                                   slot = 'counts',
                                   selected_pairs = selected_pairs,
                                   networks = spatial_network_name)
  selected_clusters = c("ExN-deep","ExN-diff","ExN-newborn-ii","oRG","IP_ExN-newborn-i",
                        "vRG","RG-G2M", "ExN-pioneer","RG-cycling" )
  bo_test<-AnalysisSpatialNetworks(object=bo_test,
                                   cluster_column = 'celltype.rpca.merge',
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
proportion_all = NULL
for(dataset in c(ctrl_name,case_name)){
  data_folders = paste0(data_dir,dataset,'/')
  bo_test<-readRDS(paste0(data_folders,"1_Seurat_object_",spatial_network_name,".rds"))
  spatial_all_scores<-bo_test@graphs[[spatial_network_name]][['proportion']][[cluster_column]]
  spatial_all_scores$data = dataset
  proportion_all = rbind(proportion_all,spatial_all_scores)
}

write.csv(proportion_all,paste0(data_dir,'proportion/proportion_all_',cluster_column,'_',spatial_network_name,'.csv'))
# if saved proportion for all datasets, can directly load
#proportion_all = read.csv (paste0(data_dir,'proportion/proportion_all_',cluster_column,'_',spatial_network_name,'.csv'))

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
selected_clusters = c( "ExN-deep" ,"ExN-newborn_diff","RG","IP_ExN-newborn" ,"mitotic-RG"  )
if (cluster_column == "celltype.rpca.merge" |cluster_column == "celltype") {
  selected_clusters = c("ExN-deep","ExN-diff","ExN-newborn-ii","oRG","IP_ExN-newborn-i",
                        "vRG","RG-G2M", "ExN-pioneer","RG-cycling" )
}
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
  combn_DT$proportion_1[i] = proportion_mean[proportion_mean$LR_cell_comb %in% combn_DT$LR_cell_comb_1[i],"mean_ctrl"]
  combn_DT$proportion_2[i]  = proportion_mean[proportion_mean$LR_cell_comb %in% combn_DT$LR_cell_comb_2[i],"mean_ctrl"]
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
  annotate(geom = "text", y=c(nrow(x.text)+1), x = -0.45, label = c('receiver'), size = 6,hjust = 0)+
  annotate(geom = "text", y=c(nrow(x.text)+1), x = -0.5, label = c('sender'), size = 6, hjust = 1)+
  annotate(geom = "text", y = seq_len(nrow(x.text)), x = -0.45, label = x.text$receiver, size = 5,colour = x.text$color,hjust = 0)+
  annotate(geom = "text", y = seq_len(nrow(x.text)), x = -0.5, label = x.text$sender, size = 5,colour = x.text$color,hjust = 1)+
  coord_cartesian(xlim=c(0,1),ylim=c(0.5,nrow(x.text)+0.5),expand = FALSE, clip = "off")+
  theme(plot.margin=unit(c(2,1,1,18),'lines'),axis.text.y = element_blank(),axis.title = element_blank())
ggsave(paste0(data_dir,'proportion/',cluster_column,'_proportion_0.2_case_vs_ctrl_',spatial_network_name,'.png'),
       width = 9,height=16,units = 'in')

#-----------------------------do spatial LR cell cell interaction-----------

for (dataset in c(8:19)){
  #result saving folder 
  print(data_name[dataset])
  results_folder = paste0('/home/ubuntu/ligand-receptor/',lib,'/',data_name[dataset],'/')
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
  selected_cluster_pairs = read.csv(paste0(data_dir,'proportion/selected_cluster_pairs_proportion_',prop_thrd,'_celltype.rpca.merge_',spatial_network_name,'.csv'))
  selected_cluster_pairs = sort(selected_cluster_pairs$x)
  bo_test<-CalculateSpecificty(object=bo_test,
                               cluster_column = 'celltype.rpca.merge',
                               selected_cluster_pairs = selected_cluster_pairs,
                               assay = assay,
                               slot = 'counts',
                               selected_pairs = selected_pairs,
                               networks = spatial_network_name,
                               save.id = save.id)
  bo_test<-CalculateSpecificty(object=bo_test,
                               cluster_column = "celltype",
                               selected_cluster_pairs = selected_cluster_pairs,
                               assay = assay,
                               slot = 'counts',
                               selected_pairs = selected_pairs,
                               networks = spatial_network_name,
                               save.id = save.id)
  #save the Seurat object into .rds
  saveRDS(bo_test,paste0(results_folder,save.id,"_Seurat_object_specificity",spatial_network_name, "_assay_",assay,".rds"))
}

#-----------------------------load specificity all dataset------------
# get shortlist celltype pairs
selected_cluster_pairs = read.csv(paste0(data_dir,'proportion/selected_cluster_pairs_proportion_',prop_thrd,'_',cluster_column,'_',spatial_network_name,'.csv'))
selected_cluster_pairs = sort(selected_cluster_pairs$x)
# function to load all specificity
specificity_all_dataset = LoadAllSpecificity(case_name=case_name, ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                             cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                             spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                             assay = assay)

saveRDS(specificity_all_dataset,paste0(data_dir,'ttest/',save.id,'_all_specificity_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
#-----------------------------do t-test on spatial interaction score------------
# get shortlist celltype pairs
selected_cluster_pairs = read.csv(paste0(data_dir,'proportion/selected_cluster_pairs_proportion_0.2_',cluster_column,'_',spatial_network_name,'.csv'))
selected_cluster_pairs = sort(selected_cluster_pairs$x)
# call function run case and ctrl t-test on spatial interaction scores 
score_all_dataset = FindDifferentialInteractionScore(case_name=case_name, ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                                     cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                     spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                     assay = assay)

saveRDS(score_all_dataset,paste0(data_dir,'ttest/',save.id,'_ttest_interaction_score_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))

#-----------------------------visualize t-test results-----------
score = readRDS(paste0(data_dir_ttest,save.id,'_ttest_interaction_score_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
selected_pairs_sfari = read.csv(file='/home/ubuntu/ligand-receptor/sfari_ligand-receptor_pairs_latest2020_20210923.txt')

# set the parameter
size = "p.adjust"
color = "mean_diff_normalized"
metrics = "score"
thr.pvalue = NULL
filtering = TRUE
thr.diff = 0
thr.padjust = 0.05
thr.padjust.BH = NULL
orderby = size
top_num_per_pair = NULL#3L
top_num_all = NULL#20L
highlight = selected_pairs_sfari$LR_comb
cluster_on = "mean_diff_normalized"
max_diff=NULL
p.circle = 0.05

selected_clusters = c("ExN-pioneer","ExN-deep","ExN-diff","ExN-newborn-ii","IP_ExN-newborn-i", "oRG","vRG", "RG-cycling", "RG-G2M")
pair_order = expand.grid(selected_clusters,selected_clusters)
pair_order$sender.receiver = paste0(pair_order$Var2,'--',pair_order$Var1)
#write.csv(clus_sort_names_1,paste0(data_dir_ttest,save.id,"_top20_lig-rep_id.csv"))
#cluster_order_col = read.csv(paste0(data_dir_ttest,save.id,"_top20_lig-rep_id_2.csv"))
#cluster_order_col = paste0(cluster_order_col$ligand.receptor,"--",cluster_order_col$location)
lig.rep_order = ttestDotplot(metric_score=score, size=size,color=color,metrics = metrics,thr.padjust.BH = thr.padjust.BH,
             filtering = filtering,thr.pvalue = thr.pvalue,thr.diff = thr.diff,thr.padjust = thr.padjust,
             orderby = orderby,top_num_per_pair = top_num_per_pair,top_num_all=top_num_all,
             cluster_on =cluster_on, max_diff=max_diff,results_folder=data_dir_ttest,
             cluster_column=cluster_column,spatial_network_name=spatial_network_name,assay = assay,
             selected_pairs=selected_pairs_sfari,sfari = "_sfari",
             #highlight = highlight,
             clustering='col',cluster_order_row = pair_order$sender.receiver,#cluster_order_col = cluster_order_col,
             p.circle=p.circle,save.id=save.id,w.adjust = 3.5,h.adjust =4, saving_name = '_orderbysender')

# visualze the normalized mean diff distribution
png(paste0(data_dir_ttest,save.id,'_NMD_interaction_score_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score$mean_diff_normalized,breaks=100)
dev.off()
png(paste0(data_dir_ttest,save.id,'_NMD_-0.01_0.01_interaction_score_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score$mean_diff_normalized,breaks=5000,xlim=c(-0.01,0.01))
dev.off()
score_sub = score[score$p.adjust<=0.05,]
score_sub = score_sub[abs(score_sub$mean_diff_normalized)>0.0,]
score_sub = score_sub[score_sub$LR_comb %in% selected_pairs_sfari$LR_comb,]
png(paste0(data_dir_ttest,save.id,'_NMD_interaction_score_p.adj0.05_absmeandiff0_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score_sub$mean_diff_normalized,breaks=100)
dev.off()
png(paste0(data_dir_ttest,save.id,'_NMD_-0.05_0.05_interaction_score_p.adj0.05_absmeandiff0_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score_sub$mean_diff_normalized,breaks=200,xlim=c(-0.05,0.05))
dev.off()

#-----------------------------visualize of positive control lig-rep---------------------------------------------------
# lig-rep pairs from literature
lig_rep_positive =  read.csv(file='/home/ubuntu/ligand-receptor/B4/ttest/lig-rec-shortlist_161121.txt')
lig_rep_positive_1 = transpose(as.data.frame(strsplit(lig_rep_positive$LR_comb, split = "-")))
lig_rep_positive_1$LR_comb = paste0(lig_rep_positive_1$V1,'--',lig_rep_positive_1$V2)
# shortlist celltype pairs
celltype_select =  read.csv(file='/home/ubuntu/ligand-receptor/B4/ttest/pos-ctrl-shortlist',sep='\t')[,-1]
celltype_select_1 = transpose(as.data.frame(strsplit(celltype_select, split = "--")))
colnames(celltype_select_1) = c('sender','receiver')
celltype_select_1$sender.receiver = paste0(celltype_select_1$sender,'--',celltype_select_1$receiver)

#get the specificity for all dataset all lig-rep pairs
specificity = readRDS(paste0(data_dir_ttest,save.id,'_ttest_specificity_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
celltype_select_1 = celltype_select_1[celltype_select_1$sender.receiver %in% unique(specificity$LR_cell_comb),]

#subset control and positive selected lig-rep
specificity = specificity[specificity$LR_comb %in% lig_rep_positive_1$LR_comb,]
#subset selected celltype pairs
specificity = specificity[specificity$LR_cell_comb %in% celltype_select_1$sender.receiver,]
cluster_on = "mean_ctrl"
specificity_temp = expand.grid(celltype_select_1$sender.receiver,lig_rep_positive_1$LR_comb)
colnames(specificity_temp) = c("LR_cell_comb","LR_comb"  )
specificity_temp$LR_CC = paste0(specificity_temp$LR_comb,'---',specificity_temp$LR_cell_comb)
specificity_temp$mean_ctrl = 0
# get the mean specificity across all controls
specificity = rbind(specificity[,c("LR_cell_comb","LR_comb","LR_CC" ,"mean_ctrl" )],specificity_temp[!specificity_temp$LR_CC%in%specificity$LR_CC,])

selDT = as.data.table(specificity)
#reshape
selDT_d = data.table::dcast.data.table(selDT, LR_cell_comb ~LR_comb, value.var = cluster_on, fill = 0)
rownames = as.character(selDT_d[[1]])
write.csv(selDT_d,file='/home/ubuntu/ligand-receptor/B4/ttest/pos-ctrl-specificity')

# change the row order
clus_sort_names_row = celltype_select_1$sender.receiver
write.csv(clus_sort_names_row,paste0(data_dir_ttest,"all celltype pairs.csv"))
y.text <- transpose(as.data.frame(strsplit(clus_sort_names_row, split = "--")))
colnames(y.text ) = c('sender', 'receiver')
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
  labs(fill='mean\ncontrol\nspecificity')+
  annotate(geom = "text", x=c(0), y = -3.5, label = c('receptor'), size = 3.5, angle=90,hjust = 0)+
  annotate(geom = "text", x=c(0), y = -4, label = c('ligand'), size = 3.5, angle=90,hjust = 1)+
  annotate(geom = "text", y =c(nrow(y.text)+1), x = -7.5, label = c('sender'), size = 3.5,hjust = 1)+
  annotate(geom = "text", y = c(nrow(y.text)+1), x = -7, label = c('receiver'), size = 3.5,hjust = 0)+
  annotate(geom = "text", x = seq_len(nrow(x.text)), y = -3.5, label = x.text$receptor, size = 2.7, angle=90,hjust = 0)+
  annotate(geom = "text", x = seq_len(nrow(x.text)), y = -4, label = x.text$ligand, size = 2.7, angle=90,hjust = 1)+
  annotate(geom = "text", y = seq_len(nrow(y.text)), x = -7.5, label = y.text$sender, size = 2.7,hjust = 1)+
  annotate(geom = "text", y = seq_len(nrow(y.text)), x = -7, label = y.text$receiver, size = 2.7,hjust = 0)+
  coord_cartesian(ylim = c(0.5, nrow(y.text)+0.5),xlim=c(0.5,nrow(x.text)+0.5),expand = FALSE, clip = "off")+
  theme(plot.margin=unit(c(1.5,1,6,11),'lines'),axis.text = element_blank(),axis.title = element_blank())+
  scale_fill_gradient2(low='blue',high='red',mid='yellow',midpoint =(min+max)/2)
ggsave(paste0(data_dir_ttest,save.id,'_',cluster_column,'_mean_specificity_of_positive_lig-rep_on_ctrl_dataset_',spatial_network_name,'.png'),
       width = 6.5,height=3,units = 'in')

#-----------------------------plot hist of specificity and interaction score---------------------
specificity = readRDS(paste0(data_dir_ttest,save.id,'_ttest_specificity_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
specificity_sub = specificity[specificity$p.adjust<=0.05,]
specificity_sub = specificity_sub[abs(specificity_sub$mean_diff)>0.0,]
png(paste0(data_dir_ttest,'hist_mean_ctrl_specificity_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(specificity$mean_ctrl,breaks=100)
dev.off()
png(paste0(data_dir_ttest,'hist_mean_ctrl_specificity_padj0.05_absmeandiff0',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(specificity_sub$mean_ctrl,breaks=100)
dev.off()

score = readRDS(paste0(data_dir_ttest,save.id,'_ttest_interaction_score_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
score_sub = score[score$p.adjust<=0.05,]
score_sub = score_sub[abs(score_sub$mean_diff)>0.05,]
png(paste0(data_dir_ttest,'hist_mean_ctrl_interaction_score_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score$mean_ctrl,breaks=100)
dev.off()
png(paste0(data_dir_ttest,'hist_mean_ctrl_interaction_score__padj0.05_absmeandiff0_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score_sub$mean_ctrl,breaks=100)
dev.off()

png(paste0(data_dir_ttest,'hist_mean_ctrl_interaction_score_0_20_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score$mean_ctrl,breaks=1000,xlim=c(0,20))
dev.off()
#-----------------------------compare specificity calculated by measured and imputed expression-----------------------
# need to run spatial LR cell cell interaction on SCT assay first
assay = 'SCT'
specificity_measured = readRDS(paste0(data_dir_ttest,save.id,'_ttest_specificity_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
assay = 'SCTpred'
specificity_imputed = readRDS(paste0(data_dir_ttest,save.id,'_ttest_specificity_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
lig_rec = unique(specificity_measured$LR_comb)
max_LR_expr = data.frame(row.names = paste(lig_rec))
max_LR_expr_pred = data.frame(row.names = paste(lig_rec))
assay = 'SCTpred'
for (dataset in c(8:19)){# change dataset from 1 to length(data_name[dataset])11,15
  results_folder = paste0('/home/ubuntu/ligand-receptor/',lib,'/',data_name[dataset],'/')
  bo_test = readRDS(paste0(results_folder,save.id,"_Seurat_object_specificity",spatial_network_name, "_assay_",assay,".rds"))
  spatial_all_scores<-bo_test@graphs[[spatial_network_name]]$specificity[[cluster_column]]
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
  results_folder = paste0('/home/ubuntu/ligand-receptor/',lib,'/',data_name[dataset],'/')
  bo_test = readRDS(paste0(results_folder,save.id,"_Seurat_object_specificity",spatial_network_name, "_assay_",assay,".rds"))
  spatial_all_scores<-bo_test@graphs[[spatial_network_name]]$specificity[[cluster_column]]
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
colnames(max_LR_expr_pred_1)[3] = 'predicted'
max_LR_expr_all = max_LR_expr_1
max_LR_expr_all$predicted = max_LR_expr_pred_1$predicted

ggplot(max_LR_expr_all,aes(x=measured,y=predicted))+geom_point(color='red',shape=1)+ggtitle('max_LR_expr_all')
ggsave(paste0(data_dir,'/measured_imputed/pred-measure.png'),height=10,width=10)
max_LR_expr_all_select = max_LR_expr_all[max_LR_expr_all$predicted>0.1 & !is.na(max_LR_expr_all$measured)&max_LR_expr_all$measured>0.016,]

#draw scatter plot
all_scores = NULL
for (dataset in c(8:19)){
  
  results_folder = paste0('/home/ubuntu/ligand-receptor/',lib,'/',data_name[dataset],'/')
  if (!dir.exists(results_folder)){
    dir.create(results_folder)}
  
  LR_comb_select = max_LR_expr_all_select$LR[max_LR_expr_all_select$variable %in% data_name[dataset] ]
  if (length(LR_comb_select)!=0){
    assay = 'SCTpred'
    bo_test = readRDS(paste0(results_folder,save.id,"_Seurat_object_specificity",spatial_network_name, "_assay_",assay,".rds"))
    spatial_all_scores<-bo_test@graphs[[spatial_network_name]]$specificity[[cluster_column]]
    spatial_all_scores_pred = spatial_all_scores[spatial_all_scores$LR_comb %in% LR_comb_select,c('LR_comb',"LR_cell_comb","LR_specificity")]
    assay = 'SCT'
    bo_test = readRDS(paste0(results_folder,save.id,"_Seurat_object_specificity",spatial_network_name, "_assay_",assay,".rds"))
    spatial_all_scores<-bo_test@graphs[[spatial_network_name]]$specificity[[cluster_column]]
    spatial_all_scores = spatial_all_scores[spatial_all_scores$LR_comb %in% LR_comb_select,c('LR_comb',"LR_cell_comb","LR_specificity")]
    colnames(spatial_all_scores)[3] = c("specificity_measured")
    spatial_all_scores$specificity_imputed = spatial_all_scores_pred$LR_specificity
    spatial_all_scores$dataset = data_name[dataset]
    all_scores = rbind(all_scores,spatial_all_scores)
  }
}
saveRDS(all_scores,"/home/ubuntu/ligand-receptor/B4/measured_imputed/specificity_measured_vs_imputed.rds")

ggplot(data = all_scores)+geom_point(aes(x=log2(specificity_imputed),y=log2(specificity_measured),color=dataset))+
  geom_abline(slope=1,intercept = 0)+
  theme(title=element_text(size=20),axis.title= element_text(size=20),legend.text= element_text(size=20),axis.text = element_text(size=15) )

ggsave("/home/ubuntu/ligand-receptor/B4/measured_imputed/log2_specificity_measured_vs_imputed_color_data.png",width = 14,height=10,units = 'in')

#print the correlation
cor(all_scores$specificity_measured,all_scores$specificity_imputed)
