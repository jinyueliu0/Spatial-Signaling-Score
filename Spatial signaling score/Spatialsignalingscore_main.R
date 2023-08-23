# The main script of spatial ligand-receptor interaction
gc()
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
source("/home/ubuntu/SpatialSignalingScore/CalculateSpatialSignalingScore.R")
source("/home/ubuntu/SpatialSignalingScore/ScaleSpatialSignalingScore.R")
source("/home/ubuntu/SpatialSignalingScore/FindDifferentialSpatialSignalingScore.R")
<<<<<<< HEAD
source("/home/ubuntu/SpatialSignalingScore/ttestDotplot.R")
source("/home/ubuntu/SpatialSignalingScore/LoadAllMetrics.R")

#-----------------------------initialze all paremeters and path, must run every time-------------------------------
meta.mfish <- read.csv("/home/ubuntu/ligand-receptor-new/metadata_corielle_mfish_phenotypes_per-dataset.csv", header = T)
#all dataset name in this library
data_name = meta.mfish$data_name
#subset dataset name by diagnosis
ctrl_name = meta.mfish$data_name[meta.mfish$diagnosis=="ctrl"]
case_name = meta.mfish$data_name[meta.mfish$diagnosis=="ASD"]
=======
source("/home/ubuntu/SpatialSignalingScore/VisualizeS3Dotplot.R")
source("/home/ubuntu/SpatialSignalingScore/LoadAllMetrics.R")

#-----------------------------initialze all paremeters and path, must run every time-------------------------------
#all dataset names in this panel
data_name = read.table(paste0('/home/ubuntu/preprocessed_results_filtered/',lib,'/data_name.txt'),header = TRUE)
>>>>>>> 187c4778fc0c5b08129c3fe255b502dbbe124820

#choose assay 'SCT': measured expression,'SCTpred': imputed expression, all use 'counts' slot
assay = 'SCTpred'

#choose method of Spatial Signaling Score 1:demoninator being # of interacted receiver cells,
#                                         2:demoninator being # of all receiver cells,
save.id = 2 # default is 2

# directory of results for all dataset
root_dir = '/home/ubuntu/ligand-receptor-new/'
data_dir = '/home/ubuntu/ligand-receptor-new/B4/'
results_folder = '/home/ubuntu/ligand-receptor-new/results/'
#rename = read.csv(paste0(root_dir,"rename_dataset.csv"))
#rename = rename$new_name[1:12]

# directory of results for wilcoxon test
data_dir_ttest = '/home/ubuntu/ligand-receptor-new/wilcoxtest/'

##--- choose the clusters to be processed ---
# predicted labels from label transfer: 'celltype.rpca1': fine clusters
# de novo clustering labels: 'celltype': fine clusters
cluster_column = "imputed.celltype"

##--- choose the spatial network, 'SN_2median':physical distance < 2*median are connected ----
##                                'SN_touched':two cells are touched, juxtacrine signalling 
spatial_network_name = 'SN_touched'

##--- thresold of proportion of interacting receiver cells ---
prop_thrd = 0.2

##--- load the SFARI genes list ---
sfari.gene = read.csv("/home/ubuntu/genes to impute/SFARI-Gene_genes_01-23-2023release_03-02-2023export.csv")

#------------------------select ligend.receptor pairs----------
scrnaP2 <- readRDS("/home/ubuntu/label transfer/P/scrnaP2.rds")
Idents(scrnaP2) <- "celltype"
scrnaP2 <- subset(scrnaP2, idents = c("lncRNA-enriched Prog1", "lncRNA-enriched Prog2", "cortical hem"), invert = TRUE)
scrnaP2 <- RenameIdents(scrnaP2, "RG-S-G2M" = "RG-G2M", "RG-G1S"="cycling RG", "RG-S"="cycling RG", "vRG1"="vRG", "vRG2"="vRG", "IP-S"="IP", "IP-G2M"="IP")
scrnaP2 <- AddMetaData(object = scrnaP2, metadata = Idents(scrnaP2), col.name = 'celltype')
DimPlot(scrnaP2, reduction = "umap", label = TRUE, repel = TRUE)
ggsave(last_plot(), file=paste0( "/home/ubuntu/label transfer/Umap_scrnaP2.png"), width = 15, height = 12, units = "cm", type = "cairo")

scrnaN2 <- readRDS("/home/ubuntu/label transfer/N/scrnaN2-harmonized.rds")
scrnaN2 <- RenameIdents(scrnaN2, "deep-layer ExN1-2"="deep-layer ExN", "deep-layer ExN3"="subplate ExN", "subcortical InN1" = "Cajal-Retzius", "subcortical InN2"="subcortical InN")
scrnaN2 <- AddMetaData(object = scrnaN2, metadata = Idents(scrnaN2), col.name = 'celltype')

DimPlot(scrnaN2, reduction = "umap", label = TRUE, repel = TRUE)
ggsave(last_plot(), file=paste0( "/home/ubuntu/label transfer/Umap_scrnaN2.png"), width = 15, height = 12, units = "cm", type = "cairo")

scrna<-merge(scrnaN2,y = scrnaP2)

#----------------select LR exist in scRNAseq panel---------------
library(readxl)
ligend.receptor = read_excel('/home/ubuntu/ligand-receptor-new/41467_2020_18873_MOESM4_ESM.xlsx',sheet='literature_support')
selected_pairs = data.frame(ligend = character(length=0L),receptor=character(length=0L))

for (i in 1:nrow(ligend.receptor)){
  if (ligend.receptor[i,"Ligand gene symbol"] %in% rownames(scrna@assays[["SCT"]])){
    if (ligend.receptor[i,"Receptor gene symbol"] %in% rownames(scrna@assays[["SCT"]])){
      temp = cbind(as.character(ligend.receptor[i,"Ligand gene symbol"]),
                   as.character(ligend.receptor[i,"Receptor gene symbol"]),
                   as.character(ligend.receptor[i,"Ligand location"]))
      colnames(temp) = c('ligand','receptor','ligand.location')
      selected_pairs=rbind(selected_pairs,temp)
    }}}

write.csv(selected_pairs,file='/home/ubuntu/ligand-receptor-new/selected_ligand-receptor_pairs_latest2020_20230714.txt')

# selected_pairs = selected_pairs[selected_pairs$receptor %in% rownames(scrna@assays$SCT),]
# selected_pairs = selected_pairs[selected_pairs$ligand %in% rownames(scrna@assays$SCT),]
lig.rec = unique(c(as.character(selected_pairs$ligand),as.character(selected_pairs$receptor)))
rm(scrnaN2)
rm(scrnaP2)
gc()
best.avg = data.frame(row.names=lig.rec)
avg.scRNAseq <- AverageExpression(scrna, features=lig.rec, assays="SCT",slot='counts',group.by = "celltype",verbose =F)
best.avg$scRNAseq <- apply(avg.scRNAseq$SCT,1,max)
png(paste0(root_dir,assay,"_hist log best avg expression scrnaseq sct_bin60.png"),height=1000,width=1000)
p<-hist(log(best.avg$scRNAseq),breaks=60)
dev.off()

library(quantmod)
p$breaks[findValleys(p$density, thresh=0)] #-2.4
#peak<-p$breaks [which(p$density==max(p$density))]
lig.rec.good = lig.rec[(best.avg$scRNAseq)>exp(-2.4)]#valley of bimodel distribution
selected_pairs2= data.frame(ligend = character(length=0L),receptor=character(length=0L))

for (i in 1:nrow(selected_pairs)){
  if (selected_pairs[i,"ligand"] %in% lig.rec.good){
    if (selected_pairs[i,"receptor"] %in% lig.rec.good){
      temp = cbind(as.character(selected_pairs[i,"ligand"]),
                   as.character(selected_pairs[i,"receptor"]))
      colnames(temp) = c('ligand','receptor')
      selected_pairs2=rbind(selected_pairs2,temp)
    }}}

lig.rec.left = unique(c(as.character(selected_pairs2$ligand),as.character(selected_pairs2$receptor)))
selected_pairs = selected_pairs2
selected_pairs$LR_comb = paste0(as.character(selected_pairs$ligand),'--',as.character(selected_pairs$receptor))

write.csv(selected_pairs,file=paste0(root_dir,'selected_ligand-receptor_pairs_threshold_valley_20230714.txt'))
#=============================================================
#format of selected ligand-receptor pairs
#   "ligand"  "receptor"  "ligand.location" "LR_comb" 
# 1 ...
# 2 ...
# ...


#get selected ligand-receptor pairs
LRname = "_exp-5_intersect" #"_0.07_median"
selected_pairs = read.csv(file=paste0(root_dir,'selected_ligand-receptor_pairs_threshold_valley_20230714.txt'))
selected_pairs = selected_pairs[,-1]
selected_pairs$LR_comb = paste0(selected_pairs$ligand,'--',selected_pairs$receptor)


#-----------------------------note---------------
##all steps will saved intermediate results
##once run the steps for the first time, steps behind will directly load the saved results
#-----------------------------check lig-rep in sfari--------------------
selected_pairs_sfari = NULL
# subset lig-rep pairs of which ligand and/or receptor in SFARI genes 
for (i in 1:nrow(selected_pairs)){
  if ( selected_pairs$ligand[i] %in% sfari.gene$gene.symbol | selected_pairs$receptor[i] %in% sfari.gene$gene.symbol){
        selected_pairs_sfari=rbind(selected_pairs_sfari,selected_pairs[i,])
  }
}
write.csv(selected_pairs_sfari,file=paste0('/home/ubuntu/ligand-receptor-new/sfari_ligand-receptor_pairs_20230714.txt'))

#-----------------------------load each MerFISH dataset----------------
mean.exprs = data.frame()
mean.exprs.org = data.frame() 
scale.factor = 1000
for (x in c(1:length(data_name))){# change dataset from 1 to length(data_name[dataset])11,15
  print(meta.mfish$data_name[[x]])
  #------------------------load merfish data------
  Mer <- readRDS(paste0("/home/ubuntu/label transfer/dataset/",meta.mfish$data_name[[x]],"_imputed_18k_genes_-SCT-anchor-SCT.rds"))
  
  cell_id = names(Idents(Mer))
  cell_id = substr(cell_id,7+nchar(data_name[x]),16+nchar(data_name[x]))#*2-12
  Idents(Mer) = cell_id
  Mer<-RenameCells(Mer, new.names =as.character(Idents(Mer)))  
  # create location .txt
  loc = data.frame(row.names = Idents(Mer))
  
  loc$X = Mer$X
  loc$Y = Mer$Y
  width  = max(Mer$X)/1000
  height = max(Mer$Y)/1000
  location_save = data.frame(row.names = seq(1,length(Idents(Mer))))
  location_save$sdimx = Mer$X
  location_save$sdimy = Mer$Y
  location_save$cell_ID = Idents(Mer)
  location_save$celltype = Mer$celltype
  
  location_save$celltype.rpca = Mer$celltype.rpca
  location_save$imputed.celltype = Mer$imputed.celltype
  
  write.csv(location_save,paste0(root_dir,"cell_location/",data_name[x],'-cell_location.txt'))
  #chech the mean expression per cell per sample
  gene.list = intersect(rownames(Mer@assays$SCT),rownames(Mer@assays$SCTpred))
  count<-Mer@assays$SCTpred@data[gene.list,]
  temp = data.frame(row.names = gene.list)
  temp$mean.measured = rowMeans(Mer@assays$SCT@counts[gene.list,])
  temp$mean.imputed = rowMeans(count[gene.list,])
  temp$dataset = data_name[x]
  mean.exprs.org = rbind(mean.exprs.org,temp)
  
  counts = count/colSums(count)*scale.factor
  counts2 = Mer@assays$SCT@counts/Mer@meta.data[["nCount_SCT"]]*scale.factor
  temp = data.frame(row.names = gene.list)
  temp$mean.measured = rowMeans(counts2[gene.list,])
  temp$mean.imputed = rowMeans(counts[gene.list,])
  temp$dataset = data_name[x]
  mean.exprs = rbind(mean.exprs,temp)
}
ggplot(data=mean.exprs,aes(x=mean.measured,y=mean.imputed,color=dataset))+geom_point()
ggsave(paste0(results_folder, "/Scale.factor.1000-Normalized-mean-exprs-measured-vs-imputed-all.png"),height=10,width=15)

ggplot(data=mean.exprs,aes(x=log2(mean.measured),y=log2(mean.imputed),color=dataset))+geom_point()
ggsave(paste0(results_folder, "/Scale.factor.1000-Normalized-mean-exprs-measured-vs-imputed-all-log.png"),height=10,width=15)

mean.exprs$diagnosis = meta.mfish$diagnosis[match(mean.exprs$dataset, meta.mfish$data_name)]
ggplot(data=mean.exprs,aes(x=log2(mean.measured),y=log2(mean.imputed),color=diagnosis))+geom_point()
ggsave(paste0(results_folder, "/Scale.factor.1000-Normalized-mean-exprs-measured-vs-imputed-all-log-case-vs-ctrl.png"),height=10,width=15)

ggplot(data=mean.exprs,aes(x=(mean.measured),y=(mean.imputed),color=diagnosis))+geom_point()
ggsave(paste0(results_folder, "/Scale.factor.1000-Normalized-mean-exprs-measured-vs-imputed-all-case-vs-ctrl.png"),height=10,width=15)

ggplot(data=mean.exprs.org,aes(x=mean.measured,y=mean.imputed,color=dataset))+geom_point()
ggsave(paste0(results_folder, "/Org-Normalized-mean-exprs-measured-vs-imputed-all.png"),height=10,width=15)

ggplot(data=mean.exprs.org,aes(x=log2(mean.measured),y=log2(mean.imputed),color=dataset))+geom_point()
ggsave(paste0(results_folder, "/Org-Normalized-mean-exprs-measured-vs-imputed-all-log.png"),height=10,width=15)

mean.exprs.org$diagnosis = meta.mfish$diagnosis[match(mean.exprs.org$dataset, meta.mfish$data_name)]
ggplot(data=mean.exprs.org,aes(x=log2(mean.measured),y=log2(mean.imputed),color=diagnosis))+geom_point()
ggsave(paste0(results_folder, "/Org-Normalized-mean-exprs-measured-vs-imputed-all-log-case-vs-ctrl.png"),height=10,width=15)

ggplot(data=mean.exprs.org,aes(x=(mean.measured),y=(mean.imputed),color=diagnosis))+geom_point()
ggsave(paste0(results_folder, "/Org-Normalized-mean-exprs-measured-vs-imputed-all-case-vs-ctrl.png"),height=10,width=15)

#cor(mean.exprs$mean.measured,mean.exprs$mean.imputed)

#-----------------------------generate spatial network, calculate proportion of interacting receiver cells---------------
for (x in c(1:length(data_name))){
  results_folder = paste0(root_dir,'B4/',data_name[x],'/')
  if (!dir.exists(results_folder)){
    dir.create(results_folder)
  }
  # load single merfish dataset
  #------------------------load merfish data------
  Mer <- readRDS(paste0("/home/ubuntu/label transfer/dataset/",meta.mfish$data_name[[x]],"_imputed_18k_genes_-SCT-anchor-SCT.rds"))
  gene.list = unique(c(rownames(Mer@assays$SCT),selected_pairs$ligand,selected_pairs$receptor))
  gene.list = gene.list[gene.list %in% rownames(Mer)]
  Mer <- subset(Mer, features = gene.list)
  cell_id = names(Idents(Mer))
  cell_id = substr(cell_id,7+nchar(data_name[x]),16+nchar(data_name[x]))#*2-12
  Idents(Mer) = as.numeric(cell_id)
  Mer<-RenameCells(Mer, new.names =as.character(Idents(Mer)))  
  mer.loc <- data.frame(row.names = Idents(Mer))
  mer.loc$X = Mer$X
  mer.loc$Y = Mer$Y
  actual_height = max(Mer$Y) - min(Mer$Y)
  actual_width = max(Mer$X) - min(Mer$X)
  height = actual_height/1000 # plot height
  width = actual_width/1000 
  size = width/100
  
  # generate spatial network 
  if (spatial_network_name == 'SN_touched'){
    # cell-cell contact network/graph generated on python, directly load here
    annot_network = read.csv(paste0('/home/ubuntu/allB4/',meta.mfish$data_name[[x]],'/touched_cell_networks.csv'))
    # delete the edge of cells filtered in preprocessing
    annot_network = annot_network[annot_network$from %in% Idents(Mer) &annot_network$to %in% Idents(Mer),]
    annot_network$from = factor(annot_network$from)
    annot_network$to = factor(annot_network$to)
    annot_network$distance = sqrt((annot_network$sdimx_begin-annot_network$sdimx_end)**2+(annot_network$sdimy_begin-annot_network$sdimy_end)**2)
    
    print(paste0(meta.mfish$data_name[[x]], ":median of cell cell distance is ", median(annot_network$distance)))
    
    Mer@graphs[[spatial_network_name]] = list(name = spatial_network_name, method = 'touched',networkDT = annot_network)
  }else if (  spatial_network_name == 'SN_2median'){
    
    #find median of nearest neighbor
    nn_spatial <- dbscan::kNN(loc , k=1)
    median_neighbors = median(nn_spatial[["dist"]])
    print(paste0(data_name[dataset],': median of nearest neighbor is ',median_neighbors))
    # spatial networks, distance < 2* median
    Mer<-GenerateSpatialNetwork(Mer, threshold=median_neighbors*2,
                                    name = spatial_network_name,full_network = FALSE)
  }
  
  # visualize the cellgroups and edges on tissue map
  if(!dir.exists(paste0(results_folder,'2_spatial_network/'))){
    dir.create(paste0(results_folder,'2_spatial_network/'))
  }
  idents = Idents(Mer)
  Idents(Mer) <- Mer$imputed.celltype
  
  selected_clusters = unique(Mer$imputed.celltype)
  
  cells.select1 <- WhichCells(Mer, idents =c(selected_clusters[1]))
  mer.loc.select1 <- mer.loc[row.names(mer.loc) %in% cells.select1, ]

  cells.select2 <- WhichCells(Mer, idents =c(selected_clusters[2]))
  mer.loc.select2 <- mer.loc[row.names(mer.loc) %in% cells.select2, ]

  cells.select3 <- WhichCells(Mer, idents =c(selected_clusters[3]))
  mer.loc.select3 <- mer.loc[row.names(mer.loc) %in% cells.select3, ]

  cells.select4 <- WhichCells(Mer, idents =c(selected_clusters[4]))
  mer.loc.select4 <- mer.loc[row.names(mer.loc) %in% cells.select4, ]

  cells.select5 <- WhichCells(Mer, idents =c(selected_clusters[5]))
  mer.loc.select5 <- mer.loc[row.names(mer.loc) %in% cells.select5, ]

  cells.select6 <- WhichCells(Mer, idents =c(selected_clusters[6]))
  mer.loc.select6 <- mer.loc[row.names(mer.loc) %in% cells.select6, ]

  cells.select7 <- WhichCells(Mer, idents =c(selected_clusters[7]))
  mer.loc.select7 <- mer.loc[row.names(mer.loc) %in% cells.select7, ]

  cells.select8 <- WhichCells(Mer, idents =c(selected_clusters[8]))
  mer.loc.select8 <- mer.loc[row.names(mer.loc) %in% cells.select8, ]
  if (length(selected_clusters)>=9){
    cells.select9 <- WhichCells(Mer, idents =c(selected_clusters[9]))
    mer.loc.select9 <- mer.loc[row.names(mer.loc) %in% cells.select9, ]
  }
  if (length(selected_clusters)>=10){
    cells.select10 <- WhichCells(Mer, idents =c(selected_clusters[10]))
    mer.loc.select10 <- mer.loc[row.names(mer.loc) %in% cells.select10, ]
  }
  if (length(selected_clusters)>=11){
    cells.select11 <- WhichCells(Mer, idents =c(selected_clusters[11]))
    mer.loc.select11 <- mer.loc[row.names(mer.loc) %in% cells.select11, ]
  }
  if (length(selected_clusters)>=12){
    cells.select12 <- WhichCells(Mer, idents =c(selected_clusters[12]))
    mer.loc.select12 <- mer.loc[row.names(mer.loc) %in% cells.select12, ]
  }
  if (length(selected_clusters)>=13){
    cells.select13 <- WhichCells(Mer, idents =c(selected_clusters[13]))
    mer.loc.select13 <- mer.loc[row.names(mer.loc) %in% cells.select13, ]
  }
  if (length(selected_clusters)>=14){
    cells.select14 <- WhichCells(Mer, idents =c(selected_clusters[14]))
    mer.loc.select14 <- mer.loc[row.names(mer.loc) %in% cells.select14, ]
  }
  if (length(selected_clusters)>=15){
    cells.select15 <- WhichCells(Mer, idents =c(selected_clusters[15]))
    mer.loc.select15 <- mer.loc[row.names(mer.loc) %in% cells.select15, ]
  }
  if (length(selected_clusters)==16){
    cells.select16 <- WhichCells(Mer, idents =c(selected_clusters[16]))
    mer.loc.select16 <- mer.loc[row.names(mer.loc) %in% cells.select16, ]
  }else mer.loc.select16=c()
  
  Idents(Mer) <- idents
  p<-ggplot(data=mer.loc, aes(x = X, y = Y)) +  DarkTheme() + geom_point(colour = 'grey', size = size)+
    geom_point(data = mer.loc.select1, color = "orange", size = size) +
    geom_point(data = mer.loc.select2, color = "white", size = size) +
    geom_point(data = mer.loc.select3, color = "blue", size = size) +
    geom_point(data = mer.loc.select4, color = "magenta", size = size) +
    geom_point(data = mer.loc.select5, color = "springgreen", size = size)+
    geom_point(data = mer.loc.select6, color = "darkgreen", size = size) +
    geom_point(data = mer.loc.select7, color = "purple", size = size) +
    geom_point(data = mer.loc.select8, color = "yellow", size = size) +
    geom_point(data = mer.loc.select9, color = "red", size = size)
    if (length(selected_clusters)>=10)p<-p+ geom_point(data = mer.loc.select10, color = "lightgreen", size = size)
    if (length(selected_clusters)>=11)p<-p+ geom_point(data = mer.loc.select11, color = "bisque", size = size)
    if (length(selected_clusters)>=12)p<-p+ geom_point(data = mer.loc.select12, color = "coral", size = size)
    if (length(selected_clusters)>=13)p<-p+ geom_point(data = mer.loc.select13, color = "cyan", size = size)
    if (length(selected_clusters)>=14)p<-p+ geom_point(data = mer.loc.select14, color = "brown", size = size)
    if (length(selected_clusters)>=15)p<-p+ geom_point(data = mer.loc.select15, color = "coral4", size = size)
    if (length(selected_clusters)>=16)p<-p+ geom_point(data = mer.loc.select16, color = "cyan4", size = size)
  p<-p+geom_segment(data = Mer@graphs[[spatial_network_name]][["networkDT"]],
                 aes(x = sdimx_begin, y = sdimy_begin, xend = sdimx_end,yend = sdimy_end),
                 color='cyan', linewidth = 0.1,alpha = 1)
  ggsave(paste0(results_folder,'2_spatial_network/Networks_',spatial_network_name,'_',cluster_column,'.png'),width = width,height=height,units = 'cm')

  #-----------------------------calculate proportion of interacting receiver cell #-----------
  # we did for 4 kinds of clusters
  # select the celltypes we are interested
  # proportion save under: Mer@graphs[[spatial_network_name]][['proportion']][[cluster_column]]
  
  Mer<-AnalysisSpatialNetworks(object=Mer,
                               cluster_column = 'imputed.celltype',
                               selected_clusters = selected_clusters,
                               selected_pairs = selected_pairs,
                               networks = spatial_network_name)
  Mer<-AnalysisSpatialNetworks(object=Mer,
                               cluster_column = 'celltype',
                               selected_clusters = selected_clusters,
                               selected_pairs = selected_pairs,
                               networks = spatial_network_name)
  Mer<-AnalysisSpatialNetworks(object=Mer,
                               cluster_column = 'celltype.rpca',
                               selected_clusters = selected_clusters,
                               selected_pairs = selected_pairs,
                               networks = spatial_network_name)
  
  saveRDS(Mer,paste0(results_folder,"Seurat_object_",spatial_network_name,".rds"))
}

#-----------------------------filter proportion of interacting receiver cell-----------
##--- load proportion for all datasets ----
cluster_column = 'imputed.celltype' # celltype.rpca
proportion_all = NULL
for(dataset in c(ctrl_name,case_name)){
  data_folders = paste0(data_dir,dataset,'/')
  print(dataset)
  Mer<-readRDS(paste0(data_folders,"Seurat_object_",spatial_network_name,".rds"))
  print(unique(Mer$imputed.celltype))
  spatial_all_scores<-Mer@graphs[[spatial_network_name]][['proportion']][[cluster_column]]
  spatial_all_scores$data = dataset
  proportion_all = rbind(proportion_all,spatial_all_scores)
}

write.csv(proportion_all,paste0(root_dir,'proportion/proportion_all_',cluster_column,'_',spatial_network_name,'.csv'))
# if saved proportion for all datasets, can directly load
#proportion_all = read.csv (paste0(data_dir,'proportion/proportion_all_',cluster_column,'_',spatial_network_name,'.csv'))
png(paste0(root_dir,'proportion/hist_proportion_all_',cluster_column,'_',spatial_network_name,'.png'))
hist(proportion_all$proportion,breaks=100)
dev.off()


##--- calculate the mean proportion within diagnosis ----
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
write.csv(proportion_mean,paste0(root_dir,'proportion/proportion_mean_',cluster_column,'_',spatial_network_name,'.csv'))
# if saved proportion for all datasets, can directly load
#proportion_mean = read.csv (paste0(data_dir,'proportion/proportion_mean_',cluster_column,'_',spatial_network_name,'.csv'))


##--- give the celltypes we are interested ----
selected_clusters = unique(Mer$imputed.celltype)
# all the homotypical celltype pairs A-A and its proportion
same_DT = data.table(V1 = selected_clusters, V2 = selected_clusters)
same_DT$LR_cell_comb =  paste0(same_DT$V1,'--',same_DT$V2)
proportion_all_homo = proportion_mean[proportion_mean$LR_cell_comb %in% same_DT$LR_cell_comb,]
write.csv(proportion_all_homo,paste0(root_dir,'proportion/proportion_mean_homo_',cluster_column,'_',spatial_network_name,'.csv'))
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
write.csv(proportion_hetero_all,paste0(root_dir,'proportion/proportion_mean_hetero_',cluster_column,'_',spatial_network_name,'.csv'))
# apply threshold for homotypical celltype pairs, max proportion of two proportion for two direction > threshold
proportion_hetero_filtered = proportion_hetero_all[proportion_hetero_all$proportion>prop_thrd,]

# all the celltype pairs after applying filtering
selected_cluster_pairs = c(proportion_hetero_filtered$LR_cell_comb_1,proportion_hetero_filtered$LR_cell_comb_2,rownames(proportion_homo_filtered))
write.csv(selected_cluster_pairs,paste0(root_dir,'proportion/selected_cluster_pairs_proportion_',prop_thrd,'_',cluster_column,'_',spatial_network_name,'.csv'),col.names = NA, row.names = FALSE)

#-----------------------------visualze selected proportion of interacted receiver cell #-----------
# load celltype pairs after applying filtering
selected_cluster_pairs = read.csv(paste0(root_dir,'proportion/selected_cluster_pairs_proportion_0.2_',cluster_column,'_',spatial_network_name,'.csv'))
selected_cluster_pairs = sort(selected_cluster_pairs$x)
# load proportion for all celltype pairs and all dataset
proportion_all = read.csv(paste0(root_dir,'proportion/proportion_all_',cluster_column,'_',spatial_network_name,'.csv'))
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
  ttest=t.test(selDT_g[ctrl_name,col],selDT_g[case_name,col],na.action=na.omit)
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
ggsave(paste0(root_dir,'proportion/',cluster_column,'_proportion_',prop_thrd,'_case_vs_ctrl_',spatial_network_name,'_20230714.png'),
       width = 9.3,height=30,units = 'in')

#-----------------------------evaluate LARB cutoff------------------------
assay='SCTpred'
#scale.factor=10000
data_folders = paste0(data_dir,data_name[4],'/')

##--- load the merfish dataset with the spatial networks ---
Mer<-readRDS(paste0(data_folders,"Seurat_object_",spatial_network_name,".rds"))
Mer<-subset(Mer,feature = unique(c(selected_pairs$ligand,selected_pairs$receptor)))
expr_select = GetAssayData(object = Mer, assay = assay, slot = 'data')

print(median(colSums(expr_select)))#7501.063
cell_metadata = Mer@meta.data

##--- the annotation of spatial network ---
annot_network_directional = Mer@graphs[[spatial_network_name]][["networkDT"]]

# get the expression
# expr_select = expr_select/colSums(expr_select)*scale.factor

colnames(expr_select) = colnames(Mer) #Idents(object)
rm(Mer)
gc()

##--- check if ligand or receptor existing in the expression ---
selected_pairs_sub = selected_pairs[selected_pairs$ligand %in% rownames(expr_select),]
selected_pairs_sub = selected_pairs_sub[selected_pairs_sub$receptor %in% rownames(expr_select),]

##--- only keep the ligand-receptor pairs for ligand and receptor existing in the expression ---
select_ligands = as.character(selected_pairs_sub$ligand)
select_receptors = as.character(selected_pairs_sub$receptor)
sender.expr = as.matrix(expr_select[select_ligands,as.character(annot_network_directional$from)]) #[c(1:30000)*3]
receiver.expr = as.matrix(expr_select[select_receptors,as.character(annot_network_directional$to)])

##--- edge weight in cell-cell contact graph ---
LARB_expr = sender.expr*receiver.expr

png(paste0(data_dir_ttest,assay,"_hist of log LARBexpr.png"),height=1000,width=1000)
hist(log(LARB_expr),breaks=100)
dev.off()
png(paste0(data_dir_ttest,assay,"_hist of LARBexpr.png"),height=1000,width=1000)
hist(LARB_expr,breaks=100)
dev.off()
png(paste0(data_dir_ttest,assay,"_hist of LARBexpr_0-10.png"),height=1000,width=1000)
hist(log(LARB_expr),breaks=100000,xlim=c(0,10))
dev.off()

hist = hist(log(LARB_expr),breaks=100)
hist$mids[ which(hist$density == max(hist$density))]
pct <- hist$density / sum(hist$density) * 100
d1<-which(cumsum(pct) > 90 & pct < 5)[1]
d2<-sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
pc.dims <- min(d1, d2)

median(LARB_expr)#0.07
#peak: 0.08
LARB_cutoff = exp(-5) # 2x peak
rm(LARB_expr)
gc()

#-----------------------------calculate spatial signaling score-----------
assay="SCTpred"
cluster_column = "imputed.celltype"

for (x in c(1:length(data_name))){
  #result saving folder =1
  print(data_name[x])
  results_folder = paste0('/home/ubuntu/ligand-receptor-new/B4/',data_name[x],'/')
  if (!dir.exists(results_folder)){
    dir.create(results_folder)
  }
  data_folders = paste0(data_dir,data_name[x],'/')
  
  # load the merfish dataset with the spatial networks
  Mer<-readRDS(paste0(data_folders,"Seurat_object_",spatial_network_name,".rds"))
  #Mer<-subset(Mer,feature = unique(c(selected_pairs$ligand,selected_pairs$receptor)))
  
  #part 3: cell neighborhood: ligand-receptor cell-cell communication------------------------------------
  # LR expression
  # LR activity changes
  if(!dir.exists(paste0(results_folder,'3_lig-rec_cell-cell_communication'))){
    dir.create(paste0(results_folder,'3_lig-rec_cell-cell_communication'))
  }
  # only run for the celltype pairs shortlist
  selected_cluster_pairs = read.csv(paste0(root_dir,'proportion/selected_cluster_pairs_proportion_',prop_thrd,'_imputed.celltype_',spatial_network_name,'.csv'))
  selected_cluster_pairs = sort(selected_cluster_pairs$x)
  Mer<-CalculateSpatialSignalingScore(object=Mer,
                                      cluster_column = cluster_column,
                                      selected_cluster_pairs = selected_cluster_pairs,
                                      normalization = FALSE,
                                      scale.factor = scale.factor,
                                      LARB_cutoff = LARB_cutoff,
                                      assay = assay,
                                      slot = 'data',
                                      selected_pairs = selected_pairs,
                                      networks = spatial_network_name,
                                      save.id = save.id)
  # selected_cluster_pairs = read.csv(paste0(root_dir,'proportion/selected_cluster_pairs_proportion_',prop_thrd,'_celltype_',spatial_network_name,'.csv'))
  # selected_cluster_pairs = sort(selected_cluster_pairs$x)
  # Mer<-CalculateSpatialSignalingScore(object=Mer,
  #                                         cluster_column = "celltype",
  #                                         selected_cluster_pairs = selected_cluster_pairs,
  #                                         normalization = TRUE,
  #                                         scale.factor = scale.factor,
  #                                         LARB_cutoff = LARB_cutoff,
  #                                         assay = assay,
  #                                         slot = 'counts',
  #                                         selected_pairs = selected_pairs,
  #                                         networks = spatial_network_name,
  #                                         save.id = save.id)
  # 
  # selected_cluster_pairs = read.csv(paste0(root_dir,'proportion/selected_cluster_pairs_proportion_',prop_thrd,'_celltype.rpca_',spatial_network_name,'.csv'))
  # selected_cluster_pairs = sort(selected_cluster_pairs$x)
  # Mer<-CalculateSpatialSignalingScore(object=Mer,
  #                                     cluster_column = "celltype.rpca",
  #                                     selected_cluster_pairs = selected_cluster_pairs,
  #                                     normalization = TRUE,
  #                                     scale.factor = scale.factor,
  #                                     LARB_cutoff = LARB_cutoff,
  #                                     assay = assay,
  #                                     slot = 'counts',
  #                                     selected_pairs = selected_pairs,
  #                                     networks = spatial_network_name,
  #                                     save.id = save.id)
  # #save the Seurat object into .rds
  saveRDS(Mer,paste0(results_folder,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name, "_assay_",assay,LRname,".rds"))#"_LARB_",LARB_cutoff,"_scale.factor_",scale.factor,
}

#-----------------------------load some metrics all dataset------------
# get shortlist celltype pairs
selected_cluster_pairs = read.csv(paste0(root_dir,'proportion/selected_cluster_pairs_proportion_',prop_thrd,'_',cluster_column,'_',spatial_network_name,'.csv'))
selected_cluster_pairs = sort(selected_cluster_pairs$x)
# function to load all SpatialSignalingScore or ScaledSpatialSignalingScore
metric = "ScaledSpatialSignalingScore"
cluster_column = 'imputed.celltype'
assay = "SCTpred"
SpatialSignalingScore_all_dataset = LoadAllMetrics(case_name=case_name, ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                                   cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                   spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                   assay = assay,metric = metric,LRname = LRname)

saveRDS(SpatialSignalingScore_all_dataset,paste0(root_dir,'wilcoxtest/',save.id,'_all_',metric,'_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
#-=================
# function to load all mean ligand expression in sender cell
meanlig_all_dataset = LoadAllMetrics(case_name=case_name, ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                     cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                     spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                     assay = assay,metric = "lig_expr",LRname = LRname)

saveRDS(meanlig_all_dataset,paste0(root_dir,'ttest/',save.id,'_all_meanlig_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
# function to load all mean receptor expression in receiver cell
meanrec_all_dataset = LoadAllMetrics(case_name=case_name, ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                     cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                     spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                     assay = assay,metric = "rec_expr",LRname = LRname)

saveRDS(meanrec_all_dataset,paste0(root_dir,'ttest/',save.id,'_all_meanrec_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

# function to load all mean receptor expression in receiver cell
LR_expr_all_dataset = LoadAllMetrics(case_name=case_name, ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                     cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                     spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                     assay = assay,metric = "LR_expr",LRname = LRname)

saveRDS(LR_expr_all_dataset,paste0(root_dir,'ttest/',save.id,'_all_LARB_expr_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

png(paste0(data_dir_ttest,save.id,'_SpatialSignalingScore_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.png'),height=600,width=700)
hist(SpatialSignalingScore_all_dataset$mean_all,breaks=300)
dev.off()
png(paste0(data_dir_ttest,save.id,'_meanlig_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.png'),height=600,width=700)
hist(meanlig_all_dataset$mean_all,breaks=300)
dev.off()
png(paste0(data_dir_ttest,save.id,'_meanrep_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.png'),height=600,width=700)
hist(meanrec_all_dataset$mean_all,breaks=300)
dev.off()
png(paste0(data_dir_ttest,save.id,'_LR_expr_all_0-200',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.png'),height=600,width=700)
hist(LR_expr_all_dataset$mean_all,xlim=c(0,200),breaks=10000)
dev.off()

png(paste0(data_dir_ttest,save.id,'_meanlig_0-5_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.png'),height=600,width=700)
h1<-hist(meanlig_all_dataset$mean_all,xlim=c(0,5),breaks=700)
dev.off()
png(paste0(data_dir_ttest,save.id,'_meanrep_0-2_all_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.png'),height=600,width=700)
h2<-hist(meanrec_all_dataset$mean_all,xlim=c(0,2),breaks=700)
dev.off()

#-----------------------------do wilcoxon-test on spatial signalling score------------
# get shortlist celltype pairs
assay='SCTpred'
cluster_column = 'imputed.celltype'
selected_cluster_pairs = read.csv(paste0(root_dir,'proportion/selected_cluster_pairs_proportion_0.2_',cluster_column,'_',spatial_network_name,'.csv'))
selected_cluster_pairs = sort(selected_cluster_pairs$x)

ctrl_name = meta.mfish$data_name[meta.mfish$diagnosis=="ctrl"]
layering_ctrl = meta.mfish$data_name[meta.mfish$layering=="layered" & meta.mfish$diagnosis=="ctrl" ]
mislayered_ctrl = meta.mfish$data_name[meta.mfish$layering=="disorganized" & meta.mfish$diagnosis=="ctrl" ]

case_name = meta.mfish$data_name[meta.mfish$diagnosis=="ASD"]

aphenotypic_case = meta.mfish$data_name[meta.mfish$layering=="layered" &
                                          meta.mfish$diagnosis=="ASD" &
                                          meta.mfish$state=="canonical" &
                                          meta.mfish$bud=="present"]

phenotypeA = meta.mfish$data_name[meta.mfish$layering=="disorganized" & #bud_mis_layering_no_desease_state_case
                                    meta.mfish$diagnosis=="ASD" &
                                    meta.mfish$state=="canonical" &
                                    meta.mfish$bud=="present"]

phenotypeAB = c(phenotypeA, "20221006_JY_T2_B4_108A")

phenotypeAB2 = phenotypeAB[! phenotypeAB %in% "20220916_JY_T2_B4_50"]

phenotypeC = meta.mfish$data_name[meta.mfish$diagnosis=="ASD" &
                                 meta.mfish$state=="diseased" &
                                 meta.mfish$bud=="present"]

phenotypeCD = meta.mfish$data_name[ meta.mfish$diagnosis=="ASD" &
                                    meta.mfish$state=="diseased"]


# ##--- check which samples are left out --- 
# samples_left <- meta.mfish[meta.mfish$data_name %in% setdiff(meta.mfish$data_name, c(phenotypeA, phenotypeC, aphenotypic_case, layering_ctrl)),]


#--- use only layered controls ----
grps = list("case_name" = case_name, 
            "aphenotypic_case" = aphenotypic_case, 
            # "phenotypeA" = phenotypeA, 
            # "phenotypeAB" = phenotypeAB, 
            "phenotypeAB2" = phenotypeAB2, 
            # "phenotypeC" = phenotypeC, 
            "phenotypeCD" = phenotypeCD)
            # "mislayered_ctrl" = mislayered_ctrl)
for (group in names(grps)){
  score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=get(group), 
                                                            ctrl_name=layering_ctrl, selected_pairs= selected_pairs,
                                                            cluster_column=cluster_column, selected_cluster_pairs = selected_cluster_pairs,
                                                            spatial_network_name=spatial_network_name, data_dir=data_dir, save.id=save.id,
                                                            assay = assay, LRname = LRname)
  saveRDS(score_all_dataset,paste0(root_dir,'wilcoxtest/',save.id,'_dS3_', group, '_vs-layering-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
}

#--- use all controls (layered and mislayered) ----
for (group in names(grps)){
  score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=get(group), 
                                                          ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column, selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name, data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)
  saveRDS(score_all_dataset,paste0(root_dir,'wilcoxtest/',save.id,'_dS3_', group, '_vs-all-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
}


#--- compare random sets of controls ----
df <- data.frame()
for (itr in 1:100){
  print(itr)
  ctrl1 <- union(sample(meta.mfish$data_name[meta.mfish$layering %in% "disorganized"], 3), sample(meta.mfish$data_name[meta.mfish$layering %in% "layered"], 4))
  ctrl2 <- ctrl_name[!ctrl_name %in% ctrl1]
  score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=ctrl2, 
                                                            ctrl_name=ctrl1, selected_pairs= selected_pairs,
                                                            cluster_column=cluster_column, selected_cluster_pairs = selected_cluster_pairs,
                                                            spatial_network_name=spatial_network_name, data_dir=data_dir,save.id=save.id,
                                                            assay = assay,LRname = LRname)
  saveRDS(score_all_dataset,paste0(root_dir,'wilcoxtest/',save.id,'_dS3_ctrlvsctrl-itr', itr, '_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
  metric_score = readRDS(paste0(data_dir_ttest, save.id,'_dS3_ctrlvsctrl-itr', itr, '_',cluster_column,'_',spatial_network_name,"_assay_",assay, LRname, '.rds'))
  metric_score <- metric_score[metric_score$p.adjust < thr.padjust, ]
  print(nrow(metric_score[metric_score$p.adjust < thr.padjust,]))
  
  df[itr, 1:6] <- summary(metric_score$mean_diff_normalized)
  df[itr, 7] <- mean(abs(metric_score$mean_diff_normalized))
  print(nrow(metric_score[metric_score$p.adjust < thr.padjust & abs(metric_score$mean_diff_normalized) > 0.006, ]))
  
}

colnames(df) <- c("min","Q1", "median", "mean", "Q3", "max", "mean abs NMD")
saveRDS(df, "/home/ubuntu/ligand-receptor-new/wilcoxtest/ctrl-vs-ctrl_iterations.rds")
df <- readRDS("/home/ubuntu/ligand-receptor-new/wilcoxtest/ctrl-vs-ctrl_iterations.rds")


for (itr in 1:50){
  metric_score = readRDS(paste0(data_dir_ttest, save.id,'_dS3_ctrlvsctrl-itr', itr, '_',cluster_column,'_',spatial_network_name,"_assay_",assay, LRname, '.rds'))
  # df[itr, 10] <- quantile(metric_score$mean_diff_normalized, c(0.999)) 
  print(nrow(metric_score[metric_score$p.adjust < thr.padjust & abs(metric_score$mean_diff_normalized) > mean(df$V9), ]))
}

colnames(df[, 8:10]) <- c("95th percentile", "99th percentile", "99.9th percentile")

#======================
# call function run case and ctrl t-test on spatial signalling scores 
score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=case_name, ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=mis_layering, ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_2_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=setdiff(case_name,c(mis_layering,mix)), ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_3_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=disease_state, ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_4_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=setdiff(case_name,disease_state), ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_5_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

 score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=disease_state, ctrl_name=setdiff(case_name,disease_state), selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_6_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=mis_layering, ctrl_name=setdiff(case_name,c(mis_layering,mix)), selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_7_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=setdiff(case_name,bud_less), ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_8_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=setdiff(mis_layering,bud_less), ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_9_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=setdiff(disease_state,bud_less), ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_10_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=setdiff(setdiff(case_name,disease_state),bud_less), ctrl_name=ctrl_name, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_11_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=mis_layering, ctrl_name=layering_ctrl, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_12_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=setdiff(case_name,c(mis_layering,mix)), ctrl_name=layering_ctrl, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_13_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=disease_state, ctrl_name=layering_ctrl, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_14_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=setdiff(case_name,disease_state), ctrl_name=layering_ctrl, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_15_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=setdiff(case_name,bud_less), ctrl_name=layering_ctrl, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_16_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=setdiff(mis_layering,bud_less), ctrl_name=layering_ctrl, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_17_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=setdiff(disease_state,bud_less), ctrl_name=layering_ctrl, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_18_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=setdiff(setdiff(case_name,disease_state),bud_less), ctrl_name=layering_ctrl, selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_19_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=setdiff(disease_state,bud_less), ctrl_name=setdiff(setdiff(case_name,disease_state),bud_less), selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_20_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=setdiff(mis_layering,bud_less), ctrl_name=setdiff(case_name,c(mis_layering,mix)), selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_21_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

score_all_dataset = FindDifferentialSpatialSignalingScore(case_name=bud_less, ctrl_name=setdiff(case_name,bud_less), selected_pairs= selected_pairs,
                                                          cluster_column=cluster_column,selected_cluster_pairs = selected_cluster_pairs,
                                                          spatial_network_name=spatial_network_name,data_dir=data_dir,save.id=save.id,
                                                          assay = assay,LRname = LRname)

saveRDS(score_all_dataset,paste0(root_dir,'ttest/',save.id,'_DifferentialSpatialSignalingScore_22_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))



#-----------------------------
assay='SCTpred'
cluster_column = 'imputed.celltype'
option = ""
metric_score = readRDS(paste0(data_dir_ttest,save.id,'_DifferentialSpatialSignalingScore',option,'_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
metric_score = metric_score[metric_score$mean_ctrl>0.001&metric_score$mean_case>0.001,]
variance = data.frame(row.names=metric_score$LR_CC)
for (dataset in case_name){
  variance[[dataset]] = abs(metric_score[[dataset]] - metric_score$mean_case)/abs( metric_score$mean_case)
}

sum_case = apply(variance,2,mean,na.rm=TRUE)

variance.ctrl = data.frame(row.names=metric_score$LR_CC)
for (dataset in ctrl_name){
  variance.ctrl[[dataset]] = abs(metric_score[[dataset]] - metric_score$mean_ctrl)/abs(metric_score$mean_ctrl)
}
sum_ctrl = apply(variance.ctrl,2,mean,na.rm=TRUE)

sum_case.dataframe = data.frame(dataset= names(sum_case),S3tomean=sum_case)
sum_case.dataframe$diagnosis = 'ASD'

sum_ctrl.dataframe = data.frame(dataset= names(sum_ctrl),S3tomean=sum_ctrl)
sum_ctrl.dataframe$diagnosis = 'ctrl'

sum.dataframe = rbind(sum_case.dataframe,sum_ctrl.dataframe)
sum.dataframe$bud = 'bud'
sum.dataframe[sum.dataframe$dataset %in% bud_less,]$bud = 'budless'
ggplot(data=sum.dataframe,aes(x=diagnosis, y=S3tomean))+
  geom_boxplot(alpha=.05)+
  geom_point(aes(color=bud), size=2)+ylab("mean of S3 to mean S3 per diagnosis difference")
ggsave(paste0(root_dir,'ttest/',"S3 for each dataset to mean case or ctrl.png"),height=5,width=5)
# variance$LR_CC = metric_score$LR_CC
# variance2 = melt(variance, na.rm = FALSE, value.name = "diff.to.mean.case",id="LR_CC")
# variance2 = variance2[!is.na(variance2$diff.to.mean.case),]
# 
# colnames(variance2)[2] = "case"
# ggplot(data=variance2,aes(x=case, y=(diff.to.mean.case)))+
#   geom_violin(alpha=.05)+
#   #geom_point(aes(color=diff.to.mean.case), size=0.3, 
#   #           position = position_jitterdodge(0.2))+
#   theme(axis.text.x=element_text(angle=90))
# ggsave(paste0(root_dir,'ttest/',"S3 for each case diff to mean case.png"),height=10,width=17)
# 
# ggplot(data=variance2,aes(x=case, y=log(diff.to.mean.case)))+
#   geom_violin(alpha=.05)+
#   #geom_point(aes(color=diff.to.mean.case), size=0.3, 
#   #           position = position_jitterdodge(0.2))+
#   theme(axis.text.x=element_text(angle=90))
# ggsave(paste0(root_dir,'ttest/',"S3 for each case diff to mean case log.png"),height=10,width=17)


variance.ctrl$LR_CC = metric_score$LR_CC
variance.ctrl2 = melt(variance.ctrl, na.rm = FALSE, value.name = "diff.to.mean.ctrl",id="LR_CC")
variance.ctrl2 = variance.ctrl2[!is.na(variance.ctrl2$diff.to.mean.ctrl),]
colnames(variance.ctrl2)[2] = "ctrl"

ggplot(data=variance.ctrl2,aes(x=ctrl, y=(diff.to.mean.ctrl)))+
  geom_boxplot(alpha=.05)+
  #geom_point(aes(color=diff.to.mean.ctrl), size=0.3, 
   #          position = position_jitterdodge(0.2))+
  theme(axis.text.x=element_text(angle=90))
ggsave(paste0(root_dir,'ttest/',"S3 for each ctrl diff to mean ctrl.png"),height=10,width=17)

ggplot(data=variance.ctrl2,aes(x=ctrl, y=log(diff.to.mean.ctrl)))+
  geom_boxplot(alpha=.05)+
  #geom_point(aes(color=diff.to.mean.ctrl), size=0.3, 
  #           position = position_jitterdodge(0.2))+
  theme(axis.text.x=element_text(angle=90))
ggsave(paste0(root_dir,'ttest/',"S3 for each ctrl diff to mean ctrl_log.png"),height=10,width=17)

ggplot(data=variance.ctrl2,aes(x=ctrl, y=log(diff.to.mean.ctrl)))+
  geom_violin(alpha=.05)+
  theme(axis.text.x=element_text(angle=90))
ggsave(paste0(root_dir,'ttest/',"S3 for each ctrl diff to mean ctrl_log.png"),height=10,width=17)

old_sg_pairs = read.csv("/home/ubuntu/ligand-receptor_old2/B4/ttest/2_lig-rep_id_top_padj0.05_absNMD0.02_orderbyreceptor_jy2.csv")
metric_score_sub = metric_score[metric_score$LR_comb%in%old_sg_pairs$ligand.receptor,]
#scorepred = readRDS(paste0(data_dir_ttest,save.id,'_DifferentialSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
#scorepred = scorepred[scorepred$LR_CC %in% score$LR_CC,]

#-===============visualize t-test results---------------------------------------------------------------------------
assay='SCTpred'
cluster_column = 'imputed.celltype'

selected_pairs_sfari = read.csv(file=paste0('/home/ubuntu/ligand-receptor-new/sfari_ligand-receptor_pairs_20230714.txt'))
selected_pairs_nosfari = selected_pairs[!selected_pairs$LR_comb %in% selected_pairs_sfari$LR_comb,]
# set the parameter
size = "p.adjust"
diff = "mean_diff_normalized"
color = "mean_diff_normalized"
metrics = "score"
thr.pvalue = NULL
filtering = TRUE
thr.diff = 0.006 # mean 99th percentile of NMD distribution in 50 randomized control-to-control comparisons = 0.005808734
thr.padjust = 0.05
thr.padjust.BH = NULL
orderby = color#size
top_num_per_pair = NULL#3L
top_num_all = 200L
sfari = ""#"_sfari"
highlight = sfari.gene$gene.symbol
cluster_on = color
max_diff=NULL
p.circle = 0.05
meanlig_thr = NULL
meanrec_thr = NULL

##--- define colors for signaling class -----------------------------------
col.ls <- readRDS("/home/ubuntu/ligand-receptor-new/wilcoxtest/ArchR-col-palettes.rds")
color_map = c("FGF"= col.ls$stallion2[[3]], "others"= col.ls$stallion2[[4]], "IgSF"= col.ls$stallion2[[5]],
              "integrin"= col.ls$stallion2[[6]], "Notch"= col.ls$stallion2[[7]], "ECM"= col.ls$stallion2[[1]], 
              "TGFb"= col.ls$stallion2[[9]], "Ephrin"= col.ls$stallion2[[2]], "Wnt"= col.ls$stallion2[[11]], 
              "neuropeptide" = col.ls$stallion2[[15]], "EGF" = col.ls$stallion2[[17]], "growth factor" = col.ls$stallion2[[19]],
              "LDL"= col.ls$stallion2[[8]], "RTN"= col.ls$stallion2[[10]], "TAM"= col.ls$stallion2[[12]], "synaptic"= col.ls$stallion2[[13]])

##--- default cell identity pair order ------------------------------------
selected_clusters = c("pioneer ExN" , "Cajal-Retzius", "deep-layer ExN", "subplate ExN","maturing ExN", "migrating ExN","newborn ExN", 
                      "N-committed IP", "IP", "IP-committed RG", "oRG", "vRG" , "cycling RG", "RG-G2M")
selected_clusters_pairs = expand.grid(selected_clusters,selected_clusters)
selected_clusters_pairs$sender.receiver = paste0(selected_clusters_pairs$Var2,'--',selected_clusters_pairs$Var1)
selected_pairs$ligand.location = NA

##--- run lines below to customize cell identity pair order ---------------
selected_clusters0 = c("cycling RG", "vRG", "oRG", "IP-committed RG", "RG-G2M")
# selected_clusters1 = c("IP-committed RG",  "oRG", "vRG", "RG-G2M", "cycling RG", "N-committed IP", "IP")
# selected_clusters2 = c("pioneer ExN" , "Cajal-Retzius", "deep-layer ExN", "subplate ExN","maturing ExN", "migrating ExN","newborn ExN")

selected_clusters_pairs1 <- selected_clusters_pairs[selected_clusters_pairs$Var1 %in% selected_clusters0 & selected_clusters_pairs$Var2 %in% selected_clusters0, ]
selected_clusters_pairs2 <- selected_clusters_pairs[selected_clusters_pairs$Var1 %in% c("N-committed IP", "IP") | selected_clusters_pairs$Var2 %in% c("N-committed IP", "IP"), ]
selected_clusters_pairs3 <- selected_clusters_pairs[!selected_clusters_pairs$sender.receiver %in% selected_clusters_pairs1$sender.receiver, ]
selected_clusters_pairs3 <- selected_clusters_pairs3[!selected_clusters_pairs3$sender.receiver %in% selected_clusters_pairs2$sender.receiver, ]

grp1 = expand.grid(selected_clusters0, selected_clusters0)
grp1$sender.receiver = paste0(grp1$Var2,'--',grp1$Var1)
selected_clusters_pairs <- rbind(selected_clusters_pairs3, selected_clusters_pairs2, grp1)

#data_folders = paste0(data_dir,data_name[4],'/')
# load the merfish dataset with the spatial networks
#Mer<-readRDS(paste0(data_folders,"Seurat_object_",spatial_network_name,".rds"))
#selected_clusters = unique(Mer$imputed.celltype)



##--- plot wilcox test results --------------------------------------------
control.grp = "all"

for (option in c("case_name", "aphenotypic_case", "phenotypeAB2", "phenotypeCD")){
  metric_score = readRDS(paste0(data_dir_ttest, save.id, '_dS3_', option, '_vs-', control.grp, '-ctrls_', cluster_column,'_', spatial_network_name, "_assay_", assay, LRname,'.rds'))
  print(paste0(option, " ", nrow(metric_score[metric_score$p.adjust<thr.padjust & abs(metric_score$mean_diff_normalized) > 0.006,]), " significant LRCC"))
  
  # #---- inspect differential S3 distributions -----
  # png(paste0(data_dir_ttest,"hist of NMD option ",option,".png"))
  # hist(metric_score$mean_diff_normalized,breaks=1000,xlim=c(-0.1,0.1))
  # dev.off()
  # png(paste0(data_dir_ttest,"hist of MD option ",option,".png"))
  # hist(metric_score$mean_diff,breaks=1000,xlim=c(-10,10))
  # dev.off()
  # png(paste0(data_dir_ttest,"scatter plot of MD vs NMD option ",option,".png"))
  # plot(metric_score$mean_diff,metric_score$mean_diff_normalized,ylim=c(-0.1,0.1),xlim=c(-10,10))
  # dev.off()
  
  lig.rep_order = ttestDotplot(metric_score=metric_score, size=size,color=color,diff=diff,
                               metrics = metrics,thr.padjust.BH = thr.padjust.BH,
                               filtering = filtering, thr.pvalue = thr.pvalue, thr.diff = thr.diff,thr.padjust = thr.padjust,
                               orderby = orderby,top_num_per_pair = top_num_per_pair,top_num_all=top_num_all,
                               cluster_on =cluster_on, max_diff=max_diff,results_folder=data_dir_ttest,
                               cluster_column=cluster_column,spatial_network_name=spatial_network_name,assay = assay,
                               selected_pairs=selected_pairs,#_sfari,sfari = sfari,
                               highlight = highlight, selected_clusters_pairs = selected_clusters_pairs,
                               clustering='col',cluster_order_row = selected_clusters_pairs$sender.receiver,#cluster_order_col = cluster_order_col,
                               p.circle=p.circle,save.id=save.id,w.adjust = 5, h.adjust = 4.5, saving_name = paste0('_pearson_',option,'_', control.grp, 'ctrls', LRname))
  # write.csv(lig.rep_order,paste0(data_dir_ttest, save.id,'_', cluster_column, sfari,"_top",top_num_all, "_padj",thr.padjust, "_",option,"_",control.grp, 'ctrls', LRname,".csv"))
}


#-=============== find convergent LRCC ---------------------------------------------------
# metric_scoreC2 = readRDS(paste0(data_dir_ttest,save.id,'_dS3_phenotypeC_vs-layering-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
# metric_scoreC2 = metric_scoreC2[metric_scoreC2$p.adjust<thr.padjust, ]
# metric_scoreCD2 = readRDS(paste0(data_dir_ttest,save.id,'_dS3_phenotypeCD_vs-layering-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
# metric_scoreCD2 = metric_scoreCD2[metric_scoreCD2$p.adjust<thr.padjust, ]
# metric_score.neg = readRDS(paste0(data_dir_ttest,save.id,'_dS3_mislayered_ctrl_vs-layering-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
# metric_score.neg = metric_score.neg[metric_score.neg$p.adjust<thr.padjust, ]

# metric_scoreC = readRDS(paste0(data_dir_ttest,save.id,'_dS3_phenotypeC_vs-all-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
# metric_scoreC = metric_scoreC[metric_scoreC$p.adjust<thr.padjust, ]

metric_scoreCD = readRDS(paste0(data_dir_ttest,save.id,'_dS3_phenotypeCD_vs-all-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
metric_scoreCD = metric_scoreCD[metric_scoreCD$p.adjust<thr.padjust & abs(metric_scoreCD$mean_diff_normalized) > 0.006, ]
metric_score.aphenotypic = readRDS(paste0(data_dir_ttest,save.id,'_dS3_aphenotypic_case_vs-all-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
metric_score.aphenotypic = metric_score.aphenotypic[metric_score.aphenotypic$p.adjust<thr.padjust & abs(metric_score.aphenotypic$mean_diff_normalized) > 0.006, ]

common.LRCC <- list()
for (group in c("phenotypeAB2")){
  metric_score1 = readRDS(paste0(data_dir_ttest,save.id,'_dS3_', group, '_vs-all-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
  metric_score1 = metric_score1[metric_score1$p.adjust<thr.padjust & abs(metric_score1$mean_diff_normalized) > 0.006, ]
  common.LRCC[[paste0(group, ':CD_all-ctrls')]] <- intersect(metric_score1$LR_CC, metric_scoreCD$LR_CC)
  
  ##--- also store phenotype-specific lrcc ---- 
  common.LRCC[[paste0(group, '-specific')]] <- setdiff(metric_score1$LR_CC, intersect(metric_score1$LR_CC, metric_scoreCD$LR_CC))
  common.LRCC[[paste0('phenotypeCD-specific')]] <- setdiff(metric_scoreCD$LR_CC, intersect(metric_score1$LR_CC, metric_scoreCD$LR_CC))
  common.LRCC[[paste0('aphenotypic-specific')]] <- setdiff(metric_score.aphenotypic$LR_CC, intersect(metric_score1$LR_CC, metric_scoreCD$LR_CC))
  common.LRCC[[paste0('aphenotypic:AB_all-ctrls')]] <- intersect(metric_score.aphenotypic$LR_CC, metric_score1$LR_CC)
  common.LRCC[[paste0('aphenotypic:CD_all-ctrls')]] <- intersect(metric_score.aphenotypic$LR_CC, metric_scoreCD$LR_CC)
  
  ##--- store full results for future use --- 
  common.LRCC[[paste0('intersect_AB2_full')]] <- metric_score1[metric_score1$LR_CC %in% intersect(metric_score1$LR_CC, metric_scoreCD$LR_CC),]
  common.LRCC[[paste0('intersect_CD_full')]] <- metric_scoreCD[metric_scoreCD$LR_CC %in% intersect(metric_score1$LR_CC, metric_scoreCD$LR_CC),]
  common.LRCC[[paste0(group, '-specific_full')]] <- metric_score1[metric_score1$LR_CC %in% setdiff(metric_score1$LR_CC, intersect(metric_score1$LR_CC, metric_scoreCD$LR_CC)),]
  common.LRCC[[paste0('phenotypeCD-specific_full')]] <- metric_scoreCD[metric_scoreCD$LR_CC %in% setdiff(metric_scoreCD$LR_CC, intersect(metric_score1$LR_CC, metric_scoreCD$LR_CC)),]
  common.LRCC[[paste0('aphenotypic-specific_full')]] <- metric_score.aphenotypic[metric_score.aphenotypic$LR_CC %in% setdiff(metric_score.aphenotypic$LR_CC, intersect(metric_score1$LR_CC, metric_scoreCD$LR_CC)),]
  common.LRCC[[paste0('intersect_aphenotypic_full')]] <- metric_score.aphenotypic[metric_score.aphenotypic$LR_CC %in% intersect(metric_score1$LR_CC, metric_scoreCD$LR_CC),]
  
  # common.LRCC[paste0(group, ':C_all-ctrls')] <- as.data.frame(intersect(metric_score1$LR_CC, metric_scoreC$LR_CC)) 
  # 
  # metric_score1 = readRDS(paste0(data_dir_ttest,save.id,'_dS3_', group, '_vs-layering-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
  # metric_score1 = metric_score1[metric_score1$p.adjust<thr.padjust, ]
  # 
  # common.LRCC[paste0(group, ':C_layering-ctrls')] <- as.data.frame(intersect(metric_score1$LR_CC, metric_scoreC2$LR_CC)) 
  # common.LRCC2 <- intersect(metric_score1$LR_CC, metric_scoreC2$LR_CC)
  # common.LRCC[paste0(group, ':C_layering-ctrls-negctrl')] <- as.data.frame(setdiff(common.LRCC2, metric_score.neg$LR_CC))
  # 
  # common.LRCC[paste0(group, ':CD_layering-ctrls')] <- as.data.frame(intersect(metric_score1$LR_CC, metric_scoreCD2$LR_CC))
  # common.LRCC2 <- intersect(metric_score1$LR_CC, metric_scoreCD2$LR_CC)
  # common.LRCC[paste0(group, ':CD_layering-ctrls-negctrl')] <- as.data.frame(setdiff(common.LRCC2, metric_score.neg$LR_CC))
}

saveRDS(common.LRCC, "/home/ubuntu/ligand-receptor-new/wilcoxtest/common-LRCC_padj0.05_absNMD0.006.rds")



##--- plot Venn diagram -----
library(VennDiagram)
library(RColorBrewer)
venn.diagram(
  x = list(metric_scoreCD$LR_CC, metric_score1$LR_CC),
  category.names = c("                                                                                  C+D" , "A+B                                                       "),
  filename = 'perturbations shared by AB and CD.png',
  output=TRUE,
  imagetype="png" ,
  height = 2000 , 
  width = 2000 , 
  resolution = 600,
  fill = c("#b19cd9", "#FFFF00"), inverted = TRUE, margin = 0.2
)

##--- correlate the 2 ASD subtypes -----
metric_scoreAB2 = readRDS(paste0(data_dir_ttest,save.id,'_dS3_phenotypeAB2_vs-all-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
metric_scoreAB2 = metric_scoreAB2[metric_scoreAB2$p.adjust<thr.padjust & abs(metric_scoreAB2$mean_diff_normalized) > 0.006, ]

df <- data.frame()
df <- metric_scoreAB2[metric_scoreAB2$LR_CC %in% common.LRCC$`phenotypeAB2:CD_all-ctrls`, c("LR_CC", "mean_diff")]
colnames(df)[[2]] = "AB2"
df <- merge(df, metric_scoreCD[metric_scoreCD$LR_CC %in% common.LRCC$`phenotypeAB2:CD_all-ctrls`, c("LR_CC", "mean_diff")], by.y = "LR_CC", all.y = FALSE, all.x = FALSE)
colnames(df)[[3]] = "CD"

ggplot(df, aes(x=log2(abs(df[, "AB2"])), y=log2(abs(df[, "CD"]))) )+
  geom_point(size = 0.1) +
  theme_classic() +
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=12)) + #ylim(-14, 7)+xlim (-15, 7) +
  labs(title ="differential S3", x = paste0("log2 of absolute AB2"),  y = paste0("log2 of absolute CD") )
ggsave("dS3_log2-absAB2_vs_log2-absCD_AMD_padj0.05_absNMD0.006.png", units="px", width=1800, height=1800, dpi=600)

ggplot(df, aes(x=df[, "AB2"], y=df[, "CD"] ))+
  geom_point(size = 0.1) +
  theme_classic() +
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=12)) + #ylim(-14, 7)+xlim (-15, 7) +
  labs(title ="differential S3", x = paste0("AB2"),  y = paste0("CD") )
ggsave("dS3_AB2_vs_CD_AMD_padj0.05_absNMD0.006.png", units="px", width=1800, height=1800, dpi=600)

cor(df[, "AB2"], df[, "CD"])


##--- check correlation for a random set ----------
metric_scoreAB2 = readRDS(paste0(data_dir_ttest,save.id,'_dS3_phenotypeAB2_vs-all-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
metric_scoreCD = readRDS(paste0(data_dir_ttest,save.id,'_dS3_phenotypeCD_vs-all-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

common <- intersect(metric_scoreCD$LR_CC, metric_scoreAB2$LR_CC)
common <- setdiff(common, common.LRCC$`phenotypeAB2:CD_all-ctrls`)

set.seed(15)
common <- sample(common, 651, replace = FALSE) #5278

metric_scoreCD <- metric_scoreCD[metric_scoreCD$LR_CC %in% common, ]
metric_scoreAB2 <- metric_scoreAB2[metric_scoreAB2$LR_CC %in% common, ]

df <- data.frame()
df <- metric_scoreAB2[, c("LR_CC", "mean_diff")]
colnames(df)[[2]] = "AB2"
df <- merge(df, metric_scoreCD[, c("LR_CC", "mean_diff")], by.y = "LR_CC", all.y = FALSE, all.x = FALSE)
colnames(df)[[3]] = "CD"

cor(df[, "AB2"], df[, "CD"])

ggplot(df, aes(x=log2(abs(df[, "AB2"])), y=log2(abs(df[, "CD"]))) )+
  geom_point(size = 0.1) +
  theme_classic() +
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=12)) + #ylim(-14, 7)+xlim (-15, 7) +
  labs(title ="differential S3", x = paste0("log2 of absolute AB2"),  y = paste0("log2 of absolute CD") )
ggsave("dS3_log2-absAB2_vs_log2-absCD_AMD_random651.png", units="px", width=1800, height=1800, dpi=600)

ggplot(df, aes(x=df[, "AB2"], y=df[, "CD"] ))+
  geom_point(size = 0.1) +
  theme_classic() +
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=12)) + #ylim(-14, 7)+xlim (-15, 7) +
  labs(title ="differential S3", x = paste0("AB2"),  y = paste0("CD") )
ggsave("dS3_AB2_vs_CD_AMD_random651.png", units="px", width=1800, height=1800, dpi=600)


# ##--- check how many AB2-CD common perturbations are duplicated in all-all comparison ---- 
# lrcc <- common.LRCC$`phenotypeAB2:CD_all-ctrls`
# metric_score = readRDS(paste0(data_dir_ttest,save.id,'_dS3_case_name_vs-all-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
# metric_score <- metric_score[metric_score$p.adjust < thr.padjust & abs(metric_score$mean_diff_normalized) > 0.006, ]
# common.lrcc.in0 <- intersect(metric_score$LR_CC, lrcc) 
# write.csv(common.lrcc.in0, "AB2-CD_shared-LRCC-perturbations_found-in_all-to-all.csv")
# 
# lrcc <- as.data.frame(common.LRCC$`phenotypeAB2:CD_all-ctrls`)
# colnames(lrcc) = "lrcc"
# lrcc <- t(as.data.frame(strsplit(as.character(lrcc$lrcc), '---', fixed=TRUE)))
# write.csv(lrcc, "AB2-CD_shared-LRCC-perturbations.csv")




#-=============== DOTPLOT CONVERGENT perturbations common to AB2 and CD using all-to-all values ------- 
source("/home/ubuntu/SpatialSignalingScore/ttestDotplot2.R")
top_num_all = 100

metric_score = readRDS(paste0(data_dir_ttest,save.id,'_dS3_case_name_vs-all-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))

lig.rep_order = read_excel(paste0(data_dir_ttest,"2_imputed.celltype_top100_padj0.05_exp-5_intersect_summary.xlsx"), "AB2-CD-common_top100")
lig.rep_order$ligand.receptor...1 = NULL
colnames(lig.rep_order)[3] = "ligand.receptor"
lig.rep_order = ttestDotplot2(metric_score=metric_score, size=size,color=color,metrics = metrics,thr.padjust.BH = thr.padjust.BH,
                              filtering = filtering,thr.pvalue = thr.pvalue,thr.diff = thr.diff,thr.padjust = thr.padjust,
                              orderby = orderby,top_num_per_pair = top_num_per_pair,top_num_all=top_num_all,
                              cluster_on =cluster_on, max_diff=max_diff,results_folder=data_dir_ttest,
                              cluster_column=cluster_column,spatial_network_name=spatial_network_name,assay = assay,
                              selected_pairs=selected_pairs,#_nosfari,sfari = sfari,
                              highlight = highlight,selected_clusters_pairs = selected_clusters_pairs,
                              clustering='none',cluster_order_row = selected_clusters_pairs$sender.receiver,cluster_order_col = lig.rep_order$ligand.receptor,
                              p.circle=p.circle,save.id=save.id,w.adjust =5,h.adjust =4, saving_name = paste0("_ordered_AB2-CD-common_top100_",LRname))

lig.rep_order = read_excel(paste0(data_dir_ttest,"2_imputed.celltype_top100_padj0.05_exp-5_intersect_summary.xlsx"), "AB2-CD-common_top100")
lig.rep_order$ligand.receptor...1 <- factor(lig.rep_order$ligand.receptor...1, levels = lig.rep_order$ligand.receptor...1)
ggplot(lig.rep_order, aes(y = lig.rep_order$ligand.receptor...1, fill = lig.rep_order$`signaling class`)) +
  geom_bar() +
  scale_fill_manual(values=color_map) +
  coord_flip()+theme_classic()+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.text = element_text(size=14))
ggsave(paste0(data_dir_ttest, "AB2-CD-common_top100_legend.png"), units="px", width=8000, height=2000)


#-=============== DOTPLOT AB2-specific and CD-specific perturbations (DIVERGENT) -------------------------- 
LRorder = "ordered" # if pearson, change cluster to col and comment out cluster_order_col

for (option in c("phenotypeCD")){
  metric_score = readRDS(paste0(data_dir_ttest,save.id,'_dS3_', option, '_vs-all-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
  print(paste0(option, " ", nrow(metric_score[metric_score$p.adjust<thr.padjust & abs(metric_score$mean_diff_normalized)>0.006,]), " significant LRCC"))
  
  # remove LRCC shared by AB2 and CD
  metric_score <- metric_score[!metric_score$LR_CC %in% common.LRCC$`phenotypeAB2:CD_all-ctrls`, ]
  
  # run segment if using pre-ordered LR sequence from excel
  if (LRorder == "ordered"){
    if (option == 'phenotypeAB2'){
      sheet = 'phenotypeAB2-specific'
      }else if (option == 'phenotypeCD'){
        sheet = 'phenotypeCD-specific'
      }
    lig.rep_order = read_excel(paste0(data_dir_ttest,"2_imputed.celltype_top100_padj0.05_exp-5_intersect_summary.xlsx"), as.character(sheet))
    lig.rep_order$ligand.receptor...1 = NULL
    colnames(lig.rep_order)[3] = "ligand.receptor"
    lig.rep_order$`signaling class` <- factor(lig.rep_order$`signaling class`, levels = c("ECM", "Ephrin","IgSF","integrin", "LDL","RTN", "synaptic", "TAM", "EGF", "FGF", "growth factor","neuropeptide", "Notch",  "TGFb", "Wnt", "others"))
  }
  lig.rep_order = ttestDotplot(metric_score=metric_score, size=size,color=color,diff=diff,
                               metrics = metrics,thr.padjust.BH = thr.padjust.BH,
                               filtering = filtering, thr.pvalue = thr.pvalue, thr.diff = thr.diff,thr.padjust = thr.padjust,
                               orderby = orderby,top_num_per_pair = top_num_per_pair,top_num_all=top_num_all,
                               cluster_on =cluster_on, max_diff=max_diff,results_folder=data_dir_ttest,
                               cluster_column=cluster_column,spatial_network_name=spatial_network_name,assay = assay,
                               selected_pairs=selected_pairs,#_sfari,sfari = sfari,
                               highlight = highlight, selected_clusters_pairs = selected_clusters_pairs,
                               clustering='none',cluster_order_row = selected_clusters_pairs$sender.receiver, cluster_order_col = lig.rep_order$ligand.receptor,
                               p.circle=p.circle,save.id=save.id,w.adjust = 5, h.adjust = 4, saving_name = paste0('_', LRorder, '_',option,'-specific_allctrls_', LRname))
  print(paste0("number of sfari gene in lr pairs:",table(unique(c(lig.rep_order$ligand,lig.rep_order$receptor)) %in% sfari.gene$gene.symbol)['TRUE']))
  write.csv(lig.rep_order,paste0(data_dir_ttest, save.id, '_', cluster_column, sfari, "_top", top_num_all, "LR_padj",thr.padjust,"_",option,"-specific_allctrls_",LRname,".csv"))
  
  ##------ plot color bar for signaling class --------------
  lig.rep_order = read_excel(paste0(data_dir_ttest,"2_imputed.celltype_top100_padj0.05_exp-5_intersect_summary.xlsx"), as.character(sheet))
  lig.rep_order$ligand.receptor...1 <- factor(lig.rep_order$ligand.receptor...1, levels = lig.rep_order$ligand.receptor...1)
  lig.rep_order$`signaling class` <- factor(lig.rep_order$`signaling class`, levels = c("ECM", "Ephrin","IgSF","integrin", "LDL","RTN", "synaptic", "TAM", "EGF", "FGF", "growth factor","neuropeptide", "Notch",  "TGFb", "Wnt", "others"))
  
  ggplot(lig.rep_order, aes(y = lig.rep_order$ligand.receptor...1, fill = lig.rep_order$`signaling class`)) +
    geom_bar() +
    scale_fill_manual(values=color_map) +
    coord_flip()+theme_classic()+
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.text = element_text(size=14))
  ggsave(paste0(data_dir_ttest, as.character(option), "_legend.png"), units="px", width=8000, height=2000)
}



#=============== SIGNALING CLASS PROPORTIONS -----------------------------
# conditions: (i) convergent, (2) AB2-specific, (3) CD-specific, (4) aphenotypic
# input: excel file with signaling class annotation. convergent sheet has differen column names

#-- convergent ---
sigclass = read_excel(paste0(data_dir_ttest,"2_imputed.celltype_top100_padj0.05_exp-5_intersect_summary.xlsx"), 'AB2-CD-common')
sigclass = sigclass[, c('ligand.receptor', 'signaling class', 'class')]
sigclass = sigclass[!duplicated(sigclass), ]
sigclass$class = factor(sigclass$class, levels = c("RG", "ExN"))
sigclass$`signaling class` <- factor(sigclass$`signaling class`, levels = c("ECM", "Ephrin","IgSF","integrin", "LDL","RTN", "synaptic", "TAM", "EGF", "FGF", "growth factor","neuropeptide", "Notch",  "TGFb", "Wnt", "others"))

ggplot(sigclass, aes(x = `signaling class`, fill = `signaling class`)) + 
  geom_bar(stat = "count")+
  theme_classic() + 
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
  scale_fill_manual("Legend", values = color_map)+
  facet_wrap(~class, scales = "free_y")+
  guides(fill="none")
ggsave(last_plot(), file=paste0( "/home/ubuntu/ligand-receptor-new/wilcoxtest/AB2-CD-common_perturbed-signaling-classes.png"), width = 12, height = 7, units = "cm", type = "cairo")

## plot percentages of each signaling class in each of RG or ExN 
# lig.rep_order$class = factor(lig.rep_order$class, levels = c("RG", "ExN"))
# ggplot(data = lig.rep_order, mapping = aes(x = class, fill = `signaling class`)) + 
#   geom_bar(position = "fill") + 
#   theme_classic()+ 
#   scale_color_manual()+
#   scale_y_continuous(labels = scales::percent)+
#   scale_fill_manual("legend", values = color_map)
# ggsave(last_plot(), file=paste0( "/home/ubuntu/ligand-receptor-new/wilcoxtest/barplot_AB2-CD_commonLRCC.png"), width = 8, height = 12, units = "cm", type = "cairo")


#-- phenotype-specific ---  
# only the top 100 LRCC of each phenotype-specific set are annotated with signaling class. 
for (cond in c('phenotypeAB2-specific_full', 'phenotypeCD-specific_full', 'aphenotypic-specific_full')){
  if (cond == 'phenotypeAB2-specific_full'){
    sheet = 'phenotypeAB2-specific'
  }else if (cond == 'phenotypeCD-specific_full'){
    sheet = 'phenotypeCD-specific'
  }else if (cond == 'aphenotypic-specific_full'){
    sheet = 'aphenotypic_case'
  }
  
  sigclass = read_excel(paste0(data_dir_ttest,"2_imputed.celltype_top100_padj0.05_exp-5_intersect_summary.xlsx"), sheet)
  sigclass$ligand.receptor...1 = NULL
  colnames(sigclass)[3] = "ligand.receptor"
  sigclass = sigclass[, c('ligand.receptor', 'signaling class')]
  sigclass = sigclass[!duplicated(sigclass), ]

  df <- common.LRCC[[cond]]
  names(df)[names(df) == 'LR_comb'] <- 'ligand.receptor'
  df <- merge(df, sigclass, by = 'ligand.receptor', all.x = TRUE)
  df$`signaling class` <- factor(df$`signaling class`, levels = c("ECM", "Ephrin","IgSF","integrin", "LDL","RTN", "synaptic", "TAM", "EGF", "FGF", "growth factor","neuropeptide", "Notch",  "TGFb", "Wnt", "others"))
  

  ## signaling in top 100 perturbed LRCC   
  ggplot(df, aes(x = `signaling class`, fill = `signaling class`)) +
    geom_bar(stat = "count")+
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
    scale_fill_manual("Legend", values = color_map)+
    scale_y_continuous(limits = c(0,80))+
    guides(fill="none")
  ggsave(last_plot(), file=paste0( "/home/ubuntu/ligand-receptor-new/wilcoxtest/", cond, "_perturbed-signaling-classes.png"), width = 5, height = 5, units = "cm", type = "cairo")
}


#-=============== CELL IDENTITY PAIR PROPORTIONS ------------
for (cond in c('intersect_AB2_full')){ #}, 'phenotypeAB2-specific_full', 'phenotypeCD-specific_full', 'aphenotypic-specific_full')){
  df <- common.LRCC[[cond]]
  df <- df[df$LR_cell_comb %in% selected_clusters_pairs$sender.receiver, ]
  df$LR_cell_comb = factor(df$LR_cell_comb, levels = selected_clusters_pairs$sender.receiver)
  ggplot(df, aes(x = LR_cell_comb)) + 
    geom_bar(stat = 'count')+
    theme_classic() + 
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 10), axis.text.y = element_text(size=10))+
    coord_flip()
  ggsave(last_plot(), file=paste0( "/home/ubuntu/ligand-receptor-new/wilcoxtest/affected-cell-identity-pairs_", cond, ".png"), width = 12, height = 5, units = "cm", type = "cairo")
}



option = "case_name"
metric_score = readRDS(paste0(data_dir_ttest,save.id,'_dS3_', option, '_vs-', control.grp, '-ctrls_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
metric_score = metric_score[metric_score$p.adjust<thr.padjust & abs(metric_score$mean_diff_normalized) > 0.006, ]

selected_clusters1 = c("pioneer ExN" , "Cajal-Retzius", "deep-layer ExN", "subplate ExN","maturing ExN", "migrating ExN","newborn ExN")
selected_clusters_pairs1 = expand.grid(selected_clusters1,selected_clusters1)
selected_clusters_pairs1$sender.receiver = paste0(selected_clusters_pairs1$Var1,'--',selected_clusters_pairs1$Var2)
metrc_score.NN <- metric_score[metric_score$LR_cell_comb %in% selected_clusters_pairs1$sender.receiver, ]
table(metric_score$LR_cell_comb %in% selected_clusters_pairs1$sender.receiver)

selected_clusters2 = c( "N-committed IP", "IP",  "cycling RG", "oRG","vRG" ,"IP-committed RG", "RG-G2M")
selected_clusters_pairs2 = expand.grid(selected_clusters2,selected_clusters2)
selected_clusters_pairs2$sender.receiver = paste0(selected_clusters_pairs2$Var1,'--',selected_clusters_pairs2$Var2)
metrc_score.PP <- metric_score[metric_score$LR_cell_comb %in% selected_clusters_pairs2$sender.receiver, ]
table(metric_score$LR_cell_comb %in% selected_clusters_pairs2$sender.receiver)

metrc_score.rest <- metric_score[!metric_score$LR_cell_comb %in% c(selected_clusters_pairs1$sender.receiver, selected_clusters_pairs2$sender.receiver), ]






##--- double-check metric_score -------
test<-wilcox.test(as.numeric(metric_score[12,colnames(metric_score)%in% ctrl_name]),
                  as.numeric(metric_score[12,colnames(metric_score)%in% case_name]))














###-------------------- @ LL: need to tidy up code below ----------------------------------------------
##--- order LRs ----------------------
library(readxl)
for (option in c(0,13,23,25)){
  print(paste0("option ",option))
  metric_score = readRDS(paste0(data_dir_ttest,save.id,'_DifferentialSpatialSignalingScore_',option,'_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
  lig.rep_order = read_excel(paste0(data_dir_ttest,"2_lig-rep_id_top_padj0.05_absMD0.025_summary2.xlsx"), as.character(option))
  lig.rep_order$ligand.receptor...1 = NULL
  colnames(lig.rep_order)[3] = "ligand.receptor"
  
  # lig.rep_order_org =  read.csv(paste0(data_dir_ttest,save.id,sfari,"_lig-rep_id_top",top_num_all,
  #                                      "_padj",thr.padjust,"_absMD",thr.diff,"_",option,"_",LRname,".csv"))
  # lig.rep_order = read.csv(paste0(data_dir_ttest,save.id,sfari,"_lig-rep_id_top",top_num_all,
  #                                 "_padj",thr.padjust,"_absNMD0.015_",option,"_arranged.csv"))
  # lig.rep_order = rbind(lig.rep_order[lig.rep_order$ligand.receptor%in%lig.rep_order_org$ligand.receptor,],
  #                       lig.rep_order_org[!lig.rep_order_org$ligand.receptor%in%lig.rep_order$ligand.receptor,])
  #index = sort(lig.rep_order$receptor,index.return=TRUE)
  #lig.rep_order = lig.rep_order[index$ix,]
  lig.rep_order = ttestDotplot(metric_score=metric_score, size=size,color=color,metrics = metrics,thr.padjust.BH = thr.padjust.BH,
                               filtering = filtering,thr.pvalue = thr.pvalue,thr.diff = thr.diff,thr.padjust = thr.padjust,
                               orderby = orderby,top_num_per_pair = top_num_per_pair,top_num_all=top_num_all,
                               cluster_on =cluster_on, max_diff=max_diff,results_folder=data_dir_ttest,
                               cluster_column=cluster_column,spatial_network_name=spatial_network_name,assay = assay,
                               selected_pairs=selected_pairs,#_nosfari,sfari = sfari,
                               highlight = highlight,selected_clusters_pairs = selected_clusters_pairs,
                               clustering='none',cluster_order_row = selected_clusters_pairs$sender.receiver,cluster_order_col = lig.rep_order$ligand.receptor,
                               p.circle=p.circle,save.id=save.id,w.adjust = 5.5,h.adjust =5.5, saving_name = paste0('_orderbysender_arrangedreceptor_',option,"_",LRname))

  print(paste0("number of sfari gene in lr pairs:",table(unique(c(lig.rep_order$ligand,lig.rep_order$receptor)) %in% sfari.gene$gene.symbol)['TRUE']))

  # write.csv(lig.rep_order,paste0(data_dir_ttest,save.id,sfari,"_lig-rep_id_top",top_num_all, "_padj",thr.padjust,"_absNMD",thr.diff,"_",option,".csv"))
}

metric_score = readRDS(paste0(data_dir_ttest,save.id,'_DifferentialSpatialSignalingScore_0_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
lrcc.common = metric_score$LR_CC[metric_score$p.adjust<thr.padjust&abs(metric_score$mean_diff_normalized)>thr.diff]

for (option in c(13,25,23)){
  metric_score = readRDS(paste0(data_dir_ttest,save.id,'_DifferentialSpatialSignalingScore_',option,'_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
  lrcc.common = intersect(lrcc.common,metric_score$LR_CC[metric_score$p.adjust<thr.padjust&abs(metric_score$mean_diff_normalized)>thr.diff])
  
}

###-------------------- @ LL: need to tidy up code below ----------------------------------------------
metric_score = readRDS(paste0(data_dir_ttest,save.id,'_DifferentialSpatialSignalingScore_',option,'_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
lig.rep_order.0 = read.csv(paste0(data_dir_ttest,save.id,sfari,"_lig-rep_id_top",top_num_all,
                                  "_padj",thr.padjust,"_absNMD",thr.diff,"_0.csv"))
table(unique(c(lig.rep_order.0$ligand,lig.rep_order.0$receptor)) %in% sfari.gene$gene.symbol)['TRUE']
lig.rep_order.13 = read.csv(paste0(data_dir_ttest,save.id,sfari,"_lig-rep_id_top",top_num_all,
                                  "_padj",thr.padjust,"_absNMD",thr.diff,"_13.csv"))
table(unique(c(lig.rep_order.13$ligand,lig.rep_order.13$receptor)) %in% sfari.gene$gene.symbol)['TRUE']

lig.rep_order.23 = read.csv(paste0(data_dir_ttest,save.id,sfari,"_lig-rep_id_top",top_num_all,
                                  "_padj",thr.padjust,"_absNMD",thr.diff,"_23.csv"))
table(unique(c(lig.rep_order.23$ligand,lig.rep_order.23$receptor)) %in% sfari.gene$gene.symbol)['TRUE']
lig.rep_order.24 = read.csv(paste0(data_dir_ttest,save.id,sfari,"_lig-rep_id_top",top_num_all,
                                  "_padj",thr.padjust,"_absNMD",thr.diff,"_24.csv"))
table(unique(c(lig.rep_order.24$ligand,lig.rep_order.24$receptor)) %in% sfari.gene$gene.symbol)['TRUE']
lig.rep_order.25 = read.csv(paste0(data_dir_ttest,save.id,sfari,"_lig-rep_id_top",top_num_all,
                                  "_padj",thr.padjust,"_absNMD",thr.diff,"_25.csv"))
table(unique(c(lig.rep_order.25$ligand,lig.rep_order.25$receptor)) %in% sfari.gene$gene.symbol)['TRUE']
lr.common = intersect(intersect(intersect(intersect(lig.rep_order.0$ligand.receptor,
                                                    lig.rep_order.13$ligand.receptor),
                                          lig.rep_order.23$ligand.receptor),
                                lig.rep_order.24$ligand.receptor),
                      lig.rep_order.25$ligand.receptor)
lr.common.2 = intersect(intersect(intersect(lig.rep_order.0$ligand.receptor,
                                                  lig.rep_order.13$ligand.receptor),
                                        lig.rep_order.23$ligand.receptor),
                      lig.rep_order.25$ligand.receptor)

<<<<<<< HEAD
=======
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
>>>>>>> 187c4778fc0c5b08129c3fe255b502dbbe124820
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
lig_rep_positive =  read.csv(file='/home/ubuntu/ligand-receptor-new/positive_ctrl/lig-rec-shortlist_230705_v2.txt')
lig_rep_positive_1 = lig_rep_positive
lig_rep_positive_1 = transpose(as.data.frame(strsplit(lig_rep_positive$LR_comb, split = "--")))
lig_rep_positive_1$LR_comb = paste0(lig_rep_positive_1$V1,'--',lig_rep_positive_1$V2)

# shortlist celltype pairs
celltype_select_1 = expand.grid(selected_clusters,selected_clusters)
colnames(celltype_select_1) = c('receiver','sender')#c('sender','receiver')
celltype_select_1$sender.receiver = paste0(celltype_select_1$sender,'--',celltype_select_1$receiver)

celltype_select =  read.csv(file='/home/ubuntu/ligand-receptor-new/positive_ctrl/selected celltype pairs sender_v4.csv')[,-1]
celltype_select_1 = celltype_select_1[celltype_select_1$sender.receiver %in% celltype_select,]

celltype_select_1 = transpose(as.data.frame(strsplit(celltype_select, split = "--")))
colnames(celltype_select_1) = c('sender','receiver')

#celltype_select_1[celltype_select_1 == "mitotic RG"] = "RG-G2M"
#celltype_select_1[celltype_select_1 == "IP/newborn ExN"] = "IP"
#celltype_select_1[celltype_select_1 == "immature ExN"] = "maturing ExN"
celltype_select_1$sender.receiver = paste0(celltype_select_1$sender,'--',celltype_select_1$receiver)
#index = sort(celltype_select_1$sender,index.return=TRUE)
#celltype_select_1 = celltype_select_1[index$ix,]
#sign_celltype_pairs = c("cycling RG--RG-G2M","RG-G2M--RG-G2M","IP--oRG","IP--vRG",
#                        "IP--cycling RG","oRG--oRG" ,"maturing ExN--IP","maturing ExN--newborn ExN" ,
#                        "deep-layer ExN--newborn ExN" ,"deep-layer ExN--IP","deep-layer ExN--deep-layer ExN",
#                        "deep-layer ExN--maturing ExN")
#get the ScaledSpatialSignalingScore for all dataset all lig-rep pairs
ScaledSpatialSignalingScore = readRDS(paste0(data_dir_ttest,save.id,'_all_ScaledSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
celltype_select_1 = celltype_select_1[celltype_select_1$sender.receiver %in% unique(ScaledSpatialSignalingScore$LR_cell_comb),]
#celltype_select_1 = celltype_select_1[celltype_select_1$sender.receiver %in% sign_celltype_pairs,]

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
write.csv(selDT_d,file=paste0(root_dir,"wilcoxtest/","pos-ctrl-ScaledSpatialSignalingScore.csv"))
#png(paste0(data_dir_ttest,save.id,'_',cluster_column,'_mean_SpatialSignalingScore_of_positive_lig-rep_on_ctrl_dataset_',spatial_network_name,'.png'),
#    width = 800,height=600)
#pheatmap(selDT_d,scale='column',cluster_cols = FALSE,cluster_rows = FALSE)
#dev.off()
# change the row order
clus_sort_names_row = celltype_select_1$sender.receiver
#write.csv(clus_sort_names_row,paste0(root_dir,"positive_ctrl/","selected celltype pairs sender.csv"))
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
selDT$mean_ctrl[selDT$mean_ctrl>0.05]=0.05
max = max(selDT$mean_ctrl)
median = median(selDT$mean_ctrl)
mean = mean(selDT$mean_ctrl)
min= min(selDT$mean_ctrl)
ggplot()+ geom_tile(data = selDT, aes_string(x = "LR_comb", y = "LR_cell_comb", fill = "mean_ctrl")) +
  theme_classic() + 
  labs(fill='mean\ncontrol\nScaledSpatialSignalingScore')+
  annotate(geom = "text", x=c(0), y = -3.5, label = c('receptor'), size = 3.5, angle=90,hjust = 0,fontface="bold")+
  annotate(geom = "text", x=c(0), y = -4, label = c('ligand'), size = 3.5, angle=90,hjust = 1,fontface="bold")+
  annotate(geom = "text", y =c(nrow(y.text)+1), x = -6.5, label = c('sender'), size = 3.5,hjust = 1,fontface="bold")+
  annotate(geom = "text", y = c(nrow(y.text)+1), x = -6, label = c('receiver'), size = 3.5,hjust = 0,fontface="bold")+
  annotate(geom = "text", y = c(nrow(y.text)+1), x = -6.25, label = c('-'), size = 3.5,hjust = 0.5,fontface="bold")+
  annotate(geom = "text", x = seq_len(nrow(x.text)), y = -3.5, label = x.text$receptor, size = 2.7, angle=90,hjust = 0)+
  annotate(geom = "text", x = seq_len(nrow(x.text)), y = -4, label = x.text$ligand, size = 2.7, angle=90,hjust = 1)+
  annotate(geom = "text", y = seq_len(nrow(y.text)), x = -6.5, label = y.text$sender, colour=y.text$color,size = 2.7,hjust = 1)+
  annotate(geom = "text", y = seq_len(nrow(y.text)), x = -6.25, label = y.text$symble, colour=y.text$color,size = 2.7,hjust = 0.5)+
  annotate(geom = "text", y = seq_len(nrow(y.text)), x = -6, label = y.text$receiver, colour=y.text$color,size = 2.7,hjust = 0)+
  coord_cartesian(ylim = c(0.5, nrow(y.text)+0.5),xlim=c(0.5,nrow(x.text)+0.5),expand = FALSE, clip = "off")+
  theme(plot.margin=unit(c(1.5,1,6,11),'lines'),axis.text = element_blank(),axis.title = element_blank())+
  scale_fill_gradient2(low='blue',high='red',mid='yellow',midpoint =(min+max)/2)
ggsave(paste0(root_dir,"wilcoxtest/",save.id,'_',cluster_column,'_mean_ScaledSpatialSignalingScore_of_positive_lig-rep_on_ctrl_dataset_',spatial_network_name,LRname,'_colclip0.05.png'),
       width = 7.5,height=5.6,units = 'in')

#-----------------------------plot hist of ScaledSpatialSignalingScore score---------------------
ScaledSpatialSignalingScore = readRDS(paste0(data_dir_ttest,save.id,'_all_ScaledSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
#ScaledSpatialSignalingScore_sub = ScaledSpatialSignalingScore[ScaledSpatialSignalingScore$p.adjust<=0.05,]
ScaledSpatialSignalingScore_sub = ScaledSpatialSignalingScore[abs(ScaledSpatialSignalingScore$mean_diff)>0.0,]
png(paste0(data_dir_ttest,'hist_mean_ctrl_ScaledSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.png'),height=600,width=700)
hist(ScaledSpatialSignalingScore$mean_ctrl,breaks=100)
dev.off()
png(paste0(data_dir_ttest,'hist_mean_ctrl_ScaledSpatialSignalingScore_padj0.05_absmeandiff0',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.png'),height=600,width=700)
hist(ScaledSpatialSignalingScore_sub$mean_ctrl,breaks=100)
dev.off()

score = readRDS(paste0(data_dir_ttest,save.id,'_DifferentialSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
score_sub = score[score$p.adjust<=0.05,]
score_sub = score_sub[abs(score_sub$mean_diff)>0.0,]
png(paste0(data_dir_ttest,'hist_mean_ctrl_SpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score$mean_ctrl,breaks=100)
dev.off()
png(paste0(data_dir_ttest,'hist_mean_ctrl_SpatialSignalingScore_padj0.05_absmeandiff0_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score_sub$mean_ctrl,breaks=100)
dev.off()

png(paste0(data_dir_ttest,'hist_mean_ctrl_SpatialSignalingScore_0_20_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.png'),height=600,width=700)
hist(score$mean_ctrl,breaks=10000,xlim=c(0,20))
dev.off()
#-----------------------------compare ScaledSpatialSignalingScore calculated by measured and imputed expression-----------------------
# need to run spatial LR cell cell interaction on SCT assay first
assay = 'SCT'
cluster_column = 'celltype'
ScaledSpatialSignalingScore_measured = readRDS(paste0(data_dir_ttest,save.id,'_all_ScaledSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
#SpatialSignalingScore_measured = readRDS(paste0(data_dir_ttest,save.id,'_all_SpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
png(paste0(root_dir,"measured_imputed/hist_ScaledSpatialSignalingScore_measured_all.png"),height=1000,width=1000)
hist(ScaledSpatialSignalingScore_measured$mean_all,breaks=100)
dev.off()
assay = 'SCTpred'
cluster_column = 'imputed.celltype'

ScaledSpatialSignalingScore_imputed = readRDS(paste0(data_dir_ttest,save.id,'_all_ScaledSpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,LRname,'.rds'))
#SpatialSignalingScore_imputed = readRDS(paste0(data_dir_ttest,save.id,'_all_SpatialSignalingScore_',cluster_column,'_',spatial_network_name,"_assay_",assay,'.rds'))
png(paste0(root_dir,"measured_imputed/hist_ScaledSpatialSignalingScore_imputed_all.png"),height=1000,width=1000)
hist(ScaledSpatialSignalingScore_imputed$mean_all,breaks=100)
dev.off()

lig_rec = unique(ScaledSpatialSignalingScore_measured$LR_comb)
max_LR_expr = data.frame(row.names = paste(lig_rec))
max_LR_expr_pred = data.frame(row.names = paste(lig_rec))
assay = 'SCTpred'
cluster_column = 'imputed.celltype'

for (dataset in data_name){# change dataset from 1 to length(data_name[dataset])11,15
  results_folder = paste0(data_dir,'/',dataset,'/')
  Mer = readRDS(paste0(results_folder,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name, "_assay_",assay,LRname,".rds"))
  spatial_all_scores<-Mer@graphs[[spatial_network_name]]$SpatialSignalingScore[[cluster_column]]
  # cast the lig_expr into a separate celltypes interaction
  LR_expr = spatial_all_scores[,c('LR_comb','LR_cell_comb','LR_expr')]
  colnames(LR_expr)[3] = 'Value'
  LR_expr = dcast(LR_expr,LR_comb~LR_cell_comb)
  rownames(LR_expr) = LR_expr$LR_comb
  LR_expr = LR_expr[lig_rec,]
  LR_expr = LR_expr[,-1]
  #max lig_expr across all interaction for each lig-rep
  max_LR_expr_pred[[dataset]] = apply(LR_expr,1,max)#[lig_rec]
}
assay = 'SCT'
cluster_column = 'celltype'

for (dataset in data_name){# change dataset from 1 to length(data_name[dataset])11,15
  results_folder = paste0(data_dir,'/',dataset,'/')
  Mer = readRDS(paste0(results_folder,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name, "_assay_",assay,LRname,".rds"))
  spatial_all_scores<-Mer@graphs[[spatial_network_name]]$SpatialSignalingScore[[cluster_column]]
  # cast the lig_expr into a separate celltypes interaction
  LR_expr = spatial_all_scores[,c('LR_comb','LR_cell_comb','LR_expr')]
  colnames(LR_expr)[3] = 'Value'
  LR_expr = dcast(LR_expr,LR_comb~LR_cell_comb)
  rownames(LR_expr) = LR_expr$LR_comb
  LR_expr = LR_expr[lig_rec,]
  LR_expr = LR_expr[,-1]
  #max lig_expr across all interaction for each lig-rep
  max_LR_expr[[dataset]] = apply(LR_expr,1,max)#[lig_rec]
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
ggsave(paste0(root_dir,'/measured_imputed/imputed-measured.png'),height=10,width=10)
cutoff = 0.05
max_LR_expr_all_select = max_LR_expr_all[max_LR_expr_all$imputed>cutoff & !is.na(max_LR_expr_all$measured)&max_LR_expr_all$measured>cutoff,]

#draw scatter plot
all_scores = NULL
for (dataset in data_name){
  
  results_folder = paste0(data_dir,'/',dataset,'/')
  print(dataset)
  if (!dir.exists(results_folder)){
    dir.create(results_folder)}
  
  LR_comb_select = max_LR_expr_all_select$LR[max_LR_expr_all_select$variable %in% dataset ]
  if (length(LR_comb_select)!=0){
    assay = 'SCTpred'
    cluster_column = "imputed.celltype"
    Mer = readRDS(paste0(results_folder,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name, "_assay_",assay,LRname,".rds"))
    spatial_all_scores<-Mer@graphs[[spatial_network_name]]$SpatialSignalingScore[[cluster_column]]
    spatial_all_scores_pred = spatial_all_scores[spatial_all_scores$LR_comb %in% LR_comb_select,c('LR_comb',"LR_cell_comb","ScaledSpatialSignalingScore")]
    assay = 'SCT'
    cluster_column = "celltype"
    Mer = readRDS(paste0(results_folder,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name, "_assay_",assay,LRname,".rds"))
    spatial_all_scores<-Mer@graphs[[spatial_network_name]]$SpatialSignalingScore[[cluster_column]]
    spatial_all_scores = spatial_all_scores[spatial_all_scores$LR_comb %in% LR_comb_select,c('LR_comb',"LR_cell_comb","ScaledSpatialSignalingScore")]
    colnames(spatial_all_scores)[3] = c("ScaledSpatialSignalingScore_measured")
    spatial_all_scores$LRCC = paste0(spatial_all_scores$LR_comb,"---",spatial_all_scores$LR_cell_comb)
    spatial_all_scores_pred$LRCC = paste0(spatial_all_scores_pred$LR_comb,"---",spatial_all_scores_pred$LR_cell_comb)
    lrcc.common = intersect(spatial_all_scores$LRCC,spatial_all_scores_pred$LRCC )
    spatial_all_scores = spatial_all_scores[spatial_all_scores$LRCC %in%lrcc.common,]
    spatial_all_scores_pred = spatial_all_scores_pred[spatial_all_scores_pred$LRCC %in%lrcc.common,]
    spatial_all_scores$ScaledSpatialSignalingScore_imputed = spatial_all_scores_pred$ScaledSpatialSignalingScore[match(spatial_all_scores_pred$LRCC,spatial_all_scores$LRCC)]
    spatial_all_scores$dataset = dataset
    #spatial_all_scores$dataset = substr(rename[dataset-7],1,17)
    all_scores = rbind(all_scores,spatial_all_scores)
  }
}
saveRDS(all_scores,paste0(root_dir,"measured_imputed/ScaledSpatialSignalingScore_measured_vs_imputed_common_LR_0.05.rds"))
all_scores<-readRDS(paste0(root_dir,"measured_imputed/ScaledSpatialSignalingScore_measured_vs_imputed_common_LR_0.05.rds"))

png(paste0(data_dir,"measured_imputed/hist_ScaledSpatialSignalingScore_measured_common_LRCC.png"),height=1000,width=1000)
hist(all_scores$ScaledSpatialSignalingScore_measured,breaks=100)
dev.off()
cutoff = 0.0015
all_scores_subset = all_scores[all_scores$ScaledSpatialSignalingScore_measured>cutoff & all_scores$ScaledSpatialSignalingScore_imputed>cutoff,]
ggplot(data = all_scores_subset,aes(x=log2(ScaledSpatialSignalingScore_imputed),
                                    y=log2(ScaledSpatialSignalingScore_measured)))+geom_point(aes(color=dataset))+
  geom_abline(slope=1,intercept = 0)+theme_bw()+
  #geom_smooth(method = "lm", se = FALSE)+
  theme(title=element_text(size=20),axis.title= element_text(size=20),legend.text= element_text(size=20),axis.text = element_text(size=15) )

ggsave(paste0(root_dir,"measured_imputed/log2_ScaledSpatialSignalingScore_measured_vs_imputed_color_data_cutoff_",cutoff,".png"),width = 15,height=7,units = 'in')

#print the correlation
cor(log2(all_scores_subset$ScaledSpatialSignalingScore_measured),log2(all_scores_subset$ScaledSpatialSignalingScore_imputed))
#-------------
all_scores = NULL
for (dataset in data_name){
  
  results_folder = paste0(data_dir,dataset,'/')
  if (!dir.exists(results_folder)){
    dir.create(results_folder)}
  
  LR_comb_select = lig_rec#max_LR_expr_all_select$LR[max_LR_expr_all_select$variable %in% data_name[dataset] ]
  if (length(LR_comb_select)!=0){
    assay = 'SCTpred'
    Mer = readRDS(paste0(results_folder,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name, "_assay_",assay,".rds"))
    spatial_all_scores<-Mer@graphs[[spatial_network_name]]$SpatialSignalingScore[[cluster_column]]
    spatial_all_scores_pred = spatial_all_scores[spatial_all_scores$LR_comb %in% LR_comb_select,c('LR_comb',"LR_cell_comb","SpatialSignalingScore")]
    assay = 'SCT'
    Mer = readRDS(paste0(results_folder,save.id,"_Seurat_object_SpatialSignalingScore",spatial_network_name, "_assay_",assay,".rds"))
    spatial_all_scores<-Mer@graphs[[spatial_network_name]]$SpatialSignalingScore[[cluster_column]]
    spatial_all_scores = spatial_all_scores[spatial_all_scores$LR_comb %in% LR_comb_select,c('LR_comb',"LR_cell_comb","SpatialSignalingScore")]
    colnames(spatial_all_scores)[3] = c("SpatialSignalingScore_measured")
    spatial_all_scores$SpatialSignalingScore_imputed = spatial_all_scores_pred$SpatialSignalingScore
    spatial_all_scores$old_name = data_name[dataset]
    spatial_all_scores$dataset = substr(rename[dataset-7],1,17)
    all_scores = rbind(all_scores,spatial_all_scores)
  }
}
saveRDS(all_scores,paste0(root_dir,"measured_imputed/SpatialSignalingScore_measured_vs_imputed_common_LR.rds"))
all_scores<-readRDS(paste0(root_dir,"measured_imputed/SpatialSignalingScore_measured_vs_imputed_common_LR.rds"))

cutoff = 0
all_scores_subset = all_scores[all_scores$SpatialSignalingScore_measured>cutoff & all_scores$SpatialSignalingScore_imputed>cutoff,]
ggplot(data = all_scores_subset,aes(x=log2(SpatialSignalingScore_imputed),
                                    y=log2(SpatialSignalingScore_measured)))+geom_point(aes(color=dataset))+
  geom_abline(slope=1,intercept = 0)+
  #geom_smooth(method = "lm", se = FALSE)+
  theme(title=element_text(size=20),axis.title= element_text(size=20),legend.text= element_text(size=20),axis.text = element_text(size=15) )

ggsave(paste0(root_dir,"measured_imputed/log2_SpatialSignalingScore_measured_vs_imputed_color_data_cutoff_",cutoff,".png"),width = 14,height=10,units = 'in')

#print the correlation
cor(all_scores_subset$SpatialSignalingScore_measured,all_scores_subset$SpatialSignalingScore_imputed)

