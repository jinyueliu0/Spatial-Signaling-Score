library(stringr)
library(ggplot2)
rm(list=ls())

## select dataset and the directory where you have saved the MerFISH data

lib = 'B4'
step4_option = read.table(paste0('/home/ubuntu/preprocessed_results/',lib,'/QC_step4_option_',lib,'.txt'),header = TRUE)
??taset_info =data.frame( dataset = as.character(step4_option[,1]), cell_number = numeric(length = nrow(step4_option)),spots_number= numeric(length = nrow(step4_option)))

for (dataset in 1:nrow(step4_option)){
data_name = as.character(step4_option[dataset,??)
data_dir = paste0('/home/ubuntu/spot_assignment/',lib,'/', data_name)
results_folder = paste0('/home/ubuntu/preprocessed_results/',lib,'/',data_name)

if (file.exists(results_folder)==FALSE){
  dir.create(results_folder)
}
#dataset of BIS (10 pixels/um)??nd iris9 (14 pixels/um)
low_cutoff = 17.5 # 0.5 peak value of all dataset
high_cutoff = 165.64 # 99.9% quantile of all datasets
strict_high_cutoff = 84.6 # 95% quantile of all datasets
if (str_detect(data_name,"BSI|B4")){#BSI
  ratio = 0.01
  dilation = 2??}else {
  #iris9
  ratio = 1/14*1/14
  dilation = 30
}

#load data
## gene expression DATA ## 
bo_exprs = read.table(file = paste0(data_dir,'/gcm_alltiles.csv'))
#        cell_1 cell_2 cell_3 ...
# gene_1
# gene_2
# gene_3
# ...

## cell locations
bo_locs?? read.table(file = paste0(data_dir,'/centres_bud_alltiles.csv'),sep = ",",header=TRUE)
#4 columnbs: Feild of View cell ID X Y

## prepare cell area 
bo_area = read.table(file = paste0(data_dir,'/cell_area_EDT_',dilation,'.csv'),sep = ",",header=TRUE)
bo_a??a = bo_area[order(bo_area$cell_ID),]
rownames(bo_area) = bo_area$cell_ID
cell_ID = sort(intersect(bo_area$cell_ID,bo_locs$Cell.Label))
bo_area = bo_area[as.character(cell_ID),]

## prepare nuclei area, 'nuclei_area.csv' 
bo_nuclei_area = read.table(file =??aste0(data_dir,'/nuclei_area.csv'),sep = ",",header=TRUE)
bo_nuclei_area = bo_nuclei_area[order(bo_nuclei_area$cell_ID),]
rownames(bo_nuclei_area) = bo_nuclei_area$cell_ID
cell_ID = sort(intersect(bo_nuclei_area$cell_ID,bo_locs$Cell.Label))
bo_nuclei_area?? bo_nuclei_area[as.character(cell_ID),]
#-----------------------------------------------------------------------------------------------------------

#get the blanks expression and remove the blanks from the br_exprs
blank_index = c()
for (gene_num in 1:l??gth(rownames(bo_exprs))){
  if (substr(rownames(bo_exprs)[gene_num],1,5)=='Blank'){
    blank_index = c(blank_index,gene_num)
  }
}

#delete blank and top region cell because of labelling problem
blank_exprs<-bo_exprs[blank_index,]
bo_exprs <- bo_exprs[bl??k_index*(-1),]
#delete the first column, dont need the field of view
rownames(bo_locs) = bo_locs$Cell.Label
bo_locs <- bo_locs[,-1]
bo_locs <- bo_locs[,-1]

#-------------------------------------------------------------------------------------------------??--------
#part 0: preprocessing
### pre-processing of merfish gene-celll matrix. Modifed from Zhang 2020 biorxiv. 
### jinyue on 141020, edit by linli

##1.remove cells too small and too big and cells with zero counts--------------------------------------??-------------------------
cell_ID = bo_nuclei_area$cell_area>low_cutoff/ratio & bo_nuclei_area$cell_area<high_cutoff/ratio & colSums(bo_exprs)>0

#cells area between strict_high_cutoff = 84.6 and high_cutoff = 165.64
large_cell_ID = bo_nuclei_area$cell_ar??>strict_high_cutoff/ratio & bo_nuclei_area$cell_area<high_cutoff/ratio & colSums(bo_exprs)>0
large_cell = colnames(bo_exprs[large_cell_ID])
saveRDS(large_cell, file = paste0(results_folder,"/cell ID with area larger 84.6um**2.rds"))
#bo_nuclei_area$cell_a??a[large_cell_ID]*ratio
#----------------------------gene expression of selected cells
mer = bo_exprs[,cell_ID] # saved the normalized expression with QC
mer.exprs=bo_exprs[,cell_ID] #save the raw expression with QC

#----------------------------blank expr??sion of selected cells
blank_exprs_select = blank_exprs[,cell_ID]

#----------------------------blank fraction of selected cells
blank_sum_expr = colSums(blank_exprs_select)
total_spots = colSums(mer)+blank_sum_expr
blank_fraction = blank_sum_expr/total_s??ts

#----------------------------cell location of selected cells
mer.loc = bo_locs[cell_ID,]

# ----------------------------cell area of selected cell
mer.area <- bo_area[cell_ID,]
mer.area$cell_area <- mer.area$cell_area*(ratio) # BSI 1020px equals 10.2u??
# iris9. 2000px equals 10.2um2

q = max(table(colSums(mer))) %/% 100 * 100 + 100 ## Adjust value depending on plot area. Keep consistent between all plots
png(paste0(results_folder,"/1.step1:hist of total counts per cell.png"),height=2000,width=2000, res??00)
hist(colSums(mer), breaks =100, ylim=c(0,q), main = data_name, xlab = "total counts per cell") ## SAVE PLOT 1
dev.off()

##2 Normalize MERFISH data by cell area * 71 = median area across all datasets(for now) -----------------------------------------
??r = mer/rep(mer.area$cell_area ,each = nrow(mer))* 71
png(paste0(results_folder,"/2.step2:hist of total area-normalized counts per cell.png"),height=2000,width=2000, res=300)
hist(colSums(mer), breaks =100, ylim=c(0,q),main = data_name, xlab = "total area??ormalized counts per cell") ## SAVE PLOT 2
dev.off()



##3 remove cells with blank fraction > 0.1-----------------------------------------------------------------------------------------
cell_ID_2 = blank_fraction<=0.1
#hist(blank_fraction,breaks = 100)
??r <- mer[, cell_ID_2]
mer.exprs<-mer.exprs[,cell_ID_2]
mer.area <- mer.area[cell_ID_2,]
mer.loc <- mer.loc[cell_ID_2,]
png(paste0(results_folder,"/3.step3:hist of total area-normalized counts per cell, blankfrac > 0.1.png"),height=2000,width=2000, res=300??hist(colSums(mer), breaks = 100, ylim=c(0,q),  main = data_name, xlab = "total area-normalized counts per cell, blankfrac > 0.1") ## SAVE PLOT 3
dev.off()

#4 OPTIONAL: run only when total count distribution contains two peaks. Remove first peak----------??--------------------------
df <- density(colSums(mer))
png(paste0(results_folder,"/4.step4:density of total area-normalized counts per cell, blankfrac > 0.1.png"),height=2000,width=2000, res=300)
plot(df) ## SAVE PLOT 4
dev.off()
DensityY <- df$y
DensityX??- df$x
MinYDensity<- max(DensityY[DensityX > 1 & DensityX <20]) # Adjust DensityX depending on where first peak is
density <- DensityX[which(DensityY == MinYDensity)]

color = dimnames(rownames(mer.loc))
color[colSums(mer)<=density] = 'red'
color[colSums(??r)>density] = 'blue'
# plot(df)
# density
# ggplot(mer.loc,aes(x=X,y=Y))+geom_point(colour= color,size=0.1)
# ggplot(mer.loc[colSums(mer)<=density,],aes(x=X,y=Y))+geom_point(colour= 'red',size=0.1)
#--------------------------------------------------------??--------
#if one peak and skip from here
if (step4_option[dataset,2]==1){
png(paste0(results_folder,"/5.1.step4:dicarded cell in step4.png"),height=2000,width=2000, res=300) #8. 
d<-ggplot(mer.loc,aes(x=X,y=Y))+geom_point(colour= color,size=0.1)
print(d)
??v.off()

cell_ID_3 = colSums(mer)>density
mer <- mer[ ,cell_ID_3]
mer.exprs<-mer.exprs[,cell_ID_3]
mer.area <- mer.area[cell_ID_3,]
mer.loc <- mer.loc[cell_ID_3,]

png(paste0(results_folder,"/5.2.step4:hist of total area-normalized counts per cell, blankf??c > 0.1, QC'ed.png"),height=2000,width=2000, res=300)
hist(colSums(mer), breaks = 100, ylim=c(0,q),  main = data_name, xlab = "total area-normalized counts per cell, blankfrac > 0.1, QC'ed") ## SAVE PLOT 5
dev.off()
}else if(step4_option[dataset,2]==0){
#??art here if skip above command
png(paste0(results_folder,"/5.skip step4 for this dataset:one peak, not discard red cell.png"),height=2000,width=2000, res=300)
d<-ggplot(mer.loc,aes(x=X,y=Y))+geom_point(colour= color,size=0.1)
print(d)
dev.off()
}

##5 Nor??lize mean total area-normalized count per cell to 250-----------------------------------------------------------------------
mer <- mer/(mean(colSums(mer))/250)
assign(paste0('mer',dataset),mer)
png(paste0(results_folder,"/6.step5:hist of QC'ed mean total??rea-normalized counts per cell.png"),height=2000,width=2000, res=300)
hist(colSums(mer), breaks = 100,ylim=c(0,q),  main = data_name, xlab = "QC'ed total area-normalized counts per cell") ## SAVE PLOT 7
dev.off()

assign(paste0('mer',dataset),mer)
assign(??ste0('mer.exprs',dataset),mer.exprs)
assign(paste0('mer.loc',dataset),mer.loc)
assign(paste0('mer.area',dataset),mer.area)
}

##6 remove cells whose total count is <2nd and >98th percentile------------------------------------------------------------------??---------
TANC_per_cell = colSums(mer1)
for (dataset in 2:length(step4_option[,1])){
  TANC_per_cell = c(TANC_per_cell,colSums(get(paste0('mer',dataset))))
}
percentile_2nd = quantile(TANC_per_cell, p = 0.02)
percentile_98th = quantile(TANC_per_cell, p = ??98)

for (dataset in 1:length(step4_option[,1])){
data_name = as.character(step4_option[dataset,1])
results_folder = paste0('/home/ubuntu/preprocessed_results/',lib,'/',data_name)
mer <- get(paste0('mer',dataset))
mer.area <- get(paste0('mer.area',dataset??
mer.exprs <- get(paste0('mer.exprs',dataset))
mer.loc <- get(paste0('mer.loc',dataset))

cell_ID_4 = colSums(mer) > percentile_2nd & colSums(mer) < percentile_98th
color = dimnames(rownames(mer.loc))
color[colSums(mer) <= percentile_2nd | colSums(mer) >=??ercentile_98th] = 'red'
color[cell_ID_4] = 'blue'

png(paste0(results_folder,"/7.step6: visialization, red is dicarded cell.png"),height=2000,width=2000, res=300)
d<-ggplot(mer.loc,aes(x=X,y=Y))+geom_point(colour= color,size=0.1)
print(d)
dev.off()

png(p??te0(results_folder,"/8.step6: dicarded cell in step5.png"),height=2000,width=2000, res=300)
d<-ggplot(mer.loc[colSums(mer) <= percentile_2nd | colSums(mer) >= percentile_98th,],aes(x=X,y=Y))+geom_point(colour= 'red',size=0.1)
print(d)
dev.off()

mer <- me??,cell_ID_4]
mer.exprs<-mer.exprs[,cell_ID_4]
mer.area <- mer.area[cell_ID_4,]
mer.loc <- mer.loc[cell_ID_4,]

png(paste0(results_folder,"/9.step6: hist of final QC'ed total area-normalized counts per cell.png"),height=2000,width=2000, res=300)
hist(colSum??mer), breaks = 100, ylim=c(0,q), main = data_name, xlab = "final QC'ed total area-normalized counts per cell") ## SAVE PLOT 6
dev.off()

assign(paste0('mer',dataset),mer)
assign(paste0('mer.exprs',dataset),mer.exprs)
assign(paste0('mer.loc',dataset),mer.l??)
assign(paste0('mer.area',dataset),mer.area)

saveRDS(mer.exprs, file = paste0(results_folder,"/preprocessed_gcm.rds"))
saveRDS(mer.area, file =  paste0(results_folder,"/preprocessed_cell_area.rds"))
saveRDS(mer.loc, file =  paste0(results_folder,"/prepr??essed_cell_location.rds"))
dataset_info[dataset,2] = ncol(mer.exprs)
dataset_info[dataset,3] = sum(mer.exprs)
}

write.table(dataset_info,paste0('/home/ubuntu/preprocessed_results/',lib,'/Data_info_after_QC.txt'),sep="\t",row.names = FALSE)

TANRC_per_cel??= colSums(mer1)
for (dataset in 2:length(step4_option[,1])){
  TANRC_per_cell = c(TANRC_per_cell,colSums(get(paste0('mer',dataset))))
}
png(paste0('/home/ubuntu/preprocessed_results/',lib,'/total_area_normalized_RNA_counts_for_each_cell_in_',lib,'after_QC??ng'),height=2000,width=2000, res=300)
hist(TANRC_per_cell,breaks=100,xlab='total area normalized RNA counts for each cell after QC',main=lib)
dev.off()

##Normalize total RNA counts for each cell to median total RNA count of all cells across all datasets ??r that library-------
TRC_per_cell = colSums(mer.exprs1)
for (dataset in 2:length(step4_option[,1])){
TRC_per_cell = c(TRC_per_cell,colSums(get(paste0('mer.exprs',dataset))))
}

median_TRC_per_cell = median(TRC_per_cell)
png(paste0('/home/ubuntu/preproces??d_results/',lib,'/total_RNA_counts_for_each_cell in ',lib,'_after_QC.png'),height=2000,width=2000, res=300)
hist(TRC_per_cell,breaks=100,xlab='total RNA counts for each cell after QC',main=lib)
dev.off()

# lib = 'B3'
# step4_option = read.table(paste0('/??me/ubuntu/preprocessed_results/',lib,'/QC_step4_option_',lib,'.txt'),header = TRUE)
# 
# for (dataset in 1:length(step4_option[,1])){
#   data_name = as.character(step4_option[dataset,1])
#   results_folder = paste0('/home/ubuntu/preprocessed_results/',li??'/',data_name)
# mer.exprs<-readRDS(file = paste0(results_folder,"/preprocessed_gcm.rds"))
# assign(paste0('mer.exprs',dataset),mer.exprs)
# }
# TRC_per_cell = colSums(mer.exprs1)
# for (dataset in 2:length(step4_option[,1])){
#   TRC_per_cell = c(TRC_per??ell,colSums(get(paste0('mer.exprs',dataset))))
# }
# 
# median_TRC_per_cell = median(TRC_per_cell)


for (dataset in 1:length(step4_option[,1])){
data_name = as.character(step4_option[dataset,1])
results_folder = paste0('/home/ubuntu/preprocessed_results/??lib,'/',data_name)
# mer.loc <- get(paste0('mer.loc',dataset))
# mer.area <- get(paste0('mer.area',dataset))
# mer.exprs <- get(paste0('mer.exprs',dataset))
mer.exprs<-readRDS(file = paste0(results_folder,"/preprocessed_gcm.rds"))
#hist(colSums(mer.exprs)??reaks=100)
mer.exprs <- mer.exprs/rep(colSums(mer.exprs),each= nrow(mer.exprs))*median_TRC_per_cell
#hist(colSums(mer.exprs),breaks=100)
saveRDS(mer.exprs, file = paste0(results_folder,"/Normalized_preprocessed_gcm.rds"))

# assign(paste0('mer',dataset),m??)
# assign(paste0('mer.exprs',dataset),mer.exprs)
# assign(paste0('mer.loc',dataset),mer.loc)
# assign(paste0('mer.area',dataset),mer.area)
}

for (gene in rownames(mer)){
gene_expr = mer.exprs1[gene,]
for (dataset in 2:length(step4_option[,1])){
  gene_e??r = c(gene_expr,get(paste0('mer.exprs',dataset))[gene,])
}
results_folder2 = paste0('/home/ubuntu/preprocessed_results/',lib,'/distribution of gene expression')
if (file.exists(results_folder2)==FALSE){
  dir.create(results_folder2)
}
hist.data = hist( as??umeric(gene_expr),breaks=100, plot=F)
hist.data$counts = log10(hist.data$counts+1)

png(paste0(results_folder2,"/10.Normalized RNA counts distribution for gene ",gene,".png"),height=2000,width=2000, res=300)
plot(hist.data, ylab='log10(Frequency+1)', xlab??Normaized RNA Count',main=paste0(gene," on lib ", lib))
dev.off()
}

#part II, remove cells of which mj(total counts of genes per cell)<=10------------------------------------------------------
thresh.mj = 10
results_folder = paste0('/home/ubuntu/gcm_to_v??ul/',lib)
if (!dir.exists(results_folder)){
  dir.create(results_folder)
}
for (dataset in 1:length(step4_option[,1])){
  data_name = as.character(step4_option[dataset,1])
  results_folder = paste0('/home/ubuntu/preprocessed_results/',lib,'/',data_name)
 ??er.exprs <- readRDS(file = paste0(results_folder,"/preprocessed_gcm.rds"))
  mer.loc <- readRDS(file = paste0(results_folder,"/preprocessed_cell_location.rds"))
  cells.select = colSums(mer.exprs)>thresh.mj
  width  = max(mer.loc$X)/1000
  height = max(me??loc$Y)/1000
  
  #ggplot(mer.loc, aes(x=X, y=Y))+ geom_point( colour="white",size=0.2) + geom_point(data=mer.loc[!cells.select, ], aes(x=X, y=Y), colour="red", size=0.2) + DarkTheme()
  #ggsave(last_plot(), file=paste0(results_folder,"/10.partII: visializ??ion, red is dicarded cell.png"), width = width, height = height, units = "cm", type = "cairo")
  
  #hist(colSums(mer.exprs),breaks=100)
  mer.exprs <- mer.exprs[,cells.select]
  mer.loc <- mer.loc[cells.select,]
  #hist(colSums(mer.exprs),breaks=100)
  r??ults_folder = paste0('/home/ubuntu/gcm_to_vipul/',lib,'/',data_name)
  if (!dir.exists(results_folder)){
    dir.create(results_folder)
  }
  #saveRDS(mer.exprs, file = paste0(results_folder,"/filtered_preprocessed_gcm.rds"))
  #saveRDS(mer.loc, file = pa??e0(results_folder,"/filtered_preprocessed_cell_location.rds"))
  write.csv(mer.exprs, file = paste0(results_folder,"/filtered_preprocessed_gcm.csv"))
  write.csv(mer.loc, file = paste0(results_folder,"/filtered_preprocessed_cell_location.csv"))
}
