# function to visualize the differential spatial interaction scores using Dotplot
# input: differential spatial interaction scores from "FindDifferentialInteractionScore.R" function
#        some paremeters
# output: plot

ttestDotplot<-function(metric_score,
                       size="p.value", # representation of the dot size, "p.value" or "p.adjust"
                       diff="mean_diff_normalized",
                       color="mean_diff", # representation of the dot color,"mean_diff", or "normalized_mean_diff"
                       mean_lig = NULL, #mean_lig expression for sender cells
                       mean_rec = NULL, #mean_receptor expression for receiver cells
                       meanlig_thr = NULL, # threshold for mean_lig
                       meanrec_thr = NULL, # threshold for mean_rec
                       filtering = TRUE, # if do filtering or not
                       thr.pvalue = NULL, # threshold for p.value
                       thr.diff = NULL, #threshold for mean difference of normalized mean difference, depend on the color
                       thr.padjust = NULL, # threshold for p.adjust
                       orderby = 'p.value', # order the top significant differential interaction score by
                       top_num_per_pair = 1000, #choose the top pairs per celltype pais to visualize
                       cluster_on = "mean_diff", # clustering col or row by, follow size or color metircs
                       max_diff=NULL, # maximum of color scale
                       results_folder = NULL, 
                       cluster_column=NULL, # 
                       spatial_network_name=NULL,
                       assay=NULL,
                       selected_pairs=NULL, # shortlist ligand-receptor pairs
                       selected_clusters_pairs = NULL,#
                       sfari = NULL , #save name with safari or not
                       p.circle = NULL, # the green circle determined thresold of P.value or P.adjust
                       save.id=NULL, # method 
                       highlight = NULL, # list of ligand-receptor pairs text with red color highlight
                       thr.padjust.BH = NULL, # threshold for p.adjust.BH
                       top_num_all= NULL, #choose the top pairs for all interaction scores to visualize
                       clustering=c("both","col","row","none"), # choose if clustering col or row
                       cluster_order_row = NULL, # given the order of row
                       cluster_order_col = NULL, # given the order of col
                       saving_name = NULL, # saving name end with
                       metrics = NULL, # what the metrics use
                       w.adjust = 7, # adjust the width
                       h.adjust = 6,
                       fontsize = 5,
                       dotsize = 5.5){ # adjust the height 
  require(scales)
  # subset the interaction score for shortlist ligand-receptor pairs
  if (!is.null(selected_pairs))   metric_score = metric_score[metric_score$LR_comb %in% selected_pairs$LR_comb,]
  if (!is.null(selected_clusters_pairs))   metric_score = metric_score[metric_score$LR_cell_comb %in% selected_clusters_pairs$sender.receiver,]
  
  if (is.null(thr.padjust)) thr.padjust=1.1
  if (is.null(thr.padjust.BH)) thr.padjust.BH=1.1
  if (is.null(thr.pvalue)) thr.pvalue=1.1
  if (is.null(thr.diff)) thr.diff=-0.1
  if (filtering){#appying filtering
    selected = metric_score[metric_score$p.value<thr.pvalue&
                              abs(metric_score[[diff]])>thr.diff&
                              metric_score$p.adjust<thr.padjust&
                              metric_score$p.adjust.BH<thr.padjust.BH,]
  
  if (!is.null(meanlig_thr) & !is.null(mean_lig) )  {
    mean_lig = mean_lig[mean_lig$mean_all>meanlig_thr,]
    selected = selected[selected$LR_CC %in% mean_lig$LR_CC,]
  }
  if (!is.null(meanrec_thr) & !is.null(mean_rec) )  {
    mean_rec = mean_rec[mean_rec$mean_all>meanrec_thr,]
    selected = selected[selected$LR_CC %in% mean_rec$LR_CC,]
    
  }
  }
  if (is.null(orderby)|(orderby!='p.value'& orderby!='p.adjust'&orderby!='p.adjust.BH'&orderby!=color)){
    orderby='p.value'
    print("metrics order by p.value!")
  }
  selected$abs_mean_diff = abs(selected[[color]])
  if (orderby=='p.value'){
    setorder(selected,p.value)
  }else if (orderby=='p.adjust') {
    setorder(selected,p.adjust)
  }else if (orderby=='p.adjust.BH') {
    setorder(selected,p.adjust.BH)
  }else if (orderby==color)setorder(selected,-abs_mean_diff)
  
  if (!is.null(top_num_per_pair)){
    if (!is.integer(top_num_per_pair) |top_num_per_pair<=0) {
      print("Please enter a interger, set the top_num_per_pair as default: 3")
      top_num_per_pair = 3L
      }
    metric_score_temp = NULL
    for (celltype_pair in unique(selected$LR_cell_comb)){
      metric_score_select = selected[selected$LR_cell_comb %in% celltype_pair,]
      if (nrow(metric_score_select)>top_num_per_pair) metric_score_select = metric_score_select[1:top_num_per_pair,]
      metric_score_temp = rbind(metric_score_temp,metric_score_select)
    }
    selected = metric_score_temp
    rm(metric_score_temp)
  }
  if (!is.null(top_num_all)) {
    selected = selected[1:top_num_all,]
    thr.diff = min(selected$abs_mean_diff)-0.00000000001
  }
  #View(selected)
  #top_num_per_pair = min(top_num_per_pair,nrow(selected))
  print(paste0("There are top ", nrow(selected), " values to show"))
  #selected = selected[1:top_num_per_pair,]
  top_LR_ints = unique(selected$LR_comb)#[1:50]
  top_LR_cell_ints = unique(selected$LR_cell_comb)
  top_LR_cell_ints = sort(top_LR_cell_ints)
  selDT = as.data.table(metric_score[metric_score$LR_comb %in% top_LR_ints & 
                                                  metric_score$LR_cell_comb %in% top_LR_cell_ints,])
 
  #LR_location = as.character(selected_pairs$ligand.location)
  #names(LR_location) = as.character(selected_pairs$LR_comb)
  #selDT$LR_location = LR_location[selDT$LR_comb]
  #selDT$LR_comb_location = paste0(selDT$LR_comb,'--',selDT$LR_location)
  if (color == 'mean_diff'){
  saved_color = "meandiff"
  data.table::setorder(selDT, mean_diff)
  }else {
    saved_color = "NMD"
    data.table::setorder(selDT, mean_diff_normalized)
}
  
  dxy = density(selDT[[color]])
  #print(dxy)
  if (is.null(max_diff)) max_diff = min(abs(dxy$x[which(dxy$y<0.05)]))
  
  #print(max_diff)
  if (max_diff<thr.diff) max_diff = thr.diff*1.2
  selDT[[color]][selDT[[color]]>max_diff]=max_diff
  selDT[[color]][selDT[[color]]<(-1)*max_diff]=-1*max_diff

  #selDT_d = data.table::dcast.data.table(selDT, LR_cell_comb ~LR_comb_location, value.var = cluster_on, fill = 0)
  selDT_d = data.table::dcast.data.table(selDT, LR_cell_comb ~LR_comb, value.var = cluster_on, fill = 0)
  
  rownames = as.character(selDT_d[[1]])
  selDT_m = methods::as(as.matrix(selDT_d[, -1]), "Matrix")
  
  rownames(selDT_m) = rownames  
  sd_rows = apply(selDT_m, 1, sd)
  sd_rows_zero = names(sd_rows[sd_rows == 0])
  if (length(sd_rows_zero) > 0) selDT_m = selDT_m[!rownames(selDT_m) %in% sd_rows_zero,
                                                  ]
  sd_cols = apply(selDT_m, 2, sd)
  sd_cols_zero = names(sd_cols[sd_cols == 0])
  if (length(sd_cols_zero) > 0) selDT_m = selDT_m[, !colnames(selDT_m) %in% sd_cols_zero]
  if (length(clustering)>1) clustering = clustering[1]
  clus_names = rownames(selDT_m)
  if(clustering=="no") {
    max_col = apply(as.matrix(selDT_m),2,max)
    min_col = apply(as.matrix(selDT_m),2,min)
    
    value_col = max_col+min_col
    order = sort(value_col,index.return=T)
    cluster_order_col = colnames(as.matrix(selDT_m))[order$ix]
  }
  if (clustering=="both"|clustering=="row"){
  corclus_cells_dist = stats::as.dist(1 - cor(x = t(as.matrix(selDT_m)),method = "pearson"))
  hclusters_cells = stats::hclust(d = corclus_cells_dist,method = "ward.D")
  names(clus_names) = 1:length(clus_names)
  clus_sort_names_1 = clus_names[hclusters_cells$order]
  }else if (is.null(cluster_order_row)) {clus_sort_names_1 = clus_names
  }else clus_sort_names_1 = cluster_order_row[cluster_order_row %in% clus_names]
  
  y.text <- transpose(as.data.frame(strsplit(clus_sort_names_1, split = "--")))
  colnames(y.text ) = c('sender', 'receiver')
  #y.text$symble = "-"
  selDT[, `:=`(LR_cell_comb, factor(LR_cell_comb, clus_sort_names_1))]
  
  clus_names = colnames(selDT_m)
  if (clustering=="both"|clustering=="col"){
  corclus_genes_dist = stats::as.dist(1 -cor(x = as.matrix(selDT_m), method = "pearson"))
  hclusters_genes = stats::hclust(d = corclus_genes_dist, method = "ward.D")
  names(clus_names) = 1:length(clus_names)
  clus_sort_names = clus_names[hclusters_genes$order]
}else if (is.null(cluster_order_col)) {clus_sort_names = clus_names
}else clus_sort_names = cluster_order_col[cluster_order_col %in% clus_names]
  

  x.text <- transpose(as.data.frame(strsplit(clus_sort_names, split = "--")))
  colnames(x.text) = c('ligand', 'receptor')#,'location')
  x.text$ligand.receptor = paste0(x.text$ligand,'--',x.text$receptor)
  x.text$color.ligand = 'black'
  x.text$color.receptor = 'black'
  if (!is.null(highlight)){
  x.text$color.ligand[x.text$ligand %in% highlight] = 'red'
  x.text$color.receptor[x.text$receptor %in% highlight] = 'red'
  }
  
  selDT[, `:=`(LR_comb, factor(LR_comb, clus_sort_names))]#_location
  
  selDT_circle = selDT[selDT[[size]]<=p.circle & abs(selDT[[diff]])>thr.diff ,]
  #write.csv(clus_sort_names,paste0('/home/ubuntu/ligand-receptor/',folder,'/ttest/lig_rep_top250_specificity.txt'))
  max = max(selDT[[color]])
  min = min(selDT[[color]])
  #max = min(abs(max(selDT[[color]])),abs(min(selDT[[color]])))
  #min = -max
  if(cluster_on == "mean_diff") {color_label = "Mean difference"
  }else color_label = "Differential S3\n(normalized)"
 
  pl = ggplot()+geom_point(data = selDT, aes_string(x = "LR_comb",y = "LR_cell_comb", size = size, color = color))+
    theme_classic()+
    scale_fill_gradientn(colours = c("darkblue", "blue", "white", "red", "darkred"),values=rescale(c(min,0,max)),
                         limits=c(min,max))+scale_size_continuous(range = c(5, 0.5),breaks=c(0.01,0.05,0.1,0.2,0.5,0.99)) +
    scale_color_gradientn(colours = c("darkblue", "blue", "white", "red", "darkred"),values=rescale(c(min,0,max)),
                          limits=c(min,max))+labs(x = "celltype-celltype", y = "ligand-receptor")+
    geom_point(data = selDT_circle, aes_string(x = "LR_comb",y = "LR_cell_comb"),size = dotsize,shape=1,color='green', stroke = 1.5)+
    #theme(axis.text.y = element_text(),axis.ticks.y = element_line())+
    #theme(axis.text.x = element_text(angle = 90,vjust =0.5, hjust = 1), axis.ticks.x = element_line())+
    annotate(geom = "text", x=c(0), y = -4., label = c('receptor'), size = fontsize*1.2, angle=90,hjust = 0,fontface="bold")+
    annotate(geom = "text", x=c(0), y = -4.6, label = c('ligand'), size = fontsize*1.2, angle=90,hjust = 1,fontface="bold")+
    #annotate(geom = "text", x=c(0), y = -9.1, label = c('location'), size = fontsize*1.2, angle=90,hjust = 1,fontface="bold")+
    annotate(geom = "text", y =c(nrow(y.text)+1), x = -7.5, label = c('sender'), size = fontsize*1.2,hjust = 1,fontface="bold")+
    annotate(geom = "text", y = c(nrow(y.text)+1), x = -7.0, label = c('receiver'), size = fontsize*1.2,hjust = 0,fontface="bold")+
    annotate(geom = "text", y = c(nrow(y.text)+1), x = -7.25, label = c('-'), size = fontsize*1.2,hjust = 0.5,fontface="bold")+
    
    annotate(geom = "text", x = seq_len(nrow(x.text)), y = -4, label = x.text$receptor, size = fontsize,colour = x.text$color.receptor, angle=90,hjust = 0)+
    annotate(geom = "text", x = seq_len(nrow(x.text)), y = -4.6, label = x.text$ligand, size = fontsize,colour = x.text$color.ligand, angle=90,hjust = 1)+
    #annotate(geom = "text", x = seq_len(nrow(x.text)), y = -9.1, label = x.text$location, size = fontsize, angle=90,hjust = 1)+
    annotate(geom = "text", y = seq_len(nrow(y.text)), x = -7.5, label = y.text$sender, size = fontsize,hjust = 1)+
    annotate(geom = "text", y = seq_len(nrow(y.text)), x = -7.0, label = y.text$receiver, size = fontsize,hjust = 0)+
    annotate(geom = "text", y = seq_len(nrow(y.text)), x = -7.25, label = '-', size = fontsize,hjust = 0.5)+
    
    coord_cartesian(ylim = c(0.5, nrow(y.text)+0.5),xlim=c(0.5,nrow(x.text)+0.5),expand = FALSE, clip = "off")+
    theme(plot.margin=unit(c(3,1,15,19),'lines'),axis.text = element_blank(),axis.title = element_blank())+
    labs(colour = color_label)+
    theme(legend.text = element_text(size=18) ,legend.title = element_text(size=20), legend.box.spacing = unit(30, "pt"))
  
  thr.diff = round(thr.diff, 4)
  if (diff == "mean_diff_normalized"){
    diff2 = "NMD"
  }


  if(!is.null(results_folder)) {
    if (orderby == 'p.value'){
    ggsave(paste0(results_folder,save.id,sfari ,'_',cluster_column,'_top',top_num_all,'_p.value',thr.pvalue,
                  '_abs',diff2, thr.diff,'_',spatial_network_name,'_',assay,saving_name,'.png'),
           width=min(length(top_LR_ints)/4+w.adjust,100),height=min(length(top_LR_cell_ints)/4+h.adjust,49),units = 'in',limitsize = FALSE, dpi = 600)
    }else if (orderby == 'p.adjust'|orderby == 'mean_diff_normalized'){
      ggsave(paste0(results_folder,save.id,sfari ,'_',cluster_column,'_top',top_num_all,'_p.adj',thr.padjust,
                    '_abs',diff2, thr.diff,'_',spatial_network_name,'_',assay,saving_name,'.png'),
             width=min(length(top_LR_ints)/4+w.adjust,100),height=min(length(top_LR_cell_ints)/4+h.adjust,49),units = 'in',limitsize = FALSE, dpi = 600)
    }else if (orderby == 'p.adjust.BH'){
      ggsave(paste0(results_folder,save.id,sfari ,'_',cluster_column,'_top',top_num_all,'_p.adjBH',thr.padjust.BH,
                    '_abs',diff2, thr.diff,'_',spatial_network_name,'_',assay,saving_name,'.png'),
             width=min(length(top_LR_ints)/4+w.adjust,100),height=min(length(top_LR_cell_ints)/4+h.adjust,49),units = 'in',limitsize = FALSE, dpi = 600)
    }
    #print(min(length(top_LR_ints)/4+w.adjust,100))
    print(paste0("already save the plot into ", results_folder))
    print(paste0(save.id,sfari ,'_',cluster_column,'_top',top_num_all,'_p.adjBH',thr.padjust.BH,
           '_abs',diff,thr.diff,'_',spatial_network_name,'_',assay,saving_name,'.png'))
  }
  x.text
}