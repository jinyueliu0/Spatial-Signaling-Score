# function to calculate spatial interaction scores and specificity
# input: mFISH seurat object, with celltypes columns, assay, slots, networks
#        shortlist celltype pairs and ligand-receptor pairs
# output: mFISH seurat object with spatial interaction scores and specificity

CalculateSpatialSignalingScore<- function(object,
                               cluster_column = NULL, 
                               selected_cluster_pairs = NULL, # shortlist celltype pairs
                               normalization = TRUE,
                               scale.factor = 3000,
                               LARB_cutoff = 1,
                               assay = 'SCT',
                               slot = 'counts',
                               selected_pairs = NULL, # shortlist ligand-receptor pairs
                               networks = 'SN_touched',
                               save.id = 2) {
  #get the cell_metadata
  cell_metadata = object@meta.data
  #total # of cells in each cell type
  nr_cells_all = table(cell_metadata[,c(cluster_column)])

  # the annotation of spatial network
  annot_network_directional = object@graphs[[networks]][["networkDT"]]
  annot_network_directional$to_cell_type = cell_metadata[as.character(annot_network_directional$to),cluster_column]
  annot_network_directional$from_cell_type = cell_metadata[as.character(annot_network_directional$from),cluster_column]
  annot_network_directional = as.data.table(annot_network_directional) #
  annot_network_directional$from_to = paste0(annot_network_directional$from,'--',annot_network_directional$to)
  annot_network_directional$from_to_celltype = paste0(annot_network_directional$from_cell_type,'--',annot_network_directional$to_cell_type)

  #is not give the shortlist of celltype pairs, generate all posible combinations---------------------------------------
  if (is.null(selected_cluster_pairs))  {
    selected_clusters = unique(cell_metadata[[cluster_column]])
    #homotypic celltype pairs
    same_DT = data.table(V1 = selected_clusters, V2 = selected_clusters)
    #heterotypic celltype pairs one derection
    combn_DT = as.data.table(t(combn(selected_clusters, m = 2)))
    combn_DT = rbind(same_DT, combn_DT)
    
    #all celltype pairs-- two derection
    combn_two_direction = expand.grid(selected_clusters,selected_clusters)
    colnames(combn_two_direction) = c('sender','receiver')
  }else{
    combn_two_direction <- transpose(as.data.frame(strsplit(selected_cluster_pairs, split = "--")))
    colnames(combn_two_direction) = c('sender','receiver')
  }

  # get the expression 
  expr_select = GetAssayData(object = object, assay = assay, slot = slot)
  if (normalization){
    expr_select = expr_select/object@meta.data[[paste0("nCount_",assay)]]*scale.factor
  }
  colnames(expr_select) = colnames(object)#Idents(object)
  # check if ligand or receptor existing in the expression
  selected_pairs = selected_pairs[selected_pairs$ligand %in% rownames(expr_select),]
  selected_pairs = selected_pairs[selected_pairs$receptor %in% rownames(expr_select),]
  # only keep the ligand-receptor pairs for ligand and receptor existing in the expression
  select_ligands = as.character(selected_pairs$ligand)
  select_receptors = as.character(selected_pairs$receptor)
  # get the intersection and unique of lig-rep and genes in the expression
  unique_ligands = unique(select_ligands)
  unique_receptors = unique(select_receptors)
  #function to proprocessing each celltype pair
  finalDT = NULL
  # for loop for each celltype pairs
  for (row in 1:nrow(combn_two_direction)) {
    # get the sender and receiver celltypes in celltype pair
    cell_type_1 = as.character(combn_two_direction[row,"sender"])
    cell_type_2 = as.character(combn_two_direction[row,"receiver"])
    # cell type direction
    cell_direction = paste0(cell_type_1, "--", cell_type_2)
    
    #subset the network for cell_direction
    subset_annot_network = annot_network_directional[from_to_celltype == cell_direction]
    if (nrow(subset_annot_network) >1)  {
      # cells id of all interacted cells in this cellpair
      sender.cell = unique(subset_annot_network$from)
      receiver.cell = unique(subset_annot_network$to)
      # subset the ligand expression for cell_type_1 and receptor expression for cell_type_2
      sender.expr = expr_select[select_ligands, as.character(sender.cell)]
      receiver.expr = expr_select[select_receptors,as.character(receiver.cell)]
      #numbers of interacted cells in cell_type_1 and cell_type_2
      nr_interacted_cells = c(length(sender.cell),length(receiver.cell))
      names(nr_interacted_cells) = c(cell_type_1,cell_type_2)
      #numbers of all cells in cell_type_1 and cell_type_2
      nr_cells_selected = nr_cells_all[c(cell_type_1,cell_type_2)]
      
      #create a data.frame to save the results-------------
      comScore = data.frame(row.names = seq(1:length(select_ligands)))
      # LR_comb : ligand--receptor
      comScore$LR_comb = paste0(select_ligands,'--',select_receptors)
      # lig_cell_type: sender celltype
      comScore$lig_cell_type = cell_type_1
      # ligand
      comScore$ligand = select_ligands
      # lig_expr: ligand expression in sender cells
      if (length(sender.cell)>1){
        comScore$lig_expr = rowMeans(sender.expr)
      }else comScore$lig_expr = sender.expr
      # rec_cell_type: receiver celltype
      comScore$rec_cell_type = cell_type_2
      # receptor
      comScore$receptor = select_receptors
      # rec_expr: receptor expression in receiver cells
      if (length(receiver.cell)>1){
        comScore$rec_expr = rowMeans(receiver.expr)
      }else comScore$rec_expr = receiver.expr
      # LR_expr  =  lig_expr * rec_expr
      comScore$LR_expr = comScore$lig_expr * comScore$rec_expr
      
      # the product of the ligand expression for cell_1 and receptor expression for cell 2 for all edges: cell1->cell2
      sender.expr = as.matrix(expr_select[select_ligands,as.character(subset_annot_network$from)])
      receiver.expr = as.matrix(expr_select[select_receptors,as.character(subset_annot_network$to)])
      #edge weight in cell-cell contact graph
      LARB_expr = sender.expr*receiver.expr

      if (nrow(subset_annot_network)!=1){
        if (save.id ==1){
          # remove noise with small edge weight
          LARB_expr[which(LARB_expr<LARB_cutoff)] = 0
          # denominator: # of interacting reveiver cells
          LARB_expr = rowSums(LARB_expr)/nr_interacted_cells[[cell_type_2]]
        } else{ #save.id=2
          LARB_expr[which(LARB_expr<LARB_cutoff)] = 0
          # denominator: # of all reveiver cells
          LARB_expr = rowSums(LARB_expr)/nr_cells_selected[[cell_type_2]]
        }
        
      }
      #LARB_expr: ---------------------------------------------------
      comScore$LARB_expr = LARB_expr
      
      #for cell_type_1, get lig  percent---------------------------------------------------------
      comScore$lig_percent = rowSums(sender.expr > 0)/ncol(sender.expr)
      #for cell_type_2, get rep percent
      comScore$rec_percent = rowSums(receiver.expr > 0)/ncol(receiver.expr)
      # # of total or interacting sender or receiver cells
      comScore$total_sender_nr = nr_cells_selected[cell_type_1]
      comScore$total_receiver_nr = nr_cells_selected[cell_type_2]
      comScore$interacted_sender_nr = nr_interacted_cells[cell_type_1]
      comScore$interacted_receiver_nr = nr_interacted_cells[cell_type_2]
      finalDT = rbind(finalDT,comScore)
    }
  }

  spatial_all_scores = NULL
  #for each lig-rep pairs calculate the SpatialSignalingScore
  for(row in 1:nrow(selected_pairs)) {
  #subset the data for one lig-rep pair
  comScore = finalDT[finalDT$LR_comb==selected_pairs$LR_comb[row],]
  #sum all celltype->celltype combination LARB_expr
  LR_expr_all = sum(comScore$LARB_expr)
  comScore$LR_expr_all = LR_expr_all
  #cal SpatialSignalingScore LARB_expr/LR_expr_all
  
  if (LR_expr_all==0){
    comScore$ScaledSpatialSignalingScore = 0
  }else comScore$ScaledSpatialSignalingScore = comScore$LARB_expr/LR_expr_all
  
  comScore$SpatialSignalingScore = comScore$LARB_expr
  
  spatial_all_scores =  rbind(spatial_all_scores,comScore)
  }
  spatial_all_scores$LR_cell_comb = paste0(spatial_all_scores$lig_cell_type,"--",spatial_all_scores$rec_cell_type)
  object@graphs[[networks]][['SpatialSignalingScore']][[cluster_column]] = spatial_all_scores
  object@graphs[[networks]][["full_network"]][[cluster_column]] = annot_network_directional
  
  return(object)
  
}
