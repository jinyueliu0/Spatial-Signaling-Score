# function to calculate spatial signaling score (S3) and scaled spatial signaling score (scaled S3)
# input: mFISH seurat object, with cell identities columns, assay, slots, networks, shortlist cell identity pairs and ligand-receptor pairs
# output: mFISH seurat object with spatial signaling score (S3) and scaled spatial signaling score(scaled S3)

CalculateSpatialSignalingScore <- function(object,
                                  cluster_column = NULL, 
                                  selected_cluster_pairs = NULL, # shortlist cell identity pairs
                                  normalization = TRUE,
                                  scale.factor = 3000,
                                  LARB_cutoff = 1,
                                  assay = 'SCT',
                                  slot = 'counts',
                                  selected_pairs = NULL, # shortlist ligand-receptor pairs
                                  networks = 'SN_touched',
                                  save.id = 2) {
  #--- get the cell_metadata ---
  cell_metadata = object@meta.data
  #total # of cells in each cell identity
  nr_cells_all = table(cell_metadata[,c(cluster_column)])

  #--- the annotation of spatial network ---
  annot_network_directional = object@graphs[[networks]][["networkDT"]]
  annot_network_directional$to_cell_identity = cell_metadata[as.character(annot_network_directional$to),cluster_column]
  annot_network_directional$from_cell_identity = cell_metadata[as.character(annot_network_directional$from),cluster_column]
  annot_network_directional = as.data.table(annot_network_directional) #
  annot_network_directional$from_to = paste0(annot_network_directional$from,'--',annot_network_directional$to)
  annot_network_directional$from_to_cell_identity = paste0(annot_network_directional$from_cell_identity,'--',annot_network_directional$to_cell_identity)

  #--- if shortlist cell identity pairs are not provided, generate all posible combinations---
  if (is.null(selected_cluster_pairs))  {
    selected_clusters = unique(cell_metadata[[cluster_column]])
     
    # all cell identity pairs-- two derection
    combn_two_direction = expand.grid(selected_clusters,selected_clusters)
    colnames(combn_two_direction) = c('sender','receiver')
    
  }else{
    combn_two_direction <- transpose(as.data.frame(strsplit(selected_cluster_pairs, split = "--")))
    colnames(combn_two_direction) = c('sender','receiver')
  }

  #--- retrieve expression values ---
  expr_select = GetAssayData(object = object, assay = assay, slot = slot)
  if (normalization){
    expr_select = expr_select/colSums(expr_select)*scale.factor
  }
  
  #--- check if ligand or receptor exists in object ---
  selected_pairs = selected_pairs[selected_pairs$ligand %in% rownames(expr_select),]
  selected_pairs = selected_pairs[selected_pairs$receptor %in% rownames(expr_select),]
  
  #--- Keep only the ligand-receptor pairs for which both ligand and receptor exist ---
  select_ligands = as.character(selected_pairs$ligand)
  select_receptors = as.character(selected_pairs$receptor)
  
  unique_ligands = unique(select_ligands)
  unique_receptors = unique(select_receptors)

  #--- Calculate Spatial Signaling Score ---
  finalDT = NULL
  for (row in 1:nrow(combn_two_direction)) {
    # get the sender and receiver cell identitys in cell identity pair
    cell_identity_1 = as.character(combn_two_direction[row,"sender"])
    cell_identity_2 = as.character(combn_two_direction[row,"receiver"])
    
    # cell identity direction
    cell_direction = paste0(cell_identity_1, "--", cell_identity_2)
    
    # subset the network for cell_direction
    subset_annot_network = annot_network_directional[from_to_cell_identity == cell_direction]
    
    if (nrow(subset_annot_network) >1)  {
      # cells id of all interacted cells in this cellpair
      sender.cell = unique(subset_annot_network$from)
      receiver.cell = unique(subset_annot_network$to)
      
      # subset the ligand expression for cell_identity_1 and receptor expression for cell_identity_2
      sender.expr = expr_select[select_ligands, as.character(sender.cell)]
      receiver.expr = expr_select[select_receptors,as.character(receiver.cell)]
      
      # number of interacted cells in cell_identity_1 and cell_identity_2
      nr_interacted_cells = c(length(sender.cell),length(receiver.cell))
      names(nr_interacted_cells) = c(cell_identity_1,cell_identity_2)
      
      # number of all cells in cell_identity_1 and cell_identity_2
      nr_cells_selected = nr_cells_all[c(cell_identity_1,cell_identity_2)]
      
      # create a data.frame to save the results
      comScore = data.frame(row.names = seq(1:length(select_ligands)))
      
      # LR_comb : ligand--receptor
      comScore$LR_comb = paste0(select_ligands,'--',select_receptors)
      
      # lig_cell_identity: sender cell_identity
      comScore$lig_cell_identity = cell_identity_1
      
      # ligand
      comScore$ligand = select_ligands
      
      # lig_expr: ligand expression in sender cells
      if (length(sender.cell)>1){
        comScore$lig_expr = rowMeans(sender.expr)
      }else comScore$lig_expr = sender.expr
      
      # rec_cell_identity: receiver cell_identity
      comScore$rec_cell_identity = cell_identity_2
      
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
      
      # edge weight in cell-cell contact graph
      LARB_expr = sender.expr*receiver.expr

      if (nrow(subset_annot_network)!=1){
        if (save.id ==1){
          # remove noise with small edge weight
          LARB_expr[which(LARB_expr<LARB_cutoff)] = 0
          # denominator: # of interacting reveiver cells
          S3 = rowSums(LARB_expr)/nr_interacted_cells[[cell_identity_2]]
        } else{ #save.id=2
          LARB_expr[which(LARB_expr<LARB_cutoff)] = 0
          # denominator: # of all reveiver cells
          S3 = rowSums(LARB_expr)/nr_cells_selected[[cell_identity_2]]
        }
        
      }
      comScore$S3 = S3
      comScore$lig_percent = rowSums(sender.expr > 0)/ncol(sender.expr)
      comScore$rec_percent = rowSums(receiver.expr > 0)/ncol(receiver.expr)
      
      # total number of interacting sender or receiver cells
      comScore$total_sender_nr = nr_cells_selected[cell_identity_1]
      comScore$total_receiver_nr = nr_cells_selected[cell_identity_2]
      comScore$interacted_sender_nr = nr_interacted_cells[cell_identity_1]
      comScore$interacted_receiver_nr = nr_interacted_cells[cell_identity_2]
      finalDT = rbind(finalDT,comScore)
    }
  }

  #--- scale S3 ---
  LR_comb_finalDT = replicate(nrow(selected_pairs),finalDT$LR_comb)
  LR_comb_selected_pairs = t(replicate(nrow(finalDT),selected_pairs$LR_comb))
  S3_finalDT = replicate(nrow(selected_pairs),finalDT$S3) * (LR_comb_finalDT == LR_comb_selected_pairs)
  S3_all = colSums(S3_finalDT)
  S3_all_matrix = t(replicate(nrow(finalDT),S3_all))
  S3_finalDT = S3_finalDT/S3_all_matrix
  S3_finalDT[is.na(S3_finalDT)] = 0
  finalDT$S3_all = rowSums(S3_all_matrix* (LR_comb_finalDT == LR_comb_selected_pairs))
  finalDT$ScaledSpatialSignalingScore = rowSums(S3_finalDT)

  finalDT$SpatialSignalingScore = finalDT$S3
  finalDT$LR_cell_comb = paste0(finalDT$lig_cell_identity,"--",finalDT$rec_cell_identity)
  object@graphs[[networks]][['SpatialSignalingScore']][[cluster_column]] = finalDT
  object@graphs[[networks]][["full_network"]][[cluster_column]] = annot_network_directional
  
  return(object)  
}
