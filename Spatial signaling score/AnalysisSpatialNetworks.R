AnalysisSpatialNetworks<- function(object,
                               cluster_column = NULL, 
                               selected_clusters = NULL,
                               selected_pairs = NULL,
                               networks = 'spatial_network_2median') {
  cell_metadata = object@meta.data
  nr_cells_all = table(cell_metadata[,c(cluster_column)])
  
  #--- Retrieve annotations of spatial network ---
  annot_network_directional = object@graphs[[networks]][["networkDT"]]
  annot_network_directional$to_cell_identity = cell_metadata[as.character(annot_network_directional$to),cluster_column]
  annot_network_directional$from_cell_identity = cell_metadata[as.character(annot_network_directional$from),cluster_column]
  annot_network_directional = as.data.table(annot_network_directional) 
  annot_network_directional$from_to = paste0(annot_network_directional$from,'--',annot_network_directional$to)
  annot_network_directional$from_to_celltype = paste0(annot_network_directional$from_cell_identity,'--',annot_network_directional$to_cell_identity)
  
  if (is.null(selected_clusters))  selected_clusters = unique(cell_metadata[[cluster_column]])
  combn_two_direction = expand.grid(selected_clusters,selected_clusters)
  finalDT = NULL
  
  for (row in 1:nrow(combn_two_direction)) {                            
    #--- Retrieve cell types in celltype pairs ---
    cell_identity_1 = as.character(combn_two_direction[row,"Var1"])
    cell_identity_2 = as.character(combn_two_direction[row,"Var2"])
    
    #--- cell type direction ---
    cell_direction = paste0(cell_identity_1, "--", cell_identity_2)
    
    #--- subset the network for cell_direction_1 ---
    subset_annot_network = annot_network_directional[from_to_celltype == cell_direction]
    
    #--- for cell_direction_2, from-cells are to cells in cell_direction_1
    #                          and to-cells are from-cells in cell_direction_1
    
    if (nrow(subset_annot_network) >1) {
      #--- cells id of all interacted cells in this cell pair ---
      sender.cell = unique(subset_annot_network$from)
      receiver.cell = unique(subset_annot_network$to)
      
      #--- number of interacted cells in cell_identity_1 and cell_identity_2 ---
      nr_interacted_cells = c(length(sender.cell),length(receiver.cell))
      names(nr_interacted_cells) = c(cell_identity_1,cell_identity_2)
      
      #--- number of all cells in cell_identity_1 and cell_identity_2 ---
      nr_cells_selected = nr_cells_all[c(cell_identity_1,cell_identity_2)]
      comScore = data.frame(row.names = row)
      comScore$lig_cell_identity = cell_identity_1
      comScore$rec_cell_identity = cell_identity_2
      
      comScore$total_sender_nr = nr_cells_selected[cell_identity_1]
      comScore$total_receiver_nr = nr_cells_selected[cell_identity_2]
      comScore$interacted_sender_nr = nr_interacted_cells[cell_identity_1]
      comScore$interacted_receiver_nr = nr_interacted_cells[cell_identity_2]
      comScore$proportion = comScore$interacted_receiver_nr/comScore$total_receiver_nr
      
      finalDT = rbind(finalDT,comScore)
    }
  }
  
  finalDT$LR_cell_comb = paste0(finalDT$lig_cell_identity,"--",finalDT$rec_cell_identity)
  object@graphs[[networks]][['proportion']][[cluster_column]] = finalDT
  object@graphs[[networks]][["full_network"]][[cluster_column]] = annot_network_directional
  
  return(object)
}
