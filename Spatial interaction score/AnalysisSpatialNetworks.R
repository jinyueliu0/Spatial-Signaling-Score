AnalysisSpatialNetworks<- function(object,
                               cluster_column = NULL, 
                               selected_clusters = NULL,
                               assay = 'SCT',
                               slot = 'counts',
                               selected_pairs = NULL,
                               networks = 'spatial_network_2median') {
  #get the cell_metadata
  cell_metadata = object@meta.data
  #rownames(cell_metadata) = substr(rownames(cell_metadata),6,15)
  #total # of cells in each cell type
  nr_cells_all = table(cell_metadata[,c(cluster_column)])
  
  # the annotation of spatial network
  annot_network_directional = object@graphs[[networks]][["networkDT"]]
  
  annot_network_directional$to_cell_type = cell_metadata[as.character(annot_network_directional$to),cluster_column]
  annot_network_directional$from_cell_type = cell_metadata[as.character(annot_network_directional$from),cluster_column]
  annot_network_directional = as.data.table(annot_network_directional) #
  annot_network_directional$from_to = paste0(annot_network_directional$from,'--',annot_network_directional$to)
  annot_network_directional$from_to_celltype = paste0(annot_network_directional$from_cell_type,'--',annot_network_directional$to_cell_type)
  
  #unique of all clusters---------------------------------------------------------
  if (is.null(selected_clusters))  selected_clusters = unique(cell_metadata[[cluster_column]])

  #homotypic celltype pairs
  same_DT = data.table(V1 = selected_clusters, V2 = selected_clusters)
  #heterotypic celltype pairs one derection
  combn_DT = as.data.table(t(combn(selected_clusters, m = 2)))
  combn_DT = rbind(same_DT, combn_DT)
  
  #all celltype pairs-- two derection
  combn_two_direction = expand.grid(selected_clusters,selected_clusters)
  
  #function to proprocessing each celltype pair
  finalDT = NULL
  for (row in 1:nrow(combn_two_direction)) {
    #for (row in c(1:nrow(combn_two_direction))){                                
    # get the cell types in celltype pair
    cell_type_1 = as.character(combn_two_direction[row,"Var1"])
    cell_type_2 = as.character(combn_two_direction[row,"Var2"])
    # cell type direction
    cell_direction = paste0(cell_type_1, "--", cell_type_2)
    
    #subset the network for cell_direction_1
    subset_annot_network = annot_network_directional[from_to_celltype == cell_direction]
    #for cell_direction_2, from-cells are to cells in cell_direction_1
    #                  and to-cells are from-cells in cell_direction_1
    
    if (nrow(subset_annot_network) >1)  {
      # cells id of all interacted cells in this cellpair
      sender.cell = unique(subset_annot_network$from)
      receiver.cell = unique(subset_annot_network$to)
      #numbers of interacted cells in cell_type_1 and cell_type_2
      nr_interacted_cells = c(length(sender.cell),length(receiver.cell))
      names(nr_interacted_cells) = c(cell_type_1,cell_type_2)
      #numbers of all cells in cell_type_1 and cell_type_2
      nr_cells_selected = nr_cells_all[c(cell_type_1,cell_type_2)]
      comScore = data.frame(row.names = row)
      comScore$lig_cell_type = cell_type_1
      comScore$rec_cell_type = cell_type_2
      

      comScore$total_sender_nr = nr_cells_selected[cell_type_1]
      comScore$total_receiver_nr = nr_cells_selected[cell_type_2]
      comScore$interacted_sender_nr = nr_interacted_cells[cell_type_1]
      comScore$interacted_receiver_nr = nr_interacted_cells[cell_type_2]
      comScore$proportion = comScore$interacted_receiver_nr/comScore$total_receiver_nr
      
      finalDT = rbind(finalDT,comScore)
    }
  }
  

  finalDT$LR_cell_comb = paste0(finalDT$lig_cell_type,"--",finalDT$rec_cell_type)
  object@graphs[[networks]][['proportion']][[cluster_column]] = finalDT
  object@graphs[[networks]][["full_network"]][[cluster_column]] = annot_network_directional
  
  return(object)
  
}
