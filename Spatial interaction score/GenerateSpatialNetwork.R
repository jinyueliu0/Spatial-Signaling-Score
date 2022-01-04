# create the spatial network(undirected) based on the physical distance cutoff
GenerateSpatialNetwork<- function(object,
                                  threshold=100,
                                  name = 'spatial_networks',
                                  full_network = FALSE) {
  #read the spatial location matrix from object
  spatial_locations = data.frame(row.names = seq(1,length(Idents(object))))
  spatial_locations$cell_ID = Idents(object)
  spatial_locations$sdimx = object$X
  spatial_locations$sdimy = object$Y
  spatial_locations_matrix = as.matrix(spatial_locations[, c("sdimx", "sdimy")])
  #calculate the physical distance
  distance = dist(spatial_locations_matrix, method = "euclidean", diag = FALSE, upper = full_network, p = 2)
  #change the distance date to data.frame format
  distance = DistToDataframe(distance)
  #interacted cells: the physical distance less than the threshold
  interacted_cell_ID = distance[distance$value<threshold,]
  # create the network annotation
  #cells id 
  interacted_cell_ID$from = spatial_locations$cell_ID[as.numeric(interacted_cell_ID$row)] 
  interacted_cell_ID$to = spatial_locations$cell_ID[as.numeric(interacted_cell_ID$col)]
  #cells location
  interacted_cell_ID$sdimx_begin = spatial_locations$sdimx[as.numeric(interacted_cell_ID$row)]
  interacted_cell_ID$sdimy_begin = spatial_locations$sdimy[as.numeric(interacted_cell_ID$row)]
  interacted_cell_ID$sdimx_end = spatial_locations$sdimx[as.numeric(interacted_cell_ID$col)]
  interacted_cell_ID$sdimy_end = spatial_locations$sdimy[as.numeric(interacted_cell_ID$col)]
  
  annot_network_temp = interacted_cell_ID
  annot_network_temp$from = interacted_cell_ID$to
  annot_network_temp$to = interacted_cell_ID$from
  annot_network_temp$sdimx_begin = interacted_cell_ID$sdimx_end
  annot_network_temp$sdimy_begin = interacted_cell_ID$sdimy_end
  annot_network_temp$sdimx_end = interacted_cell_ID$sdimx_begin
  annot_network_temp$sdimy_end = interacted_cell_ID$sdimy_begin
  interacted_cell_ID = rbind(interacted_cell_ID,annot_network_temp)
  
  
  colnames(interacted_cell_ID)[3] = 'distance'
  #save the threshold parameter
  parameters = list(maximum_distance = threshold)

  object@graphs[[name]] = list(name = name, method = 'physical_diatance', parameters = parameters, 
                               networkDT = interacted_cell_ID,threshold = threshold)
  
  return(object)
}