#Community PD measures
SpatialPhyloDiv <- function(rangedf, phy, speciesgrid){
  require('raster')
  require('phytools')
  source("Scripts/NTI.p.modified.R")
  rangedf <- filter(rangedf, not_in_Leache_et_al_2016 == "")

  r <- readRDS("Outputs/blank_raster.RDS")
  
  speciesgrid <- subset_speciesgrid(subset = rangedf$index ,speciesgrid = speciesgrid)
  
  grid_communities <- lapply(speciesgrid, function(x){
    rangedf$tree_name[match(unlist(x), rangedf$index)]
  })
  
  #what are the unique sceloporus communities?
  unique_communities <- unique(grid_communities)
  # remove the communities with less than 2 species
  unique_communities <- unique_communities[sapply(unique_communities, 
                                                  FUN = function(x){length(x)>1})]
  
  community_data <- data.frame(species = paste0(unique_communities))
  
  #Gernerate phylogenetic distance matrix
  phydist <- cophenetic(phy)
  
  # generate matrix of communities for the iCAMP NTI analysis
  community_occurrence_matrix <- sapply(unique_communities, function(x){
    rangedf$tree_name %in% unlist(x)
  }) * 1 
  rownames(community_occurrence_matrix) <- rangedf$tree_name
  
  nti.community <- NTI.p.modified(t(community_occurrence_matrix), phydist, nworker = 4, weighted = FALSE,
                                  output.MNTD = FALSE)
  
  community_data$NTI <- nti.community[,1]
  
  
  community_data$community_pd <- unlist(lapply(unique_communities, function(x){
    sp <- unlist(x)
    
    sp <- sp[which(sp %in% phy$tip.label)]
    
    phy.com <- keep.tip(phy,sp)
    
    sum(phy.com$edge.length)
  }))
  # 
  # community_data$community_age <- unlist(lapply(unique_communities, function(x){
  #   sp <- unlist(x)
  #   
  #   sp <- sp[which(sp %in% phy$tip.label)]
  #   
  #   phy.com <- keep.tip(phy,sp)
  #   
  #   max(nodeHeights(phy.com))
  # }
  # )
  # )
  
  grid_communities_pasted <- paste0(grid_communities)
  
  pd_raster <-r
  NTI_raster <- r
  # comm_age_raster <- r
  
  values(pd_raster) <- community_data$community_pd[
    match(grid_communities_pasted, community_data$species)]
  
  values(NTI_raster) <- community_data$NTI[
    match(grid_communities_pasted, community_data$species)]
  # values(comm_age_raster) <- community_data$community_age[
  #   match(grid_communities_pasted, community_data$species)]
  
  
  comm_raster <- stack(list(phyloDiversity = pd_raster,
                            NTI = NTI_raster#,
                            #communityAge = comm_age_raster
                            ))
  return(comm_raster)
}
