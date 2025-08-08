#run this script to make rasters that store 
#1 - sceloporus species richness
#2 - sceloporus karyotypic richness
#3 - sceloporus species richness - kt richness
#4 - sceloporus species richness (only species within the phylogeny)
#5 - sceloporus karyotypic richness (only species within the phylogeny)
#6 - sceloporus species richness - kt richness (only species within the phylogeny)
#4 - sceloporus community phylogenetic diversity
#5 - sceloporus community Nearest Taxon index
#6 - sceloporus community age
#7 - sceloporus community kt residuals for kt ~sp
#8 - sceloporus community kt residuals for kt~sp*NTI

make_spatialrasters<- function(rangedf, sizeclass = "kt_div"){
  #source("Scripts/subset_speciesgrid.R")
  
  speciesgrid <- readRDS("Outputs/species_grid.RDS")
  
  #### Set up Species grid for species subset ####r
  #speciesgrid <- subset_speciesgrid(rangedf$index, readRDS("Outputs/species_grid.RDS"))
  #speciesgrid.phy <- subset_speciesgrid(rangedf$index[which(rangedf$not_in_Leache_et_al_2016 == "")], 
                                        #readRDS("Outputs/species_grid.RDS"))
  
  
  #### Generate rasters of species and karyotype diversity ####
  
  #Set load in
  #r is a raster object used for tallying species and groups
  #0.5 degree resolution
  # it is created when the script"initial data setup.R" is run
  r <- readRDS("Outputs/blank_raster.RDS")
  
  
  divrasters <- function(speciesgrid, phylogenetic = FALSE){
    # Translate species counts to karyotype counts
    # x is a list of integers. 
    # each element corresponds to an instance of a sceloporus species in a grid square. 
    # each unique integer corresponds to a species
    
    karyotypegrid <-lapply(speciesgrid, function(x){
      rangedf$chromosome_group[match(unlist(x), rangedf$index)]
    })
    
    speciesgrid <-lapply(speciesgrid, function(x){
      rangedf$index[match(unlist(x), rangedf$index)]
    })
    
    
    ##=====##
    #Karyotype count values for pixels in raster
    kt_values <- sapply(karyotypegrid, function(x) length(unique(na.omit( x )))) #count the number of unique karyotypes in each grid square
    
    #species count values for pixels in raster
    sp_values <- sapply(speciesgrid, function(x) length(unique(na.omit( x ))))
    
    #NTI values for pixels in raster
    if(phylogenetic){
      #Measure NTI 
      source("Scripts/SpatialPhyloDiv.R")
      phymaps <- SpatialPhyloDiv(rangedf, 
                                 phy = readRDS("Outputs/SceloporusTree.rds"),
                                 speciesgrid = speciesgrid)
    }
    
    
    # Generate raster layers for sceloporus species and karyotype diversity
    #species diversity raster
    r_sp <- r #copy raster grid
    r_sp[] <- sp_values #value of each grid square corresponds to the # of species in that square
    
    sp_table <- table(sp_values) #check out how many squares have x number of species
    
    #karyotype diversity raster
    r_kt <- r
    r_kt[] <- kt_values
    
    kt_table <- table(kt_values)
    
    #difference between r_sp and r_kt
    r_diff <- r_sp - r_kt 
    
    excess_kt_sp <- r_diff/r_sp
    
    if(phylogenetic){
      return(stack(list(phy_sp = r_sp,
                        phy_kt = r_kt,
                        phy_diff = r_diff,
                        pd = phymaps$phyloDiversity,
                        NTI = phymaps$NTI#,
                        #age = phymaps$communityAge
      )))
    }
    else{
      return(stack(list(r_sp = r_sp,
                        r_kt = r_kt,
                        r_diff = r_diff)))    
    }
    
    
  }
  
  divR_naive <- divrasters(speciesgrid)
  
  #cut rangedf down to just the ones in the phylogeny
  rangedf <- filter(rangedf, not_in_Leache_et_al_2016  == "")
  divR_phy <- divrasters(speciesgrid, phylogenetic = TRUE)
  
  kt <- divR_phy$phy_kt@data@values
  sp <- divR_phy$phy_sp@data@values
  nti <- divR_phy$NTI@data@values
  #select just the cells that have communitites (2 species or more)
  x <- which(sp > 1)
  
  
  #model kt ~ sp
  simplecorr <- glm(kt[x] ~ sp[x])
  
  r_simplecorr <- r #copy raster grid
  r_simplecorr[sp > 1] <- simplecorr$residuals
  
  #model kt ~sp*nti
  NTIcorr <- glm(kt[x] ~ sp[x] * nti[x])
  r_NTIcorr <- r #copy raster grid
  r_NTIcorr[sp > 1] <- NTIcorr$residuals
  
  # save the rasters
  rStack <- stack(divR_naive, divR_phy,r_simplecorr,r_NTIcorr)
  names(rStack) <- c('species','karyotype','difference',
                     'species_phy','karyotype_phy','difference_phy',
                     'phylogenetic diversity',' nearest taxon index', #'community age',
                     'corr_resid_nonti','corr_resid_nti')
  
  saveRDS(rStack, paste0("Outputs/", sizeclass, "_rasters.rds"))
}
