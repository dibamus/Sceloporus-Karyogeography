#this code generates a raster stack of karyotype richness rasters
#the first raster is the observed karyotype richness data
#rasters 1:1000 are karyotype richness data based on modeled karyotype values
rangedf <- readRDS("Outputs/Sceloporus_data_frame.RDS")

speciesgrid <- readRDS("Outputs/species_grid.RDS")

#### Karyotype Matrix Construction ####
#Make a big matrix of observed and modeled karyotype groups
# important: the species in this matrix are in the same order that they are 
# in the rangedf data frame. This way, their row name is their original 
# species index in the df.

#load in modeled karyotype groups
modeledKTs <- read.csv("Outputs/simulated_karyotype_groups.csv", row.names = 1) %>%t()

# start karyotype matrix with first column (observed data)
#and second column (blank)
karyotype.matrix <- matrix(data = c(rangedf$chromosome_group, rep(NA,length(rangedf$TID))), 
                           ncol = 2, 
                           dimnames = list(rangedf$tree_name,c("observed_full","observed_phylo")))
#slot the modeled karyotype data (64 species) into a matrix with rows for 97 species
modeled.kt.matrix <- matrix(nrow = length(rangedf$chromosome_group), ncol = 1000,
                            dimnames = list(rangedf$tree_name,paste0("sim_",1:1000)))
used.rows <- match(dimnames(modeledKTs)[[1]], dimnames(modeled.kt.matrix)[[1]])

modeled.kt.matrix[used.rows,] <- modeledKTs

#fill in info for species within the 64 species subset for which phylo info is available
karyotype.matrix[used.rows,2] <- karyotype.matrix[used.rows,1]

# put these two matrices together into one 95x1001 matrix
karyotype.matrix <- cbind(karyotype.matrix,modeled.kt.matrix)


#### geographic richness ####
#Generate geographic karyotype richness data for a given column of karyotype.matrix
# and a vector of species to filter out (for size guilds)

#this method is under-counting relative to the raster!

raster <- readRDS("Outputs/blank_raster.RDS")
karyotype_vector <- karyotype.matrix[,2]
filter_vector <- rangedf$Size_guild == "medium"
#translate speciesgrid into count of karyotypes
karyoRaster_values <- function(speciesgrid, karyotype_vector, filter_vector){
  #each element corresponds to an instance of a sceloporus species in a grid square. 
  #each unique integer corresponds to a species
  karyotype_vector[!filter_vector] <- NA
  kt_vec_filtered <- karyotype_vector
  #kt_vec_filtered <- karyotype_vector[filter_vector]
  
  
  karyotypegrid <-lapply(speciesgrid, function(x){
    karyotype_vector[match(unlist(x), rangedf$index)]
  })
  
  ##=====##
  #Karyotype count values for pixels in raster
  #count the number of unique values in each grid square, omitting NAs
  kt_values <- sapply(karyotypegrid, function(x) length(unique(na.omit(x))))
  return(kt_values)
}

ktrichness <- matrix(nrow = length(raster),ncol = dim(karyotype.matrix)[2])

fillin <- function(filter_vector){
  # copy the empty ktrichness dataset
  
  sapply(1:1002, function(x){ print(x)
    karyoRaster_values(speciesgrid = speciesgrid,
                                         karyotype_vector = karyotype.matrix[,x],
                                         filter_vector = filter_vector)})

}

#run fillin to generate 1002 vectors of karyotype richness values 
#for all size guilds, plus the entire group

sm.ktr <- fillin(filter_vector = rangedf$Size_guild == "small" & rangedf$focal & rangedf$not_in_Leache_et_al_2016=="" )
med.ktr <- fillin(filter_vector = rangedf$Size_guild == "medium" & rangedf$focal & rangedf$not_in_Leache_et_al_2016=="" )
large.ktr <- fillin(filter_vector = rangedf$Size_guild == "large" & rangedf$focal & rangedf$not_in_Leache_et_al_2016=="" )
all.ktr <- fillin(filter_vector = rangedf$focal & rangedf$not_in_Leache_et_al_2016=="" ) 

#save these datasets
saveRDS(sm.ktr, "Outputs/small_kt_richness.RDS")
saveRDS(med.ktr, "Outputs/medium_kt_richness.RDS")
saveRDS(large.ktr, "Outputs/large_kt_richness.RDS")
saveRDS(all.ktr, "Outputs/kt_div_kt_richness.RDS")
