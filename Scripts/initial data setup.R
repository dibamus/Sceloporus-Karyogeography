####create sceloporus geographic dataset####
library("sf")
library("dplyr")
library("raster")
#### initial DF setup ####
#Load in the Sceloporus from the GARD dataset (original dataset not included)
load("Data/SceloporusRanges.sf")
#Load in a CSV of species-specific data
species.data <- read.csv("Data/Chromosomes.csv", fileEncoding = 'UTF-8-BOM')

# Set up data frame
row.names(species.data) <- species.data$Binomial

species.data$tree_name <- gsub(" ","_",species.data$Binomial)

species.data$species <- gsub("Sceloporus_","",species.data$tree_name)

species.data$focal <- species.data$chromosomally_diverse_clade &
  species.data$chromosome_group != "" &
  species.data$insular_endemic == FALSE
species.data$Riv_focal <- species.data$focal & species.data$in_Rivera_et_al

SceloporusRanges <- left_join(SceloporusRanges, species.data, by = "Binomial")
SceloporusRanges$index <- 1:length(SceloporusRanges$Binomial)

#### Species grid construction ####

CRS <- st_crs(SceloporusRanges)
extent <- st_bbox(SceloporusRanges)


#Set up grid 
#r is a raster object used for tallying species and groups
#grid is an sf dataframe which corresponds to the raster grid r
#0.5 degree resolution
r <- raster(extent(matrix( c(extent), nrow=2)), resolution = c(0.5,0.5), 
            crs = CRS$wkt) #"+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0")

saveRDS(r, "Outputs/blank_raster.RDS")
grid <- st_as_sf(as(r,'SpatialPolygonsDataFrame'))
#Check for range intersections between Sceloporus species and grid squares
#spit out sparse matrix
speciesgrid <- st_intersects(grid,SceloporusRanges, sparse = TRUE)

#### generate rasters of karyotypic and nti
source("Scripts/make_spatialrasters.R")
make_spatialrasters(filter(SceloporusRanges, focal),  sizeclass = "kt_div")
make_spatialrasters(filter(SceloporusRanges, Size_guild == "small", focal),  sizeclass = "small")
make_spatialrasters(filter(SceloporusRanges, Size_guild == "medium", focal),  sizeclass = "medium")
make_spatialrasters(filter(SceloporusRanges, Size_guild == "large", focal),  sizeclass = "large")

#### find congeners ####
ls <- sort(unique(unlist(speciesgrid)))

#set up empty matrix to count how frequently species geographically co-occur
partnermatrix <- matrix(nrow = length (ls), ncol = length(ls))

#fill in co-occurrence extent (number of grid squares) for each species pair
for (i in ls){
  cells <- sapply(speciesgrid, function(x){i %in% x})
  for (j in ls){
    partnermatrix[i,j] <- length(which(sapply(speciesgrid[cells], function(y){
      j %in% unlist(y)
    })))
  }
}

#get number of grid cells each species is present in
rangesize <- sapply(ls, function(sp){
  length(which(sapply(speciesgrid, function(cell){sp %in% cell})))
})

countcongeners <- function(x, species_vec){
  length(which(partnermatrix[x,species_vec]!= 0))}

SceloporusRanges$logGridSq <- log(rangesize)
SceloporusRanges$congeners <- sapply(ls, countcongeners, ls)
SceloporusRanges$Scongeners <- sapply(ls, 
                                            countcongeners, 
                                            which(SceloporusRanges$Size_guild == "small"))
SceloporusRanges$Mcongeners <- sapply(ls, 
                                            countcongeners, 
                                            which(SceloporusRanges$Size_guild == "medium"))
SceloporusRanges$Lcongeners <- sapply(ls, 
                                            countcongeners, 
                                            which(SceloporusRanges$Size_guild == "large"))

SceloporusRanges$Guild_congeners <- sapply(ls,
                                                 function(sp){
                                                   if(SceloporusRanges$Size_guild[sp] == "small"){
                                                     return(SceloporusRanges$Scongeners[sp])
                                                   }
                                                   if(SceloporusRanges$Size_guild[sp] == "medium"){
                                                     return(SceloporusRanges$Mcongeners[sp])
                                                   }
                                                   if(SceloporusRanges$Size_guild[sp] == "large"){
                                                     return(SceloporusRanges$Lcongeners[sp])
                                                   }
                                                 }
)

saveRDS(SceloporusRanges, "Outputs/Sceloporus_data_frame.RDS")
saveRDS(speciesgrid, "Outputs/species_grid.RDS")
