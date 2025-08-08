#subset a species grid
#this function takes a vector of species IDs from the full Sceloporus dataset
#and an sgbp object, a sparse matrix that indicates which species occur where
# in an 0.580.5 degree grid
subset_speciesgrid <- function(subset, speciesgrid){
  newgrid <- speciesgrid
  
  for (i in 1:length(speciesgrid)){
    if(length(speciesgrid[[i]]) == 0){
      newgrid[i]<- list(integer(0))
    }
    else{
      m <- intersect(subset,speciesgrid[[i]])
      
      if(identical(m, integer(0))){
        newgrid[i]<- list(integer(0))
      }
      else{newgrid[i]<-list(m)}
      
    }
  } 
  return(newgrid)
}