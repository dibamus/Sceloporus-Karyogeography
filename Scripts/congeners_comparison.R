SceloporusRanges <- readRDS("Outputs/Sceloporus_data_frame.RDS")
#remove the karyotypically non-diverse clade & the island endemics
SceloporusRanges_focal <- subset(SceloporusRanges, focal)
#read in the species overlap grid
grid <- readRDS("Results/kt_div/kt_divrandom_speciesgrid.rds")
# get vector of species (stored as numbers corresponding to their position 
# in SceloporusRanges_focal)
ls <- sort(unique(unlist(grid)))

#set up empty matrix to count how frequently species geographically co-occur
partnermatrix <- matrix(nrow = length (ls), ncol = length(ls))

#fill in co-occurrence extent (number of grid squares) for each species pair
for (i in ls){
  cells <- sapply(grid, function(x){i %in% x})
  for (j in ls){
    partnermatrix[i,j] <- length(which(sapply(grid[cells], function(y){
      j %in% unlist(y)
    })))
  }
}
#get number of grid cells each species is present in
rangesize <- sapply(ls, function(sp){
  length(which(sapply(grid, function(cell){sp %in% cell})))
})

countcongeners <- function(x, species_vec){
  length(which(partnermatrix[x,species_vec]!= 0))}

SceloporusRanges_focal$logGridSq <- log(rangesize)
SceloporusRanges_focal$congeners <- sapply(ls, countcongeners, ls)
SceloporusRanges_focal$Scongeners <- sapply(ls, 
                                            countcongeners, 
                                            which(SceloporusRanges_focal$Size_guild == "small"))
SceloporusRanges_focal$Mcongeners <- sapply(ls, 
                                            countcongeners, 
                                            which(SceloporusRanges_focal$Size_guild == "medium"))
SceloporusRanges_focal$Lcongeners <- sapply(ls, 
                                            countcongeners, 
                                            which(SceloporusRanges_focal$Size_guild == "large"))

SceloporusRanges_focal$Guild_congeners <- sapply(ls,
                                                 function(sp){
                                                   if(SceloporusRanges_focal$Size_guild[sp] == "small"){
                                                     return(SceloporusRanges_focal$Scongeners[sp])
                                                   }
                                                   if(SceloporusRanges_focal$Size_guild[sp] == "medium"){
                                                     return(SceloporusRanges_focal$Mcongeners[sp])
                                                   }
                                                   if(SceloporusRanges_focal$Size_guild[sp] == "large"){
                                                     return(SceloporusRanges_focal$Lcongeners[sp])
                                                   }
                                                 }
                                                 )

ggplot(SceloporusRanges_focal) +
  geom_boxplot(aes(x = Size_guild, y = Guild_congeners, color = Size_guild))

ggplot(SceloporusRanges_focal) +
  geom_boxplot(aes(x = Size_guild, y = congeners, color = Size_guild))

ggplot(SceloporusRanges_focal) +
  geom_boxplot(aes(x = Size_guild, y = logGridSq , color = Size_guild))

ggplot(SceloporusRanges_focal) +
  geom_point(aes(x = logGridSq, y = congeners, color = Size_guild))
ggplot(SceloporusRanges_focal) +
  geom_point(aes(x = logGridSq, y = Guild_congeners, color = Size_guild))


# Size guilds have the same relationship between log range size and number of congeners

ggplot(SceloporusRanges_focal,aes(x = logGridSq, y = congeners, color = Size_guild)) +
  geom_point()+
  geom_smooth(method = "glm", formula = y ~x, alpha = 0.2)

lmx <- glm(congeners ~ logGridSq*Size_guild , data = SceloporusRanges_focal) #AIC 523.93
lmp <- glm(congeners ~ logGridSq+Size_guild , data = SceloporusRanges_focal)# AIC 523.16
lm0 <- glm(congeners ~ logGridSq, data = SceloporusRanges_focal) #AIC 521.12 - lower than the last by 2

# Size guilds don't have the same relationship between log range size and number of size guild congeners:


ggplot(SceloporusRanges_focal, aes(x = logGridSq, y = Guild_congeners, color = Size_guild)) +
  geom_point() +
  geom_smooth(method = "glm", formula = y ~x)

clmx <- glm(Guild_congeners ~ logGridSq*Size_guild , data = SceloporusRanges_focal) #AIC 388.98
clmp <- glm(Guild_congeners ~ logGridSq+Size_guild , data = SceloporusRanges_focal)# AIC 388.52
clm0 <- glm(Guild_congeners ~ logGridSq, data = SceloporusRanges_focal) #AIC 395.41

summary(clmp) # the small size guild has less overlap between congeners of the same size guild

