#Karyo-Community
#Within communities, how are species diversity and karyotypic diversity related?
#Outputs
# 
# a raster stack with 3 layers
# 1 - species diversity
# 2 - karyotype diversity
# 3 - species diversity - karyotype diversity
#
# 1 data frame of species diversity & karyotype diversity in each grid cell
#
# 1 set of 1000 resampled karyotype-species mappings
# 1 plot of the distribution of possible species/karyptype correlations 
# versus the observed species/karyotype diversity

#### COMMUNITY-LEVEL ANALYSIS ####
#Copy geographic data from Sceloporus Ranges
community_analysis <- function(sizeclass = "kt_div", nrep = 1000){
  library(spatialreg)
  library(spdep)
  karyotypes <- readRDS(paste0("Outputs/",sizeclass,"_kt_richness.RDS"))
  data_raster <-  readRDS(paste0("Outputs/",sizeclass,"_rasters.RDS"))
  
  #create neighbor list for spatialreg ----
  r <- readRDS("Outputs/blank_raster.RDS")
  nblist <- cell2nb(nrow = nrow(r), ncol = ncol(r), type="queen", torus=FALSE, legacy=FALSE, x=NULL)
  set.ZeroPolicyOption(TRUE)
  nb <- nb2listw(nblist, zero.policy = TRUE)
  
  
  trW <- trW(as(nb,"CsparseMatrix"), type="mult")
  
  KaryoCorr.nti <- function(data_raster, karyotype_vector, spatial = c("none","error","gnm")) { 
    # if (length(sp) != length(kt)){
    #   print("vectors of unequal lengths")
    #   return()
    # }
    #else
    kt <- karyotype_vector
    sp <- data_raster$species_phy@data@values
    nti <- data_raster$nearest.taxon.index@data@values
    #select just the cells that have communitites (2 species or more)
    x <- which(sp > 1)
    
    if(spatial == "none"){
      #model kt ~ sp
      simplecorr <- glm(kt[x] ~ sp[x])
      #model kt ~sp*nti
      nticorr <- glm(kt[x] ~ sp[x] * nti[x])
      
      models <- list(simplecorr = simplecorr,nticorr = nticorr)
    }
    
    if(spatial == "error"){
      #Spatial Error Model
      errorSAR <- errorsarlm(kt ~ sp * nti , listw = nb, 
                             na.action = na.omit, 
                             zero.policy = T, 
                             Durbin = FALSE,
                             tol.solve = 1.0e-15)
      
      
      models <- list(errorSAR = errorSAR)
    }
    if(spatial == "gnm"){
      #general nested spatial model
      suppressWarnings(gnmSAR <- sacsarlm(kt ~ sp * nti , listw = nb, 
                         na.action = na.omit, zero.policy = T, Durbin = TRUE))
      imp <- impacts(gnmSAR,tr = trW)
      models <- list(gnmSAR = gnmSAR, impacts = imp)
    }
    
    return(models)  
  }
  
  
  print("running non-spatial models")
  ls.nospat <- lapply(1:(nrep+1), function(x){
    KaryoCorr.nti(data_raster, karyotypes[,x+1], spatial = c("none"))
    })
  print("running spatial error model")                    
  ls.error <- lapply(1:151, function(x){
    paste("errormodel",x)
    try(KaryoCorr.nti(data_raster, karyotypes[,x+1], spatial = c("error")))
  })
  
  # print("running spatial mixed model") 
  # ls.gnm <- lapply(1:101, function(x){
  #   paste("errormodel",x)
  #   KaryoCorr.nti(data_raster, karyotypes[,x+1], spatial = c("gnm"))
  # })
  print("complete, saving model results")
   saveRDS(list(ls.nospat = ls.nospat,
                ls.error = ls.error#,
                # ls.gnm = ls.gnm
                ),
           file = paste0("Results/",sizeclass,"_allmodels.RDS"))
  
}
# 
# community_analysis(sizeclass = "kt_div")
# community_analysis(sizeclass = "small")
# community_analysis(sizeclass = "medium")
# community_analysis(sizeclass = "large")
# 
# 
# #### Checking in
# 
# ns_simple.coef <- sapply(ls.nospat, function(x){
#   x$simplecorr$coefficients[2]
# })
# ns_nti.coef <- sapply(ls.nospat, function(x){
#   x$nticorr$coefficients[2]
# })
# 
# ns_simple.coef <- sapply(ls.nospat, function(x){
#   x$simplecorr$coefficients[2]
# })
# 
# ns_nti.coef.nti <- sapply(ls.nospat, function(x){
#   x$nticorr$coefficients[3]
# })
#   
# length(which(ns_nti.coef[2:1001] > ns_nti.coef[1]))/1000 # 0.449
# length(which(ns_simple.coef[2:1001] > ns_simple.coef[1]))/1000 # 0.748
# 
# length(which(ns_nti.coef.nti[2:1001] > ns_nti.coef.nti[1]))/1000 # 0.833

  
  
  #### Old Code ####
  
  # source("Scripts/subset_speciesgrid.R")
  # nresamples = dim(resampledvals)[2]
  # 
  # #### Set up Species grid for species subset ####
  # speciesgrid <- subset_speciesgrid(rangedf$index, readRDS("Outputs/species_grid.RDS"))
  # speciesgrid.phy <- subset_speciesgrid(rangedf$index[which(rangedf$not_in_Leache_et_al_2016 == "")], 
  #                                       readRDS("Outputs/species_grid.RDS"))
  # 
  # 
  # #### Generate rasters of species and karyotype diversity ####
  # 
  # #Set load in
  # #r is a raster object used for tallying species and groups
  # #0.5 degree resolution
  # # it is created when the script"initial data setup.R" is run
  # r <- readRDS("Outputs/blank_raster.RDS")
  # 
  # 
  # divrasters <- function(speciesgrid, phylogenetic = FALSE){
  #   #Translate species counts to karyotype counts
  #   x <- unlist(speciesgrid) #x is a list of integers. each element corresponds to an instance of a sceloporus species in a grid square. each unique integer corresponds to a species
  #   
  #   #the next steps look up which species are in which karyotype groups and them substitute karyotype group for species in x
  #   
  #   from <- c(1:length(rangedf$chromosome_group))
  #   
  #   to <- rangedf$chromosome_group #this is the vector that needs to be resampled for frequentist comparisons
  #   map <- setNames(to, from) #now we can look up karyotype group based on the species integers in x
  #   
  #   x[] <- map[x]
  #   
  #   karyotypegrid <- relist(x, skeleton=speciesgrid)
  #   
  #   ##=====##
  #   #Karyotype count values for pixels in raster
  #   kt_values <- sapply(karyotypegrid, function(x) length(unique(x))) #count the number of unique karyotypes in each grid square
  #   
  #   kt_commons <- sapply(karyotypegrid, function(x) sort(table(x),decreasing=TRUE)) # not currently used for anything: makes a list of the most common karyotypes (descending order of commonness) in each grid square
  #   
  #   #species count values for pixels in raster
  #   sp_values <- lengths(speciesgrid)
  #   
  #   #NTI values for pixels in raster
  #   if(phylogenetic){
  #     #Measure NTI 
  #     source("Scripts/SpatialPhyloDiv.R")
  #     phymaps <- SpatialPhyloDiv(rangedf, 
  #                                phy = readRDS("Outputs/SceloporusTree.rds"),
  #                                speciesgrid = speciesgrid)
  #   }
  #   
  #   
  #   # Generate raster layers for sceloporus species and karyotype diversity
  #   #species diversity raster
  #   r_sp <- r #copy raster grid
  #   r_sp[] <- sp_values #value of each grid square corresponds to the # of species in that square
  #   
  #   sp_table <- table(sp_values) #check out how many squares have x number of species
  #   
  #   #karyotype diversity raster
  #   r_kt <- r
  #   r_kt[] <- kt_values
  #   
  #   kt_table <- table(kt_values)
  #   
  #   #difference between r_sp and r_kt
  #   r_diff <- r_sp - r_kt 
  #   
  #   excess_kt_sp <- r_diff/r_sp
  #   
  #   if(phylogenetic){
  #     return(stack(list(phy_sp = r_sp,
  #                       phy_kt = r_kt,
  #                       phy_diff = r_diff,
  #                       pd = phymaps$phyloDiversity,
  #                       NTI = phymaps$NTI,
  #                       age = phymaps$communityAge
  #     )))
  #   }
  #   else{
  #     return(stack(list(r_sp = r_sp,
  #                       r_kt = r_kt,
  #                       r_diff = r_diff)))    
  #   }
  #   
  #   
  # }
  # 
  # divR_naive <- divrasters(speciesgrid)
  # divR_phy <- divrasters(speciesgrid, phylogenetic = TRUE)
  
  
  #### Set up correlation measuring functions ####
  ##VECTOR COMPARISON
  # since all pixels with 0 and 1 species necessarily contain 0 and 1 karyotype groups, they cannot be included in an analysis of correlation between species diversity and karyotype diversity
  #therefore, correlating species and karyotype vectors needs a custom function

  #### Correlation ####
  
  
  # 
  # #Run correlations with and without NTI
  # karyocorr_all <- function(divR_naive, divR_phy, kar_modeled, kar_random, realdata = FALSE){
  #   kt.cor_naive <- KaryoCorr.nti(getValues(divR_naive$r_sp),
  #                                 #kar_random #for random karyotype values
  #                                 kar_modeled,
  #                                 phylogenetic = FALSE)
  #   
  #   kt.cor_phy <- KaryoCorr.nti(getValues(divR_phy$phy_sp),
  #                               kar_modeled,
  #                               getValues(divR_phy$NTI),
  #                               phylogenetic = TRUE)
  #   return(c(kt.cor_naive, kt.cor_phy))
  # }
  
  ##RESAMPLING
  #quickly compare actual data correlation between species and karyotype to 
  #simulated data where karyotypes are distributed randomly to species
  
  # kt.res <-function(){
  #   gp <- rangedf$chromosome_group
  #   
  #   x <- unlist(speciesgrid)
  #   
  #   from <- c(1:length(gp))
  #   
  #   to <- sample(gp) #this is the vector that needs to be re-sampled for frequentist comparisons
  #   map <- setNames(to, from)
  #   
  #   x[] <- map[x]
  #   
  #   ktres <- relist(x, skeleton=speciesgrid)
  #   ktval <- sapply(ktres, function(x) length(unique(x)))
  #   return(ktval)
  # }
  
  # kt.modelgrab <-function(index){
  #   gp <- subset(rangedf, not_in_Leache_et_al_2016 == "")$Binomial
  #   
  #   x <- unlist(speciesgrid.phy)
  #   
  #   from <- c(1:length(gp))
  #   #grab a vector of karyotypes from the 1000 rounds of modeled evolution
  #   to <- resampledvals[,index][gp]
  #   map <- setNames(to, from)
  #   
  #   x[] <- map[x]
  #   
  #   ktres <- relist(x, skeleton=speciesgrid)
  #   ktval <- sapply(ktres, function(x) length(unique(x)))
  #   return(ktval)
  # }
  # 
  # correlate.resamples <- function(index){
  #   print(index)
  #   #rkt <- kt.res() # for randomly drawing karyotypes rather than relying on modelled karyotypes
  #   rkt <- kt.modelgrab(index)
  #   mkt <- kt.modelgrab(index)
  #   return(KaryoCorr.nti(divR_naive, divR_phy, kar_modeled = mkt, kar_random = rkt))
  # }
  # 
  # #### Run correlations with resampled karyotypes ####
  # resampled_ktvals <- sapply(1:nresamples, FUN = correlate.resamples) %>% t()
  # 
  # saveRDS(resampled_ktvals, paste0("Results/",sizeclass, "/", sizeclass, "resampledktvals.rds"))
  # 
  # Obs.cor <-KaryoCorr.nti(sp = getValues(divR_naive$r_sp),
  #                         kt = getValues(divR_naive$r_sp),
  #                         kar_random = getValues(divR_naive$r_kt),
  #                         kar_modeled = getValues(divR_phy$phy_kt),
  #                         realdata = TRUE)
  # 
  # kt.cor.p <- length(resampled_ktvals[,1][which(resampled_ktvals[,1] < Obs.cor[1])])/nresamples #(this is a p value) 
  # 
  # kt.phy.p <- length(resampled_ktvals[,2][which(resampled_ktvals[,2] < Obs.cor[2])])/nresamples #(this is a p value)
  # 
  # kt.aic.p <- length(resampled_ktvals[,4][which(resampled_ktvals[,4] < Obs.cor[4])])/nresamples #(this is a p value)
  # 
  #save this correlation result
  # saveRDS(Obs.cor,
  #         paste0("Results/",sizeclass, "/", sizeclass, "_observed_correlation.rds"))
  # 
  # # save the rasters
  # rStack <- stack(divR_naive, divR_phy)
  # names(rStack) <- c('species','karyotype','difference',
  #                    'species_phy','karyotype_phy','difference_phy',
  #                    'phylogenetic diversity',' nearest taxon index', 'community age')
  # 
  # saveRDS(rStack, paste0("Results/",sizeclass, "/", sizeclass, "_rasters.rds"))
  
  # #save the observed sp & kt values
  # gridDF <- data.frame(kt_values,sp_values)
  # saveRDS(gridDF,paste0("Results/",sizeclass, "/", sizeclass, "_observedDF.rds"))
