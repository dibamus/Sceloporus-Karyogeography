#### Sceloporus Karyogeography
####create sceloporus geographic dataset####
setwd("C:/Users/Isaac/Syncthing-Docs/Sceloporus Karyogeography")

#### PHYLOGENY ####
library("phytools")
##Adjust phylogeny 
phy2 <- read.tree(file = "Data/Scel_tree.txt")

#Sceloporus tips to remove:
rm <- c("Sceloporus_occidentalis_uwbm6281",
        "Sceloporus_formosus_rvt76",
        "Sceloporus_grammicus_microlepidotus",
        "Sceloporus_formosus_scitulus",
        "Sceloporus_megalepidurus_pictus",
        "Sceloporus_torquatus_uogv2526",
        "Sceloporus_insignis_anmo1130",
        "Sceloporus_aureolus_rvt54",
        "Sceloporus_orcutti_uwbm7654",
        "Sceloporus_zosteromus_ADG74",
        "Sceloporus_samcolemani_rwb06263",
        "Sceloporus_scalaris_rwb06247",
        "Sceloporus_subniger_rwb0645",
        "Sceloporus_pyrocephalus_utar53473",
        "Sceloporus_siniferus_uwbm6653",
        "Sceloporus_magister_uniformis_mvz162077"
        
)
#Sceloporus tips to rename:
#current names:
oldnames <- c("Sceloporus_occidentalis_mvz245697",
              "Sceloporus_acanthinus_anmo1932",
              "Sceloporus_taeniocnemis_mvz4213",
              "Sceloporus_formosus_anmo1248",
              "Sceloporus_torquatus_uwbm6600",
              "Sceloporus_serrifer_utar39870",
              "Sceloporus_aureolus_jac22409",
              "Sceloporus_orcutti_rwm798",
              #"Sceloporus_magister_uniformis_mvz162077",
              "Sceloporus_magister_bimaculosus_dgm924",
              "Sceloporus_magister_uniformis_dgm474",
              "Sceloporus_magister_cephaloflavus_uwbm7395",
              "Sceloporus_magister_magister_rom14488",
              "Sceloporus_zosteromus_ADG49",
              "Sceloporus_samcolemani_jjw698",
              "Sceloporus_scalaris_uwbm6589",
              "Sceloporus_subniger_rwb0686",
              "Sceloporus_pyrocephalus_unknown",
              "Sceloporus_siniferus_mvz236299",
              "Sceloporus_tristicus",
              "Sceloporus_cowelsi"
)
#new names:
newnames<-c("Sceloporus_occidentalis",
            "Sceloporus_acanthinus",
            "Sceloporus_taeniocnemis",
            "Sceloporus_formosus",
            "Sceloporus_torquatus",
            "Sceloporus_serrifer",
            "Sceloporus_aureolus",
            "Sceloporus_orcutti",
            #"Sceloporus_uniformis",
            "Sceloporus_bimaculosus",
            "Sceloporus_uniformis",
            "Sceloporus_cephaloflavus",
            "Sceloporus_magister",
            "Sceloporus_zosteromus",
            "Sceloporus_samcolemani",
            "Sceloporus_scalaris",
            "Sceloporus_subniger",
            "Sceloporus_pyrocephalus",
            "Sceloporus_siniferus",
            "Sceloporus_tristichus",
            "Sceloporus_cowlesi"
)


phy2 <- drop.tip(phy2,rm)

matches<-match(oldnames,phy2$tip.label)

phy2$tip.label[matches] <- newnames

nonSceltips <- grep("Sceloporus",phy2$tip.label,invert = TRUE)

phy2 <- drop.tip(phy2,nonSceltips)

saveRDS(phy2,file = "Outputs/SceloporusTree.rds")

#### Set up sceloporus data frame ####

setup <- function(){source("Scripts/initial data setup.R", local = TRUE)}
#This script sets up:
## Outputs/species.grid.RDS
# - an sgbp object documenting which Sceloporus species are present 
# in 0.5x 0.5km grid squares
## Outputs/Sceloporus_data_frame.RDS
# = a data frame contatining info about the Sceloporus species
#a data frame with some information about geographic overlap
setup()



#### Community Analysis####
library("sf")
library("dplyr")
library("raster")
source("Scripts/community_analysis.R")
source("Scripts/community_spatial_lm.R")

# import sceloporus range data frame, but just the focal species:
# focal species:
# 1) have GARD ranges
# 2) are part of the karyotypically diverse group
# 3) are not island endemics
SceloporusRanges_focal <- subset(readRDS("Outputs/Sceloporus_data_frame.RDS"), 
                                 focal)

#### Correlate karyoptype and species diversity within communities ####
modeledKTs <- read.csv("Outputs/simulated_karyotype_groups.csv", row.names = 1) %>%t()

rownames(modeledKTs)<- gsub("_"," ", rownames(modeledKTs))

# 64 focal group species sampled in the phylogeny

#For all karyotypically diverse sceloporus
#community_analysis(SceloporusRanges_focal,modeledKTs, sizeclass = "kt_div")

## Pause for a moment to consider whether our model is well-specified ##

rs <- readRDS("Outputs/kt_div_rasters.rds")

spatial_info <- data.frame(sp_values = rs$species_phy@data@values,
                           kt_values = rs$karyotype_phy@data@values,
                           nti_values = rs$nearest.taxon.index@data@values)

#all grid squares with 1 species MUST have 1 karyotype group and unspecified NTI
sp2 <- which(spatial_info$sp_values>1) #exclude them from the analysis

library("MASS")
library("ggplot2")
nbinom <- glm.nb(kt_values ~ sp_values + nti_values, data = spatial_info[sp2,])
poisson <- glm(kt_values ~ sp_values + nti_values, data = spatial_info[sp2,], family = "poisson")
standard <- glm(kt_values ~ sp_values + nti_values, data = spatial_info[sp2,])
standard_nonti <- glm(kt_values ~ sp_values, data = spatial_info[sp2,])
std_x_nti <- glm(kt_values ~ sp_values* nti_values, data = spatial_info[sp2,])

#COMPARE THESE 4 MODELS
modelcomp <- data.frame(model = c("nbinom","poisson",
                                  "standard","standard_nonti","std_x_nti"),
                        LogLik= c(logLik(nbinom),logLik(poisson),
                                  logLik(standard),logLik(standard_nonti),logLik(std_x_nti)),
                        AIC = c(AIC(nbinom),AIC(poisson),
                                AIC(standard),AIC(standard_nonti),AIC(std_x_nti)))
# the standard (Gaussian) regreession performs best
# adding NTI information substantially improves the model
# a multiplicative model provides the best results

spatial_info$predkt <- NA
spatial_info$predkt[sp2] <- predict(std_x_nti)

ggplot(data = spatial_info[sp2,], aes(x = sp_values, y = nti_values, color = predkt))+
  geom_point( size = 10)

#sp and kt are positively correlated
spkt <- ggplot(data = spatial_info[sp2,], aes(x = sp_values, y = kt_values))+
  geom_jitter(aes(color = nti_values))+
  geom_smooth(method = glm,formula = y ~ x)

#sp and nti are positively correlated
spnti <- ggplot(data = spatial_info[sp2,], aes(x = sp_values, y = nti_values))+
  geom_jitter(aes(color = kt_values))+
  geom_smooth(method = glm,formula = y ~ x)

ktnti <- ggplot(data = spatial_info[sp2,], aes(x = kt_values, y = nti_values))+
  geom_jitter(aes(color = sp_values))+
  geom_smooth(method = glm,formula = y ~ x)

#sp and nti are positively correlated
spnti <- ggplot(data = spatial_info[sp2,], aes(x = sp_values, y = nti_values))+
  geom_jitter(aes(color = kt_values))+
  geom_smooth(method = glm,formula = y ~ x)

QQsp <- ggplot(data = spatial_info[sp2,], aes(sample = sp_values)) + 
  #stat_qq_band()+
  stat_qq() + stat_qq_line() + labs( x = "Theoretical Quantiles",
                                     y = "Sample Quantiles",
                                     title = "Q-Q plot of Species Richness")

QQkt <- ggplot(data = spatial_info[sp2,], aes(sample = kt_values)) + 
  stat_qq() + stat_qq_line() + labs( x = "Theoretical Quantiles",
                                     y = "Sample Quantiles",
                                     title = "Q-Q plot of Karyotype Richness")

QQnti <- ggplot(data = spatial_info[sp2,], aes(sample = nti_values)) + 
  stat_qq() + stat_qq_line() + labs( x = "Theoretical Quantiles",
                                     y = "Sample Quantiles",
                                     title = "Q-Q plot of NTI values")

QQresid_simple <- ggplot(data = data.frame(standard_nonti$residuals), 
                         aes(sample = standard_nonti.residuals)) + 
  stat_qq() + stat_qq_line() + labs( x = "Theoretical Quantiles",
                                     y = "Sample Quantiles",
                                     title = "Q-Q plot of residuals for kt ~ sp")
QQresid_add <- ggplot(data = data.frame(standard$residuals), 
                         aes(sample = standard.residuals)) + 
  stat_qq() + stat_qq_line() + labs( x = "Theoretical Quantiles",
                                     y = "Sample Quantiles",
                                     title = "Q-Q plot of residuals for kt ~ sp + NTI")

QQresid_mult <- ggplot(data = data.frame(std_x_nti$residuals), 
                      aes(sample = std_x_nti.residuals)) + 
  stat_qq() + stat_qq_line() + labs( x = "Theoretical Quantiles",
                                     y = "Sample Quantiles",
                                     title = "Q-Q plot of residuals for kt ~ sp * NTI")

library('patchwork')

QQplots <- (QQsp/QQkt/QQnti)|(QQresid_simple/QQresid_add/QQresid_mult)
ggsave("Plots/QQplots.png",QQplots, width = 8, height = 8, units = "in")

simplerelation <- spkt / spnti / ktnti

ggsave("Plots/simple_relation.png",simplerelation, width = 8, height = 8, units = "in")




# # when the ratio of kt/sp is higher, (closer to 1:1), nti is slightly higher
# # more closely related communities have a slightly closer match between kt and sp richness
# spatial_info$kt_sp_ratio <- spatial_info$kt_values/spatial_info$sp_values
# summary(glm(nti_values~kt_sp_ratio , data = spatial_info[sp2,]))
# 
# ggplot(data = spatial_info[sp2,], aes(x = sp_values/nti_values, y = kt_values))+
#   geom_jitter()+
#   #geom_smooth(method = "glm")+
#   geom_smooth(method = glm,formula = y ~ x)


# Now, consider the spatial component.
library('raster')
library('spatialreg')
library('spdep')
#Moran's index using queen neighbors
#0.94 - species diversity is extremely clustered
Moran(rs$species)
#0.93 - same for karyotype
Moran(rs$karyotype)
#0.759 residual error in kt ~sp*nti is spatially organized
Moran(rs$corr_resid_nonti)

#create neighbor list for spatialreg ----
r <- readRDS("Outputs/blank_raster.RDS")
nblist <- cell2nb(nrow = nrow(r), ncol = ncol(r), type="queen", torus=FALSE, legacy=FALSE, x=NULL)
set.ZeroPolicyOption(TRUE)
nb <- nb2listw(nblist, zero.policy = TRUE)


trW <- trW(as(nb,"CsparseMatrix"), type="mult")

#Spatial Error Model
errorSAR <- errorsarlm(kt_values ~ sp_values * nti_values , data = spatial_info, listw = nb, 
                       na.action = na.omit, zero.policy = T)
#Spatial Lag model
lagSAR <- lagsarlm(kt_values ~ sp_values * nti_values , data = spatial_info, listw = nb, 
                       na.action = na.omit, zero.policy = T, Durbin = FALSE)
#spatial Durbin model
durSAR <- lagsarlm(kt_values ~ sp_values * nti_values , data = spatial_info, listw = nb, 
                   na.action = na.omit, zero.policy = T, Durbin = TRUE)
#spatial autocorrelative model
sacSAR <- sacsarlm(kt_values ~ sp_values * nti_values , data = spatial_info, listw = nb, 
                   na.action = na.omit, zero.policy = T, Durbin = FALSE)
#general nested spatial model
gnmSAR <- sacsarlm(kt_values ~ sp_values * nti_values , data = spatial_info, listw = nb, 
                   na.action = na.omit, zero.policy = T, Durbin = TRUE)

modelcomp <- rbind(modelcomp,c("errorSAR",logLik(errorSAR),AIC(errorSAR)))
modelcomp <- rbind(modelcomp,c("lagSAR",logLik(lagSAR),AIC(lagSAR)))
modelcomp <- rbind(modelcomp,c("durSAR",logLik(durSAR),AIC(durSAR)))
modelcomp <- rbind(modelcomp,c("sacSAR",logLik(sacSAR),AIC(sacSAR)))
modelcomp <- rbind(modelcomp,c("gnmSAR",logLik(gnmSAR),AIC(gnmSAR)))

#best model is the spatial error model or the gnm SAR (AIC = 962 for both)
#the durSAR & sacSAR models are only slightly less favored
#for all models, the observed sp coefficient is ~0.51
impacts(gnmSAR,tr=trW) #sp_cf(total) = 0.51 #nt_cf(total) = -0.27
summary(errorSAR) #sp_cf = 0.51 nt_cf = -0.16
summary(durSAR) #sp_cf = 0.51 nt_cf = -0.15
summary(sacSAR) #sp_cf = 0.51 nt_cf = -0.16

write.csv(modelcomp, file = "Results/ModelComparison.csv")

#for full dataset
community_analysis(sizeclass = "kt_div")
#For SMALL
community_analysis(sizeclass = "small")

#for MEDIUM
community_analysis(sizeclass = "medium")

#for LARGE
community_analysis(sizeclass = "large")

#### Size Guilds VS Karyotypes ####
#Are Sceloporus size guilds more karyotypically diverse than expected by chance?
species.data <- readRDS("Outputs/Sceloporus_data_frame.rds")
species.data <- filter(species.data, focal == TRUE)

guild_n <- table(species.data$Size_guild)

resample_sizes <- function(df, guild, n = 10000){
  table <- filter(df, Size_guild == guild)$chromosome_group %>% table
  total_sp <- sum(table)
  total_chr <- length(table)
  sims <- rep(NA, times = n)
  for (i in 1:n){
    sims[i] <-length(unique(df[sample(dim(df)[1],total_sp),]$chromosome_group))
  }
  
  return(list(sims = sims, observed = total_chr))
}

sm <- resample_sizes(species.data, guild = "small")
sm.p <- length(which(sm$sims <= sm$observed))/10000 #0.71
med <- resample_sizes(species.data, guild = "medium")
med.p <- length(which(med$sims <= med$observed))/10000 #0.502
lg <- resample_sizes(species.data, guild = "large")
lg.p <- length(which(lg$sims <= lg$observed))/10000 #0.18





#Generate Fig 2 and table 1
t2f1 <- function(){
  source("maps+correlations_plotting_coefficients_noslope.R")
  source("RetrieveModels.R")
}
t2f1()

#### Plot Simmap ####
library("phytools")
library("ape")
library("tidyverse")
library("picante")
species.data <- readRDS("Outputs/Sceloporus_data_frame.rds")
species.data <- species.data[which(species.data$chromosome_group !=""),]
phy <- readRDS(file = "Outputs/SceloporusTree.rds")

species.data$treeName <- gsub(" ","_",species.data$Binomial)

phy <- drop.tip(phy, which(!(phy$tip.label %in% species.data$treeName)))

species.data$treeName[which(!(species.data$treeName %in% phy$tip.label))]

chromosomegroup <- species.data$chromosome_group[species.data$treeName %in% phy$tip.label] %>% as.factor()
names(chromosomegroup)<- species.data$treeName[species.data$treeName %in% phy$tip.label]


ScSimMap <- make.simmap(phy,chromosomegroup,model = "ER", nsim = 100)#

cols <- setNames(c("darkslategray3","gray60","gold","lightskyblue","darkolivegreen3","tomato","orange1","orangered3","orchid","mediumpurple","darkorchid","black","royalblue4","rosybrown","darkgreen"),
                 levels(chromosomegroup))
plot(ScSimMap[[1]],cols,fsize=0.8,lwd=4,ftype="i")
add.simmap.legend(colors=cols,x=0.9*par()$usr[1],
                  y=0.9*par()$usr[4],prompt=FALSE,fsize=0.9)

plot(summary(ScSimMap),colors=cols,fsize=0.9,cex=c(0.5,0.2))
add.simmap.legend(colors=cols,x=0.9*par()$usr[1],
                  y=0.9*par()$usr[4],prompt=FALSE,fsize=0.9)



#3 pairs of sister species have different chromosome arrangements
diffSis <- c("Sceloporus_zosteromus","Sceloporus_lineatulus",
             "Sceloporus_palaciosi","Sceloporus_anahuacus",
             "Sceloporus_maculosus","Sceloporus_gadoviae") %>%
  matrix(nrow =3,ncol =2,byrow = T)

which(sisters %in% diffSis)

