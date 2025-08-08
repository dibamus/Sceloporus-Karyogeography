#### PLOTS ####
library('dplyr')
library("ggplot2")
library("sf")
library("raster")
library("terra")
library('tidyterra')
library("rnaturalearth")
fullset <- readRDS("Outputs/kt_div_rasters.rds") %>% terra::rast()
small <- readRDS("Outputs/small_rasters.rds") %>% terra::rast()
medium <- readRDS("Outputs/medium_rasters.rds") %>% terra::rast()
large <- readRDS("Outputs/large_rasters.rds") %>% terra::rast()

world <- st_as_sf(ne_countries(scale = "medium", returnclass = "sf"))

scel_aes <- c(scale_x_continuous(limits = ext(fullset)[c(1,2)], expand = c(0, 0)),
              scale_y_continuous(limits = ext(fullset)[c(3,4)], expand = c(0, 0)))

low_value <- "#7a7a7a44"

scel_theme <- theme(axis.text.x=element_blank(),
                    axis.title.x=element_blank(),
                    axis.text.y=element_blank(),
                    axis.title.y=element_blank(),
                    axis.ticks=element_blank(),
                    strip.text.x = element_blank(),
                    plot.title = element_text(hjust = 0.5),
                    legend.position = "none")

left_theme <- theme(axis.title.y= element_text(size = 12,
                                               angle = 90))
right_theme <- theme(strip.text.x = element_text(),
                    strip.text.y = element_blank(),
                    axis.title.y= element_blank(),
                    legend.position = "right",
                    legend.position.inside = c(1,1),
                    legend.justification = c(1,1),
                    legend.title = element_blank(),
                    legend.direction="vertical",
                    legend.text=element_text(size=10),
                    legend.text.position = "right",
                    legend.justification.right = "left")
                    #legend.background = element_rect(fill = "#ffffff"))

fsmax <- as.character(minmax(fullset$species)[2])
fsmax_kt <- as.character(minmax(fullset$karyotype)[2])
fsdiff <- as.character(minmax(fullset$species - fullset$karyotype)[2])
fsnti_low <- as.character(round(minmax(fullset$nearest.taxon.index)[1],2))
fsnti_high <- as.character(round(minmax(fullset$nearest.taxon.index)[2],2))

spgrad <- scale_fill_gradient(low =low_value,high ="#10ccdaff", na.value="#00000000", 
                              breaks = c(1, minmax(fullset$species)[2]), 
                              limits = c(1, minmax(fullset$species)[2]),
                              labels = c("1",fsmax),
                              name = "")
ktgrad <- scale_fill_gradient(low =low_value, high ="#ffdd66ff", na.value="#00000000", 
                              breaks = c(1, minmax(fullset$karyotype)[2]), 
                              limits = c(1, minmax(fullset$karyotype)[2]), 
                              labels = c("1",fsmax_kt),
                              name = "")
difgrad <- scale_fill_gradient(low =low_value,high ="#ff7777ff", na.value="#00000000",
                               breaks = c(1, minmax(fullset$difference)[2]),
                               limits = c(1, minmax(fullset$difference)[2]),
                               labels = c("1",fsdiff),
                               name = "")
ntgrad <- scale_fill_gradient(low =low_value,high ="#00cc77ff", na.value="#00000000", 
                    breaks = c(minmax(fullset$nearest.taxon.index)[1],
                               minmax(fullset$nearest.taxon.index)[2]), 
                    
                    limits = c(minmax(fullset$nearest.taxon.index)[1],
                               minmax(fullset$nearest.taxon.index)[2]), 
                    labels = c(fsnti_low,fsnti_high),
                    name = "nearest taxon index")


#Sceloporus community richness maps
#full set
fullset_plot_sp <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = fullset$species_phy) +
  spgrad +
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("a",paste("max = ", fsmax))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +
  
  scel_aes +
  scel_theme +
  left_theme +
  ylab("species richness") +
  
  ggtitle('all species')
  

fullset_plot_kt <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = fullset$karyotype_phy) +
  ylab("karyotype richness") +
  ktgrad +
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("e",paste("max = ", fsmax_kt))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +
  
  scel_aes +
  scel_theme +
  left_theme

fullset_plot_diff <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = fullset$difference_phy) +
  ylab("difference") +
  difgrad +
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("i",paste("max = ", 
                                           fsdiff))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +
  
  scel_aes +
  scel_theme +
  left_theme


fullset_plot_nti <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = fullset$nearest.taxon.index) +
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("m",paste("max = ", 
                                           round(minmax(fullset$nearest.taxon.index)[2],2)))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +
  ntgrad+
  scel_aes +
  scel_theme +
  left_theme +
  ylab("nearest taxon index")


#plot smalls

small_plot_sp <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = small$species_phy) +
  spgrad +
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("b",paste("max = ", 
                                           minmax(small$species)[2]))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +
  scel_aes +
  scel_theme +
  theme(strip.text.x = element_text(),
        strip.text.y = element_text())+
  ggtitle('small species')

small_plot_kt <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = small$karyotype_phy) +
  ktgrad +
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("f",paste("max = ", 
                                           minmax(small$karyotype)[2]))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +
  scel_aes +
  scel_theme +
  theme(strip.text.x = element_text(),
        strip.text.y = element_text())

small_plot_diff <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = small$difference_phy) +
  difgrad +
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("j",paste("max = ", 
                                           minmax(small$difference)[2]))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +

  scel_aes +
  scel_theme +
  theme(strip.text.x = element_text(),
        strip.text.y = element_text())

small_plot_nti <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = small$nearest.taxon.index) +
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("n",paste("max = ", 
                                           round(minmax(small$nearest.taxon.index)[2],2)))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +
  ntgrad+
  scel_aes +
  scel_theme +
  theme(strip.text.x = element_text(),
        strip.text.y = element_text())

#plot mediums

medium_plot_sp <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = medium$species_phy) +
  spgrad +
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("c",paste("max = ", 
                                           minmax(medium$species)[2]))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +

  scel_aes +
  scel_theme +
  theme(strip.text.x = element_text(),
        strip.text.y = element_text())+
  ggtitle('mid-sized species')

medium_plot_kt <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = medium$karyotype_phy) +
  ktgrad +
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("g",paste("max = ", 
                                           minmax(medium$karyotype)[2]))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +

  scel_aes +
  scel_theme +
  theme(strip.text.x = element_text(),
        strip.text.y = element_text())

medium_plot_diff <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = medium$difference_phy) +
  difgrad +
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("k",paste("max = ", 
                                           minmax(medium$difference)[2]))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +

  scel_aes +
  scel_theme +
  theme(strip.text.x = element_text(),
        strip.text.y = element_text())

medium_plot_nti <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = medium$nearest.taxon.index) +
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("o",paste("max = ", 
                                           round(minmax(medium$nearest.taxon.index)[2],2)))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +
  ntgrad+
  scel_aes +
  scel_theme +
  theme(strip.text.x = element_text(),
        strip.text.y = element_text())

#larges

large_plot_sp <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = large$species_phy) +
  spgrad +
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("d",paste("max = ", 
                                           minmax(large$species)[2]))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +

  scel_aes +
  scel_theme +
  right_theme +
  theme(strip.text.x = element_text(),
        strip.text.y = element_text())+
  ggtitle('large species')

large_plot_kt <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = large$karyotype_phy) +
  ktgrad +
  
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("h",paste("max = ",
                                           minmax(large$karyotype)[2]))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +

  scel_aes +
  scel_theme +
  right_theme +
  theme(strip.text.x = element_text(),
        strip.text.y = element_text())

large_plot_diff <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = large$difference_phy) +
  difgrad +
  
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("l",paste("max = ",
                                           minmax(large$difference)[2]))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +
  scel_aes +
  scel_theme +
  right_theme +
  theme(strip.text.x = element_text(),
        strip.text.y = element_text())

large_plot_nti <- ggplot() +
  geom_sf(data = world, fill = "white")+ theme_bw()+
  geom_spatraster(data = large$nearest.taxon.index) +
  geom_text(data = data.frame(x = c(-120, -120), y = c(45,12), 
                              text = c("p",paste("max = ", 
                                           round(minmax(large$nearest.taxon.index)[2],2)))),
            aes(x = x, y = y, label = text), size = 3, hjust = "left") +
  ntgrad+
  scel_aes +
  scel_theme +
  right_theme +
  theme(strip.text.x = element_text(),
        strip.text.y = element_text())


#Spatially explicit regression correlations####
get_spatreg_slopes <- function(filename) {
  models <- readRDS(filename)
  #run this line on only the small dataset to generate a histogram of R2 values
  models_simple_rsq<- sapply(models$ls.nospat, function(x){
    with(summary(x$simplecorr), 1 - deviance/null.deviance)
    })
  hist(models_simple_rsq)
  
  models_simple <- sapply(models$ls.nospat, function(x){
    x$simplecorr$coefficients[2]
  })
  models_nti <- sapply(models$ls.nospat, function(x){
    x$nticorr$coefficients[2:4]
  })
  
  models_spat <- sapply(models$ls.error , function(x){
    try(x$errorSAR$coefficients[2:4])
  })
  gc()
  if(typeof(models_spat) == "list"){
    models_spat <- models_spat[sapply(models_spat, length) == 3]
    models_spat <- sapply(models_spat, function(x){x[1:3]})
  }
  
  sp_coef <- data.frame(
    value = c(models_simple[2:1001], #the first entry is the observed data
                models_nti[1,2:1001], #all subsequent entries are from modeled data
                models_spat[1, 2:101]),
    model = c(rep("simple",1000),
              rep("sp*nti",1000),
              rep("errorSAR", 100)))
  observed <- data.frame(
    value = c(models_simple[1], #the first entry is the observed data
              models_nti[1,1], #all subsequent entries are from modeled data
              models_spat[1,1]),
    model = c("simple","sp*nti","errorSAR"))
  
  pvals <- data.frame(p_sp = c(length(which(models_simple[2:1001]>models_simple[1]))/1000,
                        length(which(models_nti[1,2:1001]>models_nti[1,1]))/1000,
                        length(which(models_spat[1,2:101]>models_spat[1,1]))/100),
                      p_nti = c(NA,
                               length(which(models_nti[2,2:1001]>models_nti[2,1]))/1000,
                               length(which(models_spat[2,2:101]>models_spat[2,1]))/100),
                      model = c("simple","sp*nti","errorSAR"))
    
  return(list(sp_coef = sp_coef, observed = observed, pvals = pvals))
}

#correlation data####

cor_aes <- c(scale_x_continuous(
  breaks = c(-1,-0.5,0,0.5,1,1.5, 2), labels = c('-1','-0.5','0','0.5','1','1.5','2'),
  limits = c(-1,2), expand = c(0, 0)))
cor_theme <- theme_bw() + theme(panel.grid.major.y = element_blank(),
                   panel.grid.minor.y = element_blank(),
                   panel.grid.minor.x = element_blank(),
                   axis.title.x = element_text("karyotype coefficient"),
                   axis.title.y = element_blank(),
                   axis.text.y = element_blank(),
                   axis.ticks = element_blank(),
                   legend.position = "none",
                   aspect.ratio= 0.5)

cor_colors <- c(simple = "#aaaaaa",
                `sp*nti` = "#44aa55",
                errorSAR = "#10ccdaff")
cor_lty <- c(simple = 2, `sp*nti` = 1, errorSAR = 1)

# getpvals <-function(df,cor){
#   reg = length(which(df[which(df[,1]=="kt_coef"),2]>cor[1,1]))/1000
#   phy = length(which(df[which(df[,1]=="kt_coef.phy"),2]>cor[2,1]))/1000
#   spa = length(which(df[which(df[,1]=="kt_coef.sp.phy"),2]>cor[3,1]))/100
#   return(data.frame(reg.p= reg, reg.coef = round(cor[1,1],3),
#               phy.p = phy, phy.coef = round(cor[2,1],3),
#               physp.p = spa, physp.coef = round(cor[3,1],3)))
# }


#follow this example####
kt_df <- get_spatreg_slopes("Results/kt_div_allmodels.RDS")
small_df <- get_spatreg_slopes("Results/small_allmodels.RDS") #
medium_df <- get_spatreg_slopes("Results/medium_allmodels.RDS")
large_df <- get_spatreg_slopes("Results/large_allmodels.RDS")

pvals <- rbind(kt_df$pvals,small_df$pvals,medium_df$pvals,large_df$pvals) %>% 
  mutate(subset = c("all","all","all",
                    "small","small","small",
                    "medium","medium","medium",
                    "large","large","large"))
pvals$holm_bonferroni_p_sp <- p.adjust(pvals$p_sp, "holm")
pvals$holm_bonferroni_p_nti <- p.adjust(pvals$p_nti, "holm")
write.csv(pvals, 'Results/regression_values.csv')

#plot density plots
kt_dens <- ggplot() + 
  geom_density(data = kt_df$sp_coef , 
               aes(x=value, 
                   group = model, 
                   color = model, 
                   linetype = model),
    fill = "#cccccc55",
               linewidth = 0.5) +
  geom_vline(data = kt_df[[2]], aes(xintercept = value, 
                                color = model, 
                                linetype = model),
             linewidth = 0.5) + 
  geom_text(data = data.frame(x = -0.8, density = 4.5, 
                              text = "q"),
            aes(x = x, y = density, label = text), size = 3, hjust = "left", vjust = "top") +
  scale_color_manual(values = cor_colors) + 
  scale_linetype_manual(values = cor_lty) + cor_aes + 
  theme_bw() + theme(panel.grid.major.y = element_blank(),
                     panel.grid.minor.y = element_blank(),
                     panel.grid.minor.x = element_blank(),
                     axis.title.x = element_text("karyotype coefficient"),
                     axis.title.y = element_text("density", angle = 90),
                     axis.text.y = element_blank(),
                     axis.ticks = element_blank(),
                     legend.position = "none",
                     aspect.ratio= 0.5)+
  
  xlab("species coefficient")



small_dens <- ggplot() + 
  geom_density(data = small_df$sp_coef , 
               aes(x=value, 
                   group = model, 
                   color = model, 
                   linetype = model),
               fill = "#cccccc55",
               linewidth = 0.5) +
  geom_vline(data = small_df$observed , aes(xintercept = value, 
                                    color = model, 
                                    linetype = model),
             linewidth = 0.5) + 
  geom_text(data = data.frame(x = -0.8, y = 1.5, 
                              text = "r"),
            aes(x = x, y = y, label = text), size = 3, hjust = "left", vjust = "top") +
  scale_color_manual(values = cor_colors) + 
  scale_linetype_manual(values = cor_lty) + cor_aes + cor_theme + 
  theme(axis.title.y = element_blank()) +
  xlab("species coefficient")


medium_dens <- ggplot() + 
  geom_density(data = medium_df$sp_coef , 
               aes(x=value, 
                   group = model, 
                   color = model, 
                   linetype = model),
               fill = "#cccccc55",
               linewidth = 0.5) +
  geom_vline(data = medium_df$observed , aes(xintercept = value, 
                                            color = model, 
                                            linetype = model),
             linewidth = 0.5) + 
  geom_text(data = data.frame(x = -0.8, y = 2.6, 
                              text = "s"),
            aes(x = x, y = y, label = text), size = 3, hjust = "left", vjust = "top") +
  scale_color_manual(values = cor_colors) + 
  scale_linetype_manual(values = cor_lty) + cor_aes + cor_theme + 
  theme(axis.title.y = element_blank()) +
  xlab("species coefficient")

large_dens <- ggplot() + 
  geom_density(data = large_df$sp_coef , 
               aes(x=value, 
                   group = model, 
                   color = model, 
                   linetype = model),
               fill = "#cccccc55",
               linewidth = 0.5) +
  geom_vline(data = large_df$observed , aes(xintercept = value, 
                                             color = model, 
                                             linetype = model),
             linewidth = 0.5) + 
  geom_text(data = data.frame(x = -0.8, y = 2.1, 
                              text = "t"),
            aes(x = x, y = y, label = text), size = 3, hjust = "left", vjust = "top") +
  scale_color_manual(values = cor_colors) + 
  scale_linetype_manual(values = cor_lty) + cor_aes + cor_theme + 
  theme(legend.position = "right")+
  theme(axis.title.y = element_blank()) +
  xlab("species coefficient")




# pvals <- rbind(kt_df$pvals,small_df$pvals,medium_df$pvals,large_df$pvals) %>% 
#   mutate(subset = c("all","all","all",
#            "small","small","small",
#            "medium","medium","medium",
#            "large","large","large"))
# write.csv(pvals, 'Results/regression_values.csv')

library('patchwork')

big_grid <- (fullset_plot_sp / fullset_plot_kt / fullset_plot_diff /fullset_plot_nti / kt_dens) |
  (small_plot_sp / small_plot_kt / small_plot_diff /small_plot_nti / small_dens) |
  (medium_plot_sp / medium_plot_kt / medium_plot_diff / medium_plot_nti / medium_dens) |
  (large_plot_sp / large_plot_kt / large_plot_diff /large_plot_nti / large_dens) +
  plot_annotation(tag_levels = 'A')
dev.off()
gc()
big_grid

ggsave("Plots/Maps&Correlations-multiple_kts.pdf",big_grid, width = 8, height = 8, units = "in")
ggsave("Plots/Maps&Correlations-multiple_kts.png",big_grid, width = 8, height = 8, units = "in")
