#retrieve all models on observed data

retrieve_models<- function(filename, dset){
  f <- readRDS(filename)
  simple <-  f$ls.nospat[[1]]$simplecorr
  `sp*nti` = f$ls.nospat[[1]]$nticorr
  errorSAR = f$ls.error[[1]]$errorSAR
  
  df <- data.frame(subset = dset, 
                   model = c("simple","sp*nti","errorSAR"),
                   rsq_sp_McFadden = c(with(summary(simple), 1 - deviance/null.deviance),
                              with(summary(`sp*nti`), 1 - deviance/null.deviance),
                              NA),
                   intercept = c(simple$coefficients[1],
                                 `sp*nti`$coefficients[1],
                                 errorSAR$coefficients[1]),
                   sp = c(simple$coefficients[2],
                          `sp*nti`$coefficients[2],
                          errorSAR$coefficients[2]),
                   nti = c(NA,
                          `sp*nti`$coefficients[3],
                          errorSAR$coefficients[3]),
                   sp_x_nti = c(NA,
                                `sp*nti`$coefficients[4],
                                errorSAR$coefficients[4]),
                   lambda = c(NA, NA, errorSAR$lambda),
                   AIC = c(simple$aic,`sp*nti`$aic, AIC(errorSAR)))
  return(df)
}
kt <- retrieve_models("Results/kt_div_allmodels.RDS","all")
sm <- retrieve_models("Results/small_allmodels.RDS","small")
med <- retrieve_models("Results/medium_allmodels.RDS","medium")
large <- retrieve_models("Results/large_allmodels.RDS","large")

bigdf <- rbind(kt,sm,med,large)

write.csv(bigdf, file = "Results/RegressionStats.csv")
