rm(list= ls())

library(tidyverse)
library(xtable)

# path donde guardamos las bd
path <- "DataSim_sc1/"


############################ Functions ############################ 
SimPOSM <- function(n, q, SetCov, H, alpha, phi, beta, covariables, phi1.iszero = TRUE, repar = TRUE, Approx.start.values = FALSE, 
                    method = "BFGS", Data = FALSE, Resultslist = FALSE, OSM = FALSE, Do.fit = TRUE, 
                    fileData, fileFit, subIndex){
  
  #### Compute the probability
  BetaX <- matrix(NA, nrow = n, ncol = H)
  for(i in 1:n){
    for(h in 1:H){
      NumCol <- which(SetCov == h)
      BetaX[i,h] <- sum(beta[NumCol] * covariables[i,NumCol])
    }
  }
  
  PhiBetaX <- matrix(1, nrow = n, ncol = q)
  for(k in 2:q){
    PhiBetaX[,k] <- exp(alpha[k] + apply(BetaX, 1, function(x) sum(x * phi[k,])))
  }
  if(any(is.na(PhiBetaX))){
    stop("There is some PhiBetaX Inf")
  }
  
  prob <- round(PhiBetaX / rowSums(PhiBetaX),10)
  if(any(is.na(prob))){
    stop("There is some probability Inf")
  }
  
  #### Compute Y
  Y <- apply(prob, 1, function(x) which(rmultinom(1,size = 1,prob = x) == 1))
  
  D <- cbind(Y, covariables) %>% 
    as.data.frame()
  
  if(Do.fit){
    fit <- try(POSM_Laia(D = D, response = c("Y"), covariates = colnames(covariables), SetCov = SetCov, phi1.iszero = phi1.iszero,
                         repar = repar, Approx.start.values = Approx.start.values, method = method), silent = TRUE)
    if(class(fit) == "try-error"){
      OUT <- cbind(table(D$Y), round(prop.table(table(D$Y))*100,2))
    } else {
      if(Resultslist){
        OUT <- NULL
        if(Data){
          OUT$Data <- D
        }
        
        OUT$TabY <- cbind(table(D$Y), round(prop.table(table(D$Y))*100,2))
        
        OUT$alpha <- fit$alpha[,1]
        OUT$SE.alpha <- fit$alpha[,2]
        
        OUT$phi <- fit$phi[,1:H]
        OUT$SE.phi <- fit$phi[,H+1:H]
        
        OUT$beta <- fit$beta[,1]
        OUT$SE.beta <- fit$beta[,2]
        
      } else {
        OUT <- c(table(D$Y), round(prop.table(table(D$Y))*100,2), fit$alpha[,1], fit$alpha[,2], as.vector(fit$phi[,1:H]), 
                 as.vector(fit$phi[,H+1:H]), fit$beta[,1], fit$beta[,2], as.vector(fit$phi.beforeRep[,1:H]), as.vector(fit$phi.beforeRep[,H+1:H]))
        
      }
      
      
      if(OSM){
        fitOSM <- OSM_Laia(D = D, response = c("Y"), covariates = colnames(covariables), phi1.iszero = phi1.iszero,
                           repar = repar, Approx.start.values = Approx.start.values, method = method)
        if(Resultslist){
          OUT$OSM_alpha <- fitOSM$alpha[,1]
          OUT$OSM_SE.alpha <- fitOSM$alpha[,2]
          
          OUT$OSM_phi <- fitOSM$phi[,1]
          OUT$OSM_SE.phi <- fitOSM$phi[,2]
          
          OUT$OSM_beta <- fitOSM$beta[,1]
          OUT$OSM_SE.beta <- fitOSM$beta[,2]
          
        } else {
          MenoslogLikelihood <- fit$MenoslogLikelihood < fitOSM$MenoslogLikelihood
          AIC <- fit$AIC < fitOSM$AIC
          BIC <- fit$BIC < fitOSM$BIC
        }
        OUT <- c(OUT, fitOSM$alpha[,1], fitOSM$alpha[,2], fitOSM$phi[,1], fitOSM$phi[,2], fitOSM$beta[,1], fitOSM$beta[,2],
                 MenoslogLikelihood=MenoslogLikelihood, AIC = AIC, BIC = BIC)
      }
      
    }
  } else {
    # OUT <- ifelse(comp, round(prop.table(table(D$Y))*100,2), D)
    # OUT <- cbind(table(D$Y), round(prop.table(table(D$Y))*100,2))
    # OUT <- round(prop.table(table(D$Y))*100,2)
    OUT <- D
  }
  
  
  return(OUT)
  
}

##################### Example: Scenario 1 UnifUnif ##################### 
sc <- 1
cov <- "UnifUnif"

q <- 3
SetCov <- c(1,2)
H <- 2

phi <- cbind(c(0,0.4,0.7,1),c(0, 0.5,0.8, 1))
alpha <- c(0, 0.3, 0.1, -0.2)

beta <- c(0.5, -0.5)

n <- 50
X1 <- runif(n, min = 0, max = 10)
X2 <- runif(n, min = 0, max = 10)
covariables <- cbind(X1,X2)
S <- ncol(covariables)

Sim <- lapply(1:200, function(i) SimPOSM(n = n, q = q,SetCov = SetCov, H = H, alpha = alpha, phi = phi, beta = beta, 
                                                 covariables = covariables, OSM = FALSE,Do.fit = FALSE))
saveRDS(Sim, file = paste0(path, "Sim_sc", sc, "_n",n, "_", cov, ".rds"))


