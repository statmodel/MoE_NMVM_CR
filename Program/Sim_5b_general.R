rm(list=ls())

WD.PATH  <- file.path(getwd(), "Functions")
source(file.path(WD.PATH, "Additional.r"))
source(file.path(WD.PATH, "GHST-mix-censored.r"))
source(file.path(WD.PATH, "NIG-mix-censored.r"))
source(file.path(WD.PATH, "NMVBS-mix-censored.r"))
source(file.path(WD.PATH, "NMVL-mix-censored.r"))
source(file.path(WD.PATH, "VG-mix-censored.r"))
source(file.path(WD.PATH, "SL-mix-censored.r"))

source(file.path(WD.PATH, "Moment_SMSNT.r"))
source(file.path(WD.PATH, "Integral_nu_float.r"))
source(file.path(WD.PATH, "algEM.fmr.ST.crFinal.r"))  # Park (2024)

suppressPackageStartupMessages({
  library(MomTrunc)
  library(mixsmsn)
  library(mclust)   
  library(writexl)  
})

nrun    <- 500
nsize   <- c(100, 500, 1000)
cperc   <- c(0.075, 0.15, 0.35)
outperc <- c(0.00, 0.02, 0.04, 0.06)
g       <- 2   
p       <- 2   

alpha1 <- c(3, -0.7)   
beta1  <- c(0, 2)
beta2  <- c(2, -1.5)

sas_params <- list(
  comp1 = list(sigma=1.0, lambda=-0.5, delta=0.7),
  comp2 = list(sigma=0.5, lambda= 1.2, delta=0.9)
)

rSAS <- function(n, mu, sigma, lambda, delta){
  z <- rnorm(n)
  mu + sigma * sinh((asinh(z) + lambda)/delta)
}

induce_interval_censor <- function(y, perc){
  n <- length(y)
  NC <- floor(n*perc)
  IND <- if (NC>0) sort(sample(seq_len(n), NC, replace=FALSE)) else integer(0)
  rho <- rep(0L, n)
  if (NC>0){
    sdy <- sd(y)
    rho[IND] <- 1L
    l1 <- y[IND] - sdy
    l2 <- y[IND] + sdy
  }
  list(rho=rho, l1=l1, l2=l2, IND=IND)
}

inject_outliers <- function(y, perc){
  n <- length(y)
  NCo <- floor(n*perc)
  if (NCo>0){
    INDo <- sort(sample(seq_len(n), NCo, replace=FALSE))
    y[INDo] <- -20
  }
  y
}

compute_mspe_moe <- function(beta_est, alpha, beta_true, sas_params, n_test=2000){
  Xtest <- cbind(1, runif(n_test, 0, 10))
  pi1 <- exp(alpha[1] + alpha[2]*Xtest[,2])/(1+exp(alpha[1] + alpha[2]*Xtest[,2]))
  pi2 <- 1-pi1
  
  y_true <- numeric(n_test)
  comp_test <- rbinom(n_test, 1, pi1)+1
  for (i in 1:n_test){
    if (comp_test[i]==1){
      mu <- beta1[1] + beta1[2]*Xtest[i,2]
      y_true[i] <- mu + rSAS(1, 0, sas_params$comp1$sigma, sas_params$comp1$lambda, sas_params$comp1$delta)
    } else {
      mu <- beta2[1] + beta2[2]*Xtest[i,2]
      y_true[i] <- mu + rSAS(1, 0, sas_params$comp2$sigma, sas_params$comp2$lambda, sas_params$comp2$delta)
    }
  }
  
  if (is.null(beta_est)) return(NA_real_)
  y_pred <- rowSums(cbind(pi1,pi2) * (Xtest %*% beta_est))
  sqrt(mean((y_true - y_pred)^2))
}

compute_ari <- function(true_class, est_class){
  adjustedRandIndex(true_class, est_class)
}

all_results <- list()
row_id <- 0L

t_start <- Sys.time()
ptm <- proc.time()
out_file <- file.path(getwd(), "simulation_B_results.xlsx")

for (cp in cperc){
  for (op in outperc){
    for (n in nsize){
      for (run in seq_len(nrun)){
        X <- cbind(1, runif(n, 0, 10))
        pi1 <- exp(alpha1[1] + alpha1[2]*X[,2])/(1+exp(alpha1[1] + alpha1[2]*X[,2]))
        pi2 <- 1-pi1
        pis <- cbind(pi1,pi2)
        
        comp <- apply(pis, 1, function(p) sample(1:2, 1, prob=p))
        y <- numeric(n)
        for (i in 1:n){
          if (comp[i]==1){
            mu <- beta1[1] + beta1[2]*X[i,2]
            y[i] <- mu + rSAS(1, 0, sas_params$comp1$sigma, sas_params$comp1$lambda, sas_params$comp1$delta)
          } else {
            mu <- beta2[1] + beta2[2]*X[i,2]
            y[i] <- mu + rSAS(1, 0, sas_params$comp2$sigma, sas_params$comp2$lambda, sas_params$comp2$delta)
          }
        }
        
        y <- inject_outliers(y, op)
        
        cen <- induce_interval_censor(y, cp)
        rho <- cen$rho; d1 <- cen$l1; d2 <- cen$l2
        w   <- y; w[rho==1] <- NA_real_
        
        t0 <- proc.time()
        res <- try(mix.reg.ST.EM.censor( w, X, d1, d2, typecensor="interval",
                                          beta=NULL, sigma2=NULL, lambda=NULL, nu=NULL, r=X, alpha=NULL,
                                          g=g, Class=NULL, p=p, error=1e-5, iter.max=500, Stp.rule="Log.like",
                                          error.est=FALSE, per=1, print=FALSE, fix.sigma=FALSE),
                   silent=TRUE)
        t1 <- proc.time()
        if(!inherits(res,"try-error")){
          mspe <- compute_mspe_moe(res$beta, alpha1, list(beta1=beta1,beta2=beta2), sas_params)
          ari  <- compute_ari(comp, res$group)
          all_results[[length(all_results)+1]] <- data.frame(
            n=n, censor=cp, outlier=op, run=run, method="GHST",
            mspe=mspe, ari=ari, loglik=res$loglik, aic=res$aic,
            bic=res$bic, edc=res$edc, iter=res$iter,
            time_sec = as.numeric((t1 - t0)[3])
          )
        }
        
        t0 <- proc.time()
        res <- try(mix.reg.nig.EM.censor(w, X, d1, d2, typecensor="interval",
                                          beta=NULL, sigma2=NULL, lambda=NULL, r=X, alpha=NULL, nu=NULL,
                                          g=g, Class=NULL, p=p, error=1e-5, iter.max=500, Stp.rule="Log.like",
                                          error.est=FALSE, per=1, print=FALSE, fix.sigma=FALSE),
                   silent=TRUE)
        t1 <- proc.time()
        if(!inherits(res,"try-error")){
          mspe <- compute_mspe_moe(res$beta, alpha1, list(beta1=beta1,beta2=beta2), sas_params)
          ari  <- compute_ari(comp, res$group)
          all_results[[length(all_results)+1]] <- data.frame(
            n=n, censor=cp, outlier=op, run=run, method="NIG",
            mspe=mspe, ari=ari, loglik=res$loglik, aic=res$aic,
            bic=res$bic, edc=res$edc, iter=res$iter,
            time_sec = as.numeric((t1 - t0)[3])
          )
        }
        
        t0 <- proc.time()
        res <- try(mix.reg.NMVBS.EM.censor(w, X, d1, d2, typecensor="interval",
                                            beta=NULL, sigma2=NULL, lambda=NULL, r=X, alpha=NULL, alpha2=NULL,
                                            g=g, Class=NULL, p=p, error=1e-5, iter.max=500, Stp.rule="Log.like",
                                            error.est=FALSE, per=1, print=FALSE, fix.sigma=FALSE),
                   silent=TRUE)
        t1 <- proc.time()
        if(!inherits(res,"try-error")){
          mspe <- compute_mspe_moe(res$beta, alpha1, list(beta1=beta1,beta2=beta2), sas_params)
          ari  <- compute_ari(comp, res$group)
          all_results[[length(all_results)+1]] <- data.frame(
            n=n, censor=cp, outlier=op, run=run, method="NMVBS",
            mspe=mspe, ari=ari, loglik=res$loglik, aic=res$aic,
            bic=res$bic, edc=res$edc, iter=res$iter,
            time_sec = as.numeric((t1 - t0)[3])
          )
        }
        
        t0 <- proc.time()
        res <- try(mix.reg.NMVL.EM.censor(w, X, d1, d2, typecensor="interval",
                                           beta=NULL, sigma2=NULL, lambda=NULL, r=X, alpha=NULL, alpha2=NULL,
                                           g=g, Class=NULL, p=p, error=1e-5, iter.max=500, Stp.rule="Log.like",
                                           error.est=FALSE, per=1, print=FALSE, fix.sigma=FALSE),
                   silent=TRUE)
        t1 <- proc.time()
        if(!inherits(res,"try-error")){
          mspe <- compute_mspe_moe(res$beta, alpha1, list(beta1=beta1,beta2=beta2), sas_params)
          ari  <- compute_ari(comp, res$group)
          all_results[[length(all_results)+1]] <- data.frame(
            n=n, censor=cp, outlier=op, run=run, method="NMVL",
            mspe=mspe, ari=ari, loglik=res$loglik, aic=res$aic,
            bic=res$bic, edc=res$edc, iter=res$iter,
            time_sec = as.numeric((t1 - t0)[3])
          )
        }
        
        t0 <- proc.time()
        res <- try(mix.reg.VG.EM.censor(w, X, d1, d2, typecensor="interval",
                                         beta=NULL, sigma2=NULL, lambda=NULL, nu=NULL, r=X, alpha=NULL,
                                         g=g, Class=NULL, p=p, error=1e-5, iter.max=500, Stp.rule="Log.like",
                                         error.est=FALSE, per=1, print=FALSE, fix.sigma=FALSE),
                   silent=TRUE)
        t1 <- proc.time()
        if(!inherits(res,"try-error")){
          mspe <- compute_mspe_moe(res$beta, alpha1, list(beta1=beta1,beta2=beta2), sas_params)
          ari  <- compute_ari(comp, res$group)
          all_results[[length(all_results)+1]] <- data.frame(
            n=n, censor=cp, outlier=op, run=run, method="VG",
            mspe=mspe, ari=ari, loglik=res$loglik, aic=res$aic,
            bic=res$bic, edc=res$edc, iter=res$iter,
            time_sec = as.numeric((t1 - t0)[3])
          )
        }
        
        t0 <- proc.time()
        res <- try(mix.reg.SLap.EM.censor(w, X, d1, d2, typecensor="interval",
                                           beta=NULL, sigma2=NULL, lambda=NULL, r=X, alpha=NULL,
                                           g=g, Class=NULL, p=p, error=1e-5, iter.max=500, Stp.rule="Log.like",
                                           error.est=FALSE, per=1, print=FALSE, fix.sigma=FALSE),
                   silent=TRUE)
        t1 <- proc.time()
        if(!inherits(res,"try-error")){
          mspe <- compute_mspe_moe(res$beta, alpha1, list(beta1=beta1,beta2=beta2), sas_params)
          ari  <- compute_ari(comp, res$group)
          all_results[[length(all_results)+1]] <- data.frame(
            n=n, censor=cp, outlier=op, run=run, method="SL",
            mspe=mspe, ari=ari, loglik=res$loglik, aic=res$aic,
            bic=res$bic, edc=res$edc, iter=res$iter,
            time_sec = as.numeric((t1 - t0)[3])
          )
        }
        
        t0 <- proc.time()
        res <- try(EM.skewCens.mixR(rho, y, X, Abetas=NULL, sigma2=NULL, shape=NULL, pii=NULL,
                                    nu=NULL, g=g, get.init=TRUE, criteria=TRUE, group=TRUE,
                                    family="Normal", error=1e-5, iter.max=500, obs.prob=FALSE,
                                    kmeans.param=NULL, aitken=TRUE, IM=TRUE),
                   silent=TRUE)
        t1 <- proc.time()
        if(!inherits(res,"try-error")){
          mspe <- compute_mspe_moe(res$Abetas, alpha1, list(beta1=beta1,beta2=beta2), sas_params)
          ari  <- compute_ari(comp, res$group)
          all_results[[length(all_results)+1]] <- data.frame(
            n=n, censor=cp, outlier=op, run=run, method="Park-Normal",
            mspe=mspe, ari=ari, loglik=res$loglik, aic=res$aic,
            bic=res$bic, edc=res$edc, iter=res$iter,
            time_sec = as.numeric((t1 - t0)[3])
          )
        }
        
        t0 <- proc.time()
        res <- try(EM.skewCens.mixR(rho,y,X, Abetas=NULL, sigma2=NULL, shape=NULL, pii=NULL,
                                    nu=4, g=g, get.init=TRUE, criteria=TRUE, group=TRUE,
                                    family="T", error=1e-5, iter.max=500, obs.prob=FALSE,
                                    kmeans.param=NULL, aitken=TRUE, IM=TRUE), silent=TRUE)
        t1 <- proc.time()
        if(!inherits(res,"try-error")){
          mspe <- compute_mspe_moe(res$Abetas, alpha1, list(beta1=beta1,beta2=beta2), sas_params)
          ari  <- compute_ari(comp, res$group)
          all_results[[length(all_results)+1]] <- data.frame(
            n=n, censor=cp, outlier=op, run=run, method="Park-T",
            mspe=mspe, ari=ari, loglik=res$loglik, aic=res$aic,
            bic=res$bic, edc=res$edc, iter=res$iter,
            time_sec = as.numeric((t1 - t0)[3])
          )
        }
        
        t0 <- proc.time()
        res <- try(EM.skewCens.mixR(rho,y,X,Abetas=NULL, sigma2=NULL, shape=NULL, pii=NULL,
                                    nu=NULL, g=g, get.init=TRUE, criteria=TRUE, group=TRUE,
                                    family="SN", error=1e-5, iter.max=500, obs.prob=FALSE,
                                    kmeans.param=NULL, aitken=TRUE, IM=TRUE), silent=TRUE)
        t1 <- proc.time()
        if(!inherits(res,"try-error")){
          mspe <- compute_mspe_moe(res$Abetas, alpha1, list(beta1=beta1,beta2=beta2), sas_params)
          ari  <- compute_ari(comp, res$group)
          all_results[[length(all_results)+1]] <- data.frame(
            n=n, censor=cp, outlier=op, run=run, method="Park-SN",
            mspe=mspe, ari=ari, loglik=res$loglik, aic=res$aic,
            bic=res$bic, edc=res$edc, iter=res$iter,
            time_sec = as.numeric((t1 - t0)[3])
          )
        }
        
        t0 <- proc.time()
        res <- try(EM.skewCens.mixR(rho,y,X,Abetas=NULL, sigma2=NULL, shape=NULL, pii=NULL,
                                    nu=4, g=g, get.init=TRUE, criteria=TRUE, group=TRUE,
                                    family="ST", error=1e-5, iter.max=500, obs.prob=FALSE,
                                    kmeans.param=NULL, aitken=TRUE, IM=TRUE), silent=TRUE)
        t1 <- proc.time()
        if(!inherits(res,"try-error")){
          mspe <- compute_mspe_moe(res$Abetas, alpha1, list(beta1=beta1,beta2=beta2), sas_params)
          ari  <- compute_ari(comp, res$group)
          all_results[[length(all_results)+1]] <- data.frame(
            n=n, censor=cp, outlier=op, run=run, method="Park-ST",
            mspe=mspe, ari=ari, loglik=res$loglik, aic=res$aic,
            bic=res$bic, edc=res$edc, iter=res$iter,
            time_sec = as.numeric((t1 - t0)[3])
          )
        }
        if (row_id %% 10 == 0) {
          res_df_tmp <- do.call(rbind, all_results)
          writexl::write_xlsx(list(results=res_df_tmp), path=out_file)
          cat("✅ Progress saved at row", row_id, "\n")
        }
      }
    }
  }
}

res_df <- do.call(rbind, all_results)
out_file <- file.path(getwd(), "simulation_B_results.xlsx")
writexl::write_xlsx(list(results=res_df), path=out_file)


summary_df <- aggregate(
  cbind(mspe,ari, loglik, aic, bic, edc, time_sec) ~  n + censor + outlier + method,
  data = res_df,
  FUN = function(z) c(mean=mean(z, na.rm=TRUE), sd=sd(z, na.rm=TRUE))
)

out_file <- file.path(getwd(), "simulation_5B_results_summary.xlsx")
writexl::write_xlsx(
  list(
    results = summary_df
  ),
  path = out_file
)

print(proc.time() - ptm)
