
rm(list=ls())

WD.PATH  <- file.path(getwd(), "Functions")
source(file.path(WD.PATH,  "Additional.r"))
source(file.path(WD.PATH,  "GHST-mix-censored.r"))
source(file.path(WD.PATH,  "NIG-mix-censored.r"))
source(file.path(WD.PATH,  "NMVBS-mix-censored.r"))
source(file.path(WD.PATH,  "NMVL-mix-censored.r"))
source(file.path(WD.PATH,  "VG-mix-censored.r"))
source(file.path(WD.PATH,  "SL-mix-censored.r"))

source(file.path(WD.PATH, "Moment_SMSNT.r"))
source(file.path(WD.PATH, "Integral_nu_float.r"))
source(file.path(WD.PATH, "algEM.fmr.ST.crFinal.r"))  

source(file.path(WD.PATH, "fit_smsn_icr.r"))         

suppressPackageStartupMessages({
  library(MomTrunc)
  library(mixsmsn)
})

if (!requireNamespace("writexl", quietly = TRUE)) {
  install.packages("writexl")
}
library(writexl)

nrun    <- 500
nsize   <- c(100, 500, 1000)
cperc   <- c(0.075, 0.15, 0.35)   
outperc <- c(0.00, 0.02, 0.04, 0.06) 
g       <- 1   
p       <- 2   

beta0 <- 1
beta1 <- 2
sigma <- 1

rSAS <- function(n, mu, sigma, lambda, delta){
  z <- rnorm(n)
  mu + sigma * sinh((asinh(z) + lambda)/delta)
}
scenarios <- list(
  list(name="Mild skew & heavy tails", lambda=-0.5, delta=0.7),
  list(name="High skew & light tails", lambda= 1.2, delta=0.9),
  list(name="High skew & heavy tails", lambda= 1.2, delta=0.6)
)

safe_num <- function(x) ifelse(is.null(x) || length(x)==0 || is.na(x)[1], NA_real_, as.numeric(x)[1])
k_from_par <- function(obj){
  if (!is.null(obj$param)) return(length(unlist(obj$param)))
  parts <- c(obj$Abetas, obj$sigma2, obj$shape, obj$nu, obj$pii)
  parts <- parts[!sapply(parts, is.null)]
  if (length(parts)==0) return(NA_integer_)
  return(length(unlist(parts)))
}

fill_ic <- function(ll, k, n){
  if (is.na(ll) || is.na(k)) return(list(aic=NA_real_, bic=NA_real_, edc=NA_real_))
  aic <- 2*k - 2*ll
  bic <- log(n)*k - 2*ll
  edc <- 2*k*log(log(n)) - 2*ll
  list(aic=aic, bic=bic, edc=edc)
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

inject_outliers <- function(y, x, perc){
  n <- length(y)
  NCo <- floor(n*perc)
  if (NCo>0){
    INDo <- sort(sample(seq_len(n), NCo, replace=FALSE))
    y[INDo] <- -10  
  }
  y
}

predict_linear <- function(X, Abetas){
  as.vector(X %*% Abetas)
}

compute_mspe <- function(beta_hat, beta0_true, beta1_true, sigma_true, sc, n_test=2000){
  if (any(is.na(beta_hat))) return(NA_real_)
  Xtest <- cbind(1, runif(n_test, 0, 10))
  y_true <- beta0_true + beta1_true * Xtest[,2] + rSAS(n_test, 0, sigma_true, sc$lambda, sc$delta)
  y_pred <- as.vector(Xtest %*% beta_hat)
  sqrt(mean((y_pred - y_true)^2))
}

grab_metrics <- function(fit, n, beta_hat){
  # logLik
  ll <- NA_real_
  for (nm in c("loglike","loglik", "logLik", "ll", "lk", "loglikT")){
    if (!is.null(fit[[nm]])) { ll <- safe_num(fit[[nm]]); break }
  }
  # iter
  it <- NA_integer_
  for (nm in c("iter", "count", "iterations")){
    if (!is.null(fit[[nm]])) { it <- as.integer(safe_num(fit[[nm]])); break }
  }
  # AIC/BIC/EDC
  aic <- bic <- edc <- NA_real_
  for (nm in c("aic","AIC")) if (!is.null(fit[[nm]])) { aic <- safe_num(fit[[nm]]); break }
  for (nm in c("bic","BIC")) if (!is.null(fit[[nm]])) { bic <- safe_num(fit[[nm]]); break }
  for (nm in c("edc","EDC","hqic","HQIC","caic","CAIC")){
    if (!is.null(fit[[nm]])) { edc <- safe_num(fit[[nm]]); break }
  }
  if (is.na(aic) || is.na(bic) || is.na(edc)){
    k <- k_from_par(fit)
    ic <- fill_ic(ll, k, n)
    if (is.na(aic)) aic <- ic$aic
    if (is.na(bic)) bic <- ic$bic
    if (is.na(edc)) edc <- ic$edc
  }
  list(loglik=ll, aic=aic, bic=bic, edc=edc, iter=it)
}

all_results <- list()
row_id <- 0L

t_start <- Sys.time()
ptm <- proc.time()
out_file <- file.path(getwd(), "simulation_A_results.xlsx")
for (sc in scenarios){
  for (cp in cperc){
    for (op in outperc){
      for (n in nsize){
        
        for (run in seq_len(nrun)){
          
          X <- cbind(1, runif(n, 0, 10))
          y <- beta0 + beta1*X[,2] + rSAS(n, 0, sigma, sc$lambda, sc$delta)
          
          y_contam <- inject_outliers(y, X, op)
          
          cen <- induce_interval_censor(y_contam, cp)
          rho <- cen$rho; d1 <- cen$l1; d2 <- cen$l2
          w <- y_contam
          w[rho==1] <- NA_real_
          
          results_run <- list()
          method <- "GHST"
          t0 <- proc.time()
          res <- try(
            mix.reg.ST.EM.censor(
              w, X, d1, d2, typecensor="interval",
              beta=NULL, sigma2=NULL, lambda=NULL, nu=NULL, r=X, alpha=NULL,
              g=g, Class=NULL, p=p, error=1e-5, iter.max=500, Stp.rule="Log.like",
              error.est=FALSE, per=1, print=FALSE, fix.sigma=FALSE
            ),
            silent=TRUE
          )
          t1 <- proc.time()
          if (!inherits(res, "try-error")){
            beta_hat <- safe_num(res$beta)
            if (length(res$beta)>1) beta_hat <- res$beta else beta_hat <- res$beta
            mspe <- compute_mspe(beta_hat=beta_hat, beta0_true=beta0, beta1_true=beta1,
                                 sigma_true=sigma, sc=sc, n_test=2000)
            mets <- grab_metrics(res, n, beta_hat)
            row_id <- row_id + 1L
            all_results[[row_id]] <- data.frame(
              scenario = sc$name, n=n, censor=cp, outlier=op, run=run,
              method = method,beta0=beta_hat[1,],beta1=beta_hat[2,], 
              mspe = mspe,
              loglik = mets$loglik, aic = mets$aic, bic = mets$bic, edc = mets$edc,
              iter = mets$iter,
              time_sec = as.numeric((t1 - t0)[3]),
              stringsAsFactors = FALSE
            )
          }
          method <- "NIG"
          t0 <- proc.time()
          res <- try(
            mix.reg.nig.EM.censor(
              w, X, d1, d2, typecensor="interval",
              beta=NULL, sigma2=NULL, lambda=NULL, r=X, alpha=NULL, nu=NULL,
              g=g, Class=NULL, p=p, error=1e-5, iter.max=500, Stp.rule="Log.like",
              error.est=FALSE, per=1, print=FALSE, fix.sigma=FALSE
            ),
            silent=TRUE
          )
          t1 <- proc.time()
          if (!inherits(res, "try-error")){
            beta_hat <- if (!is.null(res$beta)) res$beta else rep(NA_real_, p)
            mspe <- compute_mspe(beta_hat, beta0, beta1, sigma, sc)
            mets <- grab_metrics(res, n, beta_hat)
            row_id <- row_id + 1L
            all_results[[row_id]] <- data.frame(
              scenario=sc$name, n=n, censor=cp, outlier=op, run=run,
              method=method, beta0=beta_hat[1,],beta1=beta_hat[2,], mspe=mspe,
              loglik=mets$loglik, aic=mets$aic, bic=mets$bic, edc=mets$edc,
              iter=mets$iter, time_sec=as.numeric((t1-t0)[3]),
              stringsAsFactors = FALSE
            )
          }
          method <- "NMVBS"
          t0 <- proc.time()
          res <- try(
            mix.reg.NMVBS.EM.censor(
              w, X, d1, d2, typecensor="interval",
              beta=NULL, sigma2=NULL, lambda=NULL, r=X, alpha=NULL, alpha2=NULL,
              g=g, Class=NULL, p=p, error=1e-5, iter.max=500, Stp.rule="Log.like",
              error.est=FALSE, per=1, print=FALSE, fix.sigma=FALSE
            ),
            silent=TRUE
          )
          t1 <- proc.time()
          if (!inherits(res, "try-error")){
            beta_hat <- if (!is.null(res$beta)) res$beta else rep(NA_real_, p)
            mspe <- compute_mspe(beta_hat, beta0, beta1, sigma, sc)
            mets <- grab_metrics(res, n, beta_hat)
            row_id <- row_id + 1L
            all_results[[row_id]] <- data.frame(
              scenario=sc$name, n=n, censor=cp, outlier=op, run=run,
              method=method, beta0=beta_hat[1,],beta1=beta_hat[2,],mspe=mspe,
              loglik=mets$loglik, aic=mets$aic, bic=mets$bic, edc=mets$edc,
              iter=mets$iter, time_sec=as.numeric((t1-t0)[3]),
              stringsAsFactors = FALSE
            )
          }
          method <- "NMVL"
          t0 <- proc.time()
          res <- try(
            mix.reg.NMVL.EM.censor(
              w, X, d1, d2, typecensor="interval",
              beta=NULL, sigma2=NULL, lambda=NULL, r=X, alpha=NULL, alpha2=NULL,
              g=g, Class=NULL, p=p, error=1e-5, iter.max=500, Stp.rule="Log.like",
              error.est=FALSE, per=1, print=FALSE, fix.sigma=FALSE
            ),
            silent=TRUE
          )
          t1 <- proc.time()
          if (!inherits(res, "try-error")){
            beta_hat <- if (!is.null(res$beta)) res$beta else rep(NA_real_, p)
            mspe <- compute_mspe(beta_hat, beta0, beta1, sigma, sc)
            mets <- grab_metrics(res, n, beta_hat)
            row_id <- row_id + 1L
            all_results[[row_id]] <- data.frame(
              scenario=sc$name, n=n, censor=cp, outlier=op, run=run,
              method=method, beta0=beta_hat[1,],beta1=beta_hat[2,], mspe=mspe,
              loglik=mets$loglik, aic=mets$aic, bic=mets$bic, edc=mets$edc,
              iter=mets$iter, time_sec=as.numeric((t1-t0)[3]),
              stringsAsFactors = FALSE
            )
          }
          method <- "VG"
          t0 <- proc.time()
          res <- try(
            mix.reg.VG.EM.censor(
              w, X, d1, d2, typecensor="interval",
              beta=NULL, sigma2=NULL, lambda=NULL, nu=NULL, r=X, alpha=NULL,
              g=g, Class=NULL, p=p, error=1e-5, iter.max=500, Stp.rule="Log.like",
              error.est=FALSE, per=1, print=FALSE, fix.sigma=FALSE
            ),
            silent=TRUE
          )
          t1 <- proc.time()
          if (!inherits(res, "try-error")){
            beta_hat <- if (!is.null(res$beta)) res$beta else rep(NA_real_, p)
            mspe <- compute_mspe(beta_hat, beta0, beta1, sigma, sc)
            mets <- grab_metrics(res, n, beta_hat)
            row_id <- row_id + 1L
            all_results[[row_id]] <- data.frame(
              scenario=sc$name, n=n, censor=cp, outlier=op, run=run,
              method=method, beta0=beta_hat[1,],beta1=beta_hat[2,], mspe=mspe,
              loglik=mets$loglik, aic=mets$aic, bic=mets$bic, edc=mets$edc,
              iter=mets$iter, time_sec=as.numeric((t1-t0)[3]),
              stringsAsFactors = FALSE
            )
          }
          method <- "SL"
          t0 <- proc.time()
          res <- try(
            mix.reg.SLap.EM.censor(
              w, X, d1, d2, typecensor="interval",
              beta=NULL, sigma2=NULL, lambda=NULL, r=X, alpha=NULL,
              g=g, Class=NULL, p=p, error=1e-5, iter.max=500, Stp.rule="Log.like",
              error.est=FALSE, per=1, print=FALSE, fix.sigma=FALSE
            ),
            silent=TRUE
          )
          t1 <- proc.time()
          if (!inherits(res, "try-error")){
            beta_hat <- if (!is.null(res$beta)) res$beta else rep(NA_real_, p)
            mspe <- compute_mspe(beta_hat, beta0, beta1, sigma, sc)
            mets <- grab_metrics(res, n, beta_hat)
            row_id <- row_id + 1L
            all_results[[row_id]] <- data.frame(
              scenario=sc$name, n=n, censor=cp, outlier=op, run=run,
              method=method, beta0=beta_hat[1,],beta1=beta_hat[2,], mspe=mspe,
              loglik=mets$loglik, aic=mets$aic, bic=mets$bic, edc=mets$edc,
              iter=mets$iter, time_sec=as.numeric((t1-t0)[3]),
              stringsAsFactors = FALSE
            )
          }
          method <- "Park-Normal"
          t0 <- proc.time()
          res <- try(
            EM.skewCens.mixR(cc=rho, y=y_contam, X, Abetas=NULL, sigma2=NULL, shape=NULL, pii=NULL,
                             nu=NULL, g=g, get.init=TRUE, criteria=TRUE, group=TRUE,
                             family="Normal", error=1e-5, iter.max=500, obs.prob=FALSE,
                             kmeans.param=NULL, aitken=TRUE, IM=TRUE),
            silent=TRUE
          )
          t1 <- proc.time()
          if (!inherits(res, "try-error")){
            beta_hat <- if (!is.null(res$Abetas)) res$Abetas else rep(NA_real_, p)
            mspe <- compute_mspe(beta_hat, beta0, beta1, sigma, sc)
            mets <- grab_metrics(res, n, beta_hat)
            row_id <- row_id + 1L
            all_results[[row_id]] <- data.frame(
              scenario=sc$name, n=n, censor=cp, outlier=op, run=run,
              method=method, beta0=beta_hat[1,],beta1=beta_hat[2,], mspe=mspe,
              loglik=mets$loglik, aic=mets$aic, bic=mets$bic, edc=mets$edc,
              iter=mets$iter, time_sec=as.numeric((t1-t0)[3]),
              stringsAsFactors = FALSE
            )
          }
          method <- "Park-T"
          t0 <- proc.time()
          res <- try(
            EM.skewCens.mixR(cc=rho, y=y_contam, X, Abetas=NULL, sigma2=NULL, shape=NULL, pii=NULL,
                             nu=4, g=g, get.init=TRUE, criteria=TRUE, group=TRUE,
                             family="T", error=1e-5, iter.max=500, obs.prob=FALSE,
                             kmeans.param=NULL, aitken=TRUE, IM=TRUE),
            silent=TRUE
          )
          t1 <- proc.time()
          if (!inherits(res, "try-error")){
            beta_hat <- if (!is.null(res$Abetas)) res$Abetas else rep(NA_real_, p)
            mspe <- compute_mspe(beta_hat, beta0, beta1, sigma, sc)
            mets <- grab_metrics(res, n, beta_hat)
            row_id <- row_id + 1L
            all_results[[row_id]] <- data.frame(
              scenario=sc$name, n=n, censor=cp, outlier=op, run=run,
              method=method, beta0=beta_hat[1,],beta1=beta_hat[2,], mspe=mspe,
              loglik=mets$loglik, aic=mets$aic, bic=mets$bic, edc=mets$edc,
              iter=mets$iter, time_sec=as.numeric((t1-t0)[3]),
              stringsAsFactors = FALSE
            )
          }
          method <- "Park-SN"
          t0 <- proc.time()
          res <- try(
            EM.skewCens.mixR(cc=rho, y=y_contam, X, Abetas=NULL, sigma2=NULL, shape=NULL, pii=NULL,
                             nu=NULL, g=g, get.init=TRUE, criteria=TRUE, group=TRUE,
                             family="SN", error=1e-5, iter.max=500, obs.prob=FALSE,
                             kmeans.param=NULL, aitken=TRUE, IM=TRUE),
            silent=TRUE
          )
          t1 <- proc.time()
          if (!inherits(res, "try-error")){
            beta_hat <- if (!is.null(res$Abetas)) res$Abetas else rep(NA_real_, p)
            mspe <- compute_mspe(beta_hat, beta0, beta1, sigma, sc)
            mets <- grab_metrics(res, n, beta_hat)
            row_id <- row_id + 1L
            all_results[[row_id]] <- data.frame(
              scenario=sc$name, n=n, censor=cp, outlier=op, run=run,
              method=method, beta0=beta_hat[1,],beta1=beta_hat[2,], mspe=mspe,
              loglik=mets$loglik, aic=mets$aic, bic=mets$bic, edc=mets$edc,
              iter=mets$iter, time_sec=as.numeric((t1-t0)[3]),
              stringsAsFactors = FALSE
            )
          }
          method <- "Park-ST"
          t0 <- proc.time()
          res <- try(
            EM.skewCens.mixR(cc=rho, y=y_contam, X, Abetas=NULL, sigma2=NULL, shape=NULL, pii=NULL,
                             nu=4, g=g, get.init=TRUE, criteria=TRUE, group=TRUE,
                             family="ST", error=1e-5, iter.max=500, obs.prob=FALSE,
                             kmeans.param=NULL, aitken=TRUE, IM=TRUE),
            silent=TRUE
          )
          t1 <- proc.time()
          if (!inherits(res, "try-error")){
            beta_hat <- if (!is.null(res$Abetas)) res$Abetas else rep(NA_real_, p)
            mspe <- compute_mspe(beta_hat, beta0, beta1, sigma, sc)
            mets <- grab_metrics(res, n, beta_hat)
            row_id <- row_id + 1L
            all_results[[row_id]] <- data.frame(
              scenario=sc$name, n=n, censor=cp, outlier=op, run=run,
              method=method, beta0=beta_hat[1,],beta1=beta_hat[2,], mspe=mspe,
              loglik=mets$loglik, aic=mets$aic, bic=mets$bic, edc=mets$edc,
              iter=mets$iter, time_sec=as.numeric((t1-t0)[3]),
              stringsAsFactors = FALSE
            )
          }
          method <- "Gil-SN"
          t0 <- proc.time()
          res <- try(
            fit_smsn_icr(y_contam, X, d1, d2, rho, family="SN",
                         start=NULL, control=list(maxit=500, reltol=1e-8), hessian=FALSE),
            silent=TRUE
          )
          t1 <- proc.time()
          if (!inherits(res, "try-error")){
            beta_hat <- if (!is.null(res$Abetas)) res$Abetas else res$beta
            mspe <- compute_mspe(beta_hat, beta0, beta1, sigma, sc)
            ll <- safe_num(res$loglik)
            aic <- safe_num(res$aic); bic <- safe_num(res$bic); edc <- safe_num(res$edc)
            it  <- safe_num(res$iter)
            if (is.na(aic) || is.na(bic) || is.na(edc)){
              ic <- fill_ic(ll, k_from_par(res), n)
              if (is.na(aic)) aic <- ic$aic
              if (is.na(bic)) bic <- ic$bic
              if (is.na(edc)) edc <- ic$edc
            }
            row_id <- row_id + 1L
            all_results[[row_id]] <- data.frame(
              scenario=sc$name, n=n, censor=cp, outlier=op, run=run,
              method=method, beta0=beta_hat[1],beta1=beta_hat[2],mspe=mspe,
              loglik=ll, aic=aic, bic=bic, edc=edc,
              iter=as.integer(it), time_sec=as.numeric((t1-t0)[3]),
              stringsAsFactors = FALSE
            )
          }
          method <- "Gil-ST"
          t0 <- proc.time()
          res <- try(
            fit_smsn_icr(y_contam, X, d1, d2, rho, family="ST",
                         start=NULL, control=list(maxit=500, reltol=1e-8), hessian=FALSE),
            silent=TRUE
          )
          t1 <- proc.time()
          if (!inherits(res, "try-error")){
            beta_hat <- if (!is.null(res$Abetas)) res$Abetas else res$beta
            mspe <- compute_mspe(beta_hat, beta0, beta1, sigma, sc)
            ll <- safe_num(res$loglik)
            aic <- safe_num(res$aic); bic <- safe_num(res$bic); edc <- safe_num(res$edc)
            it  <- safe_num(res$iter)
            if (is.na(aic) || is.na(bic) || is.na(edc)){
              ic <- fill_ic(ll, k_from_par(res), n)
              if (is.na(aic)) aic <- ic$aic
              if (is.na(bic)) bic <- ic$bic
              if (is.na(edc)) edc <- ic$edc
            }
            row_id <- row_id + 1L
            all_results[[row_id]] <- data.frame(
              scenario=sc$name, n=n, censor=cp, outlier=op, run=run,
              method=method, beta0=beta_hat[1],beta1=beta_hat[2],mspe=mspe,
              loglik=ll, aic=aic, bic=bic, edc=edc,
              iter=as.integer(it), time_sec=as.numeric((t1-t0)[3]),
              stringsAsFactors = FALSE
            )
          }
          method <- "Gil-SCN"
          t0 <- proc.time()
          res <- try(
            fit_smsn_icr(y_contam, X, d1, d2, rho, family="SCN",
                         start=NULL, control=list(maxit=500, reltol=1e-8), hessian=FALSE),
            silent=TRUE
          )
          t1 <- proc.time()
          if (!inherits(res, "try-error")){
            beta_hat <- if (!is.null(res$Abetas)) res$Abetas else res$beta
            mspe <- compute_mspe(beta_hat, beta0, beta1, sigma, sc)
            ll <- safe_num(res$loglik)
            aic <- safe_num(res$aic); bic <- safe_num(res$bic); edc <- safe_num(res$edc)
            it  <- safe_num(res$iter)
            if (is.na(aic) || is.na(bic) || is.na(edc)){
              ic <- fill_ic(ll, k_from_par(res), n)
              if (is.na(aic)) aic <- ic$aic
              if (is.na(bic)) bic <- ic$bic
              if (is.na(edc)) edc <- ic$edc
            }
            row_id <- row_id + 1L
            all_results[[row_id]] <- data.frame(
              scenario=sc$name, n=n, censor=cp, outlier=op, run=run,
              method=method, beta0=beta_hat[1],beta1=beta_hat[2],mspe=mspe,
              loglik=ll, aic=aic, bic=bic, edc=edc,
              iter=as.integer(it), time_sec=as.numeric((t1-t0)[3]),
              stringsAsFactors = FALSE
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
}         

res_df <- do.call(rbind, all_results)
out_file <- file.path(getwd(), "simulation_A_results.xlsx")
writexl::write_xlsx(
  list(
    results = res_df
  ),
  path = out_file
)

summary_df <- aggregate(
  cbind(beta0, beta1, mspe, loglik, aic, bic, edc, time_sec) ~ scenario + n + censor + outlier + method,
  data = res_df,
  FUN = function(z) c(mean=mean(z, na.rm=TRUE), sd=sd(z, na.rm=TRUE))
)

out_file <- file.path(getwd(), "simulation_5A_results_summary.xlsx")
writexl::write_xlsx(
  list(
    results = summary_df
  ),
  path = out_file
)

print(proc.time() - ptm)
