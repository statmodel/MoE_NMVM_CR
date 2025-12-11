# ============================
# Interval-Censored Regression under SMSN families (SN, ST, SCN)
# Observed-likelihood maximization (CML) via optim()
# Returns: list(Abetas, sigma2, shape, sd, nu, loglik, loglikT, aic, bic, edc, iter, n)
# ============================

# ---- Utilities ----
.logit <- function(p) log(p/(1-p))
.invlogit <- function(eta) 1/(1+exp(-eta))
.pos <- function(x) ifelse(x > 0, x, .Machine$double.eps)

phi <- function(z) dnorm(z)
Phi <- function(z) pnorm(z)

# Skew-normal: pdf, cdf with Azzalini "alpha" (shape)
dsn_SN <- function(y, mu, sigma, alpha) {
  z <- (y - mu)/sigma
  2 * dnorm(z) * pnorm(alpha * z) / sigma
}
psn_SN <- function(y, mu, sigma, alpha) {
  # Owen’s T-free approximation using sn::psn if available; otherwise numeric
  if (requireNamespace("sn", quietly = TRUE)) {
    return(sn::psn(y, xi = mu, omega = sigma, alpha = alpha))
  } else {
    # Fallback: simple quadrature per point (slower for many points)
    sapply(y, function(yy) {
      integrate(function(t) dsn_SN(t, mu, sigma, alpha), -Inf, yy,
                rel.tol = 1e-7)$value
    })
  }
}

# Skew-t (Azzalini type): pdf/cdf via package 'sn' if available, else approximate loglik with sn::dst
dst_ST <- function(y, mu, sigma, alpha, nu) {
  if (!requireNamespace("sn", quietly = TRUE))
    stop("Package 'sn' is required for Skew-t (install.packages('sn')).")
  sn::dst(y, xi = mu, omega = sigma, alpha = alpha, nu = nu)
}
pst_ST <- function(y, mu, sigma, alpha, nu) {
  if (!requireNamespace("sn", quietly = TRUE))
    stop("Package 'sn' is required for Skew-t (install.packages('sn')).")
  sn::pst(y, xi = mu, omega = sigma, alpha = alpha, nu = nu)
}

# Scale-contaminated normal (SCN): 2-component scale mixture
# Params: eta = (w, c) with 0<w<1, c>1 (contamination scale)
# pdf = w * N(mu, sigma^2/c) + (1-w) * N(mu, sigma^2)
d_SCN <- function(y, mu, sigma, w, c) {
  w * dnorm(y, mu, sigma/sqrt(c)) + (1-w) * dnorm(y, mu, sigma)
}
p_SCN <- function(y, mu, sigma, w, c) {
  w * pnorm(y, mu, sigma/sqrt(c)) + (1-w) * pnorm(y, mu, sigma)
}

# ---- Log-likelihood for interval-censored regression ----
# Data encoding:
#  - For uncensored i: Ci=0, Li1=Li2= observed yi
#  - For interval-censored i: Ci=1, Li1 <= Yi <= Li2
#  - Left-censored: Li1 = -Inf; Right-censored: Li2 = +Inf
# X: n x p design matrix (with intercept if you want it)
# family: "SN","ST","SCN"
loglik_obs <- function(par, X, Li1, Li2, Ci, family) {
  n <- nrow(X)
  p <- ncol(X)
  
  # Unpack parameters by family
  if (family == "SN") {
    beta <- par[1:p]
    log_sigma <- par[p+1]; sigma <- exp(log_sigma)
    alpha <- par[p+2] # skewness (Azzalini alpha)
    mu <- as.vector(X %*% beta)
    
    # contributions
    dens <- dsn_SN(Li2, mu, sigma, alpha)  # when uncensored Li1=Li2
    cdf2 <- psn_SN(Li2, mu, sigma, alpha)
    cdf1 <- psn_SN(Li1, mu, sigma, alpha)
    contr <- ifelse(Ci==1, pmax(cdf2 - cdf1, .Machine$double.eps), pmax(dens, .Machine$double.eps))
    return(sum(log(contr)))
  }
  
  if (family == "ST") {
    beta <- par[1:p]
    log_sigma <- par[p+1]; sigma <- exp(log_sigma)
    alpha <- par[p+2]
    log_nu <- par[p+3]; nu <- exp(log_nu) + 2 # ensure nu>2
    mu <- as.vector(X %*% beta)
    
    dens <- dst_ST(Li2, mu, sigma, alpha, nu)
    cdf2 <- pst_ST(Li2, mu, sigma, alpha, nu)
    cdf1 <- pst_ST(Li1, mu, sigma, alpha, nu)
    contr <- ifelse(Ci==1, pmax(cdf2 - cdf1, .Machine$double.eps), pmax(dens, .Machine$double.eps))
    return(sum(log(contr)))
  }
  
  if (family == "SCN") {
    beta <- par[1:p]
    log_sigma <- par[p+1]; sigma <- exp(log_sigma)
    eta1 <- par[p+2]        # logit(w)
    w <- .invlogit(eta1)
    log_cminus1 <- par[p+3] # log(c-1) ensures c>1
    c <- exp(log_cminus1) + 1
    mu <- as.vector(X %*% beta)
    
    dens <- d_SCN(Li2, mu, sigma, w, c)
    cdf2 <- p_SCN(Li2, mu, sigma, w, c)
    cdf1 <- p_SCN(Li1, mu, sigma, w, c)
    contr <- ifelse(Ci==1, pmax(cdf2 - cdf1, .Machine$double.eps), pmax(dens, .Machine$double.eps))
    return(sum(log(contr)))
  }
  
  stop("Unknown family")
}

# Wrapper to minimize negative loglik
.negLL <- function(par, X, Li1, Li2, Ci, family) {
  val <- loglik_obs(par, X, Li1, Li2, Ci, family)
  if (!is.finite(val)) return(1e50)
  -val
}

# ---- Main fit function ----
fit_smsn_icr <- function(y = NULL, X, Li1, Li2, Ci,
                         family = c("SN","ST","SCN"),
                         start = NULL, control = list(maxit = 500, reltol = 1e-8),
                         hessian = TRUE) {
  
  family <- match.arg(family)
  n <- nrow(X); p <- ncol(X)
  
  # If raw y provided, encode as exact intervals:
  if (!is.null(y)) {
    Li1 <- y; Li2 <- y; Ci <- rep(0L, length(y))
  }
  
  # Initials
  if (is.null(start)) {
    # OLS on uncensored (if any), else midpoints
    idx_u <- which(Ci == 0)
    if (length(idx_u) >= p) {
      beta0 <- as.vector(solve(t(X[idx_u,])%*%X[idx_u,], t(X[idx_u,])%*%Li2[idx_u]))
    } else {
      mid <- ifelse(is.finite(Li1) & is.finite(Li2), 0.5*(Li1+Li2),
                    ifelse(is.infinite(Li1), Li2 - 1, Li1 + 1))
      beta0 <- as.vector(solve(t(X)%*%X, t(X)%*%mid))
    }
    # sigma via residuals (use uncensored if possible)
    mu0 <- as.vector(X %*% beta0)
    resid <- if (length(idx_u)>0) Li2[idx_u] - mu0[idx_u] else ( (ifelse(is.finite(Li2),Li2,mu0) - mu0) )
    sig0 <- max(sd(resid, na.rm=TRUE), 0.1)
    
    if (family == "SN") {
      par0 <- c(beta0, log(sig0), 0.1)  # alpha ~ 0.1
    } else if (family == "ST") {
      par0 <- c(beta0, log(sig0), 0.1, log(5-2))  # nu ~ 5
    } else { # SCN
      par0 <- c(beta0, log(sig0), .logit(0.2), log(3-1))  # w=0.2, c=3
    }
  } else par0 <- start
  
  # Optimize
  opt <- optim(par0, .negLL, X=X, Li1=Li1, Li2=Li2, Ci=Ci, family=family,
               control = c(list(fnscale=1), control), hessian = hessian, method="BFGS")
  
  parhat <- opt$par
  ll <- -opt$value
  
  # Unpack & report
  if (family == "SN") {
    beta <- parhat[1:p]
    sigma <- exp(parhat[p+1]); sigma2 <- sigma^2
    alpha <- parhat[p+2]
    nu <- NA
    k <- p + 2  # beta (p) + log_sigma + alpha
    shape <- alpha
  } else if (family == "ST") {
    beta <- parhat[1:p]
    sigma <- exp(parhat[p+1]); sigma2 <- sigma^2
    alpha <- parhat[p+2]
    nu <- exp(parhat[p+3]) + 2
    k <- p + 3  # + log_sigma + alpha + log_nu
    shape <- alpha
  } else { # SCN
    beta <- parhat[1:p]
    sigma <- exp(parhat[p+1]); sigma2 <- sigma^2
    w <- .invlogit(parhat[p+2])
    c <- exp(parhat[p+3]) + 1
    nu <- NA
    k <- p + 3
    shape <- c(w = w, c = c)  # گزارشِ پارامترهای شکل SCN
  }
  
  # Information criteria
  aic <- -2*ll + 2*k
  bic <- -2*ll + log(n)*k
  edc <- -2*ll + (log(log(n)))*k*2  # HQIC تقریباً: 2*k*log(log(n))  (EDC/HQIC)
  
  # sd (SEs) from Hessian if requested:
  if (hessian && !is.null(opt$hessian)) {
    H <- opt$hessian
    cov_par <- try(solve(H), silent = TRUE)
    if (inherits(cov_par, "try-error")) {
      desv <- rep(NA, length(parhat))
    } else {
      desv <- sqrt(pmax(diag(cov_par), 0))
    }
  } else {
    desv <- rep(NA, length(parhat))
  }
  
  # Construct loglik of complete-data (placeholder since CML used)
  loglikT <- NA_real_
  
  # Map SDs to reported order:
  names(desv) <- c(colnames(X), "log_sigma", if(family!="SCN") "alpha" else "logit_w",
                   if(family=="ST") "log_nu" else if(family=="SCN") "log(c-1)" )
  
  out <- list(
    Abetas = as.vector(beta),
    sigma2 = sigma2,
    shape  = shape,
    sd     = desv,
    nu     = nu,
    loglik = ll,
    loglikT = loglikT,
    aic = aic,
    bic = bic,
    edc = edc,
    iter = opt$counts[["function"]],
    n = n
  )
  class(out) <- paste0("fit_", family, "_ICR")
  return(out)
}

# ---- Convenience: build X with intercept if user gives a vector x ----
build_X <- function(x) {
  x <- as.numeric(x)
  cbind(Intercept = 1, x = x)
}

# ============================
# Example (simulate small SN data)
# ============================
# set.seed(123)
# n <- 300
# x <- runif(n,0,10)
# X <- build_X(x)
# beta <- c(1, 2)
# sigma <- 1
# alpha <- 1.2
# mu <- as.vector(X %*% beta)
# y  <- mu + rnorm(n,0,sigma) # (for quick test; true SN needs rSN, omitted)
# # Interval-encoding: say 20% interval-censored with width 0.5
# Ci <- rbinom(n,1,0.2)
# Li1 <- Li2 <- y
# w <- 0.5
# idx <- which(Ci==1)
# Li1[idx] <- y[idx] - w/2; Li2[idx] <- y[idx] + w/2
# fit <- fit_smsn_icr(X=X, Li1=Li1, Li2=Li2, Ci=Ci, family="SN")
# str(fit)
