
##------------------------------------------------------##
##----- mixture of normal ARCH model -------------------##
##------------------------------------------------------##
mix.reg.norm.EM.censor <- function(y, x, d1=NULL, d2=NULL, typecensor=c("none","right","left","interval"), beta=NULL, sigma2 = NULL, 
                                   g = NULL, r, alpha=NULL, Class = NULL,
                                   error = 0.00001,p=NULL, iter.max = 100, 
                                   Stp.rule = c("Log.like", "Atiken"), 
                                   error.est = F, per = 1, print = T, fix.sigma = F)
{
  if(isTRUE(print)){
    cat(paste(rep("-", 70), sep = "", collapse = ""), "\n")
    cat('Finite mixture of normally-based reg model','\n')
  }
  
  if(typecensor=="right"){
    n = length(y)
    ind=which(is.na(y))
    y[which(is.na(y))]=d1
  }else if(typecensor=="left"){
    n = length(y)
    ind=which(is.na(y))
    y[which(is.na(y))]=d2
  }else if(typecensor=="interval"){
    n = length(y)
    ind=which(is.na(y))
    yd1=yd2=y
    yd1[which(is.na(y))]=d1
    yd2[which(is.na(y))]=d2
  }else{
    n = length(y)
  }
  
  if(is.null(sigma2) || is.null(alpha) || is.null(beta) ){
    
    class = Class
    if(is.null(g) && is.null(class) ) 
      stop("The model is not specified correctly.\n")
    if(!is.null(class)){
      tt = table(Class)
      if(g == 0 || max(as.numeric(labels(tt)$Class)) != g) 
        g = max(as.numeric(labels(tt)$Class))
    }
    
    if(is.null(class)) {
      minMaxScaler <- function(data) {  
        return ((data - min(data)) / (max(data) - min(data)))  
      }
      if(typecensor=="interval"){
        classd1= kmeans(minMaxScaler(yd1),g)[[1]]
        classd2= kmeans(minMaxScaler(yd2),g)[[1]]
      }
      else{
        class= kmeans(minMaxScaler(y),g)[[1]]
      }
    }
    library(moments)
    if(typecensor=="interval"){
      betad1=betad2=matrix(NA,p,g)
      sigma2d1=sigma2d2=rep(0,0)
      for(j in 1:g){
        betad1[,j]=solve(t(x[classd1==j,])%*%x[classd1==j,])%*%t(x[classd1==j,])%*%yd1[classd1==j]
        betad2[,j]=solve(t(x[classd2==j,])%*%x[classd2==j,])%*%t(x[classd2==j,])%*%yd2[classd2==j]
        sigma2d1[j]=var(yd1[classd1==j]-x[classd1==j,]%*%betad1[,j])
        sigma2d2[j]=var(yd2[classd2==j]-x[classd2==j,]%*%betad2[,j])
      }
      pI = table(classd1)/n
      CC=1/pI[g]
      rstar=apply(r,2,mean)
      q=length(rstar)
      al<-function(par){
        ll=par[1]
        for(i in 2:(q-1)){
          ll=ll+par[i]*rstar[i]
        }
        ll=CC
      }
      opt<- nlminb(rep(1,q), al, lower = rep(0.01, q), 
                   upper = rep(20, q), control = list(iter.max = 2000))
      alpha=opt$par
      alpha=matrix(rep(alpha,g-1),ncol=(g-1))
      alphad1=alphad2=alpha
    }
    else{
      beta=matrix(NA,p,g)
      sigma2=rep(0,0)
      for(j in 1:g){
        beta[,j]=solve(t(x[class==j,])%*%x[class==j,])%*%t(x[class==j,])%*%y[class==j]
        sigma2[j]=var(y[class==j]-x[class==j,]%*%beta[,j])
      }
      pI = table(class)/n
      CC=1/pI[g]
      rstar=apply(r,2,mean)
      q=length(rstar)
      al<-function(par){
        ll=par[1]
        for(i in 2:(q-1)){
          ll=ll+par[i]*rstar[i]
        }
        ll=CC
      }
      opt<- nlminb(rep(1,q), al, lower = rep(0.01, q), 
                   upper = rep(20, q), control = list(iter.max = 2000))
      alpha=opt$par
      alpha=matrix(rep(alpha,g-1),ncol=(g-1))
    }
  }else{
    class = Class
    if(is.null(g) && is.null(class) ) 
      stop("The model is not specified correctly.\n")
    if(!is.null(class)){
      tt = table(Class)
      if(g == 0 || max(as.numeric(labels(tt)$Class)) != g) 
        g = max(as.numeric(labels(tt)$Class))
    }
    
    if(is.null(class)) {
      minMaxScaler <- function(data) {  
        return ((data - min(data)) / (max(data) - min(data)))  
      }
      if(typecensor=="interval"){
        classd1= kmeans(minMaxScaler(yd1),g)[[1]]
        classd2= kmeans(minMaxScaler(yd2),g)[[1]]
      }
      else{
        class= kmeans(minMaxScaler(y),g)[[1]]
      }
    }
    library(moments)
    if(typecensor=="interval"){
      betad1=betad2=beta
      sigma2d1=sigma2d2=sigma2
      pI = table(classd1)/n
      CC=1/pI[g]
      alphad1=alphad2=alpha
    }
    else{
      beta=beta
      sigma2=sigma2
      pI = table(class)/n
      CC=1/pI[g]
      alpha=alpha
    }
    
  }
  
  g = length(pI)
  
  
  ##------------------------------------------------------##
  ##-------- PDF of mix-normal distribution --------------##
  ##------------------------------------------------------##
  d.Norm.mix <- function(y, x, beta, sigma2, r, alpha,class, log = F)
  {
    g = length(sigma2)
    sigma = sqrt(sigma2)
    PDF = 0
    for(j in 1:g){
      Cent=y[class==j]-x[class==j,]%*%beta[,j]
      rnew=r[class==j,]
      for(i in 1:length(Cent)){
        if(j!=g) pI=c(exp(rnew[i,]%*%alpha[,j])/(1+sum(c(exp(t(alpha)%*%rnew[i,])))))
        if(j==g) pI=c(1/(1+sum(c(exp(t(alpha)%*%rnew[i,])))))
        PDF = PDF + pI* dnorm(Cent[i],0, sigma[j], log = F)
      }
    }
    Out = sum(PDF)
    Out[which(Out == 0)] <- .Machine$double.xmin
    ifelse(log == T, return(log(Out)), return(Out))
  }
  
  start.time = Sys.time()
  if(typecensor=="interval"){
    lkd1 = sum(d.Norm.mix(yd1, x, betad1, sigma2d1, r, alpha, classd1, log = T))
    lkd2 = sum(d.Norm.mix(yd2, x, betad2, sigma2d2, r, alpha, classd2, log = T))
    lk=c(lkd1,lkd2)
    beta=list(betad1,betad2)[which.max(lk)][[1]]
    sigma2=list(sigma2d1,sigma2d2)[which.max(lk)][[1]]
    class=list(classd1,classd2)[which.max(lk)][[1]]
    lk = lk.old=lk[which.max(lk)][[1]]
  }else{
    lk = lk.old = sum(d.Norm.mix(y, x, beta, sigma2, r, alpha, class, log = T))
  }
  criterio  <- 1
  count  <- 0
  if(isTRUE(print)){
    cat(paste(rep("-", 70), sep = "", collapse = ""), "\n")
    cat("iter =", count, "\t logli.old=",  lk.old, "\n")
    cat(paste(rep("-", 70), sep = "", collapse = ""), "\n")
  }
  repeat
  {
    count = count + 1
    if(typecensor=="interval"){
      tal = matrix(0,n, g)
      for(j in 1:g){
        for(i in which(class==j)){
          e=x[i,]%*%beta[,j]
          pI=c(exp(t(alpha)%*%r[i,])/(1+sum(c(exp(t(alpha)%*%r[i,])))))
          pI=c(pI,c(1/(1+sum(c(exp(t(alpha)%*%r[i,]))))))
          if(yd1[i]==yd2[i]) tal[i, j] = pI[j] * dnorm(y[i]-e, sqrt(sigma2[j]), log= F)
          else tal[i, j] = pI[j] * dnorm(yd2[i]-e, 0,sqrt(sigma2[j]), log= F)-pI[j] * dnorm(yd1[i]-e, 0,sqrt(sigma2[j]), log= F)
        }
      }
    }else{
      tal = matrix(0,n, g)
      for(j in 1:g){
        for(i in which(class==j)){
          e=x[i,]%*%beta[,j]
          pI=c(exp(t(alpha)%*%r[i,])/(1+sum(c(exp(t(alpha)%*%r[i,])))))
          pI=c(pI,c(1/(1+sum(c(exp(t(alpha)%*%r[i,]))))))
          tal[i, j] = pI[j] * (dnorm(y[i]-e, 0,sqrt(sigma2[j]), log= F))
        }
      }
    }
    for(k in 1:n) if(all(tal[k,] == 0)) tal[k,] = .Machine$double.xmin
    tal = tal/rowSums(tal)
    class=apply(tal, 1, which.max)
    if(typecensor=="interval"){
      SSd1=SSd2 = 0
      for (j in 1:g)
      {
        ### M-step: 
        
        betad1[,j]=solve(t(x[class==j,])%*%x[class==j,])%*%t(x[class==j,])%*%(yd1[class==j])
        betad2[,j]=solve(t(x[class==j,])%*%x[class==j,])%*%t(x[class==j,])%*%(yd2[class==j])
        
        Centd1=c(yd1[class==j]-betad1[,j]%*%t(x[class==j,]))
        Centd2=c(yd2[class==j]-betad2[,j]%*%t(x[class==j,]))
        
        bbd1 = (Centd1)^2 
        sigma2d1[j] = sum( bbd1 ) / sum(tal[, j])
        bbd2 = (Centd2)^2 
        sigma2d2[j] = sum( bbd2 ) / sum(tal[, j])
        if(fix.sigma){
          SSd1 = sum(bbd1) + SSd1
          SSd2 = sum(bbd2) + SSd2
        } 
        
        ss=0
        for(i in 1:n) ss=ss+(tal[i, j]-c(exp(t(alpha)%*%r[i,])/(1+sum(c(exp(t(alpha)%*%r[i,])))))[j])*r[i,]
        if(j!=g) alpha[,j]=((4/sum(diag(r%*%t(r))))*ss)+alpha[,j]
      }
      
      if(fix.sigma){
        sigma2d1 = rep(SSd1/(n), g)
        sigma2d2 = rep(SSd2/(n), g)
      } 
      
      lkd1.new = sum(d.Norm.mix(yd1, x, betad1, sigma2d1, r, alpha, class, log = T))
      lkd2.new = sum(d.Norm.mix(yd2, x, betad2, sigma2d2, r, alpha, class, log = T))
      lk.new=c(lkd1.new,lkd2.new)
      beta=list(betad1,betad2)[which.max(lk.new)][[1]]
      sigma2=list(sigma2d1,sigma2d2)[which.max(lk.new)][[1]]
      lk.new=lk.new[which.max(lk.new)][[1]]
    }else{
      SS = 0
      for (j in 1:g)
      {
        ### M-step: 
        
        beta[,j]=solve(t(x[class==j,])%*%x[class==j,])%*%t(x[class==j,])%*%(y[class==j])
        
        Cent=c(y[class==j]-beta[,j]%*%t(x[class==j,]))
        
        bb = (Cent)^2 
        sigma2[j] = sum( bb ) / sum(tal[, j])
        if(fix.sigma) SS = sum(bb) + SS
        
        ss=0
        for(i in 1:n) ss=ss+(tal[i, j]-c(exp(t(alpha)%*%r[i,])/(1+sum(c(exp(t(alpha)%*%r[i,])))))[j])*r[i,]
        if(j!=g) alpha[,j]=((4/sum(diag(r%*%t(r))))*ss)+alpha[,j]
      }
      
      if(fix.sigma) sigma2 = rep(SS/(n), g)
      
      lk.new = sum(d.Norm.mix(y, x, beta, sigma2, r, alpha, class, log = T))
      
    }
    sigma2
    if(is.nan(lk.new)) {
      lk.new = lk.old
      break
    }
    
    lk = c(lk, lk.new)
    if(Stp.rule == "Log.like") criterio = (lk.new - lk.old)/abs(lk.old)
    else { criterio = Stop.rule(lk) }
    
    diff = lk.new -lk.old
    if(count %% per == 0 || is.na(diff))
    {
      if(isTRUE(print)){
        cat('iter =', count, '\t logli =', lk.new, '\t diff =', 
            diff, Stp.rule, "'s diff =", criterio, '\n')
        cat(paste(rep("-", 60), sep = "", collapse = ""), "\n")
      }
    }
    
    if(criterio < error | count == iter.max) break
    lk.old = lk.new
  }
  
  # End of the estimation process
  lk         <- lk.new
  end.time        <- Sys.time()
  time.taken      <- end.time - start.time
  
  
  m <- g * (nrow(beta) + 1) + nrow(alpha)*(g-1) 
  if(fix.sigma) m = m - g + 1
  
  aic = -2 * lk + 2 * m
  bic = -2 * lk + log(n-p) * m
  edc = -2 * lk + 0.2 * sqrt(n) * m
  aic_c = -2 * lk + 2 * n * m / (n -p- m - 1)
  abic  = -2 * lk + m * log((n-p + 2) / 24)
  
  Group = apply(tal, 1, which.max)
  
  if(!is.null(Class)){
    true.clus = Class
    km.clus = Group
    tab = table(true.clus, km.clus)
    MCR = 1 - sum(diag(tab))/sum(tab)
    RII = aricode :: clustComp(km.clus, true.clus)
    
    obj.out = list( time = time.taken, group = Group, m = m,
                    sigma2 = sigma2, beta = beta, alpha=alpha, loglike = lk, aic = aic,
                    bic = bic, edc = edc, aic_c = aic_c, abic = abic,
                    iter = count, MCR = MCR, similarity = t(as.matrix(RII)), 
                    cross_class = tab, Zij = tal, 
                    convergence = criterio < error, crite = criterio)
  }else{obj.out <-
    list( time = time.taken, group = Group, m = m, 
          sigma2 = sigma2, beta = beta, alpha=alpha, loglike = lk, aic = aic, 
          bic = bic, edc = edc, aic_c = aic_c, abic = abic,
          iter = count, convergence = criterio < error, 
          crite = criterio)} 
  obj.out
}

