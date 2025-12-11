rm(list=ls())
start.time <- Sys.time()
ptm<-proc.time()
#######------------import function  -------------#######
WD.PATH = paste(getwd(),"/Functions", sep = "")
source(paste(WD.PATH, '/Additional.r', sep = ""))
source(paste(WD.PATH, '/NMVBS-mix-censored.r', sep = ""))
#######------------parameter -------------#######
nrun = 500
nsize = 500
per=c(0.075,0.30)
outl=c(0,0.02,0.04,0.06)
g = 2
q=2
p=2
beta0=matrix(c(0, 1, 0, -1),ncol=g)
sigma20 = c(0.5, 0.5)
lambda0 = c(0.5,1.5)
alpha0 = matrix(c(0,10),ncol=1,byrow=TRUE)
nu0 = cbind(4,5)
set.seed(25)
for(k in 1:length(per)){
  perc=per[k]
  n=nsize
  for(jj in 1:length(outl)){
    pero=outl[jj]
    result1=matrix(NA,nrow=(3+p)*g+q*(g-1),ncol=nrun)
    result2=matrix(NA,nrow=nsize,ncol=nrun*2)
    result3=matrix(NA,nrow=8,ncol=nrun)
    mis = 0
    l = 0
    i=0
    while(l <= (nrun - 1)){
      l = l + 1
      x=r=cbind(rep(1,nsize),runif(nsize,-1,1))
      out.N = r.mix.reg.SMSN(n,x,beta0, sigma20, lambda0, nu0, alpha0,r, family = "ESN")
      Class = out.N$class
      y = out.N$y
      NC=floor(n*perc)+1
      IND=sort(sample(1:n, NC, replace = FALSE))
      w=y
      w[IND]=NA
      u1=runif(NC,0,1)
      u2=runif(NC,0,1)
      d1=apply(cbind(y[IND]-u1,y[IND]+u2-1),1,max)
      d2=apply(cbind(y[IND]+u2,y[IND]-u1+1),1,min)
      rho=rep(0,n)
      rho[IND]=1
      NCo=floor(n*pero)+1
      INDo=sort(sample(1:n, NCo, replace = FALSE))
      w[INDo]=-3
      censored_data <- data.frame(Y = y, W = w, rho = rho,Class = out.N$class)
      Out.NMVBS = mix.reg.NMVBS.EM.censor(w, x,d1,d2,typecensor="left",beta=NULL, sigma2 = NULL,
                                          lambda = NULL,  r, alpha=NULL, alpha2=NULL,
                                          g = g, Class = NULL, p=p, error = 0.00001,
                                          iter.max = 1000, Stp.rule = "Log.like", 
                                          error.est = F, per = 1, print = F, fix.sigma = F)
      result1[,l] = t(as.matrix(c(as.vector(Out.NMVBS$sigma2), as.vector(Out.NMVBS$lambda), as.vector(Out.NMVBS$alpha),
                                  as.vector(Out.NMVBS$beta), as.vector(Out.NMVBS$alpha2))))
      result2[,c(2*i+1,2*i+2)]=cbind(Out.NMVBS$group,  Class)
      result3[,l]=c(Out.NMVBS$loglike,Out.NMVBS$aic,Out.NMVBS$bic,Out.NMVBS$edc,Out.NMVBS$aic_c,Out.NMVBS$abic,Out.NMVBS$iter,Out.NMVBS$crite)
      print(l)
      i=i+1
    }
    write.csv(result1, paste("Sim3_ESN/NMVBS_result1_",per[k],pero,".csv"), append = TRUE,row.names = F,col.names = F)
    write.csv(result2, paste("Sim3_ESN/NMVBS_result2_",per[k],pero,".csv"), append = TRUE,row.names = F,col.names = F)
    write.csv(result3, paste("Sim3_ESN/NMVBS_result3_",per[k],pero,".csv"), append = TRUE,row.names = F,col.names = F)
    print(outl[jj])
  }
  print(per[k])
}
proc.time()-ptm
end.time <- Sys.time()
time.taken <- end.time - start.time
time.taken 