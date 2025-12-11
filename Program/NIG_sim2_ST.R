rm(list=ls())
start.time <- Sys.time()
ptm<-proc.time()
#######------------import function  -------------#######
WD.PATH = paste(getwd(),"/Functions", sep = "")
source(paste(WD.PATH, '/Additional.r', sep = ""))
source(paste(WD.PATH, '/NIG-mix-censored.r', sep = ""))
#######------------parameter -------------#######
nrun = 100
nsize = 500
per=c(0.075,0.15,0.30)
g = 3 
q=2
p=2
beta0=matrix(c(-4, 4, 0, -2, 0, 4),ncol=g)
sigma20 = c(0.5, 1, 2)
lambda0 = c(2, 3, 4)
alpha0 = matrix(c(0,2, 13, 9),ncol=2,byrow=TRUE)
nu0 = cbind(3, 4, 5)
set.seed(110)
for(k in 1:length(per)){
  perc=per[k]
  n = nsize
  result11=matrix(NA,nrow=(3+p)*1,ncol=nrun)
  result12=matrix(NA,nrow=(3+p)*2+q*(2-1),ncol=nrun)
  result13=matrix(NA,nrow=(3+p)*3+q*(3-1),ncol=nrun)
  result14=matrix(NA,nrow=(3+p)*4+q*(4-1),ncol=nrun)
  result15=matrix(NA,nrow=(3+p)*5+q*(5-1),ncol=nrun)
  result21=result22=result23=result24=result25=matrix(NA,nrow=nsize,ncol=nrun*2)
  result31=result32=result33=result34=result35=matrix(NA,nrow=8,ncol=nrun)
  mis = 0
  l = 0
  i=0
  while(l <= (nrun - 1)){
    l = l + 1
    x=r=cbind(rep(1,nsize),runif(nsize,-2,2))
    out.N = r.mix.reg.SMSN(n,x,beta0, sigma20, lambda0, nu0, alpha0,r, family = "ST")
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
    censored_data <- data.frame(Y = y, W = w, rho = rho,Class = out.N$class)
    Out.NMVBS = mix.reg.nig.EM.censor(w, x,d1,d2,typecensor="left",beta=NULL, sigma2 = NULL,
                                      lambda = NULL,  r, alpha=NULL, nu=NULL,
                                      g = 1, Class = NULL, p=p, error = 0.00001,
                                      iter.max = 1000, Stp.rule = "Log.like", 
                                      error.est = F, per = 1, print = F, fix.sigma = F)
    
    result11[,l] = t(as.matrix(c(as.vector(Out.NMVBS$sigma2), as.vector(Out.NMVBS$lambda),                                
                                 as.vector(Out.NMVBS$beta), as.vector(Out.NMVBS$nu))))
    result21[,c(2*i+1,2*i+2)]=cbind(Out.NMVBS$group,  Class)
    result31[,l]=c(Out.NMVBS$loglike,Out.NMVBS$aic,Out.NMVBS$bic,Out.NMVBS$edc,Out.NMVBS$aic_c,Out.NMVBS$abic,Out.NMVBS$iter,Out.NMVBS$crite)
    Out.NMVBS = mix.reg.nig.EM.censor(w, x,d1,d2,typecensor="left",beta=NULL, sigma2 = NULL,
                                      lambda = NULL,  r, alpha=NULL, nu=NULL,
                                      g = 2, Class = NULL, p=p, error = 0.00001,
                                      iter.max = 1000, Stp.rule = "Log.like", 
                                      error.est = F, per = 1, print = F, fix.sigma = F)
    
    result12[,l] = t(as.matrix(c(as.vector(Out.NMVBS$sigma2), as.vector(Out.NMVBS$lambda), as.vector(Out.NMVBS$alpha),                                
                                 as.vector(Out.NMVBS$beta), as.vector(Out.NMVBS$nu))))
    result22[,c(2*i+1,2*i+2)]=cbind(Out.NMVBS$group,  Class)
    result32[,l]=c(Out.NMVBS$loglike,Out.NMVBS$aic,Out.NMVBS$bic,Out.NMVBS$edc,Out.NMVBS$aic_c,Out.NMVBS$abic,Out.NMVBS$iter,Out.NMVBS$crite)
    Out.NMVBS = mix.reg.nig.EM.censor(w, x,d1,d2,typecensor="left",beta=NULL, sigma2 = NULL,
                                      lambda = NULL,  r, alpha=NULL, nu=NULL,
                                      g = 3, Class = NULL, p=p, error = 0.00001,
                                      iter.max = 1000, Stp.rule = "Log.like", 
                                      error.est = F, per = 1, print = F, fix.sigma = F)
    result13[,l] = t(as.matrix(c(as.vector(Out.NMVBS$sigma2), as.vector(Out.NMVBS$lambda), as.vector(Out.NMVBS$alpha),                                 
                                 as.vector(Out.NMVBS$beta), as.vector(Out.NMVBS$nu))))
    result23[,c(2*i+1,2*i+2)]=cbind(Out.NMVBS$group,  Class)
    result33[,l]=c(Out.NMVBS$loglike,Out.NMVBS$aic,Out.NMVBS$bic,Out.NMVBS$edc,Out.NMVBS$aic_c,Out.NMVBS$abic,Out.NMVBS$iter,Out.NMVBS$crite)
    Out.NMVBS = mix.reg.nig.EM.censor(w, x,d1,d2,typecensor="left",beta=NULL, sigma2 = NULL,
                                      lambda = NULL,  r, alpha=NULL, nu=NULL,
                                      g = 4, Class = NULL, p=p, error = 0.00001,
                                      iter.max = 1000, Stp.rule = "Log.like", 
                                      error.est = F, per = 1, print = F, fix.sigma = F)
    result14[,l] = t(as.matrix(c(as.vector(Out.NMVBS$sigma2), as.vector(Out.NMVBS$lambda), as.vector(Out.NMVBS$alpha),                                 
                                 as.vector(Out.NMVBS$beta), as.vector(Out.NMVBS$nu))))
    result24[,c(2*i+1,2*i+2)]=cbind(Out.NMVBS$group,  Class)
    result34[,l]=c(Out.NMVBS$loglike,Out.NMVBS$aic,Out.NMVBS$bic,Out.NMVBS$edc,Out.NMVBS$aic_c,Out.NMVBS$abic,Out.NMVBS$iter,Out.NMVBS$crite)
    Out.NMVBS = mix.reg.nig.EM.censor(w, x,d1,d2,typecensor="left",beta=NULL, sigma2 = NULL,
                                      lambda = NULL,  r, alpha=NULL, nu=NULL,
                                      g = 5, Class = NULL, p=p, error = 0.00001,
                                      iter.max = 1000, Stp.rule = "Log.like", 
                                      error.est = F, per = 1, print = F, fix.sigma = F)
    result15[,l] = t(as.matrix(c(as.vector(Out.NMVBS$sigma2), as.vector(Out.NMVBS$lambda), as.vector(Out.NMVBS$alpha),                                 
                                 as.vector(Out.NMVBS$beta), as.vector(Out.NMVBS$nu))))
    result25[,c(2*i+1,2*i+2)]=cbind(Out.NMVBS$group,  Class)
    result35[,l]=c(Out.NMVBS$loglike,Out.NMVBS$aic,Out.NMVBS$bic,Out.NMVBS$edc,Out.NMVBS$aic_c,Out.NMVBS$abic,Out.NMVBS$iter,Out.NMVBS$crite)
    print(l)
    i=i+1
  }
  write.csv(result11, paste("Sim2_ST/NIG_result11_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  write.csv(result21, paste("Sim2_ST/NIG_result21_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  write.csv(result31, paste("Sim2_ST/NIG_result31_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  write.csv(result12, paste("Sim2_ST/NIG_result12_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  write.csv(result22, paste("Sim2_ST/NIG_result22_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  write.csv(result32, paste("Sim2_ST/NIG_result32_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  write.csv(result13, paste("Sim2_ST/NIG_result13_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  write.csv(result23, paste("Sim2_ST/NIG_result23_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  write.csv(result33, paste("Sim2_ST/NIG_result33_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  write.csv(result14, paste("Sim2_ST/NIG_result14_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  write.csv(result24, paste("Sim2_ST/NIG_result24_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  write.csv(result34, paste("Sim2_ST/NIG_result34_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  write.csv(result15, paste("Sim2_ST/NIG_result15_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  write.csv(result25, paste("Sim2_ST/NIG_result25_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  write.csv(result35, paste("Sim2_ST/NIG_result35_",per[k],".csv"), append = TRUE,row.names = F,col.names = F)
  print(per[k])
  
}
proc.time()-ptm
end.time <- Sys.time()
time.taken <- end.time - start.time
time.taken