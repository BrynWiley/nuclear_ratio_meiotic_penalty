library(compiler)
library(parallel)
Power <- function(x,y){x^y}
Power <- cmpfun(Power)

num_fixations <- 750
num_replicates <- 500
args <- commandArgs(trailingOnly = TRUE)
index <- as.numeric(args[1])
filename <- paste0("data/results_",index,".csv")

set.seed(index)


logistic <- function(x){
  1/(1+exp(-x))
}
logistic <- cmpfun(logistic)

realsim <- function(diffM,diffm,kappa,c,n){
  multiply=sample(c(-1,1),1)
  phim<- logistic(diffm*multiply)
  phiM<- logistic(diffM*multiply) 
  x1<-(-8 - kappa*Power(1 - 2*phiM,2) + c*(-1 + 2*phiM)*(-8 + kappa*(-1 + 2*phiM)))/(2.*(-8 + (-1 + c)*kappa*Power(1 - 2*phiM,2)))
  x1n <- as.integer(x1*n)-1
  x2n <- 1
  
  while(x2n != 0 & x1n!=0 ){

    x1 <- x1n/n
    x2 <- x2n/n
    x2p <- ((-8 - kappa*Power(1 - 2*phim,2) + c*(-1 + 2*phim)*(-8 + kappa*(-1 + 2*phim)))*x2)/(2.*((-8 + (-1 + c)*kappa*Power(1 - 2*phiM,2))*x1 + (-8 + (-1 + c)*kappa*Power(1 - 2*phim,2) - 8*c*phim + 8*c*phiM)*x2))
    x1p <- ((-8 - kappa*Power(1 - 2*phiM,2) + c*(-1 + 2*phiM)*(-8 + kappa*(-1 + 2*phiM)))*x1)/(2.*((-8 + (-1 + c)*kappa*Power(1 - 2*phiM,2))*x1 + (-8 + (-1 + c)*kappa*Power(1 - 2*phim,2) - 8*c*phim + 8*c*phiM)*x2))
    y1p <- 1-x2p-x1p

    output <- rmultinom(1,n,c(x1p,x2p,y1p))

    x1n<- output[1]
    x2n<- output[2]
    y1n<- output[3]

  }
  if(x2n==0){
    return(F)
  } else{
    return(T)
  }
}

#nu is VARIATION
simrun <- function(kappa,c,n,nu,replicates){
  diffs <- numeric(replicates)
  
  diffs[1]<-0
  for(i in 2:replicates){
    fixed=F
    while(!fixed){
      diffM=diffs[i-1]
      diffm=diffM+rnorm(1,mean=0,sd=sqrt(nu))
      fixed=realsim(diffM,diffm,kappa,c,n)
      if(fixed){
        diffs[i]<-diffm
      }
    }
  }
  return(diffs)
}

simwrapper<- function(params){
  results=simrun(params$kappa,params$c,params$n,params$nu,num_fixations)
  toreturn=data.frame(result=tail(results,1),
	kappa=params$kappa,
	c=params$c,
	n=params$n,
	nu=params$nu)
  write.table(toreturn, filename, sep = ",", col.names = !file.exists(filename), append = T)
  
}


paramlist=list()
i=1


for(kappa in c(-1,-2,-4,-6,-8)){
  for(c in c(0,0.05,0.1,0.15,0.2)){
    for(n in c(7500)){
      for(nu in c(0.1,0.01)){
        paramlist[[i]]=list(kappa=kappa,c=c,n=n,nu=nu)
        i=i+1
      }
    }
  }
}
kappa=paramlist[[index]]$kappa
c=paramlist[[index]]$c
n=paramlist[[index]]$n
nu=paramlist[[index]]$nu

paramlist=list()
i=1

for(replicate in 1:num_replicates){
 paramlist[[i]]=list(runNumber=replicate,kappa=kappa,c=c,n=n,nu=nu)
 i=i+1
}
mclapply(paramlist,simwrapper,mc.cores=10)
