library("Rcpp")
#This cpp file contains functions for individual simulations
sourceCpp("nextgen.cpp")
library(compiler)

#list of simulation results
results<-list()
i=1

set.seed(12345)

#loop over simulation parameters
for(c in c(0,0.05,0.1,0.15,0.2,0.25,0.3)){
  for(kappa in c(-1,-2,-4,-8)){
    for(nu in c(0.1,0.01)){
      for(r in c(1/2)){
        
        #Draw a set of new modifier alleles (d values)
        ds <- rnorm(500000,mean=0,sd=sqrt(nu))
        #Convert these to actual nuclear ratios
        phis <- 1/(1+exp(-ds))
        #Determine which of these fixes by running a single simulation
        #(sim() is from nextgen.cpp)
        fixes <- sapply(1:500000,function(X){
          sim(c,kappa,phis[X],r,7500)})
        
        #determine the variance in change of d value after a single mutation
        #(diffusion coefficient)
        changes <- fixes*ds
        var_d=var(changes)
        
        #convert this to nuclear ratios in hybrid offspring
        rnorm_draws=rnorm(5000,mean=0,sd=sqrt(var_d*2))
        abs_diff=mean(abs(1/2-1/(1+exp(-rnorm_draws))))
        
        
        #get confidence intervals for the nuclear ratios in offspring
        abs_diffs <- bootstrap_cpp(changes,50000)
        quantiles <- quantile(abs_diffs,probs=c(0.025,0.975))
        print(quantiles)
        results[[i]]<-c(c,kappa,nu,r,abs_diff,max(quantiles),min(quantiles))
        print(results[[i]])
        i=i+1
      }
    }
  }
}

#write results
df <- as.data.frame(do.call(rbind,results))
colnames(df)<-c("c","kappa","nu","r","abs_diff","upper","lower")

library(tidyverse)

write_csv(df,"unlinked_sim_results.csv")

