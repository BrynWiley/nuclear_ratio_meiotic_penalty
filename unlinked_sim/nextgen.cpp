//This file contains untility functions used by sim.R

#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

//x1pp, x2pp, y1pp, and y2pp are all recursion equations from the mathematica notebook,
//converted into c++ code

// [[Rcpp::export]]
double x1pp(double c, double kappa, double phi, double x1,double x2, double y1, double y2, double r){
  return
  (((-1 + c)*r*x2*y1*(8 + kappa*pow(1 - 2*phi,2)) - x1*(8*y1 + y2*(-(c*(-1 + 2*phi)*(8 + kappa*(-1 + 2*phi))) - (-1 + r)*(8 + kappa*pow(1 - 2*phi,2)) + c*r*(8 + kappa*pow(1 - 2*phi,2)))))*
    pow(-8*x1*y1 - 8*x2*y1 - 8*x1*y2 - 8*x2*y2 + (-1 + c)*kappa*x2*y1*pow(1 - 2*phi,2) + (-1 + c)*kappa*x1*y2*pow(1 - 2*phi,2),-1))/2.;
  
  }

// [[Rcpp::export]]
double x2pp(double c, double kappa, double phi, double x1,double x2, double y1, double y2, double r){
  return
  ((-8*x2*y2 + (-1 + c)*r*x1*y2*(8 + kappa*pow(1 - 2*phi,2)) + x2*y1*(c*(-1 + 2*phi)*(-8 + kappa*(-1 + 2*phi)) + (-1 + r)*(8 + kappa*pow(1 - 2*phi,2)) - c*r*(8 + kappa*pow(1 - 2*phi,2))))*
    pow(-8*x1*y1 - 8*x2*y1 - 8*x1*y2 - 8*x2*y2 + (-1 + c)*kappa*x2*y1*pow(1 - 2*phi,2) + (-1 + c)*kappa*x1*y2*pow(1 - 2*phi,2),-1))/2.;
  }

// [[Rcpp::export]]
double y1pp(double c, double kappa, double phi, double x1,double x2, double y1, double y2, double r){
  return
  ((x2*y1*(c*(-1 + 2*phi)*(8 + kappa*(-1 + 2*phi)) + (-1 + r)*(8 + kappa*pow(1 - 2*phi,2)) - c*r*(8 + kappa*pow(1 - 2*phi,2))) + x1*(-8*y1 + (-1 + c)*r*y2*(8 + kappa*pow(1 - 2*phi,2))))*
    pow(-8*x1*y1 - 8*x2*y1 - 8*x1*y2 - 8*x2*y2 + (-1 + c)*kappa*x2*y1*pow(1 - 2*phi,2) + (-1 + c)*kappa*x1*y2*pow(1 - 2*phi,2),-1))/2.;
}

// [[Rcpp::export]]
double y2pp(double c, double kappa, double phi, double x1,double x2, double y1, double y2, double r){
  return
  ((-8*x2*y2 + x1*y2*(-8 + c*(-1 + 2*phi)*(-8 + kappa*(-1 + 2*phi)) - kappa*pow(1 - 2*phi,2)) + (-1 + c)*r*(x2*y1 - x1*y2)*(8 + kappa*pow(1 - 2*phi,2)))*pow(-8*x1*y1 - 8*x2*y1 - 8*x1*y2 - 8*x2*y2 + (-1 + c)*kappa*x2*y1*pow(1 - 2*phi,2) + (-1 + c)*kappa*x1*y2*pow(1 - 2*phi,2),-1))/2.;
}

//This is the actual simulation function

// [[Rcpp::export]]
bool sim(double c, double kappa, double phi, double r, int n){
  double nd=static_cast<double>(n);
  
  //begin with one new modifier allele on the MATA background
  double x1 = (nd-1);
  double x2 = 1;
  double y1 = nd;
  double y2 = 0;
  
  x1=x1/(2*nd);
  x2=x2/(2*nd);
  y1=y1/(2*nd);
  y2=y2/(2*nd);
  
  //run simulation while neither allele is fixed
  while(((x1+y1)>0) & ((x2+y2)>0)){
    
    //get expected proportions
    NumericVector probs = {x1pp(c,kappa, phi, x1,x2,y1,y2,r),
                       x2pp(c,kappa, phi, x1,x2,y1,y2,r),
                       y1pp(c,kappa, phi, x1,x2,y1,y2,r),
                       y2pp(c,kappa, phi, x1,x2,y1,y2,r)};
    
    IntegerVector outcome(4);
    
    //draw new numbers of each haplotype according to a 
    //multinomial distribution
    rmultinom(2*n,probs.begin(),4,outcome.begin());
    
    x1=static_cast<double>(outcome[0]);
    x2=static_cast<double>(outcome[1]);
    y1=static_cast<double>(outcome[2]);
    y2=static_cast<double>(outcome[3]);
    
    x1=x1/(2*nd);
    x2=x2/(2*nd);
    y1=y1/(2*nd);
    y2=y2/(2*nd);
    
    
  }
  
  //return false if the new modifier fixed, otherwise return true
  if((x1+y1) >0){
    return false;
  }else{
    return true;
  }
}

//function for getting bootstrap confidence intervals
//vec is a vector of "d" values
//num is the number of bootstraps

// [[Rcpp::export]]
Rcpp::NumericVector bootstrap_cpp(Rcpp::NumericVector vec, int num){
  Rcpp::NumericVector boot_stat(num);
  
  
  int n = vec.size();
  
  Rcpp::NumericVector ds(n);
  
  for(int i=0; i<num; i++){
    //sample with replacement
    ds=vec[Rcpp::floor(Rcpp::runif(n,0,n))];
    
    //get the sd of the bootstrap d values
    //(multiply by 2 to convert to hybrid d values)
    double var_d = Rcpp::var(ds);
    double sd_d=std::sqrt(var_d*2);
    
    //conver this to hybrid phi value minus 1/2 (nuclear ratio)
    Rcpp::NumericVector rnorm_draws=Rcpp::rnorm(5000,0,sd_d);
    Rcpp::NumericVector phis=(0.5-1/(1+Rcpp::exp(rnorm_draws)));
    
    //return absolute phi value difference from 1/2
    double abs_phi=Rcpp::mean(Rcpp::abs(phis));
    
    
    boot_stat[i] = abs_phi;
    
  }
  
  return boot_stat;
}
