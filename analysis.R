#R File for creating figures

rm(list=ls())
library(tidyverse)
library(cowplot)




#formatting stuff for plots
plotstuff <- theme(
  axis.title.x=element_text(size=16),
  axis.title.y=element_text(size=16),
  axis.text.x=element_text(size=14),
  axis.text.y=element_text(size=14),
  legend.text=element_text(size=14),
  legend.title=element_text(size=16),
  strip.text=element_text(size=16)
)

#Figure 2
plot0 <- expand.grid(c=seq(0,0.3,0.01),kappa=c(8,4,2,1))%>%
  mutate(pred=1/2+2/(kappa)*c/(1-c))%>% #from equation (4)
  mutate(pred=if_else(pred>1,1,pred))%>% #Nuclear ratios cannot be > 1
  ggplot(aes(x=c,y=pred,color=factor(kappa)))+geom_line()+theme_bw()+
  plotstuff+labs(color=expression(kappa))+scale_color_viridis_d()+
  ylab(expression("ESS Nuclear ratio ("*phi[ESS]*")"))

ggsave("figs/fig2.jpg",plot0,width=8,heigh=6)

#Figure 3

#note that we make kappa negative, the simulations were run 
#with kappa defined as -kappa (changed in manuscript for clarity)
#we also have to define the column names in this function, because
#when the simulation was run in a multi-threaded environment the header was written
#in odd places
data <- read_csv("linked_sim/linked_sim_results.csv",col_types ="dddddd",
                 col_names = c("index","result","kappa","c","n","nu"))%>%
  filter(!is.na(kappa))%>%mutate(kappa=-kappa)

toplot1 <-data %>%
  filter(!is.na(c))%>%
  group_by(c,kappa,nu)%>%
  #derive bootstrap estimates
  group_modify(function(.data,.key){
    print(.key)
    
    phis=1/(1+exp(-.data$result))
    m=mean(abs(1/2-phis))
    
    means=sapply(1:5000,function(X){
      mean(abs(1/2-sample(phis,length(phis),replace=T)))
    })
    quantiles=quantile(means,prob=c(0.975,0.025))

    tibble(m=m,
           upper=max(quantiles),
           lower=min(quantiles),
           phis=phis,
           mp=mean(phis))
  })%>%
  mutate(nu=paste0("nu==",nu))

#Dataframe of predictions (from equation (7))
toplotpred <- expand.grid(c=seq(0,0.2,0.01),kappa=c(1,2,4,6,8),nu=c(0.10,0.01))%>%
  group_by(c,kappa,nu)%>%
  group_modify(function(.data,.key){
    v_expected <- -8*.key$c*sqrt(.key$nu)*sqrt(2/pi)/(-.key$kappa)
    rnorms2=rnorm(100000,mean=0,sd=sqrt(v_expected))
    phis2=1/(1+exp(-rnorms2))
    ex=mean(abs(1/2-phis2))
    
    
    tibble(ex=ex,
           ess=1/2+2/(-.key$kappa)*.key$c/(1-.key$c))
  })%>%
  mutate(nu=paste0("nu==",nu))


#Code for producing Figure 3
plot1 <-toplot1 %>%
  filter(kappa %in% c(2,8),c %in% c(0,0.05,0.1,0.15,0.2))%>%
  mutate(kappa=paste0("kappa==",kappa))%>%
  ggplot(aes(x=c,y=m+1/2))+
  geom_violin(aes(y=phis,group=c),width=0.025,color="black",scale="width")+
  geom_jitter(aes(y=phis),width=0.0025,size=0.25,color="black",alpha=0.25)+
  geom_point(color="red",size=2.5)+theme_bw()+
  geom_point(aes(y=mp),color="blue",size=2.5)+
  geom_errorbar(aes(x=c,ymax=upper+1/2,ymin=lower+1/2),width=0.02,color="red")+
  geom_line(data=toplotpred%>%filter(kappa%in%c(2,8),nu!="nu^{1/2}==0.05")%>%
              mutate(kappa=paste0("kappa==",kappa)),aes(y=ex+1/2),color="red")+
  scale_color_viridis_d()+facet_grid(nu~kappa,labeller = label_parsed)+plotstuff+
  ylab(expression("Nuclear ratio ("*phi*")"))

plot1

ggsave("figs/fig3.jpg",plot1,width=9,height=6)


#Figure 5

#Read in simulation data, get mean and confidence intervals for 
#fitnesses of hybrid offspring
data <- read_csv("unlinked_sim/unlinked_sim_results.csv")%>%
  mutate(kappa=-kappa,nu=paste0("nu==",nu))%>%
  mutate(fit=1-kappa/2*(abs_diff)^2,
         fit_upper=1-kappa/2*(lower)^2,
         fit_lower=1-kappa/2*(upper)^2)

#Generate data for predictions (generated from mathematica document)
pred_data <- read_csv("unlinked_sim/diff_pred.csv")%>%
  rowwise()%>%
  mutate(nu=eval(parse(text=nu)))%>%
  filter(kappa %in% c(-8,-4,-2,-1))%>%
  #Note again that kappa is defined negative, presented as positive in manuscript for 
  #clarity
  mutate(kappa=-kappa)%>%
  rowwise()%>%
  mutate(m=m)%>%
  mutate(pred=1/2+mean(abs(1/2-1/(1+exp(-rnorm(100000,mean=0,sd=sqrt(2*m)))))),
         r=1/2,
         fit=mean(1-kappa/2*(pred-1/2)^2))%>%
  mutate(c=if_else(c>0.28,0.3,c))%>%
  mutate(nu=paste0("nu==",nu))

plot2 <-pred_data %>%
  ggplot(aes(x=c,y=pred-1/2,color=factor(kappa)))+geom_line()+theme_bw()+facet_grid(.~nu,labeller = label_parsed)+
  geom_point(data=data%>%filter(r==1/2),aes(y=abs_diff))+scale_color_viridis_d()+plotstuff+labs(color=expression(kappa))+
  ylab(expression("Nuclear ratio bias (|"*phi*"-0.5|)"))+
  geom_errorbar(data=data%>%filter(r==1/2),aes(ymax=upper,ymin=lower,x=c,color=factor(kappa)),inherit.aes=F,width=0.025)


plot3 <- pred_data %>%
  ggplot(aes(x=c,y=fit,color=factor(kappa)))+geom_line()+theme_bw()+facet_wrap(.~nu,labeller=label_parsed)+
  geom_point(data=data%>%filter(r==1/2),aes(y=fit))+scale_color_viridis_d()+plotstuff+labs(color=expression(kappa))+
  geom_errorbar(data=data%>%filter(r==1/2),aes(ymax=fit_upper,ymin=fit_lower,x=c,color=factor(kappa)),inherit.aes=F,width=0.025)+
  ylab("Fitness")


plot2

legend <- get_legend(plot2)

plots_grid <- plot_grid(NULL,plot2,NULL,
                        plot3,
                        ncol=1,rel_heights = c(0.1,1,0.1,1))+
  draw_plot_label(label=c("A"," ","B"," "),size=20,x=c(0.01,0,0.01,0),y=c(1,0,0.5,0))
plots_grid

ggsave("figs/fig5.jpg",plots_grid,width=8,height=8,dpi=800)

#Figure 4
rm(list=ls())
library(cowplot)

#Read in mathematica data
pdata <- read_csv("mathematica_sim_data/pdata.csv") %>%
  apply(.,c(1,2),function(x){eval(parse(text=x))})%>%
  as.data.frame()
ddata <-read_csv("mathematica_sim_data/ddata.csv") %>%
  apply(.,c(1,2),function(x){eval(parse(text=x))})%>%
  as.data.frame()
phidata <-read_csv("mathematica_sim_data/phidata.csv") %>%
  apply(.,c(1,2),function(x){eval(parse(text=x))})%>%
  as.data.frame()

#Values of kappa, c, and gamma used by simulations
#As with mathmatica document, epsilon is used as the strength of the intrinsic fitness cost
#This is changed to gamma in the manuscript for clarity (epsilon is used elsewhere)
 
kappa <- -5
c <- 3/10
epsilon <- 4/10

Power<- function(x,y){x^y}


#This is equation (11) 
rline <- function(phi){
  #((-1 + 2*phi)*(kappa - 2*kappa*phi + c*(-8 + kappa*(-1 + 2*phi)))*(8*epsilon + kappa*Power(1 - 2*phi,2) - c*(-1 + 2*phi)*(8 + kappa*(-1 + 2*phi))))/(4.*(4*epsilon - (-1 + c)*kappa*Power(1 - 2*phi,2))*(-8 + (-1 + c)*kappa*Power(1 - 2*phi,2)))
  ((-1 + 2*phi)*(kappa - 2*kappa*phi + c*(-8 + kappa*(-1 + 2*phi)))*(8*epsilon + kappa*Power(1 - 2*phi,2) - c*(-1 + 2*phi)*(8 + kappa*(-1 + 2*phi))))/(4.*(4*epsilon - (-1 + c)*kappa*Power(1 - 2*phi,2))*(-8 + (-1 + c)*kappa*Power(1 - 2*phi,2)))
}

#This is equation (10)
philine <- function(phi){
  (4*c + kappa - c*kappa)/(2*kappa - 2*c*kappa) + Sqrt(2)*Sqrt((2*Power(c,2) - epsilon*kappa + c*epsilon*kappa)/(Power(-1 + c,2)*Power(kappa,2)))
}

Sqrt <- function(x){sqrt(x)}

#make equilibrium frequency plot
pplot <-pdata %>%
  filter(reff<=0.1)%>%
  ggplot(aes(x=phi,y=reff,fill=p))+geom_tile()+
  scale_fill_viridis_c()+theme_bw()+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )+geom_function(fun=rline,color="red",size=1)+
  scale_x_continuous(expand = c(0, 0),limits=c(1/2,1)) +
  scale_y_continuous(expand = c(0, 0),limits=c(0,0.1))+
  geom_vline(xintercept=philine(phi),
             color="red",size=1,linetype=2)+
  xlab(expression(phi))+ylab(expression(r[e]))+labs(fill=expression(paste("Equilibrium modifier\nfrequency")))
pplot


#make linkage disequilibrium plot
dplot <- ddata %>%
  filter(reff<=0.1)%>%
  ggplot(aes(x=phi,y=reff,fill=d))+geom_tile()+
  scale_fill_viridis_c()+theme_bw()+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )+geom_function(fun=rline,color="red",size=1)+
  scale_x_continuous(expand = c(0, 0),limits=c(1/2,1)) +
  scale_y_continuous(expand = c(0, 0),limits=c(0,0.1))+
  geom_vline(xintercept=philine(phi),
             color="red",size=1,linetype=2)+
  xlab(expression(phi))+ylab(expression(r[e]))+labs(fill=expression(paste("Linkage\ndisequilibrium")))
dplot


#make nuclear ratio plot
phiplot <- phidata %>%
  filter(reff<=0.1)%>%
  ggplot(aes(x=phi,y=reff,fill=phiave))+geom_tile()+
  scale_fill_viridis_c()+theme_bw()+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )+geom_function(fun=rline,color="red",size=1)+
  scale_x_continuous(expand = c(0, 0),limits=c(1/2,1)) +
  scale_y_continuous(expand = c(0, 0),limits=c(0,0.1))+
  geom_vline(xintercept=philine(phi),
             color="red",size=1,linetype=2)+
  xlab(expression(phi))+ylab(expression(r[e]))+labs(fill=expression(paste("Average nuclear\nratio")))
phiplot


plot_grid(pplot,dplot,phiplot,labels=c("A","B","C"),ncol=1)

#place them all together
align_plots(pplot,dplot,phiplot,align="v")
aligned_plot=plot_grid(dplot,pplot,phiplot,labels=c("A","B","C"),ncol=1,align="v")

ggsave("figs/fig4.jpg",aligned_plot,units="in",width=6,height=7)
