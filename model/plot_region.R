# Plot simulation results

library(ggplot2)

setwd("/Users/rexjiang/Desktop/segmentation/model")

d<-read.table(file="sim_out_region_new.txt",sep="\t") # (Re-)Read data file
w_limit<-read.table("w_limit_sim_region.txt",sep="\t") # Read fitness limit

# Initialize parameters that don't vary across simulations (may be referred to later)
n_rep=50 # Number of replicate lineages
t=5000 # Duration of each simulation
D_ances=c(10,10);n_ances=ceiling(D_ances) # Ancestral regulator expression domain sizes and segment number
sig_D=1 # Effect size SD of homeotic mutations
z_ances=c(0,0) # Ancestral segment length (log-scale)
opt_z=c(0,0) # Optimal segment lengths when region lengths aren't under selection (log-scale)
Ne=1e3 # Effective population size

# Main figure
comb=c(1.25,5,10,0)
row=which(d$omega_z_scale==comb[1] & d$omega_Z_scale==comb[2] & d$opt_Z_scale==comb[3] & d$cor_m==comb[4])
dsub=d[row,]
# Find ancestral fitness and maximum fitness without homeotic shift
row_w=which(w_limit$omega_z_scale==comb[1] & w_limit$omega_Z_scale==comb[2] & w_limit$opt_Z_scale==comb[3])
w_0=w_limit$w_ances[row_w];w_1=w_limit$w_max[row_w]

# Plot fitness
f<-ggplot(dsub,aes(x=U,y=w))
f=f+geom_point()+geom_smooth(method="loess")
f=f+xlab("")+ylab("")
f=f+theme_classic()+theme(axis.text=element_text(size=12))
f=f+geom_hline(yintercept=w_0,color="grey",linetype="dashed",linewidth=1)
f=f+geom_hline(yintercept=w_1,color="purple",linetype="dashed",linewidth=1)
f=f+ylim(0,1.1)
fn_w=paste("./plot/main/plot_region_w_",comb[1],"_",comb[2],"_",comb[3],"_",comb[4],".pdf",sep="")
ggsave(fn_w,plot=f,widt=7,height=5)

# Plot for selected region (all phenotypes converted to log fold change relative to ancestral state)
# Plot segment number in selected region 
gn_1<-ggplot(dsub,aes(x=U,y=log(n1/n_ances[1])))
gn_1=gn_1+geom_point()+geom_smooth(method="loess")
gn_1=gn_1+xlab("")+ylab("") # Empty axis labels (to be customized later)
gn_1=gn_1+theme_classic()
gn_1=gn_1+geom_hline(yintercept=log(comb[3]),color="red",linetype="dashed",linewidth=1,alpha=0.5) # Add optimum (given no segment length change)
gn_1=gn_1+geom_hline(yintercept=0,color="black",linetype="dashed",linewidth=1,alpha=0.5) # Add ancestral state

# Plot region length
gtl_1<-ggplot(dsub,aes(x=U,y=log(exp(z1)*n1/n_ances[1])))
gtl_1=gtl_1+geom_point()+geom_smooth(method="loess")
gtl_1=gtl_1+xlab("")+ylab("") # Empty axis labels (to be customized later)
gtl_1=gtl_1+theme_classic()
gtl_1=gtl_1+geom_hline(yintercept=log(comb[3]),color="red",linetype="dashed",linewidth=1,alpha=0.5) # Add optimum
gtl_1=gtl_1+geom_hline(yintercept=0,color="black",linetype="dashed",linewidth=1,,alpha=0.5) # Add ancestral state (ancestral segment length=1)

# Plot individual segment length
gsl_1<-ggplot(dsub,aes(x=U,y=z1))
gsl_1=gsl_1+geom_point()+geom_smooth(method="loess")
gsl_1=gsl_1+xlab("")+ylab("") # Empty axis labels (to be customized later)
gsl_1=gsl_1+theme_classic()+theme(axis.text=element_text(size=12))
gsl_1=gsl_1+geom_hline(yintercept=0,color="red",linetype="dashed",linewidth=1,alpha=0.5) # Add optimum (also ancestral state)

# Manually set ylim
gn_1=gn_1+ylim(-.1,3.3)
gtl_1=gtl_1+ylim(-.1,3.3)
gsl_1=gsl_1+ylim(-.5,.5)

fn_n1=paste("./plot/main/plot_region_n1_",comb[1],"_",comb[2],"_",comb[3],"_",comb[4],".pdf",sep="")
fn_Z1=paste("./plot/main/plot_region_TL1_",comb[1],"_",comb[2],"_",comb[3],"_",comb[4],".pdf",sep="")
fn_z1=paste("./plot/main/plot_region_SL1_",comb[1],"_",comb[2],"_",comb[3],"_",comb[4],".pdf",sep="")

ggsave(fn_n1,plot=gn_1,widt=5,height=5)
ggsave(fn_Z1,plot=gtl_1,widt=5,height=5)
ggsave(fn_z1,plot=gsl_1,widt=5,height=5)

# Automatically plot results under different parameter combinations
# Check the range of quantities to plot (log-fold changes)
dsub=d[which(d$omega_Z_scale==5),] # Focus on scenarios of strong selection on region length
ylim_n=range(log(dsub$n1/n_ances[1]))
ylim_tl=range(log(exp(dsub$z1)*dsub$n1/n_ances[1]))
ylim_sl=range(dsub$z1)

# Data matrix containing all parameter combinations to plot
par_plot=matrix(0,nrow=1,ncol=3)
cor_m_all=c(0,0.9) # Correlation between z1 and z2
omega_z_scale_all=c(1.25,2,5) # Strength of stabilizing selection on segment length (fitness function variance)
opt_Z1_scale_all=c(2,10) # Fold difference between optimal and ancestral Z1
for(i in 1:length(cor_m_all)){
  for(j in 1:length(omega_z_scale_all)){
    for(l in 1:length(opt_Z1_scale_all)){
        par_plot=rbind(par_plot,c(cor_m_all[i],omega_z_scale_all[j],opt_Z1_scale_all[l]))
    }
  }
}
par_plot=par_plot[-1,]
colnames(par_plot)=c("cor_m","omega_z_scale","opt_Z_scale")

for(c in 1:nrow(par_plot)){
  comb=c(par_plot[c,2],5,par_plot[c,3],par_plot[c,1])
  row=which(d$omega_z_scale==comb[1] & d$omega_Z_scale==comb[2] & d$opt_Z_scale==comb[3] & d$cor_m==comb[4])
  dsub=d[row,]
  # Find ancestral fitness and maximum fitness without homeotic shift
  row_w=which(w_limit$omega_z_scale==comb[1] & w_limit$omega_Z_scale==comb[2] & w_limit$opt_Z_scale==comb[3])
  w_0=w_limit$w_ances[row_w];w_1=w_limit$w_max[row_w]
  
  # Plot fitness
  f<-ggplot(dsub,aes(x=U,y=w))
  f=f+geom_point()+geom_smooth(method="loess")
  f=f+xlab("")+ylab("")
  f=f+theme_classic()+theme(axis.text=element_text(size=12))
  f=f+geom_hline(yintercept=w_0,color="grey",linetype="dashed",linewidth=1)
  f=f+geom_hline(yintercept=w_1,color="purple",linetype="dashed",linewidth=1)
  f=f+ylim(0,1.1)
  fn_w=paste("./plot/supp/plot_region_w_",comb[1],"_",comb[2],"_",comb[3],"_",comb[4],".pdf",sep="")
  ggsave(fn_w,plot=f,widt=7,height=5)
  
  # Plot for selected region (all phenotypes converted to log fold change relative to ancestral state)
  # Plot segment number in selected region 
  gn_1<-ggplot(dsub,aes(x=U,y=log(n1/n_ances[1])))
  gn_1=gn_1+geom_point()+geom_smooth(method="loess")
  gn_1=gn_1+xlab("")+ylab("") # Empty axis labels (to be customized later)
  gn_1=gn_1+theme_classic()
  gn_1=gn_1+geom_hline(yintercept=log(comb[3]),color="red",linetype="dashed",linewidth=1,alpha=0.5) # Add optimum (given no segment length change)
  gn_1=gn_1+geom_hline(yintercept=0,color="black",linetype="dashed",linewidth=1,alpha=0.5) # Add ancestral state
  
  # Plot region length
  gtl_1<-ggplot(dsub,aes(x=U,y=log(exp(z1)*n1/n_ances[1])))
  gtl_1=gtl_1+geom_point()+geom_smooth(method="loess")
  gtl_1=gtl_1+xlab("")+ylab("") # Empty axis labels (to be customized later)
  gtl_1=gtl_1+theme_classic()
  gtl_1=gtl_1+geom_hline(yintercept=log(comb[3]),color="red",linetype="dashed",linewidth=1,alpha=0.5) # Add optimum
  gtl_1=gtl_1+geom_hline(yintercept=0,color="black",linetype="dashed",linewidth=1,,alpha=0.5) # Add ancestral state (ancestral segment length=1)
  
  # Plot individual segment length
  gsl_1<-ggplot(dsub,aes(x=U,y=z1))
  gsl_1=gsl_1+geom_point()+geom_smooth(method="loess")
  gsl_1=gsl_1+xlab("")+ylab("") # Empty axis labels (to be customized later)
  gsl_1=gsl_1+theme_classic()+theme(axis.text=element_text(size=12))
  gsl_1=gsl_1+geom_hline(yintercept=0,color="red",linetype="dashed",linewidth=1,alpha=0.5) # Add optimum (also ancestral state)
  
  # Add unified ylim
  gn_1=gn_1+ylim(ylim_n)
  gtl_1=gtl_1+ylim(ylim_tl)
  gsl_1=gsl_1+ylim(ylim_sl)
  
  fn_n1=paste("./plot/supp/plot_region_n1_",comb[1],"_",comb[2],"_",comb[3],"_",comb[4],".pdf",sep="")
  fn_Z1=paste("./plot/supp/plot_region_TL1_",comb[1],"_",comb[2],"_",comb[3],"_",comb[4],".pdf",sep="")
  fn_z1=paste("./plot/supp/plot_region_SL1_",comb[1],"_",comb[2],"_",comb[3],"_",comb[4],".pdf",sep="")
  
  ggsave(fn_n1,plot=gn_1,widt=5,height=5)
  ggsave(fn_Z1,plot=gtl_1,widt=5,height=5)
  ggsave(fn_z1,plot=gsl_1,widt=5,height=5)
  
}
