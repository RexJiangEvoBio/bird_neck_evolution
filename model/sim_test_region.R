# Expression domain size of each regulator evolving under SSWM (as non-lethal mutations are rare)
# Segment size for each identity modeled as a BM or OU process
# Simulate evolution when there is selection on region lengths
# The anterior region is under directional selection whereas the posterior region is under stabilizing selection

library(mvtnorm) # To sample from multivariate distribution

setwd("/Users/rexjiang/Desktop/segmentation/model")

# Function to calculate fitness (Gaussian function of a multivariate phenotype with w_max=1)
fitness_calc<-function(z,opt,omega) {
  Lambda<-solve(omega)
  D2<-t(z-opt)%*%Lambda%*%(z-opt)
  w<-exp(-D2/2)
  return(as.numeric(w))
}

# Function to calculate fixation probability
# Parameters: ancestral fitness (wa), mutant fitness (wm), effective population size (Ne)
fix_prob_calc <- function(wa,wm,Ne){
  if(wa>0){
    s=(wm/wa)-1 # Coefficient of selection
    if(s==0){
      p=1/(2*Ne) # Neutral mutation
    }else{
      p=(1-exp(-2*s))/(1-exp(-4*Ne*s))
    }
  }else{ # The ancestral fitness is close to 0 (close enough to be recognized as zero by R)
    if(wm==0){ # Both ancestral and mutant fitness are close to 0
      p=1/(2*Ne) # The mutation is considered neutral
    }else{ # Ancestral fitness is close to 0 while mutant fitness isn't
      p=1 # The mutation is considered strongly beneficial
    }
  }
  return(p)
}

# Obtain the realized fitness function by multiplying 2 Gaussian fitness functions
ff_combine<-function(opt_1,opt_2,omega_1,omega_2){
  Lambda_1=solve(omega_1) # Inverse of the 1st selection matrix
  Lambda_2=solve(omega_2) # Inverse of the 1st selection matrix
  Lambda=Lambda_1+Lambda_2
  omega_new=solve(Lambda) # New selection matrix
  opt_new=omega_new%*%(Lambda_1%*%opt_1+Lambda_2%*%opt_2) # New optimum
  
  # Peak fitness
  logC=-0.5*(t(opt_1)%*%Lambda_1%*%opt_1+t(opt_2)%*%Lambda_2%*%opt_2-t(opt_new)%*%Lambda%*%opt_new)
  C=as.numeric(exp(logC))
  return(list(opt_new,omega_new,C))
}

# Additional parameters: Ne; rate of homeotic mutations per character identity (U); ancestral expression domain sizes; SD of homeotic mutation's effect on expression domain size
evo_sim <- function(z,mat,opt_z,omega_z,opt_Z,omega_Z,t,Ne,U,D,sig_D){
  # Initialize ancestral values
  z_t=z
  D_t=D
  n_t=ceiling(D)
  
  mut_num=rpois(1,lambda=2*Ne*U*length(D)*t) # Total number of homeotic mutations
  if(mut_num>0){
    t_all=sort(runif(mut_num,min=0,max=t)) # Time points at which homeotic mutations happen
    t_interval=c(t_all[1],diff(t_all)) # Time interval before each homeotic mutation
    for(i in 1:mut_num){
      # Get fitness function for z
      ff_new=ff_combine(opt_z,opt_Z-log(n_t),omega_z,omega_Z)
      
      # Evolution before the homeotic mutation
      opt_new=ff_new[[1]];omega_new=ff_new[[2]]
      alpha=solve(omega_new)
      #z_bm=z_t+t(rmvnorm(1,mean=rep(0,length(z)),sigma=t_interval[i]*mat)) # z after neutral change
      #z_t=z_bm+alpha%*%(opt_new-z_bm) # z after response to selection
      for(dt in 1:ceiling(t_interval[i])){
        z_bm=z_t+t(rmvnorm(1,mean=rep(0,length(z)),sigma=mat)) # z after neutral change
        z_t=z_bm+alpha%*%(opt_new-z_bm) # z after response to selection
      }
      
      # Effect of homeotic mutation
      affect=sample(1:length(D_ances),1) # Which expression domain to affect
      effect=rnorm(1,mean=0,sd=sig_D)
      D_mut=D_t
      D_mut[affect]=D_mut[affect]*exp(effect)
      n_mut=ceiling(D_mut)
      # Calculate fixation probability based on fitness with respect to total length
      w_Z_t=fitness_calc(z_t+log(n_t),opt_Z,omega_Z) # Fitness before homeotic mutation
      w_Z_mut=fitness_calc(z_t+log(n_mut),opt_Z,omega_Z) # Mutant fitness
      fp=fix_prob_calc(w_Z_t,w_Z_mut,Ne) # Fixation probability
      fix=rbinom(n=1,size=1,prob=fp) # If the mutation will fix
      if(fix==1){ # If fixed, assign mutant values to D_t and n_t
        D_t=D_mut
        n_t=n_mut
      }
    }
    
    # Evolution after the last homeotic mutation
    ff_new=ff_combine(opt_z,opt_Z-log(n_t),omega_z,omega_Z)
    opt_new=ff_new[[1]];omega_new=ff_new[[2]]
    alpha=solve(omega_new)
    #z_bm=z_t+t(rmvnorm(1,mean=rep(0,length(z)),sigma=(t-t_all[mut_num])*mat))
    #z_t=z_bm+alpha%*%(opt_new-z_bm)
    for(dt in 1:ceiling(t-t_all[mut_num])){
      z_bm=z_t+t(rmvnorm(1,mean=rep(0,length(z)),sigma=mat))
      z_t=z_bm+alpha%*%(opt_new-z_bm)
    }
  }
  
  # End-point fitness
  w_z=fitness_calc(z_t,opt_z,omega_z)
  w_Z=fitness_calc(z_t+log(n_t),opt_Z,omega_Z)
  
  # Write results (segment length, segment number, fitness)
  out=list(z_t,n_t,w_z*w_Z)
  return(out)
}

# Automatically run many parameter combinations
# Initialize parameters that don't vary across simulations
n_rep=50 # Number of replicate lineages
t=5000 # Duration of each simulation
D_ances=c(10,10);n_ances=ceiling(D_ances) # Ancestral regulator expression domain sizes and segment number
sig_D=1 # Effect size SD of homeotic mutations
z_ances=c(0,0) # Ancestral segment length (log-scale)
opt_z=c(0,0) # Optimal segment lengths when region lengths aren't under selection (log-scale)
Ne=1e3 # Effective population size

# Data matrix containing all parameter combinations to run
par_all=matrix(0,nrow=1,ncol=5)
cor_m_all=c(0,0.5,0.9) # Correlation between z1 and z2
omega_z_scale_all=c(1.25,2,5) # Strength of stabilizing selection on segment length (fitness function variance)
omega_Z_scale_all=c(5,10) # Strength of selection on region length (fitness function variance)
opt_Z1_scale_all=c(2,4,6,8,10) # Fold difference between optimal and ancestral Z1
U_all=c(-7,-6.5,-6,-5.5,-5,-4.5,-4) # Rate of homeotic mutations (per haploid genome per time step, log10-scale)
for(i in 1:length(cor_m_all)){
  for(j in 1:length(omega_z_scale_all)){
    for(k in 1:length(omega_Z_scale_all)){
      for(l in 1:length(opt_Z1_scale_all)){
        for(m in 1:length(U_all)){
          par_all=rbind(par_all,c(cor_m_all[i],omega_z_scale_all[j],omega_Z_scale_all[k],opt_Z1_scale_all[l],U_all[m]))
        }
      }
    }
  }
}
par_all=par_all[-1,]
colnames(par_all)=c("cor_m","omega_z_scale","omega_Z_scale","opt_Z_scale","U")
write.table(par_all,file="par_all_sim_region.txt",sep="\t")

# Calculate ancestral fitness and maximum fitness without homeotic shift
w_limit=matrix(0,nrow=1,ncol=5)
for(i in 1:length(omega_z_scale_all)){
  for(j in 1:length(omega_Z_scale_all)){
    for(k in 1:length(opt_Z1_scale_all)){
      omega_z=omega_z_scale_all[i]*rbind(c(1,0),c(0,1))
      omega_Z=omega_Z_scale_all[j]*rbind(c(1,0),c(0,1))
      opt_Z=log(n_ances)+c(log(opt_Z1_scale_all[k]),0)
      
      w_ances=fitness_calc(log(n_ances),opt_Z,omega_Z)
      ff_new=ff_combine(opt_z,opt_Z-log(n_ances),omega_z,omega_Z)
      w_limit=rbind(w_limit,c(omega_z_scale_all[i],omega_Z=omega_Z_scale_all[j],opt_Z1_scale_all[k],w_ances,ff_new[[3]]))
    }
  }
}
w_limit=w_limit[-1,]
colnames(w_limit)=c("omega_z_scale","omega_Z_scale","opt_Z_scale","w_ances","w_max")
w_limit=data.frame(w_limit)
write.table(w_limit,file="w_limit_sim_region.txt",sep="\t")

# Data matrices to store output
out_z1=matrix(0,nrow=nrow(par_all),ncol=n_rep) # Segment length of region 1 of all lineages
out_z2=matrix(0,nrow=nrow(par_all),ncol=n_rep) # Segment length of region 2 of all lineages
out_n1=matrix(0,nrow=nrow(par_all),ncol=n_rep) # Segment number in region 1 of all lineages
out_n2=matrix(0,nrow=nrow(par_all),ncol=n_rep) # Segment number in region 2 of all lineages
out_w=matrix(0,nrow=nrow(par_all),ncol=n_rep) # Fitness of all lineages

# Go through parameter combinations
for(c in 1:nrow(par_all)){
  # BM rate for segment length
  cor_m=par_all[c,1]
  mat=0.01*rbind(c(1,cor_m),c(cor_m,1))
  
  # Selection on segment length
  omega_z_scale=par_all[c,2]
  omega_z=omega_z_scale*rbind(c(1,0),c(0,1))
  
  # Selection on region length
  omega_Z_scale=par_all[c,3]
  omega_Z=omega_Z_scale*rbind(c(1,0),c(0,1))
  opt_Z=log(n_ances)+c(log(par_all[c,4]),0)
  
  U=10^par_all[c,5] # Homeotic mutation rate
  
  for(r in 1:n_rep){
    out_rep=evo_sim(z_ances,mat,opt_z,omega_z,opt_Z,omega_Z,t,Ne,U,D_ances,sig_D)
    out_z1[c,r]=out_rep[[1]][1];out_z2[c,r]=out_rep[[1]][2]
    out_n1[c,r]=out_rep[[2]][1];out_n2[c,r]=out_rep[[2]][2]
    out_w[c,r]=out_rep[[3]]
  }
}

# Rearrange data into a long data matrix
out_all=matrix(0,nrow=1,ncol=12)
for(c in 1:nrow(par_all)){
  for(r in 1:n_rep){
    row=c(c,r,par_all[c,],out_z1[c,r],out_z2[c,r],out_n1[c,r],out_n2[c,r],out_w[c,r])
    out_all=rbind(out_all,row)
  }
}
out_all=out_all[-1,]
rownames(out_all)=NULL
colnames(out_all)=c("par","rep",colnames(par_all),"z1","z2","n1","n2","w")
write.table(out_all,file="sim_out_region_new.txt",sep="\t")
