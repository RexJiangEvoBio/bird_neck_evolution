# Perform ancestral state reconstruction using RRphylo

library(ape)
library(phytools)
library(RRphylo) # node.paths will be masked from phytools

# Read phenotypic data
phe<-read.csv("phe_Theropoda.csv")
# Run either of the next 2 lines
z=log(phe[,12]);names(z)=phe$Species;trait_name="TL" # Normalized neck length
z=log(phe[,12]/phe[,6]);names(z)=phe$Species;trait_name="ML" # Mean cervical vertebrae neck length

n_tree=100 # Number of trees generated for each topology

out_ances_list=list()
for(topology_no in 1:3){
  out_ances_list[[topology_no]]=matrix(0,nrow=n_tree,ncol=12)
  out_ances_list[[topology_no]][,1]=topology_no
  for(i in 1:n_tree){
    out_ances_list[[topology_no]][i,2]=i
    tree <- read.tree(paste("./tree_dated_rand_",topology_no,"/tree_theropod_dated_",i,".tre",sep=""))
    # Nodes of interest
    MRCA_crown=findMRCA(tree,c("Gallus_gallus","Dinornis_robustus"))
    MRCA_euornithes=findMRCA(tree,c("Gallus_gallus","Hesperornis_regalis"))
    MRCA_ornithothoraces=findMRCA(tree,c("Gallus_gallus","Cathayornis_yandica"))
    MRCA_pygostylia=findMRCA(tree,c("Gallus_gallus","Confuciusornis_sanctus","Sapeornis_chaoyangensis"))
    MRCA_avialae=findMRCA(tree,c("Gallus_gallus","Archaeopteryx_lithographica","Anchiornis_huxleyi"))
    MRCA_paraves=findMRCA(tree,c("Gallus_gallus","Deinonychus_antirrhopus","Jinfengopteryx_elegans"))
    MRCA_maniraptora=findMRCA(tree,c("Gallus_gallus","Caudipteryx_zoui","Mononykus_olecranus"))
    MRCA_coelurosauria=findMRCA(tree,c("Gallus_gallus","Tyrannosaurus_rex"))
    MRCA_tetanurae=findMRCA(tree,c("Gallus_gallus","Torvosaurus_tanneri"))
    node_root=findMRCA(tree,tree$tip.label)
    
    fit <- RRphylo(tree=tree,y=z)
    ances=fit$aces[,1]
    out_ances_list[[topology_no]][i,3:12]=c(
      ances[which(names(ances)==MRCA_crown)],
      ances[which(names(ances)==MRCA_euornithes)],
      ances[which(names(ances)==MRCA_ornithothoraces)],
      ances[which(names(ances)==MRCA_pygostylia)],
      ances[which(names(ances)==MRCA_avialae)],
      ances[which(names(ances)==MRCA_paraves)],
      ances[which(names(ances)==MRCA_maniraptora)],
      ances[which(names(ances)==MRCA_coelurosauria)],
      ances[which(names(ances)==MRCA_tetanurae)],
      ances[which(names(ances)==node_root)]
    )
  }
}

out_ances_mat=out_ances_list[[1]]
for(topology_no in 2:3){
  out_ances_mat=rbind(out_ances_mat,out_ances_list[[topology_no]])
}
colnames(out_ances_mat)=c("topology_no","tree_no","Aves","Euornithes","Ornithothoraces","Pygostylia","Avialae","Paraves","Maniraptora","Coelurosauria","Tetanurae","root")
write.table(out_ances_mat,file=paste("out_RRphylo_aces_",trait_name,".txt",sep=""),sep="\t")

# Plot
trait_name="TL" # Choose the trait to plot (TL or ML)
d <- read.table(paste("out_RRphylo_aces_",trait_name,".txt",sep=""),sep="\t")
topology_no=1
d_sub=d[which(d$topology_no==topology_no),]
plot(NA,
     xlim=c(1,9),
     ylim=range(exp(d_sub[,3:11])),
     xaxt="n", # Remove number on x-axis; to be customized later
     xlab="",ylab="",
)
axis(side=1,at=seq(1,9,by=1)) 
for(i in 1:n_tree){
  lines(1:9,exp(d_sub[i,11:3]),col=rgb(0,0,1,0.2),lwd=1.5)
}
# Add a line representing the 'average' of different trees
ances_median=rep(0,9)
for(i in 1:9){
  ances_median[i]=median(d_sub[,i+2])
}
lines(1:9,exp(ances_median[9:1]),col=rgb(1,0,0),lwd=2)
