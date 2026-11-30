# Get dated dinosaur phylogenetic trees
# Need the tree files in the working directory (crown bird tree and topology of fossil taxa tree)

library(ape)
tree_crown <- read.tree("tree_crown_bird.nwk") # Read crown bird tree
max(node.depth.edgelength(tree_crown)) # Get tree depth (to be used as the age of crown birds)

library(paleotree) # Used to generate random dated trees

# Theropod tree (topology only)
topology_no=1 # Choose one out of multiple alternative topologies
tree <- read.tree(paste("topology_Theropoda_",topology_no,".tre",sep=""))

# Read geological age
ages <- read.csv("age_Theropoda.csv")
ages <- ages[match(tree$tip.label,ages$taxon),]
timeData <- as.matrix(ages[,c("FAD","LAD")])
rownames(timeData) <- ages$taxon

n_tree=100 # Number of trees to generate for each topology
# Parameter setting after Lloyd et al. (2016)
tree_paleo <-cal3TimePaleoPhy(
  tree = tree,
  timeData = timeData,
  brRate = 0.1,
  extRate = 0.1,
  sampRate = 0.01,
  ntrees = n_tree,
  root.max = 235, # Estimated age of Theropoda
  anc.wt = 0 # Tips not to be treated as ancestor of other tips
)

# Combine with crown bird tree and save the trees
tree_combined=list()
length_min=1e-6 # Minimum acceptable branch length
for(i in 1:n_tree){
  tree_combined[[i]] <- bind.tree(
    tree_paleo[[i]],
    tree_crown,
    wher=match("Aves", tree_paleo[[1]]$tip.label),
    position=0
  )
  tree_combined[[i]]$edge.length[tree_combined[[i]]$edge.length < length_min] <- length_min
  fn=paste("./tree_dated_rand_",topology_no,"/tree_theropod_dated_",i,".tre",sep="")
  write.tree(tree_combined[[i]], file=fn)
}



