# Read images, place landmarks, and get coordinates

library(StereoMorph)
library(data.table)
library(geomorph)
library(plotly)
library(borealis)
library(ggplot2)
library(viridis)

group="" # The name of a taxonomic group (should also be the name of the folder that contains the species' image
sp="" # The species

image_file=paste("image_all/",group,"/",sp,".jpg",sep="")
shapes_file=paste("shapes_all/",sp,".txt",sep="")
landmarks_ref=paste("landmarks_all/landmarks_",sp,".txt",sep="")

digitizeImages(image.file=image_file,
               shapes.file=shapes_file,
               landmarks.ref=landmarks_ref,
               curves.ref="curves.txt")

