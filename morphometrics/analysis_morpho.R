# Read images, place landmarks, and get coordinates

library(StereoMorph)
library(data.table)
library(geomorph)
library(plotly)
library(borealis)
library(ggplot2)
library(viridis)

setwd("/Users/rexjiang/Desktop/segmentation/morphometrics/")

group="Theropoda"
sp="Dendrocopus_major"

image_file=paste("image_all/",group,"/",sp,".jpg",sep="")
shapes_file=paste("shapes_all/",sp,".txt",sep="")
landmarks_ref=paste("landmarks_all/landmarks_",sp,".txt",sep="")

digitizeImages(image.file=image_file,
               shapes.file=shapes_file,
               landmarks.ref=landmarks_ref,
               curves.ref="curves.txt")

