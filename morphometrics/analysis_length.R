# Read shape files and calculate curve lengths

setwd("/Users/rexjiang/Desktop/segmentation/morphometrics")

curve_length <- function(coords) {
  sum(sqrt(diff(coords[, 1])^2+diff(coords[, 2])^2))
}

sp_list=c(sp_bird,sp_stem_bird,sp_theropod,sp_sauropodomorph,sp_ornithischia)

out=matrix(0,nrow=length(sp_list),ncol=5)
#rownames(out)=sp_list
for(i in 1:length(sp_list)){

  sp=sp_list[i]

  shapes_file=paste("shapes_all/",sp,".txt",sep="")
  lines<-readLines(shapes_file)

  # Find the beginning and end of the landmarks.pixel section
  start<-grep("<landmarks.pixel", lines)
  end<-grep("</landmarks.pixel>", lines)

  # Extract only the coordinate lines
  coordinate_lines<-lines[(start + 1):(end - 1)]

  # Convert to a data frame
  landmarks<-read.table(text=coordinate_lines,header=FALSE,stringsAsFactors=FALSE)

  # First column = landmark names
  # Columns 2 and 3 = X and Y coordinates
  rownames(landmarks)<-landmarks[, 1]

  # Keep only X and Y
  coords<-as.matrix(landmarks[, 2:3])

  row_c_end=which(rownames(coords)=="T1")
  
  row_c_end-1;curve_length(coords[1:row_c_end,]);curve_length(coords[row_c_end:(nrow(coords)-1),]);curve_length(coords[(nrow(coords)-1):nrow(coords),])
  
  out[i,1]=sp
  out[i,2]=row_c_end-1
  out[i,3]=curve_length(coords[1:row_c_end,])
  out[i,4]=curve_length(coords[row_c_end:(nrow(coords)-1),])
  out[i,5]=curve_length(coords[(nrow(coords)-1):nrow(coords),])
}
colnames(out)=c("species","count_C","length_C","length_T","length_S")
write.table(out,file="/length_raw/length_dino.txt",sep="\t")

