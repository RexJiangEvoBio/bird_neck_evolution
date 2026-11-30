# Analyze morphometric data and generate plots

library(ggplot2)

setwd("/Users/rexjiang/Desktop/segmentation/morphometrics")

# Data file containing dinosaurs (atlas not included in count)
d<-read.table("data_dino.txt",sep="\t",header=TRUE)

d$Group_Label=factor(d$Group_Label,levels=c("Ornithischia","Sauropodomorpha","Theropoda","Avialae","Aves"),ordered=TRUE) # Factorize (fix the order)
color_all=c("black","darkblue","darkgreen","purple","red") # Colors to be used in all boxplots

# Normalized neck length
g_tl<-ggplot(d,aes(x=Group_Label,y=length_C/(length_T+length_S)))
g_tl=g_tl+scale_fill_manual(values=color_all)+scale_color_manual(values=color_all) # Customize fill and border color 
g_tl=g_tl+geom_boxplot(aes(fill=Group_Label,color=Group_Label),alpha=0.4,outlier.shape=NA) # Omit outliers so they aren't duplicated
g_tl=g_tl+geom_point(aes(color=Group_Label),size=2,alpha=0.8,shape=16) # Add data points
g_tl=g_tl+ylim(0,3)
g_tl=g_tl+theme_classic()
g_tl=g_tl+theme(legend.position="none") # Remove legend (to be manually added later)
g_tl=g_tl+xlab("")+ylab("")+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank()) # Clean up axes
g_tl=g_tl+geom_hline(yintercept=exp(0.208078),colour="darkred",linetype="dashed",alpha=0.8)

# Cervical vertebrae count
g_n<-ggplot(d,aes(x=Group_Label,y=count_C+1))
g_n=g_n+scale_fill_manual(values=color_all)+scale_color_manual(values=color_all) # Customize fill and border color 
g_n=g_n+geom_boxplot(aes(fill=Group_Label,color=Group_Label),alpha=0.4,outlier.shape=NA) # Omit outliers so they aren't duplicated
g_n=g_n+geom_point(aes(color=Group_Label),size=2,alpha=0.8,shape=16) # Add data points
g_n=g_n+ylim(0,23)
g_n=g_n+theme_classic()
g_n=g_n+theme(legend.position="none") # Remove legend (to be manually added later)
g_n=g_n+xlab("")+ylab("")+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank()) # Clean up axes
g_n=g_n+geom_hline(yintercept=1+exp(0.208078)/exp(-2.452452),colour="darkred",linetype="dashed",alpha=0.8)

# Mean cervical vertebrae length (excluding C1)
g_ml<-ggplot(d,aes(x=Group_Label,y=(length_C/(length_T+length_S)/count_C)))
g_ml=g_ml+scale_fill_manual(values=color_all)+scale_color_manual(values=color_all) # Customize fill and border color 
g_ml=g_ml+geom_boxplot(aes(fill=Group_Label,color=Group_Label),alpha=0.4,outlier.shape=NA) # Omit outliers so they aren't duplicated
g_ml=g_ml+geom_point(aes(color=Group_Label),size=2,alpha=0.8,shape=16) # Add data points
g_ml=g_ml+ylim(0,0.2)
g_ml=g_ml+theme_classic()
g_ml=g_ml+theme(legend.position="none") # Remove legend (to be manually added later)
g_ml=g_ml+xlab("")+ylab("")+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank()) # Clean up axes
g_ml=g_ml+geom_hline(yintercept=exp(-2.452452),colour="darkred",linetype="dashed",alpha=0.8)

# Save plots
ggsave("./plot/plot_dino_TL.pdf",plot=g_tl,width=5,height=6)
ggsave("./plot/plot_dino_count.pdf",plot=g_n,width=5,height=6)
ggsave("./plot/plot_dino_ML.pdf",plot=g_ml,width=5,height=6)

# Read data files containing dinosaurs and non-dinosaur taxa
d<-read.table("data_mix.txt",sep="\t",header=TRUE)
d$Group_Label=factor(d$Group_Label,
                     levels=c(
                       "Aves",
                       "Avialae",
                       "Theropoda",
                       "Sauropodomorpha",
                       "Ornithischia",
                       "Dinosauromorpha",
                       "Pterosauria",
                       "Pseudosuchia",
                       "Lepidosauria",
                       "Synapsida",
                       "Mammalia"),
                     ordered=TRUE) # Factorize (fix the order)
color_all=c("red","purple","darkgreen","darkblue","black","darkgray","cyan3","yellow","brown4","orange","darkorange3")

# A version showing dots only
g<-ggplot(d,aes(x=log(length_C/(length_T+length_S)),y=count_C))
g=g+scale_color_manual(values=color_all)
g=g+geom_point(aes(color=Group_Label),size=2,alpha=0.8)
g=g+theme_classic()+xlab("Log normalized neck length")+ylab("Cervical vertebrae count")
g=g+theme(legend.position="none") # Remove legend (to be manually re-added)
g=g+ylim(0,23)

# A version with polygons illustrating morphospaces
d_hull=d %>% group_by(Group_Label) %>% slice(chull(log(length_C/(length_T+length_S)),count_C))
gh<-ggplot(d,aes(x=log(length_C/(length_T+length_S)),y=count_C,col=Group_Label))
gh=gh+scale_color_manual(values=color_all)+scale_fill_manual(values=color_all) # Customize color
gh=gh+theme_classic()+xlab("Log normalized neck length")+ylab("Cervical vertebrae count")
gh=gh+geom_polygon(data=d_hull,aes(x=log(length_C/(length_T+length_S)),y=count_C,fill=Group_Label,group=Group_Label),alpha=0.2,colour=NA,inherit.aes=FALSE)
gh=gh+geom_point(size=2,alpha=0.8)
gh=gh+theme(legend.position="none") # Remove legend (to be manually re-added)
gh=gh+ylim(0,23)

# Save plots
ggsave("./plot/plot_mix.pdf",plot=g,width=7,height=5)
ggsave("./plot/plot_mix_space.pdf",plot=gh,width=7,height=5)




