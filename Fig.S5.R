

# === Supplementary Fig. 5 ===

Sys.setenv(LANGUAGE = "en") 
options(stringsAsFactors = FALSE) 
rm(list=ls())


library(tidyverse)
library(Seurat)

setwd("E:\\MM\\WBM\\HM28")
sc.epi=readRDS("HM28_scRNA_harmony_monocytes.anno.rds")

table(sc.epi$anno)
x=sample(colnames(sc.epi),2934)

sc.epi=sc.epi[,x]
library(CytoTRACE)
exp=as.data.frame(sc.epi@assays$RNA@counts)
results <- CytoTRACE(exp)

cyto=results[[1]]
cyto=as.data.frame(cyto)

ct = as.data.frame( sc.epi@assays$RNA@data)
library(destiny)
library(Biobase)
ct <- as.ExpressionSet(as.data.frame(t(ct)  ))

dm <- DiffusionMap(ct)
getwd()
setwd("E:\\MM\\WBM\\HM28")
save(dm,file="dm.mono.rdata")


plot.DiffusionMap(dm)

library(scatterplot3d)


x=as.data.frame(eigenvectors(dm)[, 1:3])   
colnames(x)
data.meta=sc.epi@meta.data
pca.data= merge(x,data.meta,by=0)
rownames(pca.data)  = pca.data$Row.names
pca.data=pca.data[,-1]


table(data.meta$group.a)

getwd()

# 1. Source the function
source( "3D.plot.R" )
# 2. 3D scatter plot

colors.2=c("#1414e3","#14e363","#e314b6")
table(pca.data$group.a)
colors <- colors.2[as.numeric(pca.data$group.a)]
s3d <- scatterplot3d(pca.data[,c(2:4)],angle=60,
                     axis=T,tick.marks=F,col.axis="black",
                     color =cols  ,col.grid="gray",
                     pch = 16, 
                     cex.symbols = 0.5,grid=T, box=FALSE )


legend("topright",
       c("HD","OR","SOR"),
       fill=c("#1414e3","#14e363","#e314b6"),
       box.col=NA)

pca.data=merge(pca.data,cyto,by=0)
rownames(pca.data)=pca.data$Row.names
pca.data=pca.data[,-1]

library(rgl)

myColorRamp <- function(colors, values) {
  v <- (values - min(values))/diff(range(values))
  x <- colorRamp(colors)(v)
  rgb(x[,1], x[,2], x[,3], maxColorValue = 255)
}

library(viridis)

cols <- myColorRamp(viridis(256, option = "C"), pca.data$cyto.y) 


s3d <- scatterplot3d(pca.data[,c(2:4)],angle=60,
                     axis=T,tick.marks=F,col.axis="black",
                     color =cols,col.grid="grey",
                     pch = 16, 
                     cex.symbols = 0.5,grid=T, box=FALSE )
as.character(unique(pca.data$anno)) 
legend("top",
       as.character(unique(pca.data$anno)) ,
       fill= mycol ,
       box.col=NA)

library(ggraph)
pca.data%>%ggplot(aes(DC1,DC2))+
  geom_point(aes(color=group.a))+
  scale_color_manual(values =c("#1414e3","#14e363","#e314b6"))+
  theme_graph() +
  theme(panel.grid =element_blank()) +
  labs(x="DC1",y="DC2")+guides(fill=guide_legend(title = " "))+
  theme(legend.title = element_text(size = 10,face = "bold"))+
  theme(legend.text = element_text(size = 10,face="bold")) +
  theme(axis.text.x.bottom = element_text(hjust = 0.5, vjust = 0.5, angle = 0)) +
  theme(plot.title=element_text(size = 12,color="black",face="bold"),
        axis.text.x=element_text(size=12,color="black",face="bold",angle=0,hjust = 1,vjust = 1),
        axis.text.y=element_text(size=12,color="black",face="bold"),
        axis.title.x=element_text(size = 12,vjust = 1,face="bold"),
        axis.title.y=element_text(size = 12,face="bold"),
        axis.line = element_line(linewidth = 0.75, colour = "black"),
        axis.ticks = element_line(linewidth = 0.75))



pca.data=merge(pca.data,cyto,by=0)
colnames(pca.data)
geom_point(aes(color=exp))

pca.data%>%ggplot(aes(DC1,DC2))+geom_point(aes(color=cyto.y))+ 
  scale_color_gradientn(colours = rev(c("#FFD92F","#FEE391",brewer.pal(11, "Spectral")[7:11])))+
  theme_graph() +
  theme(panel.grid =element_blank()) +
  labs(x="DC1",y="DC2")+guides(fill=guide_legend(title = " "))+
  theme(legend.title = element_text(size = 10,face = "bold"))+
  theme(legend.text = element_text(size = 10,face="bold")) +
  theme(axis.text.x.bottom = element_text(hjust = 0.5, vjust = 0.5, angle = 0)) +
  theme(plot.title=element_text(size = 12,color="black",face="bold"),
        axis.text.x=element_text(size=12,color="black",face="bold",angle=0,hjust = 1,vjust = 1),
        axis.text.y=element_text(size=12,color="black",face="bold"),
        axis.title.x=element_text(size = 12,vjust = 1,face="bold"),
        axis.title.y=element_text(size = 12,face="bold"),
        axis.line = element_line(linewidth = 0.75, colour = "black"),
        axis.ticks = element_line(linewidth = 0.75))


class(pca.data$cyto.x)

library(viridis)
pca.data%>%ggplot(aes(DC1,DC2))+geom_point(aes(color=cyto.y))+ 
  viridis::scale_color_viridis(option="D")+
  theme_graph() +
  theme(panel.grid =element_blank()) +
  labs(x="DC1",y="DC2")+guides(fill=guide_legend(title = " "))+
  theme(legend.title = element_text(size = 10,face = "bold"))+
  theme(legend.text = element_text(size = 10,face="bold")) +
  theme(axis.text.x.bottom = element_text(hjust = 0.5, vjust = 0.5, angle = 0)) +
  theme(plot.title=element_text(size = 12,color="black",face="bold"),
        axis.text.x=element_text(size=12,color="black",face="bold",angle=0,hjust = 1,vjust = 1),
        axis.text.y=element_text(size=12,color="black",face="bold"),
        axis.title.x=element_text(size = 12,vjust = 1,face="bold"),
        axis.title.y=element_text(size = 12,face="bold"),
        axis.line = element_line(linewidth = 0.75, colour = "black"),
        axis.ticks = element_line(linewidth = 0.75))

mycol<-c("Mono_CD14"="#B3DE69","TAMO_IL1B"="#FCCDE5","TAMO_PADI4"="#BEBADA",
         "TAMO_MX1"="#FB8072","Mono_CD16"="#80B1D3",
         "Macrophages"="#FDB462")

pca.data%>%ggplot(aes(DC1,DC2))+
  geom_point(aes(color=anno))+
  scale_color_manual(values =mycol)+
  theme_graph() +
  theme(panel.grid =element_blank()) +
  labs(x="DC1",y="DC2")+guides(fill=guide_legend(title = " "))+
  theme(legend.title = element_text(size = 10,face = "bold"))+
  theme(legend.text = element_text(size = 10,face="bold")) +
  theme(axis.text.x.bottom = element_text(hjust = 0.5, vjust = 0.5, angle = 0)) +
  theme(plot.title=element_text(size = 12,color="black",face="bold"),
        axis.text.x=element_text(size=12,color="black",face="bold",angle=0,hjust = 1,vjust = 1),
        axis.text.y=element_text(size=12,color="black",face="bold"),
        axis.title.x=element_text(size = 12,vjust = 1,face="bold"),
        axis.title.y=element_text(size = 12,face="bold"),
        axis.line = element_line(linewidth = 0.75, colour = "black"),
        axis.ticks = element_line(linewidth = 0.75))




