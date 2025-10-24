

# === Fig.2A cell density ===

#BiocManager::install("Nebulosa")
library("Nebulosa")
library("Seurat")
library(ggraph)
library(igraph)

setwd('E:\\MM\\WBM\\HM28')
scRNA_harmony=readRDS("scRNA_harmony_HM28.anno.rds")

pt_size = 1
x=as.data.frame(scRNA_harmony@active.ident)

df <- scRNA_harmony@reductions$umap@cell.embeddings
df <- cbind(df, as.data.frame(scRNA_harmony@meta.data))

get_density <- function(x, y, ...) {
  dens <- MASS::kde2d(x, y, ...)
  ix <- findInterval(x, dens$x)
  iy <- findInterval(y, dens$y)
  ii <- cbind(ix, iy)
  return(dens$z[ii])
}

df$orig.ident
for (i in unique(df$orig.ident)) {
  id <- which(df$orig.ident==i)
  gd <- get_density(df$UMAP_1[id], df$UMAP_2[id], n = 100)
  df[id,'Density'] <- gd/max(gd)
}

font_size = 15
point_size = 0.1
point_shape = '.'
point_alpha = 0.5
point_size=0.5
point_shape=15
col_variable = NULL
breaks = seq(0,1,0.25)
library(ggplot2)
df$group.a <- factor(df$group.a,levels = c("HD", "OR", "SOR"))

p=ggplot(df,aes(x = UMAP_1,y = UMAP_2, col = Density)) +
  geom_point(size = point_size, shape = point_shape, alpha = point_alpha) +
  theme_graph() +
  theme(legend.title = element_text(size = 8,face = "bold"))+
  facet_wrap(~ group.a, ncol =3) +
  scale_colour_viridis_c(option = 'H',direction = 1,breaks = breaks) +
  theme(legend.position="right")+
  theme(axis.text.x.bottom = element_text(hjust = 0.5, vjust = 0.5, angle = 0)) +
  theme(plot.title=element_text(size = 12,color="black",face="bold"),
        axis.text.x=element_text(size=12,color="black",face="bold",angle=0,hjust = 1,vjust = 1),
        axis.text.y=element_text(size=12,color="black",face="bold"),
        axis.title.x=element_text(size = 12,vjust = 0.5,face="bold"),
        axis.title.y=element_text(size = 12,face="bold"),
        axis.line = element_line(linewidth = 0.75, colour = "black"),
        axis.ticks = element_line(linewidth = 0.75))+
  guides(color = guide_colorbar(title.vjust = 0.5,
                                barwidth = 0.5,
                                barheight = 5))

ggsave("HM28.density_group.a.tiff",dpi=300,p,width = 16,height  = 12)


# === Fig.2B 3D.Plot===

library(Seurat)
library(scatterplot3d)

setwd("E:\\MM\\WBM\\HM28")
scRNA_harmony =readRDS("scRNA_harmony_HM28.anno.new.rds")
table(scRNA_harmony@meta.data$anno)
table(scRNA_harmony@meta.data$group.a)

Idents(scRNA_harmony)="anno"
sc.pca=subset(scRNA_harmony,idents = c("CD14+monocytes","CD16+monocytes","T cells"))

Idents(sc.pca)="group.a"
sc.pca@active.ident
table(sc.pca@active.ident)
sc.pca@meta.data$group.a=factor(sc.pca@meta.data$group.a,levels = c("HD", "OR", "SOR"))
x=AverageExpression(sc.pca ,add.ident="anno")
x1=AverageExpression(sc.pca)
x=x$RNA
x1=x1$RNA
pca <- prcomp(t(x))
pca.data=pca$x
rownames(pca.data)
pca.data=as.data.frame(pca.data)
pca.data=pca.data[,1:3]
pca.data$group.x = c(rep("HD",30),rep("OR",30),rep("SOR",24))
s1=strsplit(rownames(pca.data),split = "_",fixed = T)
type=sapply(s1, function(x){x[1]} )
pca.data$cell.type = c(rep(c("CD14+monocytes","CD16+monocytes","T cells"),28 ))
Type.p=c(rep(11,28),rep(16,28),rep(17,28))
cell.type.p = c(rep(c("firebrick","blue1","orange"),28 ))
colors.lib <- c("firebrick","blue1","orange")
shapes.lib = c(11,16,17)
getwd()

# Source the function
source( "3D.plot.R" )

# 3D scatter plot
s3d <- scatterplot3d(pca.data[,c("PC1","PC2","PC3")],
                     pch = Type.p,color = cell.type.p, 
                     cex.symbols = 1,grid=FALSE, box=FALSE, 
                     main = "3D PCA plot")
legend("topright",
       c("CD14+monocytes","CD16+monocytes","T cells"),
       fill=c("firebrick","blue1","orange"),
       box.col=NA)

legend("top",
       c('HD','OR','SOR'),
       pch = shapes.lib,
       box.col=NA)

p=addgrids3d(pca.data[,c("PC1","PC2","PC3")], grid = c("xy", "xz", "yz"))
ggsave("scRNA_harmony_HM28.mono.3D.pca.tiff", dpi=300, plot = p, width = 9, height = 4)

