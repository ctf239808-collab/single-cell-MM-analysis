


## === Fig.5A ===

#BiocManager::install("SingleR")
#BiocManager::install('limma')
#install.packages("ggthemes")
#install.packages("ggprism")
#BiocManager::install("AUCell")
#BiocManager::install("clusterProfiler")
#install.packages("doParallel")
#install.packages("doRNG")
#install.packages("msigdbr")
library(dplyr)
library(Seurat)
library(tidyverse)
library(patchwork)
library('GSEABase')
library(GSVA)
library(msigdbr)
library(SingleR)
library(msigdbr)
library(limma)
library(stringr)
library(ggplot2)
library(ggthemes)
library(ggprism)
library(msigdbr)
library(harmony)
library(cowplot)
library(AUCell)
library(clusterProfiler)
library(doParallel)
library(doRNG)
library(ggraph)


setwd("E:\\MM\\WBM\\HM28")
scRNA_harmony=readRDS("HM28_scRNA_harmony_monocytes.anno.rds")

#m_df<- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "KEGG")
m_df<- msigdbr(species = "human",  category = "H" )
geneSets <- m_df %>% split(x = .$gene_symbol, f = .$gs_name)

table(scRNA_harmony$anno,scRNA_harmony$group)

Idents(scRNA_harmony)="anno"
exp=scRNA_harmony@assays$RNA@data
exp=as.matrix(exp)


GSVA_hall <- gsva(expr=exp, 
                  gset.idx.list=geneSets, 
                  mx.diff=T, 
                  kcdf="Gaussian",
                  parallel.sz=4) 
head(GSVA_hall)
#write.csv(GSVA_hall,file = "scRNA_harmony.mono.GSVA_hall.csv")

group <- factor(scRNA_harmony@meta.data$group.a, levels = c("HD","OR","SOR"))
design <- model.matrix(~0+group)
colnames(design) = levels(factor(group))
rownames(design) = colnames(GSVA_hall)
design

# Tunmor VS Normal
compare <- makeContrasts(OR - SOR, levels=design)
fit <- lmFit(GSVA_hall, design)
fit2 <- contrasts.fit(fit, compare)
fit3 <- eBayes(fit2)
Diff <- topTable(fit3, coef=1, number=200)
head(Diff)

dat_plot <- data.frame(id = row.names(Diff),
                       t = Diff$t)
dat_plot$id <- str_replace(dat_plot$id , "HALLMARK_","")
dat_plot$threshold = factor(ifelse(dat_plot$t  >-2, ifelse(dat_plot$t >= 2 ,'Up','NoSignifi'),'Down'),levels=c('Up','Down','NoSignifi'))
dat_plot <- dat_plot %>% arrange(t)
dat_plot$id <- factor(dat_plot$id,levels = dat_plot$id)

p <- ggplot(data = dat_plot,aes(x = id,y = t,fill = threshold)) +
  geom_col()+
  coord_flip() +
  scale_fill_manual(values = c('Up'= '#FFBF00','NoSignifi'='#cccccc','Down'='#DD4F4E')) +
  geom_hline(yintercept = c(-2,2),color = 'white',size = 0.5,lty='dashed') +
  xlab('') + 
  ylab('t value of GSVA score, OR VS SOR') + 
  guides(fill=F)+ 
  theme_prism(border = T) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )
p

low1 <- dat_plot %>% filter(t < -2) %>% nrow()
low0 <- dat_plot %>% filter( t < 0) %>% nrow()
high0 <- dat_plot %>% filter(t < 2) %>% nrow()
high1 <- nrow(dat_plot)

p <- p + geom_text(data = dat_plot[1:low1,],aes(x = id,y = 0.1,label = id),
                   hjust = 0,color = 'black') + 
  geom_text(data = dat_plot[(low1 +1):low0,],aes(x = id,y = 0.1,label = id),
            hjust = 0,color = 'grey') + 
  geom_text(data = dat_plot[(low0 + 1):high0,],aes(x = id,y = -0.1,label = id),
            hjust = 1,color = 'grey') + 
  geom_text(data = dat_plot[(high0 +1):high1,],aes(x = id,y = -0.1,label = id),
            hjust = 1,color = 'black') 

p

ggsave("gsva_bar_mono_OR&SOR.tiff",p,width = 15,height  = 10)


## === Fig.5B ===

m_df<- msigdbr(species = "human",  category = "H" )
geneSets <- m_df %>% split(x = .$gene_symbol, f = .$gs_name)
colnames(scRNA_harmony@meta.data)
table(scRNA_harmony$anno)
Idents(scRNA_harmony)="anno"
exp=AverageExpression(scRNA_harmony) 
exp=exp[["RNA"]]

GSVA_hall <- gsva(expr=as.matrix(exp), 
                  gset.idx.list=geneSets, 
                  mx.diff=T, 
                  kcdf="Gaussian",
                  parallel.sz=4) 
head(GSVA_hall)
library(stringr)
colanno=GSVA_hall
colanno=data.frame(GSVA_hall)
colanno$pathway=rownames(colanno)
colanno$pathway <- str_replace(colanno$pathway , "HALLMARK_","")
rownames(colanno)=colanno$pathway
colanno$pathway=NULL
plot=pheatmap::pheatmap(colanno, 
                        cluster_rows = T,
                        cluster_cols =T,
                        show_colnames=T,
                        scale = "row",
                        color =colorRampPalette(c("#0044BB", "skyblue1","lightgrey","darkgoldenrod1", "firebrick3"))(15))
setwd("E:\\MM\\WBM\\HM28")
ggsave("scRNA_harmony_HM28.mono.GSVA.Hallmark.tiff", dpi=300, plot = plot, width = 6, height = 10)  

## === Fig.5C ===

cells_rankings <- AUCell_buildRankings(sc2@assays$RNA@data,  nCores=4, plotStats=TRUE) 

cells_rankings
setwd("E:\\MM\\WBM\\HM28")
c2 <- read.gmt("c2.cp.kegg.v7.5.1.symbols.gmt")

msigdbr_species()
m_df<- msigdbr(species = "Homo sapiens",  category = "H")
fgsea_sets<- m_df %>% split(x = .$gene_symbol, f = .$gs_name)
cells_AUC <- AUCell_calcAUC(fgsea_sets, cells_rankings,nCores =1, aucMaxRank=nrow(cells_rankings)*0.1)

grep("TNF",rownames(cells_AUC@assays@data$AUC),value = T)
grep("TGF",rownames(cells_AUC@assays@data$AUC),value = T)
grep("INFLAMMATORY",rownames(cells_AUC@assays@data$AUC),value = T)

geneSet <- "HALLMARK_TNFA_SIGNALING_VIA_NFKB"
geneSet <- "HALLMARK_TGF_BETA_SIGNALING"
geneSet <- "HALLMARK_INFLAMMATORY_RESPONSE"

aucs <- as.numeric(getAUC(cells_AUC)[geneSet, ])
sc2$AUC <- aucs
df<- data.frame(sc2@meta.data, sc2@reductions$umap@cell.embeddings)
colnames(df)
class_avg <- df %>%
  group_by(group) %>%
  summarise(
    UMAP_1 = median(UMAP_1),
    UMAP_2 = median(UMAP_2)
  )
df$group.a <- factor(df$group.a,levels = c("HD", "OR", "SOR"))
plot=ggplot(df, aes(UMAP_1, UMAP_2))  +
  geom_point(aes(colour  = AUC)) + viridis::scale_color_viridis(option="C") +
  ggrepel::geom_label_repel(aes(label = anno),
                            data = class_avg,
                            size = 3,
                            label.size = 1,
                            segment.color = NA,
                            label=""
  )+  
  guides(color = guide_colorbar(title.vjust = 0.5,
                                barwidth = 0.5,
                                barheight = 5))+
  #theme(legend.position = "none") +
  #theme_bw() + 
  facet_grid(.~group.a)+
  theme_graph() +
  theme(legend.title = element_text(size = 12,face = "bold"))+
  theme(legend.text = element_text(size = 10,face="bold")) +
  theme(plot.title=element_text(size = 12,color="black",face="bold"),
        axis.text.x=element_text(size=12,color="black",face="bold",angle=0,hjust = 0.5,vjust = 0.5),
        axis.text.y=element_text(size=12,color="black",face="bold"),
        axis.title.x=element_text(size = 12,vjust = 1,face="bold"),
        axis.title.y=element_text(size = 12,face="bold"),
        axis.line = element_line(linewidth = 0.75, colour = "black"),
        axis.ticks = element_line(linewidth = 0.75))
ggsave("scRNA_harmony_HM28.mono.tiff", dpi=300, plot = plot, width = 12, height = 4)  

