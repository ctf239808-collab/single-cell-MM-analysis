

Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
rm(list=ls())

#install.packages("ggalluvial")
#install.packages('NMF')
#devtools::install_github("jokergoo/circlize")
#devtools::install_github("jokergoo/ComplexHeatmap")
#devtools::install_github("sqjin/CellChat")

library(data.table)
library(dplyr)
library(Seurat)
library(tidyverse)
library(patchwork)
library(CellChat)
library(ggalluvial)
library(ggsci)
library(ComplexHeatmap)
library(circlize)
library(NMF)
library(future)
plan("multicore", workers = 4)
plan()

CellChatDB <- CellChatDB.human
unique(CellChatDB$interaction$annotation)
CellChatDB.use <- CellChatDB

#Comparative analysis of cell-cell communication from pairs of scRNA-seq datasets
setwd("E:\\MM\\WBM\\HM28")
cellchat.OR <- readRDS("cellchat_OR.MoP.rds")
cellchat.SOR <- readRDS("cellchat_SOR.MoP.rds")

cellchat.OR <- updateCellChat(cellchat.OR)
cellchat.SOR <- updateCellChat(cellchat.SOR)

object.list <- list(OR = cellchat.OR, SOR = cellchat.SOR)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
cellchat@DB <- CellChatDB.use
saveRDS(object.list, file = "cellchat_cc.list_OR_SOR.rds")
saveRDS(cellchat, file = "cellchat_merged_OR_SOR.rds")

# === Fig.6A ===
weight.max <- getMaxWeight(object.list, attribute = c("idents","weight"))
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$weight, weight.scale = T, vertex.weight = as.numeric(table(object.list[[i]]@meta$anno)),
                   label.edge= F, edge.weight.max = weight.max[2], edge.width.max =
                     12, title.name = paste0("Interaction weights/strength - ", names(object.list)[i]))}

# === Fig. 6B ===

num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]],
                                               title = names(object.list)[i], weight.MinMax = weight.MinMax)}
patchwork::wrap_plots(plots = gg)

# === Supplementary Fig. 4F and 4G ===
cellchat <- computeNetSimilarityPairwise(cellchat, type = "functional")
cellchat <- netEmbedding(cellchat, umap.method="uwot",type = "functional") 
cellchat <- netClustering(cellchat, type = "functional",do.parallel=FALSE)
netVisual_embeddingPairwise(cellchat, type = "functional", label.size = 3.5)
netVisual_embeddingPairwiseZoomIn(cellchat, type = "functional", nCol = 2)

netVisual_bubble(cellchat, sources.use = c(1,2), targets.use = c(1:15),comparison= c(1, 2), angle.x = 45) 
gg1 <- netVisual_bubble(cellchat, sources.use = c(2), targets.use = c(1:15), comparison = c(1, 2), max.dataset = 2, title.name = "Increased signaling in OR",
                        angle.x = 45, remove.isolate = T)
gg2 <- netVisual_bubble(cellchat, sources.use = c(2), targets.use = c(1:15), comparison = c(1, 2), max.dataset = 3, title.name = "Decreased signaling in OR",
                        angle.x = 45, remove.isolate = T)
gg=gg1 + gg2
ggsave("bubble_increase_decrease_signaling.tiff",plot=gg,dpi=300,width=16,height=12)

# === Bubble plot (Fig.6G) ===
pairLR.use.up = net.up[, "interaction_name", drop = F]
gg1 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.up, sources.use = 2, targets.use = c(1:15), comparison = c(1, 2), angle.x = 90, remove.isolate =  T,title.name = paste0("Up-regulated signaling in ", names(object.list)[2]))
pairLR.use.down = net.down[, "interaction_name", drop = F]
gg2 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.down, sources.use = 2, targets.use = c(1:15), comparison = c(1, 2), angle.x = 90, remove.isolate = T,title.name = paste0("Down-regulated signaling in ", names(object.list)[2]))
gg1 + gg2
ggsave("CD14mono.up.regulated signaling in OR.tiff",plot=gg1,dpi=300,width=10,height=12)


# === Circle plot (Fig.6C)===

pathways.show <- c("THBS")
weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], edge.width.max = 10, 
                      vertex.weight = as.numeric(table(object.list[[i]]@meta$anno)),
                      signaling.name = paste(names(object.list)[i],pathways.show))}

# === Heatmap plot (Fig.6F)===

pathways.show <- c("THBS")
par(mfrow = c(1,2), xpd=TRUE)
ht <- list()
for (i in 1:length(object.list)) {
  ht[[i]] <- netVisual_heatmap(object.list[[i]], signaling = pathways.show, color.heatmap = "Reds",title.name = paste(pathways.show, "signaling ",names(object.list)[i]))
}
ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))

cellchat@meta$datasets = factor(cellchat@meta$datasets, levels = c("OR","SOR")) # set factor level
plotGeneExpression(cellchat, signaling = "THBS", split.by = "datasets", colors.ggplot = T)

# === Fig.6D and 6E ===

library(ggplot2)
library(ggpubr)
library(Seurat)

setwd("E:\\MM\\WBM\\HM28")
scRNA_harmony=readRDS("scRNA_harmony_HM28.anno.new.rds")

my_colors <- c("OR" = "#FB8072", "SOR" = "#8DD3C7")

#  === Fig.6D THBS1 ===
sc.FURIN = subset(scRNA_harmony, THBS1 > 0)
Idents(sc.FURIN) = "group.a"
sc.FURIN = subset(sc.FURIN, ident = c("OR", "SOR"))

FURIN.exp = sc.FURIN@assays$RNA@data["THBS1", ]
FURIN.exp.m = sc.FURIN@meta.data
FURIN.exp.m$exp = FURIN.exp
FURIN.exp.m$Cohort = factor(FURIN.exp.m$group.a, levels = c("OR", "SOR"))

y_upper = max(FURIN.exp.m$exp) * 1.25

p1 <- ggplot(FURIN.exp.m, aes(Cohort, exp, fill = Cohort)) +
  geom_violin(trim = FALSE, alpha = 0.9, color = "black", linewidth = 0.6) +
  geom_boxplot(width = 0.8, #fill = "white", 
               color = "black",
               outlier.shape = NA, linewidth = 0.8) +
  geom_jitter(width = 0.2, height = 0, shape = 16, size = 0.6, alpha = 0.6) +
  stat_compare_means(method = "t.test", label = "p.format",
                     label.y = y_upper * 0.98, size = 4.6, fontface = "bold") +
  scale_fill_manual(values = my_colors) +
  scale_y_continuous(limits = c(0, y_upper)) +
  theme_classic() +
  labs(y = "Expression Level", x = "", title = "THBS1") +
  theme(
    plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
    axis.text = element_text(size = 11, face = "bold"),
    axis.title.y = element_text(size = 12, face = "bold"),
    legend.position = "none",
    panel.border = element_rect(color = "black", fill = NA, size = 1.0) 
  )

p1
ggsave("THBS1.expression.pdf",p1,width = 4,height  = 4)

#  === Fig.6E SDC1 ===
sc.FURIN = subset(scRNA_harmony, SDC1 > 0)
Idents(sc.FURIN) = "group.a"
sc.FURIN = subset(sc.FURIN, ident = c("OR", "SOR"))

FURIN.exp = sc.FURIN@assays$RNA@data["SDC1", ]
FURIN.exp.m = sc.FURIN@meta.data
FURIN.exp.m$exp = FURIN.exp
FURIN.exp.m$Cohort = factor(FURIN.exp.m$group.a, levels = c("OR", "SOR"))

y_upper = max(FURIN.exp.m$exp) * 1.25

p2 <- ggplot(FURIN.exp.m, aes(Cohort, exp, fill = Cohort)) +
  geom_violin(trim = FALSE, alpha = 0.9, color = "black", linewidth = 0.6) +
  geom_boxplot(width = 0.6, #fill = "white", 
               color = "black",
               outlier.shape = NA, linewidth = 0.8) +
  geom_jitter(width = 0.35, height = 0, shape = 16, size = 0.4, alpha = 0.6) +
  stat_compare_means(method = "t.test", label = "p.format",
                     label.y = y_upper * 0.98, size = 4.6, fontface = "bold") +
  scale_fill_manual(values = my_colors) +
  scale_y_continuous(limits = c(0, y_upper)) +
  theme_classic() +
  labs(y = "Expression Level", x = "", title = "SDC1") +
  theme(
    plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
    axis.text = element_text(size = 11, face = "bold"),
    axis.title.y = element_text(size = 12, face = "bold"),
    legend.position = "none",
    panel.border = element_rect(color = "black", fill = NA, size = 1.0) 
  )

p2
ggsave("SDC1.expression.pdf",p2,width = 4,height  = 4)


