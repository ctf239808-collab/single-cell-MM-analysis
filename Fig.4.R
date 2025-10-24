

## === Fig.4A–F ===

library(Seurat)
library(cowplot)
library(dplyr)
library(patchwork)
library(viridis)
library(ggpubr)
library(ggrepel)
library(RColorBrewer)
library(reshape2)
library(tidyverse)
library(ggsignif)
library(ggplot2)
library(ggrepel)

setwd("E:\\MM\\WBM\\HM28")
scRNA_harmony <- readRDS("HM28_scRNA_harmony_monocytes.anno.rds")

ClusterName_color_panel<-c("Mono_CD14"="#B3DE69","TAMO_IL1B"="#FCCDE5","TAMO_PADI4"="#BEBADA",
                           "TAMO_MX1"="#FB8072","Mono_CD16"="#80B1D3","Macrophages"="#FDB462")

## === Fig.4A ===

p0 <- DimPlot(scRNA_harmony, group.by = "anno", label = FALSE, repel = TRUE) +
  scale_color_manual(values = ClusterName_color_panel) +
  scale_fill_manual(values = ClusterName_color_panel)

plot_data0 <- p0$data %>%
  group_by(anno) %>%
  summarize(x = median(UMAP_1), y = median(UMAP_2), .groups = 'drop')

pp0 <- p0 +
  geom_text_repel(
    data = plot_data0,
    aes(x = x, y = y, label = anno),
    size = 5,
    fontface = "bold",
    box.padding = 0.5,
    point.padding = 0.3
  ) +
  ggtitle(NULL) +
  theme(
    strip.text = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12, face = "bold"),
    axis.line = element_line(size = 0.8, color = "black"),
    axis.ticks = element_line(size = 0.8, color = "black")
  )

pp0

ggsave("scRNA_harmony_Fig.4A.tiff", dpi=300, plot=pp0, width=14, height=8)

## === Fig.4B ===

p <- DimPlot(scRNA_harmony, group.by = "anno", split.by = "group.a", label = FALSE, repel = TRUE)+
  scale_color_manual(values = ClusterName_color_panel) +
  scale_fill_manual(values = ClusterName_color_panel)

plot_data <- p$data %>%
  group_by(anno) %>%
  summarize(x = median(UMAP_1), y = median(UMAP_2), .groups = 'drop')
pp=p + geom_text_repel(
  data = plot_data,
  aes(x = x, y = y, label = anno),
  size = 5,                
  fontface = "bold",      
  box.padding = 0.5,
  point.padding = 0.3
) +
  ggtitle(NULL) +
  theme(
    strip.text = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12, face = "bold"),
    axis.line = element_line(size = 0.8, color = "black"),
    axis.ticks = element_line(size = 0.8, color = "black")
  )
ggsave("scRNA_harmony_Fig.4B.tiff", dpi=300, plot=pp, width=14, height=8)


## === Fig.4C ===
Idents(scRNA_harmony) <- factor(scRNA_harmony$anno, 
                                levels=c("Macrophages","Mono_CD16","TAMO_MX1","TAMO_IL1B","TAMO_PADI4","Mono_CD14"))

markers.all <- c("CD14","FCN1","PLBD1","PADI4","IL1B","EREG","CXCL2","VEGFA","MX1","IFIT3",
                 "FYB1","FCGR3A","LINC01272","SERPINA1","CD68","CD163","C1QA","C1QB","FOLR2")

p_dot <- DotPlot(scRNA_harmony, features = markers.all) + 
  theme(axis.text.x.bottom = element_text(angle = 90, hjust = 1, vjust = 1)) +
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression') +
  theme_cowplot() + ylab('')

ggsave("HM28.mono.anno.dotplot.tiff", dpi=300, plot=p_dot, width=10, height=4)

## === Fig.4D ===
library("Nebulosa")

plot_density(scRNA_harmony, "CD14",pal = "plasma")+
  theme(plot.title = element_text(size =15,face="bold",hjust = 0.5))+guides(fill=FALSE)
plot_density(scRNA_harmony, "FCGR3A",pal = "plasma")+
  theme(plot.title = element_text(size =15,face="bold",hjust = 0.5))+guides(fill=FALSE)
plot_density(scRNA_harmony, "IL1B",pal = "plasma")+
  theme(plot.title = element_text(size =15,face="bold",hjust = 0.5))+guides(fill=FALSE)
plot_density(scRNA_harmony, "PADI4",pal = "plasma")+
  theme(plot.title = element_text(size =15,face="bold",hjust = 0.5))+guides(fill=FALSE)
plot_density(scRNA_harmony, "MX1",pal = "plasma")+
  theme(plot.title = element_text(size =15,face="bold",hjust = 0.5))+guides(fill=FALSE)
plot_density(scRNA_harmony, "C1QB",pal = "plasma")+
  theme(plot.title = element_text(size =15,face="bold",hjust = 0.5))+guides(fill=FALSE)


## === Fig.4E ===

pB2_df <- table(scRNA_harmony$anno, scRNA_harmony$orig.ident) %>% as.data.frame()
colnames(pB2_df) <- c("Cluster", "Sample", "Number")

pB2_df$Cluster <- factor(pB2_df$Cluster,
                         levels=c("Mono_CD14","TAMO_PADI4","TAMO_IL1B","TAMO_MX1","Mono_CD16","Macrophages")
)
pB2_df$Sample <- factor(pB2_df$Sample, levels=c("HA", "HB", "HF", "HH", "HK", "HL", "HN", "HO", "HU", "HW","MM098","MM174","MM209","MM042", "MM043","MM088","MM163","MM173","MM188","MM220",
                                                "MM158","MM226","MM233","MM012", "MM023","MM089", "MM068","MM203"))

pB5 <- ggplot(pB2_df, aes(x=Sample, y=Number, fill=Cluster)) +
  geom_bar(stat="identity", width=0.8, position="fill") +
  scale_fill_manual(values=ClusterName_color_panel) +
  labs(y="Proportion", x="") +
  theme_classic() +
  theme(
    panel.grid = element_blank(),
    legend.text = element_text(size=12, face="bold"),
    axis.text.x.bottom = element_text(angle=45, hjust=1),
    axis.text = element_text(size=12, face="bold"),
    axis.title.y = element_text(size=12, face="bold")
  )

ggsave("HM28.mono.proportion.tiff", dpi=300, plot=pB5, width=3, height=4)


## === Fig.4F ===
group_map <- c(
  "HA"="HD","HB"="HD","HF"="HD","HH"="HD","HK"="HD","HL"="HD",
  "HN"="HD","HO"="HD","HU"="HD","HW"="HD",
  "MM012"="SOR","MM023"="SOR","MM042"="OR","MM043"="OR","MM068"="SOR","MM088"="OR",
  "MM089"="SOR","MM098"="OR","MM158"="SOR","MM163"="OR","MM173"="OR","MM174"="OR",
  "MM188"="OR","MM203"="SOR","MM209"="OR","MM220"="OR","MM226"="SOR","MM233"="SOR"
)

x <- table(scRNA_harmony$anno, scRNA_harmony$group)
x3 <- prop.table(t(x), 1) %>% t()
x4 <- as.data.frame(as.table(x3))
colnames(x4) <- c("celltype", "group", "Freq")
x4$proportion <- x4$Freq * 100
x4$group.a <- group_map[x4$group]
x4 <- na.omit(x4)
x4$group.a <- factor(x4$group.a, levels=c("HD","OR","SOR"))

plot_celltype_box <- function(celltype_name, data=x4) {
  df <- subset(data, celltype == celltype_name)
  ggplot(df, aes(x=group.a, y=proportion, fill=group.a)) +
    geom_boxplot(outlier.color="white") +
    geom_jitter(height=0.05, width=0.1, color="black") +
    scale_fill_manual(values=brewer.pal(3, "RdBu")[c(3,2,1)]) +
    theme_classic() +
    ylab(paste0("% ", celltype_name, " in sample")) +
    ggtitle(celltype_name) +
    geom_signif(
      comparisons = list(c("OR","HD"), c("SOR","HD"), c("OR","SOR")),
      step_increase = 0.15, map_signif_level = F, size = 1, textsize = 5, test = t.test
    ) +
    theme(
      plot.title = element_text(size=15, face="bold", hjust=0.5),
      axis.text = element_text(size=12, face="bold"),
      axis.title.y = element_text(size=12, face="bold"),
      legend.position = "none"
    )
}

# save boxplot
celltypes <- unique(x4$celltype)
dir.create("HM28_mono.boxplots", showWarnings = FALSE)

for (cell in celltypes) {
  p <- plot_celltype_box(cell)
  filename <- file.path("HM28_mono.boxplots", paste0("HM28.mono.boxplot_", gsub(" ", "_", cell), ".tiff"))
  ggsave(filename, plot = p, dpi = 300, width = 4, height = 4)
  message("saved: ", filename)
}

message("save all the boxplot to folder：HM28_mono.boxplots/")
