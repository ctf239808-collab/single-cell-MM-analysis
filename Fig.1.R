
## === Fig.1B–G ===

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

setwd("E:\\MM\\WBM\\HM28")
scRNA_harmony <- readRDS("scRNA_harmony_HM28.anno.rds")

qual_col_pals <- brewer.pal.info[brewer.pal.info$category == 'qual', ]
col_vector <- unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))
col_vector <- col_vector[-c(5,6,7,16,19)]

plot_umap_with_labels <- function(obj, group.by, label_field = "anno") {
  p <- DimPlot(obj, group.by = group.by, label = FALSE, repel = TRUE)
  label_data <- p$data %>%
    group_by(.data[[label_field]]) %>%
    summarize(x = median(UMAP_1), y = median(UMAP_2), .groups = 'drop')
  
  p + geom_text_repel(
    data = label_data,
    aes(x = x, y = y, label = .data[[label_field]]),
    size = 5, fontface = "bold", box.padding = 0.5, point.padding = 0.3
  ) +
    theme(
      strip.text = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 12, face = "bold"),
      axis.title = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 12, face = "bold"),
      axis.line = element_line(size = 0.8, color = "black"),
      axis.ticks = element_line(size = 0.8, color = "black")
    ) +
    ggtitle(NULL)
}

## === Fig.1B,C,D ===
pp1 <- plot_umap_with_labels(scRNA_harmony, "orig.ident")
ggsave("scRNA_harmony_Fig.1B.tiff", dpi=300, plot=pp1, width=14, height=8)

pp2 <- plot_umap_with_labels(scRNA_harmony, "group.a")
ggsave("scRNA_harmony_Fig.1C.tiff", dpi=300, plot=pp2, width=14, height=8)

pp3 <- plot_umap_with_labels(scRNA_harmony, "anno")
ggsave("scRNA_harmony_Fig.1D.tiff", dpi=300, plot=pp3, width=14, height=8)


## === Fig.1E ===
Idents(scRNA_harmony) <- factor(scRNA_harmony$anno, 
                                levels=c("MEPs","Megakaryocytes","mDCs","Stromal cells","pDCs","CD16+monocytes","CD14+monocytes",
                                         "NK cells","T cells","Plasma cells","B cells","Pro-B cells","Pre-B cells","GMPs","HSCs")
)

markers.all <- c("CD34","AVP","AZU1","MPO","DNTT","MME","TCL1A","CD79B","CD79A","MS4A1",
                 "SDC1","XBP1","CD3D","CD3E","GNLY","NKG7","S100A9","CD14","FCGR3A","MS4A7",
                 "LILRA4","PLD4","NNMT","CXCL12","FCER1A","CD1C","CLEC10A",
                 "ITGA2B","PPBP","PF4","GNG11","SLC40A1","PKIG")

p_dot <- DotPlot(scRNA_harmony, features = markers.all) + 
  theme(axis.text.x.bottom = element_text(angle = 90, hjust = 1, vjust = 1)) +
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression') +
  theme_cowplot() + ylab('')

ggsave("D:\\Work\\grant\\HM28.anno.dotplot.tiff", dpi=300, plot=p_dot, width=10, height=4)


## === Fig.1F ===
pB2_df <- table(scRNA_harmony$anno, scRNA_harmony$group.a) %>% as.data.frame()
colnames(pB2_df) <- c("Cluster", "Sample", "Number")

pB2_df$Cluster <- factor(pB2_df$Cluster,
                         levels=c("HSCs","GMPs","Pre-B cells","Pro-B cells","B cells","Plasma cells",
                                  "T cells","NK cells","CD14+monocytes","CD16+monocytes","pDCs",
                                  "Stromal cells","mDCs","Megakaryocytes","MEPs")
)
pB2_df$Sample <- factor(pB2_df$Sample, levels=c("HD","OR","SOR"))

pB4 <- ggplot(pB2_df, aes(x=Sample, y=Number, fill=Cluster)) +
  geom_bar(stat="identity", width=0.8, position="fill") +
  scale_fill_manual(values=col_vector[1:15]) +
  labs(y="Proportion", x="") +
  theme_classic() +
  theme(
    panel.grid = element_blank(),
    legend.text = element_text(size=12, face="bold"),
    axis.text.x.bottom = element_text(angle=45, hjust=1),
    axis.text = element_text(size=12, face="bold"),
    axis.title.y = element_text(size=12, face="bold")
  )

ggsave("HM28.proportion.tiff", dpi=300, plot=pB4, width=3, height=4)


## === Fig.1G ===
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
dir.create("HM28_boxplots", showWarnings = FALSE)

for (cell in celltypes) {
  p <- plot_celltype_box(cell)
  filename <- file.path("HM28_boxplots", paste0("HM28.boxplot_", gsub(" ", "_", cell), ".tiff"))
  ggsave(filename, plot = p, dpi = 300, width = 4, height = 4)
  message("saved: ", filename)
}

message("save all the boxplot to folder：HM28_boxplots/")
