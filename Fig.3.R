

## === Fig.3A–H ===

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
scRNA_harmony <- readRDS("HM28.P.harmony.rds")
qual_col_pals <- brewer.pal.info[brewer.pal.info$category == 'qual', ]
col_vector <- unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))
col_vector <- col_vector[-c(5,6,7,16,19)]

## === Fig.3A ===

p0 <- DimPlot(scRNA_harmony, group.by = "anno", label = FALSE, repel = TRUE) 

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

ggsave("scRNA_harmony_Fig.3A.tiff", dpi=300, plot=pp0, width=14, height=8)

## === Fig.3B ===

p <- DimPlot(scRNA_harmony, group.by = "anno", split.by = "group.a", label = FALSE, repel = TRUE)
plot_data <- p$data %>%group_by(anno) %>%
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
ggsave("scRNA_harmony_Fig.3B.tiff", dpi=300, plot=pp, width=14, height=8)


## === Fig.3C ===
Idents(scRNA_harmony) <- factor(scRNA_harmony$anno, 
                                levels=c("PB","PC","TPB","TPC","TPB_CIN","TPC_CIN"))

markers.all <- c("IGHA1","IGHA2","IGHG1","IGHG2","IGHG3","MZB1","SDC1","DKC1","RRM2","ZWINT",
                 "MCM7","ATAD2")

p_dot <- DotPlot(scRNA_harmony, features = markers.all) + 
  theme(axis.text.x.bottom = element_text(angle = 90, hjust = 1, vjust = 1)) +
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression') +
  theme_cowplot() + ylab('')

ggsave("HM28.mono.anno.dotplot.tiff", dpi=300, plot=p_dot, width=10, height=4)


## === Fig.3D ===

pB2_df <- table(scRNA_harmony$anno, scRNA_harmony$orig.ident) %>% as.data.frame()
colnames(pB2_df) <- c("Cluster", "Sample", "Number")

pB2_df$Cluster <- factor(pB2_df$Cluster,
                         levels=c("PB","PC","TPB","TPC","TPB_CIN","TPC_CIN")
)
pB2_df$Sample <- factor(pB2_df$Sample, levels=c("HA", "HB", "HF", "HH", "HK", "HL", "HN", "HO", "HU", "HW","MM098","MM174","MM209","MM042", "MM043","MM088","MM163","MM173","MM188","MM220",
                                                "MM158","MM226","MM233","MM012", "MM023","MM089", "MM068","MM203"))

pB5 <- ggplot(pB2_df, aes(x=Sample, y=Number, fill=Cluster)) +
  geom_bar(stat="identity", width=0.8, position="fill") +
  #scale_fill_manual(values=col_vector[1:6]) +
  scale_fill_manual(values=brewer.pal(12,"Set3")[c(1:6)]) +
  labs(y="Proportion", x="") +
  theme_classic() +
  theme(
    panel.grid = element_blank(),
    legend.text = element_text(size=12, face="bold"),
    axis.text.x.bottom = element_text(angle=45, hjust=1),
    axis.text = element_text(size=12, face="bold"),
    axis.title.y = element_text(size=12, face="bold")
  )

ggsave("HM28.MM.proportion.tiff", dpi=300, plot=pB5, width=3, height=4)


## === Fig.3E ===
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
dir.create("HM28_MM.boxplots", showWarnings = FALSE)

for (cell in celltypes) {
  p <- plot_celltype_box(cell)
  filename <- file.path("HM28_MM.boxplots", paste0("HM28.MM.boxplot_", gsub(" ", "_", cell), ".tiff"))
  ggsave(filename, plot = p, dpi = 300, width = 4, height = 4)
  message("saved: ", filename)
}

message("save all the boxplot to folder：HM28_MM.boxplots/")

## === Fig.3F and 3H===

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

scRNA_harmony=readRDS("HM28.P.harmony.rds")
Idents(scRNA_harmony)="orig.ident"
sc.plasma=subset(scRNA_harmony,idents = c("MM023","MM043","MM068","MM098","MM158",
                                          "MM163","MM173","MM174","MM203","MM220",
                                          "MM233"))
DefaultAssay(sc.plasma) <- "RNA"

cyto_signatures <- list(
  t_4_14 = c("NSD2", "FGFR3"),               # t(4;14)
  t_11_14 = c("CCND1"),                      # t(11;14)
  del17p = c("TP53", "FXR2"),                # del17p
  del13q = c("RB1", "DIS3"),                 # del13q
  gain1q = c("MCL1", "UBE2Q1")               # 1q gain
)

for (name in names(cyto_signatures)) {
  sc.plasma <- AddModuleScore(
    object = sc.plasma,
    features = list(cyto_signatures[[name]]),
    name = paste0(name, "_score")
  )
}

for (name in names(cyto_signatures)) {
  score_col <- paste0(name, "_score1")
  label_col <- paste0(name, "_highrisk")
  threshold <- mean(sc.plasma@meta.data[[score_col]]) + sd(sc.plasma@meta.data[[score_col]])
  
  sc.plasma@meta.data[[label_col]] <- ifelse(
    sc.plasma@meta.data[[score_col]] > threshold, "High-risk", "Low-risk"
  )
}

sc.plasma@meta.data$cyto_risk <- apply(
  sc.plasma@meta.data[, grep("_highrisk$", colnames(sc.plasma@meta.data))],
  1,
  function(x) if (any(x == "High-risk")) "High-risk_TPC" else "Standard_TPC"
)

p1 <- DimPlot(
  sc.plasma,
  group.by = "cyto_risk",
  cols = c("gray80", "#D7191C"),
  pt.size = 1.2
) + 
  ggtitle("Annotation of plasma cells with high-risk cytogenetics") +
  theme(plot.title = element_text(hjust = 0.5)) # === Fig.3F ===

feature.genes <- c("NSD2", "FGFR3","CCND1","TP53", "FXR2","RB1", "DIS3","BCL9","MCL1", "UBE2Q1")
p2 <- FeaturePlot(
  sc.plasma,
  features = feature.genes,
  cols = c("gray80", "#D7191C"),
  reduction = "umap",
  combine = TRUE,
  pt.size = 1.0,
  ncol = 5
) # === Fig.3H ===

## === Fig.3G ===
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
rm(list = ls())
options(device = "pdf", bitmapType = "cairo")
pdf.options(useDingbats = FALSE)

suppressPackageStartupMessages({
  library(Seurat)
  library(officer)
  library(xml2)
  library(dplyr)
  library(tidyr)
  library(pheatmap)
})

scRNA <- readRDS("HM28.P.harmony.rds")
Idents(scRNA) <- "group.a"
scRNA_harmony <- subset(scRNA, idents = c("OR", "SOR"))

message("Reading Table 1.docx safely via XML...")
doc <- read_docx("Table 1.docx")
doc_xml <- docx_body_xml(doc)

tbl_nodes <- xml_find_all(doc_xml, "//w:tbl")
tbl <- tbl_nodes[[1]]

rows <- xml_find_all(tbl, ".//w:tr")
table_data <- lapply(rows, function(row) {
  cells <- xml_find_all(row, ".//w:tc")
  texts <- sapply(cells, function(cell) {
    xml_text(xml_find_all(cell, ".//w:t"))
  })
  texts
})

max_cols <- max(sapply(table_data, length))
table_matrix <- t(sapply(table_data, function(x) {
  length(x) <- max_cols
  x
}))
fish_table <- as.data.frame(table_matrix, stringsAsFactors = FALSE)
colnames(fish_table) <- fish_table[1, ]
fish_table <- fish_table[-1, ]
message(" Successfully parsed Table 1 from docx.")

fish_col <- grep("FISH", names(fish_table), ignore.case = TRUE, value = TRUE)[1]
id_col <- grep("Sample", names(fish_table), ignore.case = TRUE, value = TRUE)[1]

fish_info <- fish_table %>%
  select(Sample.ID = all_of(id_col), FISH = all_of(fish_col)) %>%
  mutate(
    `t(4;14)` = ifelse(grepl("t\\(4;14\\)", FISH, ignore.case = TRUE), "detected", "non-detected"),
    `t(11;14)` = ifelse(grepl("t\\(11;14\\)", FISH, ignore.case = TRUE), "detected", "non-detected"),
    `1q gain` = ifelse(grepl("1q21", FISH, ignore.case = TRUE), "detected", "non-detected"),
    `del17p`  = ifelse(grepl("Del17p", FISH, ignore.case = TRUE), "detected", "non-detected"),
    `del13q`  = ifelse(grepl("Del13q", FISH, ignore.case = TRUE), "detected", "non-detected")
  )

gene_sets <- list(
  `t(4;14)` = c("NSD2", "FGFR3"),
  `t(11;14)` = c("CCND1"),
  `1q gain`  = c("BCL9", "MCL1", "UBE2Q1"),
  `del17p`   = c("TP53", "FXR2"),
  `del13q`   = c("RB1", "DIS3")
)
genes_use <- unique(unlist(gene_sets))

expr_mat <- GetAssayData(scRNA_harmony, slot = "data")
genes_present <- intersect(genes_use, rownames(expr_mat))

expr_mat <- expr_mat[genes_present, ]
meta <- scRNA_harmony@meta.data

sample_means <- aggregate(t(expr_mat), by = list(meta$orig.ident), FUN = mean)
rownames(sample_means) <- sample_means$Group.1
sample_means <- as.matrix(sample_means[, -1])
sample_means <- t(scale(t(sample_means))) 

fish_info$Sample.ID <- as.character(fish_info$Sample.ID)
rownames(sample_means) <- as.character(rownames(sample_means))

common_samples <- intersect(rownames(sample_means), fish_info$Sample.ID)

heatmap_data <- sample_means[common_samples, ]
fish_info <- fish_info[match(common_samples, fish_info$Sample.ID), ]

anno_df <- fish_info[, c("t(11;14)", "t(4;14)", "1q gain", "del17p", "del13q")]
anno_df <- data.frame(lapply(anno_df, function(x) factor(x, levels = c("non-detected","detected"))))
rownames(anno_df) <- fish_info$Sample.ID

anno_colors <- list(
  `t(11;14)` = c("non-detected"="gray90","detected"="#E41A1C"),
  `t(4;14)`  = c("non-detected"="gray90","detected"="#377EB8"),
  `1q gain`  = c("non-detected"="gray90","detected"="#4DAF4A"),
  `del17p`   = c("non-detected"="gray90","detected"="#984EA3"),
  `del13q`   = c("non-detected"="gray90","detected"="#FF7F00")
)

gc() 

pdf("MM_heatmap_pheatmap_stable.pdf", width = 10, height = 8)

pheatmap(
  t(heatmap_data),
  scale = "row",
  color = colorRampPalette(c("blue","white","red"))(100),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  annotation_col = anno_df,
  annotation_colors = anno_colors,
  fontsize_row = 10,
  fontsize_col = 10,
  angle_col = 45,
  border_color = NA
)

dev.off()

message("Heatmap PDF: MM_heatmap_pheatmap_stable.pdf")
