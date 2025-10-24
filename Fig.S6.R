
# === Fig.S6 ===

## ===Fig.S6A-G ===
required <- c("Seurat","dplyr","stringr","Biobase","MuSiC","survival","survminer","ggplot2")
to_install <- required[!(required %in% installed.packages()[,"Package"])]
if(length(to_install)) {
  message("installing: ", paste(to_install, collapse=", "))
  if("Biobase" %in% to_install) BiocManager::install("Biobase")
  if("MuSiC" %in% to_install) BiocManager::install("MuSiC")
  install.packages(setdiff(to_install, c("Biobase","MuSiC")))
}
lapply(required, library, character.only = TRUE)

setwd("E:\\MM\\WBM\\HM28")
scRNA_harmony =readRDS("HM28_scRNA_harmony_monocytes.anno.rds")
Idents(scRNA_harmony)="group.a"
scRNA_harmony=subset(scRNA_harmony,ident=c("OR","SOR"))

setwd("E:\\MM\\WBM\\HM28\\comparion\\WBM")

seurat_obj <- scRNA_harmony         # your Seurat object
meta_cluster_col <- "anno"          # subtype column in seurat_obj@meta.data
meta_patient_col <- "orig.ident"    # patient id column
bulk_expr_mat <- expr_BeforeTreatment  # matrix genes x samples
clin <- clinical_BeforeTreatment.merge  # clinical dataframe
clin_id_col <- "geo_accession"
clin_OS_time <- "OS_time"
clin_OS_event <- "OS_status"

table(seurat_obj@meta.data[[meta_cluster_col]]) %>% print()

monocyte_subtypes <- c("TAMO_PADI4","TAMO_IL1B","TAMO_MX1","Macrophages")
# filter Seurat to those cells
sel_cells <- WhichCells(seurat_obj, expression = !!as.name(meta_cluster_col) %in% monocyte_subtypes)
sc.sub <- subset(seurat_obj, cells = sel_cells)
message("subset cells: ", length(sel_cells))


if("RNA" %in% Assays(sc.sub)) {
  sc_counts_all <- GetAssayData(sc.sub, assay = "RNA", slot = "counts")
} else {
  sc_counts_all <- GetAssayData(sc.sub, slot = "counts")
}

sc_counts_all <- as.matrix(sc_counts_all)


cell_meta <- sc.sub@meta.data[,c(meta_cluster_col, meta_patient_col), drop=FALSE]
rownames(cell_meta) <- colnames(sc_counts_all)
avg_by_subtype <- sapply(monocyte_subtypes, function(ct){
  cells_ct <- rownames(cell_meta)[cell_meta[[meta_cluster_col]] == ct]
  if(length(cells_ct)==0) return(rep(NA, nrow(sc_counts_all)))
  rowMeans(sc_counts_all[, cells_ct, drop=FALSE])
})
rownames(avg_by_subtype) <- rownames(sc_counts_all)
message("avg_by_subtype dim: ", paste(dim(avg_by_subtype), collapse=" x "))

DefaultAssay(sc.sub) <- "RNA"
Idents(sc.sub) <- sc.sub@meta.data[[meta_cluster_col]]

all_markers <- FindAllMarkers(sc.sub, only.pos = TRUE, min.pct = 0.05, logfc.threshold = 0.25)

topN <- 20
top_markers_per_subtype <- all_markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC)) %>%
  slice_head(n = topN) %>%
  select(cluster, gene, avg_log2FC)

print(top_markers_per_subtype %>% group_by(cluster) %>% slice_head(n=5))

user7 <- c("B4GALT1","C3AR1","HCLS1","COMMD8","NAGA","SAMHD1","ZBTB16")
canonical_monocyte <- c("CD14","FCGR3A","LYZ","S100A9","S100A8","MS4A7","VCAN")

topgenes <- unique(top_markers_per_subtype$gene)
custom_signature <- unique(c(user7, canonical_monocyte, topgenes))
message("custom signature size: ", length(custom_signature))

top_markers_list <- lapply(monocyte_subtypes, function(ct){
  genes <- top_markers_per_subtype %>% filter(cluster==ct) %>% pull(gene)
  genes[!is.na(genes)]
})
names(top_markers_list) <- monocyte_subtypes

# bulk: ensure rows are genes, cols are samples
bulk_genes <- rownames(bulk_expr_mat)
message("bulk dim: ", paste(dim(bulk_expr_mat), collapse=" x "))
# Intersect genes between sc and bulk
common_genes <- intersect(rownames(sc_counts_all), bulk_genes)
length(common_genes) %>% message("common genes between sc & bulk: ", .)

# build sc ExpressionSet (genes x cells), pheno contains cell type & subject
sc_eset <- ExpressionSet(assayData = as.matrix(sc_counts_all[common_genes, , drop=FALSE]))
pdat <- sc.sub@meta.data[colnames(sc_counts_all), , drop=FALSE]
pd_df <- data.frame(cellType = pdat[[meta_cluster_col]],
                    subject = as.character(pdat[[meta_patient_col]]),
                    row.names = rownames(pdat))
phenoData(sc_eset) <- AnnotatedDataFrame(pd_df)

# build bulk ExpressionSet (genes x samples)
bulk_mat_common <- as.matrix(bulk_expr_mat[common_genes, , drop=FALSE])
bulk_eset <- ExpressionSet(assayData = bulk_mat_common)
# add sample-level pheno if available
bulk_pd <- data.frame(sample = colnames(bulk_mat_common), row.names = colnames(bulk_mat_common))
phenoData(bulk_eset) <- AnnotatedDataFrame(bulk_pd)

#BiocManager::install(c("SingleCellExperiment", "Biobase", "TOAST"))
#Sys.setenv(GITHUB_PAT = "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")
#remotes::install_github("xuranw/MuSiC")
library(MuSiC)

# Check bulk.eset
print(bulk_eset)
dim(exprs(bulk_eset))
head(pData(bulk_eset))

# Check sc.eset  
print(sc_eset)
dim(exprs(sc_eset))
head(pData(sc_eset))

# Verify the column names exist in sc.eset
colnames(pData(sc_eset))

# See what parameters the function actually expects
args(MuSiC::music_prop)
# or
formals(MuSiC::music_prop)

# View the function source code
MuSiC::music_prop

#BiocManager::install("SingleCellExperiment")

library(SingleCellExperiment)

# Convert ExpressionSet to SingleCellExperiment
sc_sce <- SingleCellExperiment(
  assays = list(counts = exprs(sc_eset)),
  colData = pData(sc_eset)
)

# Now run MuSiC with the correct object types
music.res <- music_prop(bulk.mtx = exprs(bulk_eset),
                        sc.sce = sc_sce,
                        clusters = "cellType",
                        samples = "subject",
                        verbose = TRUE)

est_prop <- music.res$Est.prop.weighted
est_prop_df <- as.data.frame(est_prop)
est_prop_df$sample <- rownames(est_prop_df)

sig_genes_present <- intersect(custom_signature, rownames(bulk_mat_common))
message("signature genes present in bulk: ", length(sig_genes_present))
sig_score <- colMeans(bulk_mat_common[sig_genes_present, , drop=FALSE], na.rm=TRUE)
sig_score_df <- data.frame(sample = names(sig_score), mono_sig_score = sig_score, row.names = NULL)

subtype_scores <- lapply(names(top_markers_list), function(ct){
  genes <- intersect(top_markers_list[[ct]], rownames(bulk_mat_common))
  if(length(genes)==0) return(rep(NA, ncol(bulk_mat_common)))
  colMeans(bulk_mat_common[genes, , drop=FALSE], na.rm=TRUE)
})
subtype_scores_mat <- do.call(rbind, subtype_scores)
rownames(subtype_scores_mat) <- names(top_markers_list)
subtype_scores_df <- as.data.frame(t(subtype_scores_mat))
subtype_scores_df$sample <- rownames(subtype_scores_df)

library(tibble)
library(dplyr)

deconv_all <- est_prop_df %>%
  rownames_to_column("sample") %>%
  select(sample, everything())

deconv_all <- est_prop_df %>%
  select(sample, everything())

head(deconv_all)


# If music.res rownames are sample names, ensure column name 'sample' exists:
if(!"sample" %in% colnames(deconv_all)) { deconv_all$sample <- rownames(deconv_all) }

# Merge clinical: assume bulk sample names == clinical$geo_accession
merged1 <- clin %>%
  mutate(sample = as.character(!!sym(clin_id_col))) %>%
  left_join(deconv_all, by = "sample") %>%
  left_join(sig_score_df, by = "sample") %>%
  left_join(subtype_scores_df, by = "sample")

message("merged rows: ", nrow(merged1), "; NAs in main prop columns:")
print(colSums(is.na(merged1[, intersect(colnames(est_prop_df), colnames(merged1))])))


library(dplyr)

merged1_fixed <- merged1 %>%
  mutate(
    TAMO_PADI4 = coalesce(TAMO_PADI4.y, TAMO_PADI4.x),
    TAMO_MX1 = coalesce(TAMO_MX1.y, TAMO_MX1.x),
    TAMO_IL1B = coalesce(TAMO_IL1B.y, TAMO_IL1B.x),
    Macrophages = coalesce(Macrophages.y, Macrophages.x)
  ) %>%
  select(-matches("\\.x$|\\.y$")) 

print(colnames(merged1_fixed))

print(colSums(is.na(merged1_fixed[, c("TAMO_PADI4","TAMO_MX1","TAMO_IL1B","Macrophages")])))


library(ggplot2)
library(dplyr)
library(survival)
library(survminer)
library(ComplexHeatmap)
library(corrplot)
library(forestplot)

dat <- merged1_fixed
deconv_cols <- c("TAMO_PADI4", "TAMO_MX1", "TAMO_IL1B", "Macrophages")

# ---- KM analysis ----
km_plot_list <- list()
for (cell in deconv_cols) {
  dat[[paste0(cell, "_group")]] <- ifelse(dat[[cell]] >= median(dat[[cell]], na.rm = TRUE), "High", "Low")
  fit <- survfit(Surv(OS_time, OS_status) ~ get(paste0(cell, "_group")), data = dat)
  p <- ggsurvplot(
    fit, data = dat, risk.table = TRUE,
    pval = TRUE, title = paste("KM curve -", cell),
    palette = c("#1F78B4", "#E31A1C")
  )
  km_plot_list[[cell]] <- p
}

print(km_plot_list[[1]])
print(km_plot_list[[2]])
print(km_plot_list[[3]])
print(km_plot_list[[4]])

target_genes <- c("C3AR1", "B4GALT1", "HCLS1", "COMMD8", "NAGA", "SAMHD1", "ZBTB16")

available_genes <- intersect(target_genes, rownames(bulk_mat_common))
message("Available target genes in bulk data: ", paste(available_genes, collapse = ", "))

if (length(available_genes) == 0) {
  stop("None of the target genes found in bulk expression data!")
}

target_gene_expr <- as.data.frame(t(bulk_mat_common[available_genes, , drop = FALSE]))
target_gene_expr$sample <- rownames(target_gene_expr)

merged1_fixed <- merged1_fixed %>%
  left_join(target_gene_expr, by = "sample")

message("Target genes added to clinical data: ", 
        paste(intersect(colnames(merged1_fixed), target_genes), collapse = ", "))

gene_km_plots <- list()
gene_cox_results <- list()

for (gene in available_genes) {
  if (sd(merged1_fixed[[gene]], na.rm = TRUE) == 0) {
    message("Skipping ", gene, ": no expression variation")
    next
  }
  
  merged1_fixed[[paste0(gene, "_group")]] <- ifelse(
    merged1_fixed[[gene]] >= median(merged1_fixed[[gene]], na.rm = TRUE), 
    "High", "Low"
  )
  
  fit <- survfit(Surv(OS_time, OS_status) ~ get(paste0(gene, "_group")), 
                 data = merged1_fixed)
  
  p <- ggsurvplot(
    fit, 
    data = merged1_fixed, 
    risk.table = TRUE,
    pval = TRUE, 
    title = paste("KM curve -", gene, "expression"),
    palette = c("#1F78B4", "#E31A1C"),
    xlab = "Time (days)",
    ylab = "Overall Survival",
    legend.title = paste(gene, "Expression"),
    legend.labs = c("High", "Low")
  )
  
  gene_km_plots[[gene]] <- p
  
  
  tamo_il1b_cells <- WhichCells(sc.sub, expression = anno == "TAMO_IL1B")
  
  sc_norm <- GetAssayData(sc.sub, assay = "RNA", slot = "data")
  genes <- c("C3AR1", "B4GALT1", "HCLS1", "COMMD8", "NAGA", "SAMHD1", "ZBTB16")
  genes_present <- intersect(genes, rownames(sc_norm))
  message("Genes present in scRNA: ", paste(genes_present, collapse=", "))
  
  weights <- rowMeans(sc_norm[genes_present, tamo_il1b_cells, drop=FALSE])
  message("Weights (mean expression in TAMO_IL1B): ")
  print(weights)
  
  bulk_genes <- bulk_mat_common[genes_present, , drop=FALSE]
  signature_score <- apply(bulk_genes, 2, function(x) {
    weighted.mean(x, w = weights, na.rm = TRUE)
  })
  
  signature_score_df <- data.frame(sample = names(signature_score), 
                                   gene_signature_score = signature_score, 
                                   row.names = NULL)
  write.csv(merged1_fixed,"moncytes_subtypes4_clinical_expdf.csv", row.names = FALSE)
  
  merged1_fixed <- merged1_fixed %>%
    left_join(signature_score_df, by = "sample")
  
  merged1_fixed$gene_sig_group <- ifelse(merged1_fixed$gene_signature_score >= median(merged1_fixed$gene_signature_score, na.rm = TRUE), "High", "Low")
  
  fit_gene_sig <- survfit(Surv(OS_time, OS_status) ~ gene_sig_group, data = merged1_fixed)
  
  p_gene_sig <- ggsurvplot(
    fit_gene_sig, data = merged1_fixed, risk.table = TRUE,
    pval = TRUE, title = "KM curve - 7 gene signature in TAMO_IL1B",
    palette = c("#1F78B4", "#E31A1C")
  )
  
  print(p_gene_sig)
  
  # === Fig.S6H ===
  
  #install.packages(c("forestmodel", "dplyr", "magrittr"))
  library(survival)
  library(survminer)
  library(dplyr)
  library(ggplot2)
  library(broom)
  library(tidyverse)
  library(forestmodel)
  
  setwd("/Users/tf/e/review")
  data=read.csv("HM28.sc&MMRF.tcga.counts.7mono.markers.tumor.csv")
  
  str(data)
  head(data)
  
  data$survival_time <- data[,6] / 365.25
  # Alive=0, Dead=1
  data$event <- ifelse(data$status1 == "Alive", 0, 1)
  
  data$gender_factor <- as.factor(data$gender)
  
  data$stage_factor <- as.factor(data$stage)
  
  summary(data)
  
  genes <- c("B4GALT1","C3AR1","HCLS1","COMMD8","NAGA","SAMHD1","ZBTB16")
  
  univariate_results <- list()
  
  for(gene in genes) {
    formula <- as.formula(paste("Surv(survival_time, event) ~", gene))
    cox_model <- coxph(formula, data = data)
    univariate_results[[gene]] <- summary(cox_model)
  }
  
  for(gene in genes) {
    cat("\n=== Univariate Cox Regression results :", gene, "===\n")
    print(univariate_results[[gene]])
  }
  
  
  supplementary_table <- data.frame(
    Gene = character(),
    HR = numeric(),
    `95% CI` = character(),
    `P-value` = numeric(),
    `Number of patients` = integer(),
    `Number of events` = integer(),
    Concordance = numeric(),
    stringsAsFactors = FALSE
  )
  
  for(gene in genes) {
    result <- univariate_results[[gene]]
    
    supplementary_table <- rbind(supplementary_table, data.frame(
      Gene = gene,
      HR = round(result$coefficients[2], 3),
      `95% CI` = paste0(round(result$conf.int[3], 3), "-", round(result$conf.int[4], 3)),
      `P-value` = format.pval(result$coefficients[5], digits = 3, eps = 1e-16),
      `Number of patients` = result$n,
      `Number of events` = result$nevent,
      Concordance = round(result$concordance[1], 3),
      stringsAsFactors = FALSE
    ))
  }
  
  supplementary_table$Significance <- ifelse(supplementary_table$P.value < 0.001, "***",
                                             ifelse(supplementary_table$P.value < 0.01, "**",
                                                    ifelse(supplementary_table$P.value < 0.05, "*", "")))
  
  print(supplementary_table)
  
  write.csv(supplementary_table, "Supplementary_Table_Univariate_Cox_Analysis.csv", row.names = FALSE)
  
  forest_data <- data.frame(
    gene = character(),
    hr = numeric(),
    lower = numeric(),
    upper = numeric(),
    pvalue = numeric(),
    stringsAsFactors = FALSE
  )
  
  for(gene in genes) {
    result <- univariate_results[[gene]]
    forest_data <- rbind(forest_data, data.frame(
      gene = gene,
      hr = result$conf.int[1],  
      lower = result$conf.int[3],  
      upper = result$conf.int[4], 
      pvalue = result$coefficients[5] 
    ))
  }
  
  print(forest_data)
  
  library(ggplot2)
  
  forest_data$gene <- factor(forest_data$gene, levels = forest_data$gene[order(forest_data$hr)])
  
  forest_plot <- ggplot(forest_data, aes(x = hr, y = gene)) +
    geom_point(aes(color = pvalue < 0.05), size = 3) +
    geom_errorbarh(aes(xmin = lower, xmax = upper, color = pvalue < 0.05), 
                   height = 0.2, size = 1) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "red", size = 1) +
    scale_color_manual(values = c("FALSE" = "gray", "TRUE" = "blue")) +
    labs(title = "Univariate Cox Regression: Prognostic Value of Monocyte-Derived Genes",
         subtitle = "Hazard Ratios for Overall Survival in Multiple Myeloma",
         x = "Hazard Ratio (95% CI)",
         y = "Gene") +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 12),
      axis.title = element_text(face = "bold", size = 12),
      legend.position = "none"
    ) +
    scale_x_continuous(trans = "log10", 
                       breaks = c(0.8, 0.9, 1, 1.1, 1.2, 1.4, 1.6, 1.8, 2.0)) +
    
    geom_text(aes(label = paste0("HR=", sprintf("%.2f", hr), 
                                 "\nP=", format.pval(pvalue, digits = 2))),
              hjust = -0.2, vjust = 0.5, size = 3)
  
  print(forest_plot)
  
  ggsave("Forest_Plot_Univariate_Cox.pdf", forest_plot, width = 10, height = 6)
  