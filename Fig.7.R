



# === Fig.7A-E ===

#BiocManager::install("scater")
#BiocManager::install("scran")
#install.packages("devtools")
#install.packages("clustree")
#BiocManager::install("monocle")
#BiocManager::install(c("DDRTree","pheatmap"))
#devtools::install_github("TomKellyGenetics/leiden") 
#https://www.jianshu.com/p/5d6fd4561bc0

library(RcppAnnoy)
library(Seurat)
library(ggplot2)
library(cowplot)
library(scater)
library(scran)
library(BiocParallel)
library(BiocNeighbors)
library(data.table)
library(dplyr)
library(Matrix)
library(clustree)
library(qlcMatrix)
library(monocle)
library(ggsci)
library(ggpubr)
library(future)
library(igraph)
plan("multicore", workers = 4)
plan()

setwd("E:\\MM\\WBM\\HM28")
scRNA_harmony=readRDS("HM28_scRNA_harmony_monocytes.anno.rds")

Mono<-scRNA_harmony

Mono_matrix<- as(as.matrix(Mono@assays$RNA@counts),'sparseMatrix')
Mono_data<- Mono@meta.data
Mono_data$celltype<-Mono@active.ident
Mono_f_data <- data.frame(gene_short_name = row.names(Mono),row.names = row.names(Mono))
pd<-new('AnnotatedDataFrame',data=Mono_data)
fd<- new('AnnotatedDataFrame',data=Mono_f_data)
Mono_matrix<- Mono_matrix[rownames(fd), ]
cds<- newCellDataSet(Mono_matrix,
                     phenoData = pd,
                     featureData = fd,
                     lowerDetectionLimit =0.5,
                     expressionFamily =negbinomial.size())
cds<-estimateSizeFactors(cds)
cds<-estimateDispersions(cds)
cds <- detectGenes(cds,min_expr = 0.1)
print(head(fData(cds)))
expressed_genes <- row.names(subset(fData(cds),num_cells_expressed >=0)) 
disp_table<-dispersionTable(cds)
disp.genes<-subset(disp_table,mean_expression >=0.1 & dispersion_empirical >= 1*dispersion_fit)$gene_id
cds<-setOrderingFilter(cds,disp.genes)

plot_ordering_genes(cds)

diff<-differentialGeneTest(cds[expressed_genes,],fullModelFormulaStr = "~anno",cores = 4)
head(diff)
deg<-subset(diff,qval<0.01)
deg<-deg[order(deg$qval,decreasing = F),]
head(deg)
write.table(deg, file = "HM28.mono.monocle2.deg.tsv",col.names = T,row.names = F,sep = "\t",quote = F)

ordergene<-rownames(deg)
cds<-setOrderingFilter(cds,ordergene)
plot_ordering_genes(cds)
cds<-reduceDimension(cds,max_components = 2, method='DDRTree')
cds<- orderCells(cds)

cds@phenoData@data[["group"]] <- factor(cds@phenoData@data[["group"]],levels = c("HA", "HB", "HF", "HH", "HK", "HL", "HN", "HO", "HU", "HW", "MM098",
                                                                                 "MM174","MM209","MM042", "MM043","MM088","MM163","MM173","MM188","MM220",
                                                                                 "MM158","MM226","MM233","MM012", "MM023","MM089", "MM068","MM203"))
library(RColorBrewer)
plot_cell_trajectory(cds, color_by = "Pseudotime",size=1,show_backbone = TRUE)+ 
  scale_color_gradientn(colours = viridis::plasma(20), name = 'expression')+
  theme(legend.position="right")+
  theme_graph() +
  theme(legend.title = element_text(size = 12,face = "bold"))+
  labs(y="Component 2",x="Component 1")+
  theme(legend.text = element_text(size = 10,face="bold")) +
  theme(axis.text.x.bottom = element_text(hjust = 0.5, vjust = 0.5, angle = 0)) +
  theme(plot.title=element_text(size = 12,color="black",face="bold"),
        axis.text.x=element_text(size=12,color="black",face="bold",angle=0,hjust = 1,vjust = 1),
        axis.text.y=element_text(size=12,color="black",face="bold"),
        axis.title.x=element_text(size = 12,vjust = 1,face="bold"),
        axis.title.y=element_text(size = 12,face="bold"),
        axis.line = element_line(linewidth = 0.75, colour = "black"),
        axis.ticks = element_line(linewidth = 0.75))

plot_cell_trajectory(cds, color_by = "celltype",size=1,show_backbone = TRUE)+
  scale_color_manual(values = ClusterName_color_panel)+
  theme(legend.position="right")+
  theme_graph() +
  theme(legend.title = element_text(size = 15,face = "bold"))+
  labs(y="Component 2",x="Component 1")+
  guides(fill=guide_legend(title = ""))+
  theme(legend.title = element_text(size = 12,face = "bold"))+
  theme(legend.text = element_text(size = 10,face="bold")) +
  theme(axis.text.x.bottom = element_text(hjust = 0.5, vjust = 0.5, angle = 0)) +
  theme(plot.title=element_text(size = 12,color="black",face="bold"),
        axis.text.x=element_text(size=12,color="black",face="bold",angle=0,hjust = 1,vjust = 1),
        axis.text.y=element_text(size=12,color="black",face="bold"),
        axis.title.x=element_text(size = 12,vjust = 0.5,face="bold"),
        axis.title.y=element_text(size = 12,face="bold"),
        axis.line = element_line(linewidth = 0.75, colour = "black"),
        axis.ticks = element_line(linewidth = 0.75))
plot_cell_trajectory(cds, color_by = "State",size=1,show_backbone = TRUE)
plot_cell_trajectory(cds, color_by = "group.a",size=1,show_backbone = TRUE)
plot_cell_trajectory(cds, color_by = "group",size=1,show_backbone = TRUE)
plot_cell_trajectory(cds, color_by = "celltype") + facet_wrap("~group",nrow = 3)+ scale_color_manual(values = colour)
plot_cell_trajectory(cds, color_by = "celltype") + facet_wrap("~group.a",nrow = 1)+ scale_color_npg()
plot_cell_trajectory(cds, color_by = "celltype") + facet_wrap("~group.a",nrow = 1)+ scale_color_nejm()


ClusterName_color_panel<-c("Mono_CD14"="#B3DE69","TAMO_IL1B"="#FCCDE5","TAMO_PADI4"="#BEBADA",
                           "TAMO_MX1"="#FB8072","Mono_CD16"="#80B1D3",
                           "Macrophages"="#FDB462")

base_size = 15
plot_cell_trajectory(cds, color_by = "celltype") + facet_wrap("~group.a",nrow = 1)+
  scale_color_manual(values = ClusterName_color_panel)+
  theme(legend.position="right")+
  theme_graph() +
  theme(legend.title = element_text(size = 12,face = "bold"))+
  labs(y="Component 2",x="Component 1")+
  guides(fill=guide_legend(title = ""))+
  theme(legend.text = element_text(size = 10,face="bold")) +
  theme(axis.text.x.bottom = element_text(hjust = 0.5, vjust = 0.5, angle = 0)) +
  theme(plot.title=element_text(size = 12,color="black",face="bold"),
        axis.text.x=element_text(size=12,color="black",face="bold",angle=0,hjust = 1,vjust = 1),
        axis.text.y=element_text(size=12,color="black",face="bold"),
        axis.title.x=element_text(size = 12,vjust = 1,face="bold"),
        axis.title.y=element_text(size = 12,face="bold"),
        axis.line = element_line(linewidth = 0.75, colour = "black"),
        axis.ticks = element_line(linewidth = 0.75)                  
  )

p1<-plot_cell_trajectory(cds, x=1,y=2,color_by = "anno") + 
  theme(legend.position = 'none',panel.border = element_blank())+
  scale_color_manual(values = colour)
p2<-plot_complex_cell_trajectory(cds, x=1,y=2,color_by = "anno") + 
  scale_color_manual(values = colour)+
  theme(legend.title = element_blank())
p1|p2 

p1<-plot_cell_trajectory(cds, x=1,y=2,color_by = "anno") + facet_wrap("~group.a",nrow = 1)+
  theme(legend.title = element_blank())+
  scale_color_manual(values = colour)
p2<-plot_complex_cell_trajectory(cds, x=1,y=2,color_by = "anno") +facet_wrap("~group.a",nrow = 1)+
  scale_color_manual(values = colour)+
  theme(legend.title = element_blank())
p1|p2 

df<-pData(cds)
View(df)
ggplot(df,aes(Pseudotime,colour=celltype))+facet_wrap("~group.a",nrow = 1)+
  geom_density(bw=0.5,size=1,alpha=0.5)+theme_classic()+
  labs(y="Density",x="Pseudotime")+
  theme_graph() +
  theme(legend.title = element_text(size = 12,face = "bold"))+
  scale_color_manual(values = ClusterName_color_panel)+
  guides(fill=guide_legend(title = ""))+
  theme(legend.text = element_text(size = 10,face="bold")) +
  theme(axis.text.x.bottom = element_text(hjust = 0.5, vjust = 0.5, angle = 0)) +
  theme(plot.title=element_text(size = 12,color="black",face="bold"),
        axis.text.x=element_text(size=12,color="black",face="bold",angle=0,hjust = 1,vjust = 1),
        axis.text.y=element_text(size=12,color="black",face="bold"),
        axis.title.x=element_text(size = 12,vjust = 1,face="bold"),
        axis.title.y=element_text(size = 12,face="bold"),
        axis.line = element_line(linewidth = 0.75, colour = "black"),
        axis.ticks = element_line(linewidth = 0.75))

ggplot(df,aes(Pseudotime,colour=celltype,fill=celltype))+facet_wrap("~group.a",nrow = 1)+
  geom_density(bw=0.5,size=1,alpha=0.5)+theme_classic2()+
  scale_fill_manual(name="",values = ClusterName_color_panel)+
  scale_color_manual(name="",values = ClusterName_color_panel)#brewer.pal(12,"Set3")

keygenes<-head(ordergene,4)
cds_subset<-cds[keygenes,]
plot_genes_in_pseudotime(cds_subset,color_by = "State")
plot_genes_in_pseudotime(cds_subset,color_by = "celltype")
plot_genes_in_pseudotime(cds_subset,color_by = "Pseudotime")

Time_diff<-differentialGeneTest(cds[ordergene,],cores = 4,
                                fullModelFormulaStr = "~sm.ns(Pseudotime)")
Time_diff<-Time_diff[,c(5,2,3,4,1,6,7)]
Time_genes<-Time_diff %>% pull(gene_short_name) %>%  as.character()
plot_pseudotime_heatmap(cds[Time_genes,],num_clusters = 4,show_rownames = T,return_heatmap = T)
p=plot_pseudotime_heatmap(cds[Time_genes,],num_clusters = 4,show_rownames = T,return_heatmap = T)
write.csv(Time_diff,"HM28.mono.Time_diff.csv")

p$tree_row
clusters<-cutree(p$tree_row,k=4)
clustering<-data.frame(clusters)
clustering[,1]<-as.character(clustering[,1])
colnames(clustering)<-"Gene_Clusters"
table(clustering)

Time_genes<-top_n(Time_diff,n=30,desc(qval)) %>% pull(gene_short_name) %>% as.character()
p=plot_pseudotime_heatmap(cds[Time_genes,],num_clusters = 4,show_rownames = T,return_heatmap = T)

hp.genes<-p$tree_row$table[p$tree_row$order]
Time_diff_sig<-Time_diff[hp.genes,c("gene_short_name","pval","qval")]
write.csv(Time_diff_sig,"Time_diff_sig.csv",row.names = F)
p

Time_genes<-c("ZBTB16","C3AR1","COMMD8","NAGA","HCLS1","SAMHD1","B4GALT1",
              "RHOC","ATP5F1","ATP5J2","TCEB2","RPL34","CCL3L3")
plot_pseudotime_heatmap(cds[Time_genes,],
                        num_clusters = 4,
                        show_rownames = T,
                        return_heatmap = T,
                        hmcols =viridis::plasma(100))

features<-c("ZBTB16","C3AR1","COMMD8","FKBP5",
            "NAGA","HCLS1","SAMHD1","B4GALT1","OTUD1",
            "EFHD2","CCL3L1","NLRP3")

plot_genes_in_pseudotime(cds[features,],color_by="celltype")

features<-c("B4GALT1","C3AR1","HCLS1","COMMD8","NAGA","SAMHD1","ZBTB16")
VlnPlot(Mono,features=features[1])
plot_genes_in_pseudotime(cds[features,],color_by="celltype",ncol=4)+
  labs(y="Relative Expression",x="Pseudotime")+
  scale_color_manual(values = ClusterName_color_panel)+
  guides(fill=guide_legend(title = ""))+
  theme_graph() +
  theme(legend.title = element_text(size = 12,face = "bold"))+
  theme(legend.text = element_text(size = 10,face="bold")) +
  theme(axis.text.x.bottom = element_text(hjust = 0.5, vjust = 0.5, angle = 0)) +
  theme(plot.title=element_text(size = 12,color="black",face="bold"),
        axis.text.x=element_text(size=12,color="black",face="bold",angle=0,hjust = 1,vjust = 1),
        axis.text.y=element_text(size=12,color="black",face="bold"),
        axis.title.x=element_text(size = 12,vjust = 1,face="bold"),
        axis.title.y=element_text(size = 12,face="bold"),
        axis.line = element_line(linewidth = 0.75, colour = "black"),
        axis.ticks = element_line(linewidth = 0.75))



# === Fig.7F Volcano map===

library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(harmony)
library(cowplot)
library(ggrepel)
library(reshape2)
library(ggplot2)
library(cowplot)
theme_set(theme_cowplot())

setwd("E:\\MM\\WBM\\HM28")
mono=readRDS("HM28_scRNA_harmony_monocytes.anno.rds")
Idents(mono)="anno"

degdf2 <- FindMarkers(mono,ident.1 = "OR",ident.2 = "SOR", logfc.threshold = 0.01,group.by = "group.a")

degdf2$symbol <- rownames(degdf2)
logFC_t=0
P.Value_t = 5e-2
degdf2$change = ifelse(degdf2$p_val_adj < P.Value_t & degdf2$avg_log2FC < 0,"down",
                       ifelse(degdf2$p_val_adj < P.Value_t & degdf2$avg_log2FC > 0,"up","stable"))
p=ggplot(degdf2, aes(avg_log2FC,  -log10(p_val_adj))) +
  geom_point(alpha=0.4, size=2.8, aes(color=change)) +
  ylab("-log10(P_val_adj)")+xlab("avg_log2FC")+
  scale_color_manual(values=c("blue", "grey","#FF0000"))+
  geom_hline(yintercept = -log10(P.Value_t),lty=4,col="black",lwd=0.8) +
  #geom_vline(xintercept = -log10(logFC_t),lty=4,col="black",lwd=0.8) +
  theme_bw()

write.csv(degdf2, "HM28_mono.OR_vs_SOR.csv", quote = F)

p+theme_bw()+
  theme(panel.border = element_blank(),panel.grid.major = element_blank(),
        
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"))



markers=c("B4GALT1","C3AR1", "HCLS1", "COMMD8", "NAGA", "SAMHD1","ZBTB16")

data_selected <- degdf2[markers,]
p + geom_label_repel(data=data_selected,
                     aes(label=rownames(data_selected)))+
  geom_point(size = 5, shape =21, data = data_selected,colour="blue",alpha = 1/10)+
  theme_graph() +
  theme(legend.title = element_text(size = 8,face = "bold"))+
  theme(legend.text = element_text(size = 8,face="bold")) +
  theme(axis.text.x.bottom = element_text(hjust = 0.5, vjust = 0.5, angle = 0)) +
  theme(plot.title=element_text(size = 12,color="black",face="bold",hjust = 0.5),
        axis.text.x=element_text(size=12,color="black",face="bold",angle=0,hjust = 1,vjust = 1),
        axis.text.y=element_text(size=12,color="black",face="bold"),
        axis.title.x=element_text(size = 12,vjust = 0.5,face="bold"),
        axis.title.y=element_text(size = 12,face="bold"),
        axis.line = element_line(linewidth = 0.75, colour = "black"),
        axis.ticks = element_line(linewidth = 0.75))

# === Fig.7G Expression Level===

library(ggplot2)
library(ggsignif)
library(Seurat)
library(ggpubr)
library(RColorBrewer)
library(patchwork)

setwd("E:\\MM\\WBM\\HM28")
scRNA_harmony <- readRDS("HM28_scRNA_harmony_monocytes.anno.rds")

markers <- c("B4GALT1","C3AR1","HCLS1","COMMD8","NAGA","SAMHD1","ZBTB16")

my_cols <- brewer.pal(9, "RdBu")[c(2,8)] 

plot_gene <- function(g){
  
  df <- FetchData(scRNA_harmony, vars=c(g,"group.a"))
  df <- df[df[, g] > 0 & df$group.a %in% c("OR","SOR"), ]
  
  if(nrow(df) == 0){
    warning(paste(" gene expression is 0:", g))
    return(NULL)
  }
  
  df$Cohort <- factor(df$group.a, levels=c("OR","SOR"))
  y_upper <- max(df[, g]) * 1.2
  
  ggplot(df, aes(Cohort, .data[[g]], fill=Cohort)) +
    geom_violin(trim=FALSE, alpha=.9, color="black", size=.6) +
    geom_boxplot(width=.15, outlier.shape=NA, color="black", size=.8) +
    geom_jitter(width=.2, size=.7, alpha=.6) +
    scale_fill_manual(values=my_cols) +
    labs(title=g, y="Expression Level", x="") +
    stat_compare_means(method="t.test", label.y = y_upper*.95, size=4) +
    scale_y_continuous(limits=c(NA, y_upper)) +
    theme_classic() +
    theme(
      plot.title=element_text(size=14, face="bold", hjust=.5),
      axis.text=element_text(size=12, face="bold"),
      axis.title.y=element_text(size=12, face="bold"),
      legend.position="none",
      panel.border=element_rect(color="black", fill=NA, size=1)
    )
}

plot_list <- lapply(markers, plot_gene)
plot_list <- Filter(Negate(is.null), plot_list)

pdf("Markers_Violin_OR_vs_SOR_2x2.pdf", width=8, height=8)
for(i in seq(1, length(plot_list), by=4)){
  print(wrap_plots(plot_list[i:min(i+3, length(plot_list))], ncol=2))
}
dev.off()

# === Fig.7H Survival plot ===

library(Seurat)
library(data.table)
library(dplyr)
library(pheatmap)
library(RColorBrewer)
library(ggplot2)
library(ggthemes)
library(plyr)
library(tidyverse)
library(survival)
library(survminer)
library(ggsci)
library(glmnet)

setwd("E:\\MM\\WBM\\HM28")

tcga.exp <- fread("MMRF-COMMPASS.star_counts.tsv.gz", header = TRUE, data.table = FALSE)
tcga.id  <- fread("gencode.v22.annotation.gene.probeMap", header = TRUE, data.table = FALSE)[, c(1,2)]
tcga.exp.id <- merge(tcga.id, tcga.exp, by.x = 1, by.y = 1)
tcga.exp.id.1 <- aggregate(tcga.exp.id[,-c(1,2)], list(tcga.exp.id$gene), FUN = sum)
tcga.exp.id.1 <- column_to_rownames(tcga.exp.id.1, 'Group.1')

tcga.phe <- fread("MMRF-COMMPASS.Xena_phenotype.tsv", header = TRUE, data.table = FALSE)
tcga.phe.1 <- tcga.phe[, c(1,12,8,24,14,11,30,31)]
rownames(tcga.phe.1) <- tcga.phe.1$samples.submitter_id
tcga.phe.1 <- tcga.phe.1[,-1]
colnames(tcga.phe.1) <- c("age","gender1","stage1","os.time","status1","sample_type","tissue_type","tmp")

tcga.phe.1 <- tcga.phe.1 %>%
  mutate(
    stage = recode(stage1, "I"="1","II"="2","III"="3"),
    status = recode(status1, "Alive"="0","Dead"="1"),
    gender = recode(gender1, "female"="0","male"="1")
  )

tcga.phe.1.tumor <- tcga.phe.1 %>%
  filter(sample_type == "Primary Blood Derived Cancer - Bone Marrow",
         tissue_type == "Tumor",
         !stage1 %in% c("unknown","Unknown"))

tcga.exp.phe.inter <- intersect(rownames(tcga.phe.1.tumor), colnames(tcga.exp.id.1))
tcga.exp.id.2 <- tcga.exp.id.1[, tcga.exp.phe.inter]

markers <- c("B4GALT1","C3AR1","HCLS1","COMMD8","NAGA","SAMHD1","ZBTB16")
exp4.e <- t(tcga.exp.id.2[markers, , drop = FALSE]) %>% as.data.frame()

s3.1 <- tcga.phe.1.tumor %>%
  select(age, gender, stage, os.time, status) %>%
  mutate(across(c(age, os.time), as.numeric) / 365) %>%
  mutate(across(c(stage, status, gender), as.numeric))
rownames(s3.1) <- rownames(tcga.phe.1.tumor)

tcga.gene.inter.1 <- intersect(rownames(s3.1), rownames(exp4.e))
s4.exp.sv <- merge(s3.1[tcga.gene.inter.1, ], exp4.e[tcga.gene.inter.1, ], by = 0)
rownames(s4.exp.sv) <- s4.exp.sv$Row.names
s4.exp.sv$Row.names <- NULL

plot_survival_gene <- function(gene, data) {
  data[[gene]] <- ifelse(data[[gene]] > median(data[[gene]]), 'high', 'low')
  fit <- survfit(Surv(os.time, status) ~ data[[gene]], data = data)
  ggsurvplot(
    fit,
    title = gene,
    pval = TRUE, conf.int = FALSE,
    risk.table = TRUE, risk.table.col = "strata",
    linetype = "strata", surv.median.line = "hv",
    ggtheme = theme_survminer(
      base_size = 12,
      base_family = "",
      font.main = c(26, "bold", "black"),
      font.submain = c(18, "bold", "black"),
      font.caption = c(18, "bold", "black"),
      font.x = c(18,"bold"), font.y = c(18,"bold"),
      font.tickslab = c(18,"bold"), font.legend = c(18,"bold")
    ),
    tables.theme = theme_survminer(
      base_size = 12,
      base_family = "",
      font.main = c(18, "bold", "black"),
      font.submain = c(18, "bold", "black"),
      font.caption = c(18, "bold", "black"),
      font.x = c(18,"bold"), font.y = c(18,"bold"),
      font.tickslab = c(18,"bold"), font.legend = "bold"
    ),
    palette = c("#FF0000", "#5599FF"),
    font.x = "bold", font.y = "bold", font.tickslab = "bold",
    font.legend = "bold",
    legend.title = "Gene",
    legend.labs = c(paste0(gene, " = high"), paste0(gene, " = low")),
    legend = "right",
    pval.size = 7,
    pval.coord = c(2.5, 1)
  ) + xlab("Time (Years)")
}

plots <- lapply(markers, plot_survival_gene, data = s4.exp.sv)

print(plots[[1]])

dir.create("survival_plots", showWarnings = FALSE)

# ggsave("B4GALT1_survival.pdf", plots[[1]], width = 7, height = 6)

for (i in seq_along(plots)) {
  ggsave(
    filename = file.path("survival_plots", paste0(markers[i], "_survival.pdf")),
    plot = plots[[i]],
    width = 7,
    height = 6
  )
}
