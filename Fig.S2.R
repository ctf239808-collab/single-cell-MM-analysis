

# === Supplementary.Fig.2 ===

#multivariate analysis

library(dplyr)
library(ggplot2)
library(broom)
library(pROC)
library(ggpubr)

setwd("E:\\MM\\WBM\\HM28")
scRNA_harmony=readRDS("HM28_scRNA_harmony_monocytes.anno.rds")
table(scRNA_harmony$anno)
Idents(scRNA_harmony)="group.a"
scRNA_harmony=subset(scRNA_harmony,ident=c("OR","SOR"))
library(dplyr)

meta <- scRNA_harmony@meta.data

IL1B_abundance <- meta %>%
  group_by(orig.ident) %>%
  summarise(
    TAMO_IL1B_fraction = mean(anno == "TAMO_IL1B")  # 或者用 sum(celltype=="TAMO_IL1B")/n()
  )

clinical <- data.frame(
  orig.ident = c("MM012","MM023","MM042","MM043","MM068","MM088","MM089","MM098",
                 "MM158","MM163","MM173","MM174","MM188","MM203","MM209","MM220",
                 "MM226","MM233"), 
  Response = c(0,0,1,1,0,1,0,1,0,1,1,1,1,0,1,1,0,0),          # 1 = Responder, 0 = Non-responder
  HR_cyto = c("na",1,"na",1,1,"na","na",1,1,1,1,0,"na",1,"na",1,"na",1)            # 1 = High-risk, 0 = Standard
)

df <- left_join(IL1B_abundance, clinical, by = "orig.ident")

# ========== 2. Input data ==========
df <- tribble(
  ~orig.ident, ~TAMO_IL1B_fraction, ~Response, ~HR_cyto,
  "MM012", 0.25, 0, NA,
  "MM023", 0.20, 0, 1,
  "MM042", 0.125, 1, NA,
  "MM043", 0.24, 1, 1,
  "MM068", 0.3636364, 0, 1,
  "MM088", 0.4240838, 1, NA,
  "MM089", 0.2083333, 0, NA,
  "MM098", 0.3288288, 1, 1,
  "MM158", 0.2758621, 0, 1,
  "MM163", 0.4897959, 1, 1,
  "MM173", 0.5, 1, 1,
  "MM174", 0.8571429, 1, 0,
  "MM188", 0.25, 1, NA,
  "MM203", 0.3333333, 0, 1,
  "MM209", 0.6284779, 1, NA,
  "MM220", 0.42, 1, 1,
  "MM226", 0.1538462, 0, NA,
  "MM233", 0.3417722, 0, 1
)

# ========== 3. Filter patients with available HR_cyto ==========
df_sub <- df %>% filter(!is.na(HR_cyto))

cat("Number of patients included in multivariate analysis:", nrow(df_sub), "\n")

# ========== 4. Fit multivariate logistic regression ==========
fit <- glm(Response ~ TAMO_IL1B_fraction + HR_cyto, data = df_sub, family = binomial)

# ========== 5. Extract results ==========
res_table <- broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
  select(term, estimate, conf.low, conf.high, p.value) %>%
  mutate(
    estimate = round(estimate, 3),
    conf.low = round(conf.low, 3),
    conf.high = round(conf.high, 3),
    p.value = signif(p.value, 3)
  )

print(res_table)

# ========== 6. Save results table ==========
setwd("E:\\MM\\WBM\\HM28")
write.csv(res_table, "Supplementary_Table_TAMO_IL1B_logistic.csv", row.names = FALSE)

# ========== 7. Visualization: Predicted probability curve ==========
newdat <- df_sub %>%
  mutate(predicted_prob = predict(fit, type = "response"))

# === Supplementary Fig.2A ===
p1 <- ggplot(newdat, aes(x = TAMO_IL1B_fraction, y = Response, color = factor(HR_cyto))) +
  geom_jitter(width = 0, height = 0.05, size = 3, alpha = 0.8) +
  stat_smooth(method = "glm", method.args = list(family = "binomial"), se = TRUE) +
  labs(
    x = "TAMO_IL1B Fraction",
    y = "Treatment Response (1=Responder)",
    color = "High-risk cytogenetics"
  ) +
  scale_color_manual(values = c("#1F77B4", "#D62728")) +
  theme_classic(base_size = 14)

# ========== 8. ROC curve & AUC ==========
roc_obj <- roc(df_sub$Response, fitted(fit))
auc_val <- round(auc(roc_obj), 3)

# === Supplementary Fig.2B ===
p2 <- ggroc(roc_obj, color = "steelblue", size = 1.2) +
  geom_abline(linetype = "dashed") +
  annotate("text", x = 0.6, y = 0.1, label = paste0("AUC = ", auc_val), size = 5) +
  theme_classic(base_size = 14) +
  labs(title = "ROC curve for multivariate logistic regression")

# ========== 9. Combine plots and export ==========
combined_plot <- ggarrange(p1, p2, ncol = 2, labels = c("A", "B"))
ggsave("Supplementary_Figure_TAMO_IL1B_logistic.pdf", combined_plot, width = 16, height = 8, dpi = 300)
