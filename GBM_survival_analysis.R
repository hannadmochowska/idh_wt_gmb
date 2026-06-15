# GBM Survival Analysis - Assignment 1 AI for Personalised Medicine
# 
# Dataset: TCGA GBM PanCan Atlas 2018 (cBioPortal)
# Download: https://datahub.assets.cbioportal.org/gbm_tcga_pan_can_atlas_2018.tar.gz
#
# Research question: Do transcriptomic pathway activity patterns identify
# molecularly distinct subgroups of IDH wild-type GBM with different somatic
# mutation landscapes and clinical outcomes?

# Set working directory
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  script_path <- rstudioapi::getActiveDocumentContext()$path
  if (nchar(script_path) > 0) {
    setwd(dirname(script_path))
    cat("Working directory set to:", dirname(script_path), "\n")
  }
}
cat("Current working directory:", getwd(), "\n")

# figures save to the same folder as the script
FIG_DIR <- getwd()

# 0. Packages
 install.packages("BiocManager")
 BiocManager::install(c("progeny", "survcomp", "maftools"))
 install.packages(c("survival", "survminer", "dplyr", "ggplot2", "stringr",
                    "reshape2", "corrplot", "glmnet", "doParallel"))

library(survival)
library(survminer)
library(dplyr)
library(ggplot2)
library(stringr)
library(reshape2)
library(corrplot)
library(progeny)
library(glmnet)
library(parallel)
library(doParallel)
library(survcomp)
library(maftools)

# Helper: corrplot wrapper that skips constant/NA columns without crashing
safe_corrplot <- function(df, title = "") {
  df  <- as.data.frame(df)
  ok  <- sapply(df, function(x) is.numeric(x) &&
                  sum(is.finite(x)) > 1 &&
                  var(x, na.rm = TRUE) > 0)
  op  <- par(no.readonly = TRUE)
  on.exit(par(op))
  corrplot(cor(df[, ok, drop = FALSE], use = "complete.obs"),
           type = "upper", order = "hclust",
           tl.col = "black", tl.srt = 45,
           mar = c(0, 0, 2, 0),
           title = title)
}

# 1. Load data
# Clinical data
clin_raw <- read.delim(
  "gbm_tcga_pan_can_atlas_2018/data_clinical_patient.txt",
  sep = "\t", skip = 4, stringsAsFactors = FALSE
)
rownames(clin_raw) <- clin_raw$PATIENT_ID

# check the columns we need are actually there
stopifnot("OS_MONTHS" %in% colnames(clin_raw),
          "OS_STATUS" %in% colnames(clin_raw))

# RNA-seq: RSEM z-scores
rna_file <- "gbm_tcga_pan_can_atlas_2018/data_mrna_seq_v2_rsem_zscores_ref_all_samples.txt"
if (!file.exists(rna_file)) {
  rna_file <- "gbm_tcga_pan_can_atlas_2018/data_mrna_seq_v2_rsem_zscores_ref_diploid_samples.txt"
}
stopifnot(file.exists(rna_file)) # stop early with clear error if file is missing

RNA_raw <- read.delim(rna_file, check.names = FALSE, stringsAsFactors = FALSE)
RNA_raw[is.na(RNA_raw)] <- 0
RNA_raw <- RNA_raw[RNA_raw$Hugo_Symbol != "", ] # remove blank gene names
RNA_raw <- RNA_raw[!duplicated(RNA_raw$Hugo_Symbol), ] # keep first entry per gene
rownames(RNA_raw) <- RNA_raw$Hugo_Symbol
RNA <- as.data.frame(t(RNA_raw[, -1:-2])) # samples as rows, genes as cols

# RNA sample IDs are like TCGA-XX-XXXX-01 - trim the last bit to match clinical IDs
patient_ids_RNA <- str_sub(rownames(RNA), end = -4)

# Somatic mutations
mut_raw <- read.delim(
  "gbm_tcga_pan_can_atlas_2018/data_mutations.txt",
  comment.char = "#", sep = "\t", stringsAsFactors = FALSE
)

# 2. Build binary mutation matrix (patients x driver genes)
driver_genes <- c("IDH1", "IDH2", "EGFR", "PTEN", "TP53",
                  "NF1", "RB1", "PIK3CA", "PIK3R1", "CDKN2A")

mut_drivers <- mut_raw[mut_raw$Hugo_Symbol %in% driver_genes, ]

# trim the barcode to the 12-char patient ID so it matches the clinical data
mut_drivers$PATIENT_ID <- substr(mut_drivers$Tumor_Sample_Barcode, 1, 12)

# pivot to patient x gene binary matrix - 1 if mutated, 0 otherwise
mut_matrix <- dcast(
  mut_drivers,
  PATIENT_ID ~ Hugo_Symbol,
  value.var     = "Hugo_Symbol",
  fun.aggregate = function(x) as.integer(length(x) > 0),
  fill = 0
)
rownames(mut_matrix) <- mut_matrix$PATIENT_ID
mut_matrix <- mut_matrix[, colnames(mut_matrix) != "PATIENT_ID"]

# add zero columns for any driver genes with no mutations in this cohort
for (g in driver_genes) {
  if (!g %in% colnames(mut_matrix)) mut_matrix[[g]] <- 0L
}

# combined IDH flag - mutated if either IDH1 or IDH2 has a mutation
mut_matrix$IDH_any <- as.integer((mut_matrix$IDH1 + mut_matrix$IDH2) > 0)

# 3. Align the three data types to a common patient set
common_patients <- Reduce(intersect, list(
  rownames(clin_raw),
  patient_ids_RNA,
  rownames(mut_matrix)
))
cat("Patients with RNA-seq + mutations + clinical data:", length(common_patients), "\n")

clin_all <- clin_raw[common_patients, ]
RNA_all  <- RNA[match(common_patients, patient_ids_RNA), ]
mut_all  <- mut_matrix[common_patients, ]
rownames(RNA_all) <- common_patients # restore patient IDs as rownames

RNA_all[is.na(RNA_all)] <- 0 # fill remaining NAs with 0 (mean z-score)

# add IDH status to clinical data so ggsurvplot can use it
clin_all$IDH_status <- factor(mut_all$IDH_any, levels = c(0, 1),
                               labels = c("IDH Wild-Type", "IDH Mutant"))

# Maftools mutation visualisation
clin_maf <- clin_all
clin_maf$Tumor_Sample_Barcode <- rownames(clin_maf)
clin_maf$Status <- as.integer(clin_maf$OS_STATUS == "1:DECEASED")

maf_obj <- read.maf(
  maf          = mut_raw,
  clinicalData = clin_maf,
  isTCGA       = TRUE,
  verbose      = FALSE
)

# overall mutation landscape: variant types, top genes, TMB distribution
png(file.path(FIG_DIR, "fig_maf_summary.png"), width = 2100, height = 1500, res = 150)
plotmafSummary(maf = maf_obj, rmOutlier = TRUE, addStat = "median", dashboard = TRUE,
               titvRaw = FALSE)
dev.off()

# oncoplot of the top 10 most frequently mutated genes across the cohort
png(file.path(FIG_DIR, "fig_maf_oncoplot.png"), width = 2100, height = 1500, res = 150)
oncoplot(maf = maf_obj, top = 10)
dev.off()

# co-occurrence and mutual exclusivity among the top mutated genes
# blue = co-occurring, red = mutually exclusive
png(file.path(FIG_DIR, "fig_maf_interactions.png"), width = 1500, height = 1500, res = 150)
somaticInteractions(maf = maf_obj, top = 10, pvalue = c(0.05, 0.1))
dev.off()

# lollipop plot for EGFR - shows where mutations fall across the protein
png(file.path(FIG_DIR, "fig_maf_lollipop_egfr.png"), width = 1800, height = 900, res = 150)
lollipopPlot(maf = maf_obj, gene = "EGFR", showMutationRate = TRUE)
dev.off()

# KM curves split by EGFR mutation status (key gene in our subtype analysis)
png(file.path(FIG_DIR, "fig_maf_survival_egfr.png"), width = 1200, height = 960, res = 150)
mafSurvival(maf = maf_obj, genes = "EGFR",
            time = "OS_MONTHS", Status = "Status", isTCGA = TRUE)
dev.off()

# KM curves split by NF1 mutation status (enriched in Subtype 1 later)
png(file.path(FIG_DIR, "fig_maf_survival_nf1.png"), width = 1200, height = 960, res = 150)
mafSurvival(maf = maf_obj, genes = "NF1",
            time = "OS_MONTHS", Status = "Status", isTCGA = TRUE)
dev.off()

# 4. Overall Kaplan-Meier curve
surv_all <- Surv(
  time  = as.numeric(clin_all$OS_MONTHS),
  event = clin_all$OS_STATUS == "1:DECEASED"
)

fit_KM_all <- survfit(surv_all ~ 1, data = clin_all)

p_fig1 <- ggsurvplot(
  fit_KM_all, data = clin_all,
  xlab         = "Months", ylab = "Overall Survival Probability",
  title        = "Overall Survival - GBM TCGA PanCan Atlas 2018",
  surv.median.line = "hv",
  legend.labs  = c("All patients (n = 120)"),
  legend.title = ""
)
print(p_fig1)

# 5. KM stratified by IDH mutation status
# IDH status is the strongest prognostic split in glioma - mutant tumours survive much longer

fit_KM_IDH <- survfit(surv_all ~ IDH_status, data = clin_all)

p_idh <- ggsurvplot(
  fit_KM_IDH, data = clin_all,
  pval = TRUE,
  xlab        = "Months", ylab = "Overall Survival Probability",
  legend.labs = c("IDH Wild-Type", "IDH Mutant"),
  palette     = c("#E64B35", "#4DBBD5"),
  title       = "Overall Survival by IDH Mutation Status",
  risk.table  = TRUE, risk.table.height = 0.25
)
print(p_idh)
# Combined KM panel: Overall survival (left) + IDH-stratified (right)
png(file.path(FIG_DIR, "fig_01_02_km_panel.png"), width = 2400, height = 960, res = 150)
arrange_ggsurvplots(list(p_fig1, p_idh), nrow = 1, ncol = 2)
dev.off()

# Restrict to IDH wild-type GBM
idh_wt      <- mut_all$IDH_any == 0
clin_all    <- clin_all[idh_wt, ]
RNA_all     <- RNA_all[idh_wt, ]
mut_all     <- mut_all[idh_wt, ]
cat("IDH wild-type patients retained for main analysis:", sum(idh_wt), "\n")

# 6. Remove patients with missing or zero survival time
keep       <- !is.na(clin_all$OS_MONTHS) & as.numeric(clin_all$OS_MONTHS) > 0
clin_filt  <- clin_all[keep, ]
RNA_filt   <- RNA_all[keep, ]
mut_filt   <- mut_all[keep, ]
cat("Patients after filtering OS_MONTHS > 0:", sum(keep), "\n")

surv_filt <- Surv(
  time  = as.numeric(clin_filt$OS_MONTHS),
  event = clin_filt$OS_STATUS == "1:DECEASED"
)

# 7. Cox model: expression z-scores for the main GBM driver genes
genes_for_cox <- c("IDH1", "EGFR", "PTEN", "TP53")
genes_for_cox <- genes_for_cox[genes_for_cox %in% colnames(RNA_filt)]

fit_cox_genes <- coxph(
  as.formula(paste("surv_filt ~", paste(genes_for_cox, collapse = " + "))),
  data = as.data.frame(RNA_filt)
)
p_fig3 <- ggforest(fit_cox_genes, data = as.data.frame(RNA_filt))
print(p_fig3)
ggsave(file.path(FIG_DIR, "fig_cox_genes.png"), plot = p_fig3, width = 9, height = 5, dpi = 150)

# 8. Cox model: somatic mutation status
mut_cox_df <- data.frame(
  IDH_any  = mut_filt$IDH_any,
  EGFR_mut = mut_filt$EGFR,
  PTEN_mut = mut_filt$PTEN,
  TP53_mut = mut_filt$TP53,
  NF1_mut  = mut_filt$NF1
)

# remove constant columns
mut_cox_df <- mut_cox_df[, sapply(mut_cox_df, function(x) length(unique(x)) > 1),
                          drop = FALSE]

fit_cox_mut <- coxph(
  as.formula(paste("surv_filt ~", paste(colnames(mut_cox_df), collapse = " + "))),
  data = mut_cox_df
)
p_fig4 <- ggforest(fit_cox_mut, data = mut_cox_df)
print(p_fig4)
ggsave(file.path(FIG_DIR, "fig_cox_mutations.png"), plot = p_fig4, width = 9, height = 5, dpi = 150)

# 9. PROGENy pathway activity scores
pathways <- progeny(as.matrix(t(RNA_filt)), scale = TRUE, organism = "Human")
path_df  <- as.data.frame(pathways)

# correlogram to see which pathways tend to co-activate
safe_corrplot(path_df, title = "PROGENy Pathway Activity Correlations (GBM)")
png(file.path(FIG_DIR, "fig_05_pathway_corrplot.png"), width = 1050, height = 975, res = 150)
safe_corrplot(path_df, title = "PROGENy Pathway Activity Correlations (GBM)")
dev.off()

# Cox on pathway scores - need backticks for names with dashes (JAK-STAT)
path_terms <- c("EGFR", "PI3K", "p53", "JAK-STAT", "Trail")
path_terms <- path_terms[path_terms %in% colnames(path_df)]
path_formula <- as.formula(
  paste("surv_filt ~",
        paste(paste0("`", path_terms, "`"), collapse = " + "))
)

fit_cox_path <- coxph(path_formula, data = path_df)
p_cox_path <- ggforest(fit_cox_path, data = path_df)
print(p_cox_path)
ggsave(file.path(FIG_DIR, "fig_cox_pathways.png"), plot = p_cox_path, width = 9, height = 6, dpi = 150)

# Unsupervised subtype discovery: k-means on pathway scores
set.seed(42)
wss_k <- sapply(1:6, function(k) {
  kmeans(path_df, centers = k, nstart = 25, iter.max = 200)$tot.withinss
})

plot(1:6, wss_k, type = "b", pch = 19,
     xlab = "Number of clusters (k)", ylab = "Total within-cluster SS",
     main = "Elbow Plot: k-means on PROGENy Pathway Scores (IDH Wild-Type GBM)")
png(file.path(FIG_DIR, "fig_07_elbow.png"), width = 1200, height = 750, res = 150)
par(mar = c(5.5, 5.5, 4, 4) + 0.1)
plot(1:6, wss_k, type = "b", pch = 19, cex = 1.3, lwd = 2,
     xlab = "Number of clusters (k)", ylab = "Total within-cluster SS",
     main = "Elbow Plot: k-means on PROGENy Pathway Scores (IDH Wild-Type GBM)",
     cex.lab = 1.2, cex.axis = 1.1, cex.main = 1.1)
dev.off()

# k-means subtype discovery (k=3) and subtype characterisation
# fit the final k=3 model
set.seed(42)
km3     <- kmeans(path_df, centers = 3, nstart = 50, iter.max = 200)
subtype <- factor(km3$cluster)

cat("\nCluster sizes (k = 3):\n")
print(table(subtype))

# check mean activity per cluster to understand what each subtype looks like
cluster_means <- aggregate(path_df, by = list(Subtype = subtype), FUN = mean)
cat("\nMean pathway activity per cluster:\n")
print(round(cluster_means[, -1], 2))

# boxplot of pathway profiles per subtype
path_box_df <- cbind(path_df, Subtype = subtype)
path_long   <- reshape2::melt(path_box_df,
                               id.vars      = "Subtype",
                               variable.name = "Pathway",
                               value.name    = "Activity")
p_fig8 <- ggplot(path_long, aes(x = Pathway, y = Activity, fill = Subtype)) +
  geom_boxplot(outlier.size = 0.5) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = c("1" = "#E64B35", "2" = "#4DBBD5", "3" = "#00A087"),
                    labels  = paste0("Subtype ", 1:3)) +
  labs(title = "PROGENy Pathway Activity by Subtype (IDH Wild-Type GBM)",
       x = "Pathway", y = "Activity Score", fill = "Subtype")
print(p_fig8)
ggsave("fig_08_pathway_boxplot.png", plot = p_fig8, width = 12, height = 7, dpi = 150)

# Subtype characterisation: mutation enrichment and survival
driver_mut_cols <- c("EGFR", "PTEN", "TP53", "NF1", "RB1", "PIK3CA", "PIK3R1", "CDKN2A")
driver_mut_cols <- driver_mut_cols[driver_mut_cols %in% colnames(mut_filt)]

# mutation rates per subtype
mut_sub_df   <- data.frame(Subtype = subtype,
                            mut_filt[, driver_mut_cols, drop = FALSE])
mut_freq_tbl <- aggregate(. ~ Subtype, data = mut_sub_df, FUN = mean)
cat("\nMutation frequencies per subtype:\n")
print(data.frame(Subtype = mut_freq_tbl$Subtype,
                 round(mut_freq_tbl[, -1, drop = FALSE], 3)))

# Fisher test to see which mutations are enriched in each subtype
cat("\nFisher exact p-values (each mutation vs each subtype):\n")
fisher_mat <- sapply(driver_mut_cols, function(gene) {
  sapply(levels(subtype), function(s) {
    tbl <- table(subtype == s, mut_filt[, gene])
    if (nrow(tbl) == 2 && ncol(tbl) == 2) fisher.test(tbl)$p.value
    else NA_real_
  })
})
rownames(fisher_mat) <- paste0("Subtype_", levels(subtype))
print(round(fisher_mat, 4))

# heatmap of mutation frequencies
mut_heat_mat        <- as.matrix(mut_freq_tbl[, -1])
rownames(mut_heat_mat) <- paste0("Subtype ", mut_freq_tbl$Subtype)
heatmap(t(mut_heat_mat),
        col     = colorRampPalette(c("white", "#E64B35"))(50),
        scale   = "none",
        margins = c(8, 8),
        main    = "Driver Mutation Frequency by Transcriptomic Subtype (IDH Wild-Type GBM)")
png(file.path(FIG_DIR, "fig_09_mutation_heatmap.png"), width = 1500, height = 1050, res = 150)
par(mar = c(2, 2, 5, 2) + 0.1)
heatmap(t(mut_heat_mat),
        col     = colorRampPalette(c("white", "#E64B35"))(50),
        scale   = "none",
        margins = c(14, 12),
        cexRow  = 1.2, cexCol = 1.3,
        main    = "Driver Mutation Frequency by Transcriptomic Subtype (IDH Wild-Type GBM)")
dev.off()

# KM curves per subtype
KM_subtype <- survfit(surv_filt ~ subtype, data = data.frame(subtype))
p_subtype  <- ggsurvplot(
  KM_subtype,
  data        = data.frame(subtype),
  pval        = TRUE,
  xlab        = "Months", ylab = "Overall Survival Probability",
  palette     = c("#E64B35", "#4DBBD5", "#00A087"),
  title       = "Overall Survival by Transcriptomic Subtype (IDH Wild-Type GBM)",
  legend.labs = paste0("Subtype ", levels(subtype)),
  risk.table  = TRUE, risk.table.height = 0.25
)
print(p_subtype)
png(file.path(FIG_DIR, "fig_10_subtype_km.png"), width = 1200, height = 960, res = 150)
print(p_subtype)
dev.off()

# 10. Cross-omics: mutations vs pathway activity
mut_path_df <- cbind(
  IDH_any  = mut_filt$IDH_any,
  EGFR_mut = mut_filt$EGFR,
  PTEN_mut = mut_filt$PTEN,
  TP53_mut = mut_filt$TP53,
  NF1_mut  = mut_filt$NF1,
  path_df
)
safe_corrplot(mut_path_df, title = "Driver Mutations vs Pathway Activities (GBM)")
png(file.path(FIG_DIR, "fig_crossomics_corrplot.png"), width = 1200, height = 1100, res = 150)
safe_corrplot(mut_path_df, title = "Driver Mutations vs Pathway Activities (GBM)")
dev.off()

# Cox on top pathway scores (IDH_any excluded - everyone is IDH wt here)
integrated_df <- data.frame(
  EGFR_pw = path_df$EGFR,
  PI3K_pw = path_df$PI3K,
  p53_pw  = path_df$p53,
  TGFb_pw = path_df$TGFb
)
fit_cox_integrated <- coxph(
  surv_filt ~ EGFR_pw + PI3K_pw + p53_pw + TGFb_pw,
  data = integrated_df
)
p_cox_int_simple <- ggforest(fit_cox_integrated, data = integrated_df)
print(p_cox_int_simple)
ggsave(file.path(FIG_DIR, "fig_cox_integrated_simple.png"), plot = p_cox_int_simple, width = 9, height = 5, dpi = 150)


# LRT: do pathway scores add prognostic value beyond mutations?
lrt_mut_cols <- c("EGFR", "PTEN", "TP53", "NF1", "RB1")
lrt_mut_cols <- lrt_mut_cols[lrt_mut_cols %in% colnames(mut_filt)]
lrt_mut_df   <- mut_filt[, lrt_mut_cols, drop = FALSE]
colnames(lrt_mut_df) <- paste0(lrt_mut_cols, "_mut")
# Drop any constant columns (no mutations in cohort)
lrt_mut_df   <- lrt_mut_df[, sapply(lrt_mut_df, function(x) var(x) > 0), drop = FALSE]

# top 5 pathway features for GBM
lrt_pw_cols  <- c("EGFR", "PI3K", "TGFb", "Hypoxia", "Trail")
lrt_pw_cols  <- lrt_pw_cols[lrt_pw_cols %in% colnames(path_df)]
lrt_path_df  <- path_df[, lrt_pw_cols, drop = FALSE]
colnames(lrt_path_df) <- paste0(lrt_pw_cols, "_pw")

lrt_df <- cbind(lrt_mut_df, lrt_path_df)

# model 1: mutations only
if (ncol(lrt_mut_df) > 0) {
  cox_lrt_mut <- coxph(
    as.formula(paste("surv_filt ~",
                     paste(colnames(lrt_mut_df), collapse = " + "))),
    data = lrt_df
  )
} else {
  cox_lrt_mut <- coxph(surv_filt ~ 1, data = lrt_df)
}

# model 2: mutations + pathway scores
cox_lrt_int <- coxph(
  as.formula(paste("surv_filt ~",
                   paste(c(colnames(lrt_mut_df), colnames(lrt_path_df)),
                         collapse = " + "))),
  data = lrt_df
)

# run the LRT
lrt_result <- anova(cox_lrt_mut, cox_lrt_int, test = "Chisq")
print(lrt_result)

lrt_pval <- lrt_result[["Pr(>|Chi|)"]][2]
cat(sprintf("\nLRT p-value (pathways added to mutations): %.4f\n", lrt_pval))
if (!is.na(lrt_pval) && lrt_pval < 0.05) {
  cat("Pathway scores add statistically significant prognostic value beyond mutations alone.\n")
} else {
  cat("Pathway scores do not reach significance over mutations alone in this cohort (p >= 0.05).\n")
  cat("Note: with n ~109, the LRT is underpowered to detect modest pathway effects.\n")
}

# forest plot for the full model
p_lrt_forest <- ggforest(cox_lrt_int, data = lrt_df,
                          main = "Multivariate Cox: Driver Mutations + Pathway Scores (IDH Wild-Type GBM)")
print(p_lrt_forest)
ggsave(file.path(FIG_DIR, "fig_cox_lrt_model.png"), plot = p_lrt_forest, width = 9, height = 6, dpi = 150)


# 11. Elastic net Cox: integrated model (PROGENy + mutations)
# combined feature matrix: pathway scores + binary mutation flags
mut_cols_for_model <- c("IDH_any", "EGFR", "PTEN", "TP53", "NF1",
                        "RB1", "PIK3CA", "PIK3R1", "CDKN2A")
mut_cols_for_model <- mut_cols_for_model[mut_cols_for_model %in% colnames(mut_filt)]

# drop mutation columns where nobody in the cohort has that mutation
mut_model_df <- mut_filt[, mut_cols_for_model, drop = FALSE]
mut_model_df <- mut_model_df[, sapply(mut_model_df, function(x) var(x) > 0), drop = FALSE]

integrated_mat <- as.matrix(cbind(path_df, mut_model_df))
cat("Integrated feature matrix dimensions:", nrow(integrated_mat),
    "patients x", ncol(integrated_mat), "features\n")

set.seed(42)

# scan alpha from pure ridge (0) to LASSO (1) to pick the best mixing parameter
alphas   <- seq(0, 1, length.out = 11)
cv_max_c_int <- numeric(length(alphas))
cv_sd_c_int  <- numeric(length(alphas))

for (i in seq_along(alphas)) {
  fit_i              <- cv.glmnet(integrated_mat, surv_filt,
                                  family = "cox", type.measure = "C",
                                  alpha = alphas[i], nfolds = 10,
                                  cox.ties = "breslow")
  best_idx           <- which.max(fit_i$cvm)
  cv_max_c_int[i]    <- fit_i$cvm[best_idx]
  cv_sd_c_int[i]     <- fit_i$cvsd[best_idx]
}

png(file.path(FIG_DIR, "fig_alpha_scan.png"), width = 1200, height = 900, res = 150)
plot(alphas, cv_max_c_int, type = "b",
     xlab = "Alpha", ylab = "C-index (CV)",
     main = "Integrated Elastic Net: Alpha Selection (Pathways + Mutations)",
     ylim = range(c(cv_max_c_int - cv_sd_c_int, cv_max_c_int + cv_sd_c_int)))
arrows(x0 = alphas, y0 = cv_max_c_int - cv_sd_c_int,
       x1 = alphas, y1 = cv_max_c_int + cv_sd_c_int,
       code = 3, angle = 90, length = 0.05)
dev.off()
# also print to screen
plot(alphas, cv_max_c_int, type = "b",
     xlab = "Alpha", ylab = "C-index (CV)",
     main = "Integrated Elastic Net: Alpha Selection (Pathways + Mutations)",
     ylim = range(c(cv_max_c_int - cv_sd_c_int, cv_max_c_int + cv_sd_c_int)))
arrows(x0 = alphas, y0 = cv_max_c_int - cv_sd_c_int,
       x1 = alphas, y1 = cv_max_c_int + cv_sd_c_int,
       code = 3, angle = 90, length = 0.05)

opt_a_int <- alphas[which.max(cv_max_c_int)]
cat("Optimal alpha (integrated model):", opt_a_int, "\n")

# refit at the best alpha
set.seed(42)
cvfit_int <- cv.glmnet(integrated_mat, surv_filt,
                       family = "cox", type.measure = "C",
                       alpha = opt_a_int, nfolds = 10,
                       cox.ties = "breslow")

plot(cvfit_int, main = "Integrated Model: Lambda CV (C-index)")
png(file.path(FIG_DIR, "fig_lambda_cv.png"), width = 1200, height = 900, res = 150)
plot(cvfit_int, main = "Integrated Model: Lambda CV (C-index)")
dev.off()

opt_l_int        <- cvfit_int$lambda[which.max(cvfit_int$cvm)]
cfs_int          <- coef(cvfit_int, s = opt_l_int)
selected_features <- rownames(cfs_int)[cfs_int[, 1] != 0]
selected_coefs   <- as.numeric(cfs_int[cfs_int[, 1] != 0])

cat("Features selected by integrated model:", length(selected_features), "\n")
if (length(selected_features) > 0)
  cat(paste(selected_features, collapse = ", "), "\n")

# save selected features and their coefficients
write.csv(
  data.frame(feature = selected_features, coefficient = selected_coefs),
  file = "GBM_integrated_signature.csv", row.names = FALSE
)

# forest plot to visualise the model coefficients
if (length(selected_features) >= 2) {
  sel_df      <- as.data.frame(integrated_mat[, selected_features, drop = FALSE])
  colnames(sel_df) <- make.names(colnames(sel_df))
  fit_cox_sel <- coxph(
    as.formula(paste("surv_filt ~", paste(colnames(sel_df), collapse = " + "))),
    data = sel_df
  )
  p_cox_sel <- ggforest(fit_cox_sel, data = sel_df,
                         main = "Hazard Ratios: Integrated Model Selected Features")
  print(p_cox_sel)
  ggsave(file.path(FIG_DIR, "fig_cox_selected_features.png"), plot = p_cox_sel,
         width = 10, height = 7, dpi = 150)
}

# 12. Compare three models: mutations only, pathways only, integrated
set.seed(42)

# model A: mutations only
mut_mat_cv <- as.matrix(mut_model_df)
cvfit_mut  <- cv.glmnet(mut_mat_cv, surv_filt,
                        family = "cox", type.measure = "C",
                        alpha = 0.5, nfolds = 10,
                        cox.ties = "breslow")
c_mut <- max(cvfit_mut$cvm)

# model B: pathways only
path_mat_cv <- as.matrix(path_df)
cvfit_path  <- cv.glmnet(path_mat_cv, surv_filt,
                         family = "cox", type.measure = "C",
                         alpha = 0.5, nfolds = 10,
                         cox.ties = "breslow")
c_path <- max(cvfit_path$cvm)

# model C: integrated (reuse cvfit_int from above)
c_integrated <- max(cvfit_int$cvm)

# bar chart comparing the three C-indices
model_names  <- c("Mutations only", "Pathways only", "Integrated\n(Pathways + Mutations)")
model_cindex <- c(c_mut, c_path, c_integrated)

png(file.path(FIG_DIR, "fig_cindex_comparison.png"), width = 1200, height = 900, res = 150)
barplot(model_cindex,
        names.arg = model_names,
        ylim = c(0, 1),
        ylab = "Cross-validated C-index",
        col  = c("#4DBBD5", "#E64B35", "#00A087"),
        main = "Survival Model Comparison: CV C-index (IDH Wild-Type GBM)")
abline(h = 0.5, lty = 2, col = "grey50")
text(x = c(0.7, 1.9, 3.1), y = model_cindex + 0.02,
     labels = sprintf("%.3f", model_cindex), cex = 0.9)
dev.off()
# also print to screen
barplot(model_cindex,
        names.arg = model_names,
        ylim = c(0, 1),
        ylab = "Cross-validated C-index",
        col  = c("#4DBBD5", "#E64B35", "#00A087"),
        main = "Survival Model Comparison: CV C-index (IDH Wild-Type GBM)")
abline(h = 0.5, lty = 2, col = "grey50")
text(x = c(0.7, 1.9, 3.1), y = model_cindex + 0.02,
     labels = sprintf("%.3f", model_cindex), cex = 0.9)

cat("\n--- Cross-validated C-index by Model ---\n")
cat(sprintf("  Mutations only:               %.3f\n", c_mut))
cat(sprintf("  Pathways only:                %.3f\n", c_path))
cat(sprintf("  Integrated (path + mut):      %.3f\n", c_integrated))

# 13. KM stratified by EGFR pathway activity
stopifnot("EGFR" %in% colnames(path_df))

pathway_data <- path_df$EGFR
uni_vals     <- sort(unique(pathway_data))
pval_scan    <- rep(1, length(uni_vals))

for (i in 2:(length(uni_vals) - 1)) {
  grp <- as.integer(pathway_data > uni_vals[i])
  if (length(unique(grp)) > 1)
    pval_scan[i] <- survdiff(surv_filt ~ grp)$pvalue
}

png(file.path(FIG_DIR, "fig_egfr_threshold_scan.png"), width = 1200, height = 900, res = 150)
plot(uni_vals, pval_scan, log = "y",
     xlab = "EGFR activity score", ylab = "Log-rank p-value",
     main = "Threshold scan - EGFR pathway activity")
dev.off()
plot(uni_vals, pval_scan, log = "y",
     xlab = "EGFR activity score", ylab = "Log-rank p-value",
     main = "Threshold scan - EGFR pathway activity")

opt_thr <- uni_vals[which.min(pval_scan)]
cat("Optimal EGFR activity threshold:", opt_thr, "\n")

n_high <- sum(pathway_data > opt_thr)
n_low  <- sum(pathway_data <= opt_thr)

path_km_df <- path_df %>%
  mutate(EGFR_group = ifelse(EGFR > opt_thr,
                             paste0("High EGFR activity (n=", n_high, ")"),
                             paste0("Low EGFR activity (n=",  n_low,  ")")))

KM_egfr <- survfit(surv_filt ~ EGFR_group, data = path_km_df)

p_egfr <- ggsurvplot(
  KM_egfr, data = path_km_df,
  pval              = TRUE,
  xlab              = "Months", ylab = "Overall Survival Probability",
  palette           = c("#E64B35", "#4DBBD5"),
  title             = "Overall Survival by EGFR Pathway Activity",
  legend.labs       = c("EGFR-high (n=8)", "EGFR-low (n=101)"),
  risk.table        = TRUE,
  risk.table.height = 0.18,
  surv.plot.height  = 0.82,
  ggtheme           = theme_bw(base_size = 13)
)
print(p_egfr)

# 14. C-index summary across all models
time_surv   <- as.numeric(clin_filt$OS_MONTHS)
status_surv <- clin_filt$OS_STATUS == "1:DECEASED"

# IDH alone as the simplest baseline
fit_idh_only <- coxph(surv_filt ~ IDH_any,
                      data = data.frame(IDH_any = mut_filt$IDH_any))
pred_idh  <- as.vector(predict(fit_idh_only))
ci_idh    <- concordance.index(pred_idh,
                               surv.time = time_surv, surv.event = status_surv)

# mutations model predictions
pred_mut  <- as.vector(predict(cvfit_mut,
                               newx = mut_mat_cv,
                               s    = cvfit_mut$lambda[which.max(cvfit_mut$cvm)],
                               type = "link"))
ci_mut    <- concordance.index(pred_mut,
                               surv.time = time_surv, surv.event = status_surv)

# pathways model predictions
pred_path <- as.vector(predict(cvfit_path,
                               newx = path_mat_cv,
                               s    = cvfit_path$lambda[which.max(cvfit_path$cvm)],
                               type = "link"))
ci_path   <- concordance.index(pred_path,
                               surv.time = time_surv, surv.event = status_surv)

# integrated model predictions
pred_int  <- as.vector(predict(cvfit_int,
                               newx = integrated_mat,
                               s    = opt_l_int,
                               type = "link"))
ci_int    <- concordance.index(pred_int,
                               surv.time = time_surv, surv.event = status_surv)

cat("\n--- C-index Summary (training-set unless noted) ---\n")
cat(sprintf("  IDH mutation alone (baseline):         %.3f (95%% CI: %.3f-%.3f)\n",
            ci_idh$c.index, ci_idh$lower, ci_idh$upper))
cat(sprintf("  Mutations elastic net (CV: %.3f):       %.3f (95%% CI: %.3f-%.3f)\n",
            c_mut, ci_mut$c.index, ci_mut$lower, ci_mut$upper))
cat(sprintf("  Pathways elastic net   (CV: %.3f):       %.3f (95%% CI: %.3f-%.3f)\n",
            c_path, ci_path$c.index, ci_path$lower, ci_path$upper))
cat(sprintf("  Integrated model       (CV: %.3f):       %.3f (95%% CI: %.3f-%.3f)\n",
            c_integrated, ci_int$c.index, ci_int$lower, ci_int$upper))

# write out for reference
cindex_summary <- data.frame(
  Model   = c("IDH mutation alone",
              "Mutations only (elastic net)",
              "Pathways only (elastic net)",
              "Integrated pathways + mutations"),
  C_index_train = c(ci_idh$c.index, ci_mut$c.index,
                    ci_path$c.index, ci_int$c.index),
  C_index_CV    = c(NA, c_mut, c_path, c_integrated),
  CI_lower      = c(ci_idh$lower, ci_mut$lower, ci_path$lower, ci_int$lower),
  CI_upper      = c(ci_idh$upper, ci_mut$upper, ci_path$upper, ci_int$upper)
)
write.csv(cindex_summary, "GBM_cindex_comparison.csv", row.names = FALSE)

# 15. KM stratified by integrated risk score (median split)
risk_score <- pred_int
risk_group <- ifelse(risk_score >= median(risk_score),
                     "High-risk (top 50%)", "Low-risk (bottom 50%)")

KM_risk <- survfit(surv_filt ~ risk_group, data = data.frame(risk_group))

p_risk <- ggsurvplot(
  KM_risk,
  data        = data.frame(risk_group),
  pval        = TRUE,
  xlab        = "Months", ylab = "Overall Survival Probability",
  palette     = c("#E64B35", "#4DBBD5"),
  title       = "Overall Survival by Integrated Risk Score (Median Split)",
  legend.labs = c("High-risk", "Low-risk"),
  risk.table  = TRUE, risk.table.height = 0.25
)
print(p_risk)
# Combined KM panel: EGFR pathway extremes (left) + Integrated risk score (right)
png(file.path(FIG_DIR, "fig_11_14_km_panel.png"), width = 2400, height = 1050, res = 150)
arrange_ggsurvplots(list(p_egfr, p_risk), nrow = 1, ncol = 2)
dev.off()

cat("\nRisk group sizes:\n")
cat("  High-risk:", sum(risk_score >= median(risk_score)), "\n")
cat("  Low-risk: ", sum(risk_score <  median(risk_score)), "\n")
