# Preprocessing, miRNA filtering, QC, and differential expression (limma) for GSE211090
# Contrast: Ulcerated (n = 19) vs. Non-Ulcerated (n = 16) Primary Melanoma.

# Packages ----
suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(limma)
  library(dplyr)
  library(ggplot2)
  library(reshape2)
  library(ggdendro)
  library(factoextra)
  library(openxlsx)
})

# Parameters ----
cohort_id     <- "GSE211090"
results_dir   <- file.path("results", cohort_id)
plots_dir     <- file.path(results_dir, "qc_plots")

contrast_str  <- "Ulcerated - NonUlcerated"
pca_sd_cutoff <- 3
fdr_cutoff    <- 0.05

dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
options(download.file.method = "libcurl")

# Helper functions ----
medianReps <- function(mat) {
  ids <- factor(as.character(rownames(mat)), levels = unique(as.character(rownames(mat))))
  df_list <- by(mat, ids, function(x) apply(x, 2, stats::median, na.rm = TRUE))
  do.call("rbind", df_list)
}

boxplot_ggplot <- function(data, groups, title = "Boxplot - Normalized expression", save_path = NULL) {
  box_data <- melt(data, varnames = c("gene", "sample"), as.is = TRUE)
  names(groups) <- colnames(data)
  box_data$Condition <- groups[box_data$sample]
  
  g <- ggplot(box_data, aes(x = sample, y = value, fill = Condition)) +
    geom_boxplot(outlier.size = 0.2) +
    labs(title = title, x = "Samples", y = "Log2 expression", fill = "Group") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, size = 7),
      axis.text.y = element_text(size = 11),
      plot.title  = element_text(hjust = 0.5, size = 14)
    )
  
  if (!is.null(save_path)) {
    ggsave(save_path, plot = g, width = 12, height = 7, bg = "white")
  }
  return(g)
}

treeclust_from_ggplot <- function(data, groups, title = "Clustering - Correlation distance",
                                  dist_method = "cor", save_path = NULL) {
  if (dist_method == "cor") {
    distancia <- as.dist((1 - cor(data)) / 2)
  } else if (dist_method == "euclid") {
    distancia <- dist(t(data), method = "euclidean")
  } else {
    stop("Accepted distance options are 'cor' or 'euclid'.")
  }
  
  cluster  <- hclust(distancia)
  dendr    <- ggdendro::dendro_data(cluster, type = "rectangle")
  clust_df <- data.frame(label = colnames(data), Condition = factor(groups), stringsAsFactors = FALSE)
  dendr[["labels"]] <- merge(dendr[["labels"]], clust_df, by = "label")
  
  g <- ggplot() +
    geom_segment(data = ggdendro::segment(dendr), aes(x = x, y = y, xend = xend, yend = yend)) +
    geom_text(data = ggdendro::label(dendr), aes(x, y, label = label, hjust = 0, color = Condition), size = 3.5) +
    coord_flip() +
    scale_y_reverse(expand = c(0.2, 0)) +
    labs(title = title) +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5, size = 14))
  
  if (!is.null(save_path)) {
    ggsave(save_path, plot = g, width = 12, height = 9, bg = "white")
  }
  return(g)
}

dif_exp <- function(expr_mat, contrast, groups, batch = NULL, trend = FALSE) {
  groups <- as.factor(groups)
  if (is.null(batch)) {
    design <- model.matrix(~ 0 + groups)
    colnames(design) <- levels(groups)
  } else {
    batch <- as.factor(batch)
    design <- model.matrix(~ 0 + groups + batch)
    colnames(design) <- c(levels(groups), paste0("batch_", levels(batch)[-1]))
  }
  
  cont_matrix <- makeContrasts(contrasts = contrast, levels = design)
  fit  <- lmFit(expr_mat, design)
  fit2 <- contrasts.fit(fit, cont_matrix)
  eBayes(fit2, trend = trend)
}

# Download and scale / normalization check ----
gse_list <- getGEO(cohort_id, GSEMatrix = TRUE, getGPL = TRUE)
if (length(gse_list) != 1) {
  stop("Multiple platforms detected in ", cohort_id, ". Review before proceeding.")
}

eset <- gse_list[[1L]]
raw_pheno <- pData(eset)
fd_all    <- fData(eset)
mat_raw   <- exprs(eset)

save(eset, file = file.path(results_dir, paste0("exData_", cohort_id, "_raw.RData")))
write.xlsx(raw_pheno, file = file.path(results_dir, paste0(cohort_id, "_raw_phenodata.xlsx")))

if (nrow(mat_raw) == 0 || all(is.na(mat_raw))) {
  stop("Expression matrix in ", cohort_id, " is empty or all NA. Check GEO supplementary files.")
}

min_val <- min(mat_raw, na.rm = TRUE)
max_val <- max(mat_raw, na.rm = TRUE)

# Log2-transform if values appear to be on a linear scale
if (min_val >= 0 && max_val > 50) {
  message(sprintf("[%s] Linear scale (max = %.2f). Applying log2(x + 1)...", cohort_id, max_val))
  mat_proc <- log2(mat_raw + 1)
} else {
  message(sprintf("[%s] Already on log scale (range: %.2f to %.2f).", cohort_id, min_val, max_val))
  mat_proc <- mat_raw
}

# Normalize between arrays if sample medians show wide spread
med_spread <- max(apply(mat_proc, 2, median, na.rm = TRUE)) - min(apply(mat_proc, 2, median, na.rm = TRUE))
if (med_spread > 1.0) {
  message(sprintf("[%s] Median spread = %.3f (> 1.0). Applying quantile normalization...", cohort_id, med_spread))
  mat_proc <- normalizeBetweenArrays(mat_proc, method = "quantile")
} else {
  message(sprintf("[%s] Sample medians aligned (spread = %.3f).", cohort_id, med_spread))
}

# Human miRNA filtering and probe collapse ----
cand_cols <- intersect(c("miRNA_ID", "Name", "ID", "miRNA", "Symbol"), colnames(fd_all))
if (length(cand_cols) > 0 && any(grepl("^hsa-", as.character(fd_all[[cand_cols[3]]])))) {
  mir_ids <- as.character(fd_all[[cand_cols[3]]])
} else {
  mir_ids <- rownames(mat_proc)
}

# Strip suffixes after '|' if present
mir_ids <- sub("\\|.*$", "", trimws(mir_ids))
rownames(mat_proc) <- mir_ids

keep_hsa <- grepl("^hsa-", rownames(mat_proc))
exprs_hsa <- medianReps(mat_proc[keep_hsa, , drop = FALSE])

message(sprintf("[%s] Retained human miRNAs: %d | Samples: %d", cohort_id, nrow(exprs_hsa), ncol(exprs_hsa)))

# Phenotypes and QC ----
source_txt <- tolower(as.character(raw_pheno$source_name_ch1))
ulc_status <- ifelse(grepl("non-ulcerated", source_txt), "NonUlcerated",
                     ifelse(grepl("ulcerated", source_txt), "Ulcerated", NA_character_))

if (anyNA(ulc_status)) {
  stop("Unclassified ulceration status in ", cohort_id, ". Check source_name_ch1.")
}

pheno_df <- data.frame(
  sample     = rownames(raw_pheno),
  ulceration = ulc_status,
  title      = as.character(raw_pheno$title),
  stringsAsFactors = FALSE
)
rownames(pheno_df) <- pheno_df$sample

expr_mat <- as.data.frame(exprs_hsa)
stopifnot(identical(colnames(expr_mat), pheno_df$sample))
stopifnot(identical(colnames(expr_mat), rownames(pheno_df)))

agg <- count(pheno_df, ulceration)
p_bar <- ggplot(agg, aes(x = ulceration, y = n, fill = ulceration)) +
  geom_bar(stat = "identity", width = 0.6) +
  geom_text(aes(label = n), vjust = -0.4, size = 4) +
  labs(title = paste(cohort_id, "- Sample Distribution"), x = "Ulceration Status", y = "Samples") +
  theme_minimal() +
  theme(legend.position = "none")
ggsave(file.path(plots_dir, paste0(cohort_id, "_barplot.png")), plot = p_bar, width = 7, height = 5, bg = "white")

boxplot_ggplot(as.matrix(expr_mat), pheno_df$ulceration,
               title = paste(cohort_id, "- Normalized Expression"),
               save_path = file.path(plots_dir, paste0(cohort_id, "_boxplot.png")))

treeclust_from_ggplot(as.matrix(expr_mat), pheno_df$ulceration,
                      title = paste(cohort_id, "- Sample Clustering"),
                      save_path = file.path(plots_dir, paste0(cohort_id, "_dendrogram.png")))

res_pca <- prcomp(t(expr_mat), scale. = FALSE)
p_pca <- fviz_pca_ind(res_pca, habillage = factor(pheno_df$ulceration),
                      geom = "point", pointsize = 3.5, invisible = "quali") +
  ggtitle(paste(cohort_id, "- PCA"))
ggsave(file.path(plots_dir, paste0(cohort_id, "_PCA.png")), plot = p_pca, width = 9, height = 7, bg = "white")

# Quick outlier flag based on distance to group centroid in PC1-PC2 (> 3 SD)
pc_df <- data.frame(
  sample = rownames(res_pca$x),
  PC1    = res_pca$x[, 1],
  PC2    = res_pca$x[, 2],
  group  = pheno_df$ulceration,
  stringsAsFactors = FALSE
)

flagged <- pc_df %>%
  group_by(group) %>%
  mutate(
    dist_cent  = sqrt((PC1 - mean(PC1))^2 + (PC2 - mean(PC2))^2),
    is_flagged = dist_cent > (mean(dist_cent) + pca_sd_cutoff * sd(dist_cent))
  ) %>%
  filter(is_flagged)

message(sprintf(
  "[%s] PCA flags (>%d SD from group centroid): %s",
  cohort_id, pca_sd_cutoff,
  ifelse(nrow(flagged) == 0, "None", paste(flagged$sample, collapse = ", "))
))

save(pheno_df, expr_mat, file = file.path(results_dir, paste0(cohort_id, "_harmonized.RData")))

# Differential expression ----
ed_res <- dif_exp(expr_mat, contrast_str, pheno_df$ulceration)
save(ed_res, file = file.path(results_dir, paste0(cohort_id, "_ED_Ulcerated_vs_NonUlcerated.RData")))

res_all <- topTable(ed_res, number = Inf, sort.by = "P")
res_sig <- res_all[res_all$adj.P.Val < fdr_cutoff, ]

write.xlsx(cbind(miRNA_ID = rownames(res_all), res_all),
           file = file.path(results_dir, paste0(cohort_id, "_limma_all.xlsx")))
write.xlsx(cbind(miRNA_ID = rownames(res_sig), res_sig),
           file = file.path(results_dir, paste0(cohort_id, "_limma_signif.xlsx")))

message(sprintf("[%s] Significant miRNAs (FDR < %.2f): %d (UP: %d, DOWN: %d)",
                cohort_id, fdr_cutoff, nrow(res_sig),
                sum(res_sig$logFC > 0), sum(res_sig$logFC < 0)))

# Session info ----
writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo.txt"))