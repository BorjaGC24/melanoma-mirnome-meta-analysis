# Consolidated script for the study blocks that feed networks and GO-BP figures:
# 1. Tripartite miRTarBase target filtering (strong evidence or >= 3 less-strong methods)
# 2. Significant miRNA (|logFC| > 0.5) to target mapping across TarBase and miRTarBase
#    plus multi-miRNA co-regulation counts for target prioritization
# 3. GO-BP semantic similarity clustering and word clouds (simplifyEnrichment)
#    with scenario-specific LOR cutoffs (> 0.5 for PM, > 0.75 for Ulcerated)
# 4. Final GO-BP enrichment dotplot (adapted from leer_resultados_funcionales.R)

library(readxl)
library(dplyr)
library(dbplyr)
library(ggplot2)
library(forcats)
library(grid)
library(GO.db)
library(org.Hs.eg.db)
library(simplifyEnrichment)

project_dir <- "."
results_dir <- file.path(project_dir, "resultados")
plots_dir   <- file.path(project_dir, "plots")
cyto_dir    <- file.path(results_dir, "cytoscape")

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cyto_dir, recursive = TRUE, showWarnings = FALSE)

# Load reference target databases once for blocks 1 and 2
tarbase_database <- read.table(
  file = file.path(project_dir, "tarbase_database.txt"),
  header = TRUE,
  sep = "\t"
)
tarbase_database <- tarbase_database[tarbase_database$target_symbol != "", ]
tarbase_database <- tarbase_database[tarbase_database$mature_mirna_acc != "", ]
tarbase_database$combi <- paste0(tarbase_database$mature_mirna_id, "_", tarbase_database$target_symbol)

mirtarbase_database <- read_excel(file.path(project_dir, "mirtarbase_database.xlsx"))
mirtarbase_database$combi <- paste0(mirtarbase_database$miRNA, "_", mirtarbase_database$`Target Gene`)

# Block 1: Tripartite miRTarBase filtering ----
contraste <- "PM" # "PM" or "Ulcerated"
direccion <- "down" # "up" or "down"

if (contraste == "PM") {
  mat <- read.table(
    file = file.path(project_dir, "Metaanalisis/Diagnostico/PM_nevus/MAresults/MA_Melanoma_Nevus/all.genes.tsv"),
    header = TRUE,
    sep = "\t"
  )
  mirtarbase_sub_db <- read.table(
    file = file.path(results_dir, paste0("PM_MM_", direccion, "_mirtarbase.csv")),
    header = TRUE,
    sep = ","
  )
} else if (contraste == "Ulcerated") {
  mat <- read.table(
    file = file.path(project_dir, "Metaanalisis/Ulceracion/MAresults/MA_Ulcerated/all.genes.tsv"),
    header = TRUE,
    sep = "\t"
  )
  mat$ID <- rownames(mat)
  mirtarbase_sub_db <- read.table(
    file = file.path(results_dir, paste0("UM_NUM_", direccion, "_mirtarbase.csv")),
    header = TRUE,
    sep = ","
  )
} else {
  stop("Unsupported contrast: ", contraste)
}

# Threshold A: strong evidence (> 0)
mirtarbase_strong <- mirtarbase_sub_db[, c(1:8)]
mirtarbase_strong$combi <- paste0(mirtarbase_strong$miRNA, "_", mirtarbase_strong$Target)
mirtarbase_strong$sum <- rowSums(mirtarbase_strong[6:8], na.rm = TRUE)
res_strong <- mirtarbase_strong[mirtarbase_strong$sum > 0, ]

# Threshold B: >= 3 less-strong evidence methods
mirtarbase_less_strong <- mirtarbase_sub_db[, -c(6, 7, 8, 12)]
mirtarbase_less_strong$combi <- paste0(mirtarbase_less_strong$miRNA, "_", mirtarbase_less_strong$Target)
mirtarbase_less_strong$sum <- rowSums(mirtarbase_less_strong[6:9], na.rm = TRUE)
res_less_strong <- mirtarbase_less_strong[mirtarbase_less_strong$sum > 2, ]

selected_targets <- unique(c(res_strong$Target, res_less_strong$Target))
selected_mirnas  <- unique(c(res_strong$miRNA, res_less_strong$miRNA))

writeLines(selected_targets)
writeLines(selected_mirnas)

# Block 2: miRNA-to-gene and gene-to-miRNA pairs for Cytoscape ----
if (contraste == "PM") {
  mat_sig <- read.table(
    file = file.path(project_dir, "Metaanalisis/Diagnostico/PM_nevus/MAresults/MA_Melanoma_Nevus/sig.genes.tsv"),
    header = TRUE,
    sep = "\t"
  )
} else if (contraste == "Ulcerated") {
  mat_sig <- read.table(
    file = file.path(project_dir, "Metaanalisis/Ulceracion/MAresults/MA_Ulcerated/sig.genes.tsv"),
    header = TRUE,
    sep = "\t"
  )
  mat_sig$ID <- rownames(mat_sig)
}

# Table 1 specifies |logFC| > 0.5 (none of the current miRNAs sit at exact 0.5)
mat_sig <- mat_sig[abs(mat_sig$logFC) > 0.5, ]
sig_mirna_ids <- if (direccion == "up") {
  mat_sig[mat_sig$logFC > 0.5, "ID"]
} else {
  mat_sig[mat_sig$logFC < -0.5, "ID"]
}

tb_pairs <- tarbase_database[, c(3, 4, 11)]
colnames(tb_pairs) <- c("mature_mirna_id", "target_symbol", "combi")

mtb_pairs <- mirtarbase_database[, c(2, 4, 10)]
colnames(mtb_pairs) <- c("mature_mirna_id", "target_symbol", "combi")

edges_all <- rbind(tb_pairs, mtb_pairs)
edges_all <- edges_all[edges_all$target_symbol != "", ]
edges_all <- edges_all[edges_all$mature_mirna_id %in% sig_mirna_ids, ]

mirna_target_pairs <- distinct(edges_all[, c("mature_mirna_id", "target_symbol")])
gene_to_mirna <- split(mirna_target_pairs$mature_mirna_id, mirna_target_pairs$target_symbol)

# Restrict to targets passing the tripartite filter and count co-regulating DE miRNAs
target_filter <- selected_targets
edges_filtered <- mirna_target_pairs[mirna_target_pairs$target_symbol %in% target_filter, ]
gene_to_mirna_filtered <- gene_to_mirna[names(gene_to_mirna) %in% target_filter]

target_coregulation <- edges_filtered %>%
  count(target_symbol, name = "n_coregulating_mirnas") %>%
  arrange(desc(n_coregulating_mirnas), target_symbol)

writeLines(edges_filtered$mature_mirna_id)
writeLines(edges_filtered$target_symbol)
writeLines(as.character(names(gene_to_mirna_filtered)))
writeLines(unique(unlist(gene_to_mirna_filtered)))
print(target_coregulation)

# Block 3: GO-BP semantic similarity clustering and word clouds (simplifyEnrichment) ----
cohort_se <- "PM" # "PM" or "Ulcerated"
lor_se_cutoff <- if (cohort_se == "PM") {
  0.5
} else if (cohort_se == "Ulcerated") {
  0.75
} else {
  stop("Unsupported cohort for simplifyEnrichment: ", cohort_se)
}

cutoff <- 0.8
register_clustering_methods(
  personalizado = function(m) binary_cut(m, try_all_partition_fun = TRUE, cutoff = cutoff)
)

# Optional Cytoscape subnetwork test input:
# cyto_go <- read.table(file = file.path(cyto_dir, "input_UM_NUM_cluster_1_goterms_short.csv"), header = TRUE, sep = ",")
# cyto_go <- cyto_go[cyto_go$X..background.genes > 15 & cyto_go$X..background.genes < 500, ]
# go.id <- cyto_go$term.name

gsea_se_df <- readRDS(file.path(results_dir, paste0("GSEA_", cohort_se, "_biomart.rds")))$GO
gsea_se_df <- gsea_se_df[gsea_se_df$padj < 0.05 & gsea_se_df$lor > lor_se_cutoff, ]
go.id <- rownames(gsea_se_df)

go_sim_mat <- GO_similarity(
  go.id,
  ont = "BP",
  db = "org.Hs.eg.db",
  measure = "Rel"
)
select_cutoff(go_sim_mat)

set.seed(123)
se_clusters <- simplifyGO(
  go_sim_mat,
  method = "personalizado",
  plot = FALSE,
  draw_word_cloud = FALSE
)
se_clusters$description <- mdgsa::getGOnames(se_clusters$id, verbose = TRUE)

set.seed(123)
se.plot <- ht_clusters(
  go_sim_mat,
  se_clusters$cluster,
  stat = "pvalue",
  min_stat = 0.05,
  draw_word_cloud = TRUE,
  column_title = paste0(nrow(go_sim_mat), " GO terms clustered by ", cutoff),
  col = c("#FFFFFF", "#007F70"),
  min_term = round(nrow(go_sim_mat) * 0.01),
  order_by_size = TRUE,
  exclude_words = character(0),
  word_cloud_grob_param = list(
    max_width = 100,
    word_space = unit(10, "pt"),
    line_space = unit(5, "pt")
  ),
  max_words = 6,
  fontsize_range = c(20, 30),
  bg_gp = gpar(fill = "#DDDDDD", col = "#AAAAAA"),
  use_raster = TRUE
)

svg(file.path(results_dir, paste0(cohort_se, "_2SE_UP.svg")), width = 15, height = 10, bg = "white")
plot(se.plot)
dev.off()

# Block 4: Final GO-BP enrichment dotplot (from leer_resultados_funcionales.R) ----
cohort_dp <- "PM" # "PM" or "Ulcerated"
padj_dp <- 0.05
lor_dp  <- 0.75

dp_input <- readRDS(file.path(results_dir, paste0("GSEA_", cohort_dp, "_biomart.rds")))$GO
dp_sub   <- dp_input[dp_input$padj < 0.05 & dp_input$lor >= 0.5, ]

up_dp <- dp_sub[dp_sub$lor >= lor_dp & dp_sub$padj < padj_dp, ]
up_dp <- up_dp[order(up_dp$lor, decreasing = TRUE), ]
up_dp$lor <- abs(up_dp$lor)
if ("lor" %in% colnames(up_dp)) {
  colnames(up_dp)[colnames(up_dp) == "lor"] <- "NES"
}

up_dp$description[up_dp$description == "positive regulation of nuclear-transcribed mRNA catabolic process, deadenylation-dependent decay"] <-
  "positive regulation of mRNA catabolism via deadenylation-dependent decay"

p_go_dp <- ggplot(up_dp[1:15, ], aes(x = NES, y = fct_reorder(description, NES))) +
  geom_point(aes(size = N, color = padj)) +
  theme_bw(base_size = 14) +
  scale_colour_gradient(low = "red") +
  xlab("NES") +
  ylab(NULL) +
  theme(
    legend.position = "right",
    strip.text.y = element_text(colour = "black", size = 10, angle = 0),
    strip.text.x = element_text(colour = "black", size = 18),
    legend.justification = c("right"),
    legend.box.just = "left",
    legend.box.margin = margin(6, 6, 6, 6),
    axis.text.y = element_text(size = 25),
    legend.key.size = unit(0.5, "cm"),
    legend.key.height = unit(0.6, "cm")
  ) +
  ggtitle(paste0("GO enrichment ", cohort_dp))

svg(file.path(results_dir, paste0(cohort_dp, "_dotplot_UP_NUEVO_size.svg")), width = 18, height = 10)
plot(p_go_dp)
dev.off()