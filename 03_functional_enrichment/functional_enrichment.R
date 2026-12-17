# Aim: reduce the number of significant miRNAs by restricting miRNA-target
# pairs to higher-confidence interactions (overlapping across databases or
# combined) and running ORA or GSEA on the resulting gene sets.

# Data preparation ----
pacman::p_load(multiMiR, mdgsa, readxl, org.Hs.eg.db, GO.db, reactome.db, KEGGREST, KEGG.db, dplyr, forcats)

project_dir <- "."
results_dir <- file.path(project_dir, "resultados")
plots_dir   <- file.path(project_dir, "plots")
cyto_dir    <- file.path(project_dir, "resultados_cytoscape")

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cyto_dir, recursive = TRUE, showWarnings = FALSE)

# Connect to GO.db
con <- GO.db::GO_dbconn()
go_term <- tbl(con, "go_term")
go_db <- as.data.frame(go_term)

# Load target databases and drop empty IDs/symbols
tarbase_database <- read.table(file = file.path(project_dir, "tarbase_database.txt"), header = TRUE, sep = "\t")
tarbase_database <- tarbase_database[!tarbase_database$target_symbol == "", ]
tarbase_database <- tarbase_database[!tarbase_database$mature_mirna_acc == "", ]
tarbase_database$combi <- paste0(tarbase_database$mature_mirna_id, "_", tarbase_database$target_symbol)

mirtarbase_database <- read_excel(file.path(project_dir, "mirtarbase_database.xlsx"))
mirtarbase_database$combi <- paste0(mirtarbase_database$miRNA, "_", mirtarbase_database$`Target Gene`)

tarbase_micro <- unique(tarbase_database$mature_mirna_id)
mirtarbase_micro <- unique(mirtarbase_database$miRNA)

# Control parameters
combine      <- FALSE
analysis     <- "GSEA" # "GSEA" or "ORA"
universe     <- FALSE
study        <- "PM" # "PM_MM", "Ulcerated", "PM"
ontology     <- "BP"
logfc_cutoff <- 0 # Used for ORA only; GSEA should rank/filter on LOR
database     <- "biomart" # "biomart" or "hs"

# Load meta-analysis miRNA results
if (study == "PM") {
  mat <- read.table(file = file.path(project_dir, "Metaanalisis/Diagnostico/PM_nevus/MAresults/MA_Melanoma_Nevus/all.genes.tsv"), header = TRUE, sep = "\t")
} else if (study == "PM_MM") {
  mat <- read.table(file = file.path(project_dir, "Metaanalisis/Diagnostico/PM_MM_Nevus/MAresults/MA_PM_MM_Nevus/all.genes.tsv"), header = TRUE, sep = "\t")
} else if (study == "Ulcerated") {
  mat <- read.table(file = file.path(project_dir, "Metaanalisis/Ulceracion/MAresults/MA_Ulcerated/all.genes.tsv"), header = TRUE, sep = "\t")
  mat$ID <- rownames(mat)
}

load(file.path(project_dir, "Metaanalisis/df_resSex.RData"))

mirna <- mat$ID

# Combine miRNA-target interactions: either intersection (common to both)
# or union (all experimentally validated pairs). Using the union can inflate
# false positives by chance if a miRNA has many targets.
if (combine == TRUE) {
  union <- merge(tarbase_database, mirtarbase_database, by = "combi")
  union <- union[!union$target_symbol == "", ]
  union <- union[union$mature_mirna_id %in% mirna, ]
  mirna.union <- unique(union$combi)
} else {
  a <- tarbase_database[, c(3, 4, 11)]
  colnames(a) <- c("mature_mirna_id", "target_symbol", "combi")
  b <- mirtarbase_database[, c(2, 4, 10)]
  colnames(b) <- c("mature_mirna_id", "target_symbol", "combi")
  union <- rbind(a, b)
  union <- union[!union$target_symbol == "", ]
  union <- union[union$mature_mirna_id %in% mirna, ]
  mirna.union <- unique(union$combi)
}

length(unique(mirna.union))

if (analysis == "ORA") {
  # ORA ----
  # Gene universe = targets of all miRNAs in the meta-analysis
  gene_universe <- unique(union$target_symbol)
  gene_universe <- gene_universe[grep("^[a-zA-Z0-9.-]+$", gene_universe)]

  select.mirna <- mat %>% filter(logFC > logfc_cutoff, p.adjust.fdr < 0.05) %>% pull(ID)
  select.genes <- unique(union[union$mature_mirna_id %in% select.mirna, "target_symbol"])

  go_genes <- AnnotationDbi::select(org.Hs.eg.db, keys = gene_universe,
                                    columns = c("SYMBOL", "GOALL"),
                                    keytype = "SYMBOL")

  go_term <- merge(go_db, go_genes, by.x = "go_id", by.y = "GOALL")
  go_term_ont <- go_term[go_term$ontology == ontology, ]

  gentogo <- split(go_term_ont$go_id, go_term_ont$SYMBOL)
  gotogen <- split(go_term_ont$SYMBOL, go_term_ont$go_id)

  if (universe == TRUE) {
    x <- clusterProfiler::enricher(
      gene = select.genes,
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      universe = gene_universe,
      minGSSize = 15,
      maxGSSize = 500,
      qvalueCutoff = 0.2,
      TERM2GENE = go_term_ont[, c("go_id", "SYMBOL")],
      TERM2NAME = go_term_ont[, c("go_id", "definition")]
    )
    up_bp <- x@result
  } else {
    ego <- enrichGO(gene = select.genes,
                    keyType = "SYMBOL",
                    OrgDb = org.Hs.eg.db,
                    ont = ontology,
                    minGSSize = 15,
                    maxGSSize = 500,
                    pAdjustMethod = "BH",
                    pvalueCutoff = 0.05,
                    qvalueCutoff = 0.05,
                    readable = FALSE)
    up_bp <- ego@result
  }
} else {
  # GSEA ----
  pvalue <- as.numeric(mat$pvalue)
  names(pvalue) <- mat$ID
  statistic <- as.numeric(mat$logFC)
  names(statistic) <- mat$ID

  rindex0 <- rindexT <- rindex <- list()
  rindex0[[study]] <- pval2index(pval = pvalue, sign = statistic)
  rindex0[[2]] <- NULL
  rindexT[[2]] <- NULL

  get_mirna_targets <- function(mirna) {
    unique(subset(union, union$mature_mirna_id == mirna, select = target_symbol, drop = TRUE))
  }

  mirna_targets <- lapply(names(rindex0[[study]]), get_mirna_targets)
  names(mirna_targets) <- names(rindex0[[study]])

  # Transfer miRNA ranking to gene-level ranking ('sum' gives more terms, 'average' fewer)
  rindexT[[study]] <- transferIndex(index = rindex0[[study]],
                                    targets = mirna_targets,
                                    method = "average")

  rindex[[study]] <- indexTransform(index = rindexT[[study]],
                                    method = "normalize")

  genes <- unlist(names(rindex[[study]]))
  error.genes <- rindex[[study]][grep("^[a-zA-Z0-9.-]+$", genes)]
  diferencia <- setdiff(genes, names(error.genes))

  for (i in diferencia) {
    rindex[[study]] <- rindex[[study]][-(which(names(rindex[[study]]) == i))]
  }

  # Functional enrichment ----
  if (database == "biomart") {
    library(biomaRt)
    mart <- useMart(biomart = "ensembl", dataset = "hsapiens_gene_ensembl")

    go_terms <- getBM(attributes = c("ensembl_gene_id", "hgnc_symbol", "go_id", "name_1006", "namespace_1003"),
                      filter = "hgnc_symbol",
                      values = names(rindex[[study]]),
                      mart = mart)

    go_terms <- go_terms[!(go_terms$go_id == ""), ]

    # Fill missing namespace entries using GO.db
    missing_ns <- go_terms[which(go_terms$namespace_1003 == ""), 3]

    con <- GO.db::GO_dbconn()
    go_term <- tbl(con, "go_term")
    go_db_full <- as.data.frame(go_term)

    fixed_ns <- go_db_full[go_db_full$go_id %in% missing_ns, c(2, 3, 4)]
    fixed_ns$ontology <- gsub("MF", "molecular_function", fixed_ns$ontology)
    fixed_ns$ontology <- gsub("BP", "biological_process", fixed_ns$ontology)
    fixed_ns$ontology <- gsub("CC", "cellular_component", fixed_ns$ontology)
    colnames(fixed_ns) <- c("go_id", "name_1006", "namespace_1003")

    merged_ns <- merge(go_terms, fixed_ns, by = "go_id")
    merged_ns <- merged_ns[, -c(4, 5)]
    merged_ns <- merged_ns[, c(2, 3, 1, 4, 5)]
    colnames(merged_ns) <- colnames(go_terms)

    go_terms <- go_terms[-which(go_terms$namespace_1003 == ""), ]
    go_terms <- rbind(go_terms, merged_ns)

    go_bp <- go_terms[go_terms$namespace_1003 == "biological_process", ]
    go_bp <- go_bp[, c(1:4)]
    gentogo <- split(go_bp$go_id, go_bp$hgnc_symbol)
    gotogen <- split(go_bp$hgnc_symbol, go_bp$go_id)

    go_cc <- go_terms[go_terms$namespace_1003 == "cellular_component", ]
    go_cc <- go_cc[, c(1:4)]
    gentoset_cc <- split(go_cc$go_id, go_cc$hgnc_symbol)
    settogen_cc <- split(go_cc$hgnc_symbol, go_cc$go_id)

    go_mf <- go_terms[go_terms$namespace_1003 == "molecular_function", ]
    go_mf <- go_mf[, c(1:4)]
    gentoset_mf <- split(go_mf$go_id, go_mf$hgnc_symbol)
    settogen_mf <- split(go_mf$hgnc_symbol, go_mf$go_id)
  } else {
    # Fallback to org.Hs.eg.db
    go_genes <- AnnotationDbi::select(org.Hs.eg.db, keys = names(rindex[[study]]),
                                      columns = c("SYMBOL", "GO"),
                                      keytype = "SYMBOL")

    go_term <- merge(go_db, go_genes, by.x = "go_id", by.y = "GO")
    go_term_ont <- go_term[go_term$ontology == ontology, ]

    gentogo <- split(go_term_ont$go_id, go_term_ont$SYMBOL)
    gotogen <- split(go_term_ont$SYMBOL, go_term_ont$go_id)
  }

  # Reactome ----
  genes_entrez <- na.omit(AnnotationDbi::select(org.Hs.eg.db, keys = genes,
                                                columns = c("SYMBOL", "ENTREZID"),
                                                keytype = "SYMBOL"))

  reactome_db <- AnnotationDbi::select(reactome.db, keys = genes_entrez$ENTREZID,
                                       columns = c("ENTREZID", "PATHID"),
                                       keytype = "ENTREZID")

  reactome_db <- na.omit(merge(reactome_db, genes_entrez, by.x = "ENTREZID", by.y = "ENTREZID"))
  genetoreactome <- split(reactome_db$PATHID, reactome_db$SYMBOL)
  reactometogen <- split(reactome_db$SYMBOL, reactome_db$PATHID)

  # KEGG ----
  pathways.list <- keggList("pathway", "hsa")
  kegg_db <- data.frame(codigo = names(pathways.list),
                        summary = pathways.list)

  kegg_genes <- AnnotationDbi::select(org.Hs.eg.db, keys = genes,
                                      columns = c("SYMBOL", "PATH"),
                                      keytype = "SYMBOL")
  kegg_genes <- na.omit(kegg_genes)
  kegg_genes$PATH <- paste0("hsa", kegg_genes$PATH)

  kegg <- merge(kegg_db, kegg_genes, by.x = "codigo", by.y = "PATH")

  gentokegg <- split(kegg$codigo, kegg$SYMBOL)
  keggtogen <- split(kegg$SYMBOL, kegg$codigo)

  rm(kegg_genes, kegg_db)

  universe_list <- list(gotogen, reactometogen, keggtogen)
  list_of_datasets <- list()
  for (i in 1:length(universe_list)) {
    annot <- annotFilter(universe_list[[i]], rindex[[study]])
    res.uv <- uvGsa(rindex[[study]], annot, p.adjust.method = "fdr")
    if (i == 1) {
      res.uv$description <- getGOnames(res.uv, verbose = TRUE)
    }
    list_of_datasets[[i]] <- res.uv[order(res.uv$padj), ]
    resultados <- rownames(uvSignif(list_of_datasets[[i]]))
  }

  list_of_datasets[[1]]$description <- getGOnames(rownames(list_of_datasets[[1]]))
  names(list_of_datasets) <- c("GO", "REACTOME", "KEGG")

  gsea_go <- list_of_datasets[[1]]
  gsea_reactome <- list_of_datasets[[2]]
  gsea_kegg <- list_of_datasets[[3]]
}

saveRDS(list_of_datasets, file = file.path(results_dir, paste0(analysis, "_", study, "_", database, ".rds")))

# Post-hoc filtering and plots ----
x <- gsea_go[gsea_go$padj < 0.01 & gsea_go$lor > 0, ]
x <- gsea_go[gsea_go$padj < 0.05 & gsea_go$lor >= 0.5, ]
x <- gsea_go[gsea_go$padj < 0.01 & gsea_go$lor >= 1, ]

x <- gsea_reactome[gsea_reactome$padj < 0.01 & gsea_reactome$lor > 0, ]
x <- gsea_reactome[gsea_reactome$padj < 0.01 & gsea_reactome$lor >= 0.5, ]
x <- gsea_reactome[gsea_reactome$padj < 0.01 & gsea_reactome$lor >= 1, ]

x <- readRDS(file.path(project_dir, "GSEA_Ulcerated_biomart.rds"))$GO
lor <- 0.75
padj <- 0.05
up <- x[x$lor >= lor & x$padj < padj, ]
up$ID <- rownames(up)
writeLines(paste0(up$ID, "\t", up$padj))
down <- x[x$lor <= -lor & x$padj < padj, ]
dim(down)[1]

# Top terms for Cytoscape export
up <- up[order(up$lor, decreasing = TRUE), ]
top <- up[1:150, ]
up$top <- 0
for (termino in top$ID) {
  up[up$ID == termino, 7] <- 1
}
openxlsx::write.xlsx(up[, c(4, 5, 6, 7)], file = file.path(cyto_dir, "nuevo_top_100.xlsx"), rowNames = TRUE)

# Dotplots
nombre <- "PM"
x <- readRDS(file.path(project_dir, paste0("GSEA_", nombre, "_biomart.rds")))$GO
padj <- 0.05
lor <- 0.75

up <- x[x$lor >= lor & x$padj < padj, ]
up <- up[order(up$lor, decreasing = TRUE), ]
up$lor <- abs(up$lor)
p <- ggplot(up[1:30, ], aes(x = lor, y = fct_reorder(description, lor))) +
  geom_point(aes(size = lor, color = padj)) +
  theme_bw(base_size = 14) +
  scale_colour_gradient(low = "red") +
  ylab(NULL) +
  ggtitle(paste0("GO enrichment", " ", nombre))
ggsave(file.path(plots_dir, paste0(nombre, "_dotplot_UP.png")), width = 15, height = 10, bg = "white")
plot(p)
dev.off()

down <- x[x$lor <= -lor & x$padj < padj, ]
down <- down[order(down$lor, decreasing = FALSE), ]
down$lor <- abs(down$lor)
if (dim(down)[1] > 30) {
  down <- down[1:30, ]
}
p <- ggplot(down, aes(x = lor, y = fct_reorder(description, lor))) +
  geom_point(aes(size = lor, color = padj)) +
  theme_bw(base_size = 14) +
  scale_colour_gradient(low = "red") +
  ylab(NULL) +
  ggtitle(paste0("GO pathway enrichment", " ", nombre))
ggsave(file.path(plots_dir, paste0(nombre, "_dotplot_DOWN.png")), width = 15, height = 10, bg = "white")
plot(p)
dev.off()

# Venn diagram (PM vs BN and Ulcerated vs Non-Ulcerated)
library(ggvenn)
pm_bn <- read.table(file = file.path(project_dir, "Metaanalisis/Diagnostico/PM_nevus/MAresults/MA_Melanoma_Nevus/all.genes.tsv"), header = TRUE, sep = "\t")
pm_bn <- pm_bn[pm_bn$p.adjust.fdr < 0.05 & abs(pm_bn$logFC) >= 0.5, ]

pm_mm_bn <- read.table(file = file.path(project_dir, "Metaanalisis/Diagnostico/PM_MM_Nevus/MAresults/MA_PM_MM_Nevus/all.genes.tsv"), header = TRUE, sep = "\t")
pm_mm_bn <- pm_mm_bn[pm_mm_bn$p.adjust.fdr < 0.05 & abs(pm_mm_bn$logFC) >= 0.5, ]

ulc_nulc <- read.table(file = file.path(project_dir, "Metaanalisis/Ulceracion/MAresults/MA_Ulcerated/all.genes.tsv"), header = TRUE, sep = "\t")
ulc_nulc$ID <- rownames(ulc_nulc)
ulc_nulc <- ulc_nulc[ulc_nulc$p.adjust.fdr < 0.05 & abs(ulc_nulc$logFC) >= 0.5, ]

resultados_procesados <- list(`PM vs. BN` = pm_bn[, "ID"],
                              `Ulc vs. N Ulc` = ulc_nulc[, "ID"])

venn <- ggvenn(resultados_procesados, c("PM vs. BN", "Ulc vs. N Ulc"),
               show_percentage = FALSE,
               fill_color = c("green1", "orange1"),
               text_size = 4,
               set_name_size = 3)

ggsave(file.path(plots_dir, "venn_diagram.png"), width = 7, height = 2, bg = "white")
plot(venn)
dev.off()

mirna_compartidos <- intersect(resultados_procesados$`PM vs. BN`, resultados_procesados$`Ulc vs. N Ulc`)

# Volcano plot: PM vs BN
mat <- read.table(file = file.path(project_dir, "Metaanalisis/Diagnostico/PM_nevus/MAresults/MA_Melanoma_Nevus/all.genes.tsv"), header = TRUE, sep = "\t")

mat[, 12][mat[, 12] == 0] <- 12345
mat[, 12][mat[, 12] == 12345] <- min(mat[, 12]) * 0.1

mat$diffexpres <- "NO"
for (posicion in 1:length(mat$p.adjust.fdr)) {
  if (mat$p.adjust.fdr[posicion] < 0.05) {
    if (mat$logFC[posicion] > 0) {
      mat[posicion, 15] <- "UP"
    } else {
      mat[posicion, 15] <- "DOWN"
    }
  }
}

up <- mat[order(mat$logFC, decreasing = TRUE), ]
top_mirna_up <- up[up$p.adjust.fdr < 0.05, 1][1:7]
down <- mat[order(mat$logFC, decreasing = FALSE), ]
top_mirna_down <- down[down$p.adjust.fdr < 0.05, 1][1:7]
top_mirna <- c(top_mirna_up, top_mirna_down)

keyvals.colour <- ifelse(
  mat$logFC < -0.5 & mat$p.adjust.fdr < 0.05, "red",
  ifelse(mat$logFC > 0.5 & mat$p.adjust.fdr < 0.05, "blue",
         "grey")
)
keyvals.colour[is.na(keyvals.colour)] <- "grey"
names(keyvals.colour)[keyvals.colour == "blue"] <- "Upregulated"
names(keyvals.colour)[keyvals.colour == "grey"] <- "NS"
names(keyvals.colour)[keyvals.colour == "red"] <- "Downregulated"

mirna_compartidos <- intersect(resultados_procesados$`PM vs. BN`, resultados_procesados$`Ulc vs. N Ulc`)

keyvals.shape <- ifelse(mat$ID %in% mirna_compartidos, 17, 16)
keyvals.shape[is.na(keyvals.shape)] <- 16
names(keyvals.shape)[keyvals.shape == 16] <- "Not shared miRNA"
names(keyvals.shape)[keyvals.shape == 17] <- "Shared miRNA"

x <- EnhancedVolcano::EnhancedVolcano(
  toptable = mat,
  lab = mat$ID,
  subtitle = "",
  x = "logFC",
  y = "p.adjust.fdr",
  title = "Primary melanoma vs. Benign nevi",
  colCustom = keyvals.colour,
  shapeCustom = keyvals.shape,
  pointSize = ifelse(mat$ID %in% mirna_compartidos, 5, 2),
  pCutoff = 0.05,
  FCcutoff = 0.5,
  selectLab = top_mirna,
  legendLabSize = 10,
  legendIconSize = 3.0,
  legendPosition = "NA",
  drawConnectors = TRUE,
  boxedLabels = FALSE
)

x <- x +
  ggplot2::coord_cartesian(xlim = c(-4, 4), ylim = c(0, 5)) +
  ggplot2::scale_x_continuous(breaks = seq(-4, 4, 1))

ggsave(file.path(plots_dir, "Volcano_PM_BN.png"), width = 15, height = 10, bg = "white")
plot(x)
dev.off()

# Volcano plot: Ulcerated vs Non-Ulcerated
mat <- read.table(file = file.path(project_dir, "Metaanalisis/Ulceracion/MAresults/MA_Ulcerated/all.genes.tsv"), header = TRUE, sep = "\t")
mat$ID <- rownames(mat)

mat[, 11][mat[, 11] == 0] <- 12345
mat[, 11][mat[, 11] == 12345] <- min(mat[, 11]) * 0.1

mat$diffexpres <- "NO"
for (posicion in 1:length(mat$p.adjust.fdr)) {
  if (mat$p.adjust.fdr[posicion] < 0.05) {
    if (mat$logFC[posicion] > 0) {
      mat[posicion, 15] <- "UP"
    } else {
      mat[posicion, 15] <- "DOWN"
    }
  }
}

up <- mat[order(mat$logFC, decreasing = TRUE), ]
top_mirna_up <- up[up$p.adjust.fdr < 0.05, "ID"][1:7]
down <- mat[order(mat$logFC, decreasing = FALSE), ]
top_mirna_down <- down[down$p.adjust.fdr < 0.05, "ID"][1:7]
top_mirna <- c(top_mirna_up, top_mirna_down)

keyvals.colour <- ifelse(
  mat$logFC < -0.5 & mat$p.adjust.fdr < 0.05, "red",
  ifelse(mat$logFC > 0.5 & mat$p.adjust.fdr < 0.05, "blue",
         "grey")
)
keyvals.colour[is.na(keyvals.colour)] <- "grey"
names(keyvals.colour)[keyvals.colour == "blue"] <- "Upregulated"
names(keyvals.colour)[keyvals.colour == "grey"] <- "NS"
names(keyvals.colour)[keyvals.colour == "red"] <- "Downregulated"

mirna_compartidos <- intersect(resultados_procesados$`PM vs. BN`, resultados_procesados$`Ulc vs. N Ulc`)

keyvals.shape <- ifelse(mat$ID %in% mirna_compartidos, 17, 16)
keyvals.shape[is.na(keyvals.shape)] <- 16
names(keyvals.shape)[keyvals.shape == 16] <- "Not shared miRNA"
names(keyvals.shape)[keyvals.shape == 17] <- "Shared miRNA"

y <- EnhancedVolcano::EnhancedVolcano(
  toptable = mat,
  subtitle = "",
  lab = mat$ID,
  x = "logFC",
  y = "p.adjust.fdr",
  title = "Ulcerated vs. Non ulcerated",
  selectLab = top_mirna,
  colCustom = keyvals.colour,
  shapeCustom = keyvals.shape,
  pointSize = ifelse(mat$ID %in% mirna_compartidos, 5, 2),
  pCutoff = 0.05,
  FCcutoff = 0.5,
  legendPosition = "NA",
  legendLabSize = 10,
  legendIconSize = 3.0,
  drawConnectors = TRUE,
  boxedLabels = FALSE
)

y <- y +
  ggplot2::coord_cartesian(xlim = c(-3, 3), ylim = c(0, 5)) +
  ggplot2::scale_x_continuous(breaks = seq(-3, 3, 1))

ggsave(file.path(plots_dir, "Volcano_Ulc_Nulc.png"), width = 15, height = 10, bg = "white")
plot(y)
dev.off()

# Extension 1: top targeted genes per contrast ----
# sig.mirna <- read.table(file = file.path(project_dir, "Metaanalisis/Diagnostico/PM_nevus/MAresults/MA_Melanoma_Nevus/sig.genes.tsv"), header = TRUE, sep = "\t")
sig.mirna <- read.table(file = file.path(project_dir, "Metaanalisis/Ulceracion/MAresults/MA_Ulcerated/sig.genes.tsv"), header = TRUE, sep = "\t")
sig.mirna$ID <- rownames(sig.mirna)

target.up <- sig.mirna[sig.mirna$logFC > 0.5, ]
print(paste0("Number of participating miRNAs: ", length(target.up$ID)))
target.up <- unlist(mirna_targets[names(mirna_targets) %in% target.up$ID])
x <- as.data.frame(table(target.up))
y <- x[order(x$Freq, decreasing = TRUE), ]
write.table(y, file = file.path(results_dir, paste0(study, "_UP_top_targets.txt")), sep = "\t", col.names = FALSE, quote = FALSE, row.names = FALSE)

target.down <- sig.mirna[sig.mirna$logFC < 0, ]
print(paste0("Number of participating miRNAs: ", length(target.down$ID)))
target.down <- unlist(mirna_targets[names(mirna_targets) %in% target.down$ID])
a <- as.data.frame(table(target.down))
b <- a[order(a$Freq, decreasing = TRUE), ]
write.table(b, file = file.path(results_dir, paste0(study, "_DOWN_top_targets.txt")), sep = "\t", col.names = FALSE, quote = FALSE, row.names = FALSE)

intersect(y[y$Freq > 2, 1], b[b$Freq > 2, 1])
writeLines(as.character(y[y$Freq > 2, 1]))

# Extension 2: gene -> miRNAs and miRNA -> genes mapping ----
study <- "PM"
direction <- "up"

if (study == "PM") {
  mat_sig <- read.table(file = file.path(project_dir, "Metaanalisis/Diagnostico/PM_nevus/MAresults/MA_Melanoma_Nevus/sig.genes.tsv"), header = TRUE, sep = "\t")
  mat_sig <- mat_sig[abs(mat_sig$logFC) >= 0.5, ]
  mirna <- if (direction == "up") mat_sig[mat_sig$logFC >= 0.5, "ID"] else mat_sig[mat_sig$logFC <= -0.5, "ID"]

  a <- tarbase_database[, c(3, 4, 11)]
  colnames(a) <- c("mature_mirna_id", "target_symbol", "combi")
  b <- mirtarbase_database[, c(2, 4, 10)]
  colnames(b) <- c("mature_mirna_id", "target_symbol", "combi")
  union <- rbind(a, b)
  union <- union[!union$target_symbol == "", ]
  union <- union[union$mature_mirna_id %in% mirna, ]
  mirna.union <- unique(union$combi)
} else if (study == "PM_MM") {
  mat_sig <- read.table(file = file.path(project_dir, "Metaanalisis/Diagnostico/PM_MM_Nevus/MAresults/MA_PM_MM_Nevus/sig.genes.tsv"), header = TRUE, sep = "\t")
} else if (study == "Ulcerated") {
  mat_sig <- read.table(file = file.path(project_dir, "Metaanalisis/Ulceracion/MAresults/MA_Ulcerated/sig.genes.tsv"), header = TRUE, sep = "\t")
  mat_sig$ID <- rownames(mat_sig)
  mat_sig <- mat_sig[abs(mat_sig$logFC) >= 0.5, ]
  mirna <- if (direction == "up") mat_sig[mat_sig$logFC >= 0.5, "ID"] else mat_sig[mat_sig$logFC <= -0.5, "ID"]

  a <- tarbase_database[, c(3, 4, 11)]
  colnames(a) <- c("mature_mirna_id", "target_symbol", "combi")
  b <- mirtarbase_database[, c(2, 4, 10)]
  colnames(b) <- c("mature_mirna_id", "target_symbol", "combi")
  union <- rbind(a, b)
  union <- union[!union$target_symbol == "", ]
  union <- union[union$mature_mirna_id %in% mirna, ]
  mirna.union <- unique(union$combi)
}

mirna_targe <- distinct(union[, c(1, 2)])
gen_to_mirna <- split(mirna_targe$mature_mirna_id, mirna_targe$target_symbol)

x <- c("IL6ST", "MAT2A", "CASZ1", "POU2F1", "DYRK3", "ENPP1", "BZW1")
gen_to_mirna_filter <- gen_to_mirna[names(gen_to_mirna) %in% x]
writeLines(as.character(gen_to_mirna_filter))
writeLines(as.character(names(gen_to_mirna_filter)))
writeLines(unique(unlist(gen_to_mirna_filter)))

# Extension 3: Open Targets and JensenLab melanoma overlap ----
PM_up <- read.table(file = file.path(results_dir, "PM_UP_top_targets.txt"))
PM_down <- read.table(file = file.path(results_dir, "PM_DOWN_top_targets.txt"))
Ulcerated_up <- read.table(file = file.path(results_dir, "Ulcerated_UP_top_targets.txt"))
Ulcerated_down <- read.table(file = file.path(results_dir, "Ulcerated_DOWN_top_targets.txt"))

# genes_interes <- PM_up[PM_up$V2 > 1, ][, 1]
genes_interes <- c("NFE2L2", "TP53INP1", "ULK1", "TGFBR2", "SMAD3", "RAC1", "ZEB1", "SIRT1", "HIF1A", "SOCS1", "CLDN1", "PTEN", "ABL2", "MCL1", "SRI", "TMEM87A", "IL6ST", "ITGAV", "PLAT", "KIT", "TPT1-AS1", "CASP2", "CANX", "CDK6", "FAM217B", "AFF4", "BCL10", "BZW1", "CASZ1", "CCND1", "CEP120", "DYRK3", "ELFN1", "ENPP1", "FKTN", "FOXK1", "FUT10", "HIF1AN", "IGSF8", "KLHL15", "LCLAT1", "LDLR", "MAT2A", "NACC1", "POU2F1", "PRRG4", "PTBP1", "PVR", "RBM12", "RCC2", "REPIN1", "SAR1A", "SBNO1", "SDAD1")

jensenlab <- vroom::vroom(file.path(project_dir, "jensen_human_disease_textmining_full.tsv"), col_names = FALSE)
colnames(jensenlab) <- c("gene_identifier", "gene_name", "disease_identifier", "disease_name", "z-score", "confidence_score", "URL")

y <- grepl("Skin melanoma", jensenlab$disease_name)
z <- jensenlab[y, ]

ot <- vroom::vroom(file.path(project_dir, "open_target_melanoma.tsv"))

jensenlab_interes <- z[z$gene_name %in% genes_interes, ]
jensenlab_interes <- jensenlab_interes[order(jensenlab_interes$`z-score`, decreasing = TRUE), ]
ot_interes <- ot[ot$symbol %in% genes_interes, ]
ot_interes <- ot_interes[order(ot_interes$globalScore, decreasing = TRUE), ]
writeLines(intersect(jensenlab_interes$gene_name, ot_interes$symbol))

# Extension 4: miR2Disease and HMDD lookup ----
pm <- read.table(file = file.path(project_dir, "Metaanalisis/Diagnostico/PM_nevus/MAresults/MA_Melanoma_Nevus/sig.genes.tsv"), header = TRUE, sep = "\t")
ulcerated <- read.table(file = file.path(project_dir, "Metaanalisis/Ulceracion/MAresults/MA_Ulcerated/sig.genes.tsv"), header = TRUE, sep = "\t")
ulcerated$ID <- rownames(ulcerated)

pm_up <- pm[pm$logFC >= 0.5, ]
pm_down <- pm[pm$logFC <= -0.5, ]
ulcerated_up <- ulcerated[ulcerated$logFC >= 0.5, ]
ulcerated_down <- ulcerated[ulcerated$logFC <= -0.5, ]

g2d <- vroom::vroom(file.path(project_dir, "mir2disease_database.txt"), col_names = FALSE)
hmdd <- read_excel(file.path(project_dir, "hmdd_database.xlsx"))

g2d_filter <- g2d[grepl("melanoma", g2d$X2), ]
hmdd_filter <- hmdd[grepl("(?i)melanoma", hmdd$disease), ]
hmdd_filter$miRNA <- gsub("mir", "miR", hmdd_filter$miRNA)

x <- g2d_filter[g2d_filter$X1 %in% ulcerated_down$ID, ]
y <- hmdd_filter[hmdd_filter$miRNA %in% ulcerated_down$ID, ]

pm <- read.table(file = file.path(project_dir, "Metaanalisis/Diagnostico/PM_nevus/MAresults/MA_Melanoma_Nevus/sig.genes.tsv"), header = TRUE, sep = "\t")
pm <- pm[order(pm$logFC, decreasing = TRUE), ]
pm <- pm[abs(pm$logFC) >= 0.5, ]
pm[, 12][pm[, 12] == 0] <- 12345
pm[, 12][pm[, 12] == 12345] <- min(pm[, 12]) * 0.1
writeLines(paste0(pm$ID, " ", pm$logFC, " ", format(pm$p.adjust.fdr, scientific = FALSE)))

ulcerated <- read.table(file = file.path(project_dir, "Metaanalisis/Ulceracion/MAresults/MA_Ulcerated/sig.genes.tsv"), header = TRUE, sep = "\t")
ulcerated$ID <- rownames(ulcerated)
ulcerated <- ulcerated[order(ulcerated$logFC, decreasing = TRUE), ]
ulcerated <- ulcerated[abs(ulcerated$logFC) >= 0.5, ]
ulcerated[, "p.adjust.fdr"][ulcerated[, "p.adjust.fdr"] == 0] <- 12345
ulcerated[, "p.adjust.fdr"][ulcerated[, "p.adjust.fdr"] == 12345] <- min(ulcerated[, "p.adjust.fdr"]) * 0.1
writeLines(paste0(ulcerated$ID, " ", ulcerated$logFC, " ", format(ulcerated$p.adjust.fdr, scientific = FALSE)))