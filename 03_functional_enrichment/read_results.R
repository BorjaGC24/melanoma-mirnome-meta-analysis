# Inspect and plot functional enrichment results

library(ggplot2)
library(forcats)

project_dir <- "."
results_dir <- file.path(project_dir, "resultados")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

# Primary melanoma results
cohort <- "PM"
input <- readRDS(file.path(results_dir, paste0("GSEA_", cohort, "_biomart.rds")))$GO
x <- input[input$padj < 0.05 & input$lor >= 0.5, ]

# res.primario = openxlsx::read.xlsx("resultados/resultados_PM_nevus.xlsx", sheet = 1)
# rownames(res.primario) = res.primario[,1]
# res.primario = res.primario[,-1]
# res.primario.up = res.primario[res.primario$padj < 0.05 & res.primario$lor >= 0.5,]

padj <- 0.05
lor <- 0.75

# Upregulated terms
up <- x[x$lor >= lor & x$padj < padj, ]
up <- up[order(up$lor, decreasing = TRUE), ]
up$lor <- abs(up$lor)
if ("lor" %in% colnames(up)) {
  colnames(up)[colnames(up) == "lor"] <- "NES"
}

# Shorten a long description found in ulcerated/enriched terms while keeping meaning
up$description[up$description == "positive regulation of nuclear-transcribed mRNA catabolic process, deadenylation-dependent decay"] <- "positive regulation of mRNA catabolism via deadenylation-dependent decay"

p <- ggplot(up[1:15, ], aes(x = NES, y = fct_reorder(description, NES))) +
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
  ggtitle(paste0("GO enrichment ", cohort))

# ggsave(file.path(results_dir, paste0(cohort, "_dotplot_UP_NUEVO.png")), width = 18, height = 10, bg = "white")

svg(file.path(results_dir, paste0(cohort, "_dotplot_UP_NUEVO_size.svg")), width = 18, height = 10)
plot(p)
dev.off()

p + theme(
  text = element_text(size = 10),
  axis.text.y = element_text(color = "grey20", size = 10)
)