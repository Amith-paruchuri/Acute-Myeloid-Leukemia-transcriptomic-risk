source("R/00_config.R")

library(data.table)
library(dplyr)
library(tibble)
library(limma)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)

expr_raw <- fread("data/expression.csv") |> as.data.frame()
expr <- expr_raw |>
  distinct(gene, .keep_all = TRUE) |>
  column_to_rownames("gene") |>
  as.matrix()
mode(expr) <- "numeric"

clin        <- fread("results/analysis_clinical_with_risk.csv") |> as.data.frame()
matched_ids <- intersect(colnames(expr), clin$patient_id)
clin        <- clin[match(matched_ids, clin$patient_id), ]
expr        <- expr[, matched_ids, drop = FALSE]

# ── Differential expression: High vs Low risk ─────────────────────────────────
design <- model.matrix(~ 0 + factor(clin$risk_group, levels = c("Low", "High")))
colnames(design) <- c("Low", "High")

fit              <- lmFit(expr, design)
contrast_matrix  <- makeContrasts(High_vs_Low = High - Low, levels = design)
fit              <- contrasts.fit(fit, contrast_matrix)
fit              <- eBayes(fit)

deg <- topTable(fit, number = Inf, adjust.method = "BH") |>
  rownames_to_column("gene")

fwrite(deg, "results/deg_high_vs_low.csv")
cat("Total DEGs (FDR<0.05, |logFC|>=1):", sum(deg$adj.P.Val < 0.05 & abs(deg$logFC) >= 1), "\n")

# ── GOBP enrichment ───────────────────────────────────────────────────────────
significant_deg <- deg |> filter(adj.P.Val < 0.05, abs(logFC) >= 1)

gene_conversion <- bitr(
  significant_deg$gene,
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb    = org.Hs.eg.db
)

gobp <- enrichGO(
  gene          = unique(gene_conversion$ENTREZID),
  OrgDb         = org.Hs.eg.db,
  ont           = "BP",
  pAdjustMethod = "BH",
  readable      = TRUE
)

fwrite(as.data.frame(gobp), "results/gobp_enrichment_high_vs_low.csv")

# ── GOBP dot plot ─────────────────────────────────────────────────────────────
top_terms <- as.data.frame(gobp) |>
  arrange(p.adjust) |>
  slice_head(n = 10) |>
  mutate(Description = factor(Description, levels = rev(Description)))

p_gobp <- ggplot(top_terms, aes(x = GeneRatio, y = Description, size = Count, color = p.adjust)) +
  geom_point() +
  scale_color_gradient(low = "#D7301F", high = "#2C7FB8", name = "p.adjust",
                       labels = scales::label_scientific()) +
  scale_size(range = c(4, 10), name = "Count") +
  labs(
    title = "GO Biological Processes Enriched in High-Risk AML",
    x     = "GeneRatio",
    y     = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 13))

ggsave("results/gobp_dotplot.png", p_gobp, width = 8, height = 6, dpi = 300)
cat("GOBP dot plot saved.\n")
