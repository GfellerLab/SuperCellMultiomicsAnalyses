library(Seurat)
library(SuperCell)
library(stringr)
library(ggplot2)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)
output_path <- if (length(args) >= 1) args[1] else "~/Documents/UNIL/supercellV2/revisions/SuperCellMultiomicsAnalyses"
if (!endsWith(output_path, "/")) output_path <- paste0(output_path, "/")

simplify <- TRUE
file_tag <- "_simplified"

pbmc.cite.sc <- readRDS(paste0(output_path, "output/pbmcCiteSeqAtlas/P1_0/singlecells_analysis/seuratWNN.rds"))
pbmc.cite.sc$celltype <- as.vector(pbmc.cite.sc$celltype.l1.5)
Idents(pbmc.cite.sc) <- "celltype"
DefaultAssay(pbmc.cite.sc) <- "RNA"
pbmc.cite.sc <- NormalizeData(pbmc.cite.sc)
DefaultAssay(pbmc.cite.sc) <- "ADT"
pbmc.cite.sc <- NormalizeData(pbmc.cite.sc, normalization.method = "CLR", margin = 2)
pbmc.cite.sc$size <- 1

# Fixed gene list (genes with a cell-type group assignment) -----------------------------
# Built by buildCiteSeqGeneGroupMapCL.R -- restricts both real and null correlations to
# the exact same gene subset used by the within-cell-type permutation null, so real vs
# null is always an apples-to-apples comparison (same convention as the GA/motif scripts).

features.protein.pbmc <- readRDS(paste0(output_path, "output/pbmcCiteSeqAtlas/P1_0/singlecells_analysis/celltype_markers_protein_genes.rds"))
cat("n genes with a cell-type group assignment:", length(features.protein.pbmc), "\n")

genes.to.prot <- read.csv(paste0(output_path, "input/pbmcCiteSeqAtlas/gene_protein.csv"), header = TRUE)
genes.to.prot <- genes.to.prot[genes.to.prot$gene.name %in% features.protein.pbmc, ]
cat("n gene-protein pairs after filtering to that gene list:", nrow(genes.to.prot), "\n")

w.cor.pearson <- FeatureFeaturePlot.SuperCell(seurat.obj = pbmc.cite.sc,
                                               feature.x = genes.to.prot$gene.name,
                                               feature.y = genes.to.prot$X.protein,
                                               assays = c("RNA", "ADT"),
                                               is.normalized = TRUE,
                                               plot = FALSE)
w.cor.pearson$input <- "Single-cells"
w.cor.pearson$gamma <- 1

# Single-cell within-cell-type permutation (gamma = 1).
permFile.sc.wct <- paste0(output_path, "output/pbmcCiteSeqAtlas/P1_0/singlecells_analysis/permutation_null_protein_fixedMarkers_withinCelltype.rds")
if (file.exists(permFile.sc.wct)) {
  permRes.sc.wct <- readRDS(permFile.sc.wct)
  nullTable.sc.wct <- permRes.sc.wct$null[, c("feature1", "feature2", "w.cor", "w.pval", "w.qval")]
  nullTable.sc.wct$input <- "Permutation null, within cell type (single-cell)"
  nullTable.sc.wct$gamma <- 1
  w.cor.pearson <- rbind(w.cor.pearson, nullTable.sc.wct)
} else {
  cat("No single-cell within-cell-type permutation null found at", permFile.sc.wct, "-- skipping\n")
}

# Gamma loop: real methods + permutation -------------------------------------------------

corTableAll <- w.cor.pearson

for (g in c("10", "20", "50", "75", "100", "200")) {
  print(g)
  for (i in c("SuperCellMulti", "randomMetacellsByCelltype")) {
    file <- paste0(output_path, "output/pbmcCiteSeqAtlas/P1_0/", i, "/g", g, "/corrTablePearson.csv")
    if (file.exists(file)) {
      corTable <- read.csv(file, row.names = 1)
      label <- if (i == "SuperCellMulti") "Metacells" else "Pseudocell"
      corTable$input <- label
      corTable$gamma <- g
      corTable$gene <- str_split_fixed(corTable$feature1, pattern = "_", n = 2)[, 2]
      corTable <- corTable[corTable$gene %in% features.protein.pbmc, ]
      corTableAll <- rbind(corTableAll[, intersect(colnames(corTableAll), colnames(corTable))],
                            corTable[, intersect(colnames(corTableAll), colnames(corTable))])
    } else {
      cat("No corrTablePearson.csv found at", file, "-- skipping\n")
    }
  }

  # Pseudocell's own within-cell-type permutation null.
  permFile.rgct.wct <- paste0(output_path, "output/pbmcCiteSeqAtlas/P1_0/randomMetacellsByCelltype/g", g, "/permutation_null_protein_fixedMarkers_withinCelltype.rds")
  if (file.exists(permFile.rgct.wct)) {
    permRes.rgct.wct <- readRDS(permFile.rgct.wct)
    nullTable.rgct.wct <- permRes.rgct.wct$null[, c("feature1", "feature2", "w.cor", "w.pval", "w.qval")]
    nullTable.rgct.wct$input <- "Pseudocell (permutations)"
    nullTable.rgct.wct$gamma <- g
    corTableAll <- rbind(corTableAll[, intersect(colnames(corTableAll), colnames(nullTable.rgct.wct))],
                          nullTable.rgct.wct[, intersect(colnames(corTableAll), colnames(nullTable.rgct.wct))])
  } else {
    cat("No randomMetacellsByCelltype within-cell-type permutation null found at", permFile.rgct.wct, "for g =", g, "-- skipping\n")
  }
}

corTableAll$gamma <- factor(corTableAll$gamma, level = c("1", "10", "20", "50", "75", "100", "200"))

method_levels <- c("Single-cells", "Pseudocell (permutations)", "Pseudocell", "Metacells")

corTableAll <- corTableAll[corTableAll$input %in% method_levels, ]
corTableAll$method <- factor(corTableAll$input, level = method_levels)

table(corTableAll$input, corTableAll$gamma)

# Correlation plot -------------------------------------------------------------------------------
color.methods <- c(
  "Single-cells" = "#e7298a",
  "Metacells" = "#0072B2",
  "Pseudocell" = "#66a61e",
  "Pseudocell (permutations)" = colorRampPalette(c("#66a61e", "grey95"))(3)[2]
)

corTableAll$w.cor[is.na(corTableAll$w.cor)] <- 0

# Statistical tests --------------------------------------------------------

run_comparisons <- function(df, comparisons) {
  rows <- list()
  for (cmp in comparisons) {
    for (g in levels(df$gamma)) {
      ref_vals <- df$w.cor[df$gamma == g & df$input == cmp$ref]
      method_vals <- df$w.cor[df$gamma == g & df$input == cmp$method]
      if (length(ref_vals) < 2 || length(method_vals) < 2) next
      wt <- wilcox.test(method_vals, ref_vals, alternative = cmp$alternative)
      rows[[paste(g, cmp$method, cmp$ref)]] <- data.frame(
        gamma = g, method = cmp$method, ref = cmp$ref, alternative = cmp$alternative,
        n_method = length(method_vals), n_ref = length(ref_vals),
        median_method = median(method_vals), median_ref = median(ref_vals),
        p_value = wt$p.value
      )
    }
  }
  out <- dplyr::bind_rows(rows)
  out$p_adj <- p.adjust(out$p_value, method = "BH")
  out$signif <- cut(out$p_adj, breaks = c(-Inf, 0.001, 0.01, 0.05, Inf), labels = c("***", "**", "*", "ns"))
  out
}

comparisons <- list(
  list(method = "Pseudocell", ref = "Pseudocell (permutations)", alternative = "greater"),
  list(method = "Metacells", ref = "Pseudocell", alternative = "two.sided"),
  list(method = "Metacells", ref = "Pseudocell (permutations)", alternative = "greater")
)

stat_table <- run_comparisons(corTableAll, comparisons)
print(stat_table)
dir.create(paste0(output_path, "output/tables/"), recursive = TRUE, showWarnings = FALSE)
write.csv(stat_table, paste0(output_path, "output/tables/protein_RNA_permutation_wilcoxon_comparisons_pbmcciteatlas", file_tag, ".csv"), row.names = FALSE)

boxplot.corr.pbmc.cite <- ggplot(corTableAll, aes(x = gamma, y = w.cor, fill = method)) +
  theme_bw() + geom_boxplot(position = position_dodge2(preserve = "single")) +
  ylab("Weighted pearson r") + xlab(paste0("Graining level (γ)")) +
  scale_fill_manual(values = color.methods) + theme(legend.position = "bottom") +
  guides(fill = guide_legend(ncol = 2)) + theme(legend.title = element_blank()) +
  ggtitle("RNA-Protein correlations (PBMC CITE-seq Atlas, P1_0)") +
  theme(axis.text = element_text(size = 14), axis.title = element_text(size = 16),
        plot.title = element_text(size = 18), legend.text = element_text(size = 14))

plot_output_path <- paste0(output_path, "pdf_files/revisions/rna_protein_cor_pbmcciteatlas/")
dir.create(plot_output_path, recursive = TRUE, showWarnings = FALSE)
pdf(paste0(plot_output_path, "boxplots_pbmcciteatlas", file_tag, ".pdf"), h = 6, w = 12)
boxplot.corr.pbmc.cite
dev.off()

# --- Same plot, with significance stars -------------------------------------------------
box_positions <- ggplot_build(boxplot.corr.pbmc.cite)$data[[1]]
group_map <- corTableAll %>%
  distinct(gamma, method) %>%
  arrange(gamma, method) %>%
  mutate(group = row_number(), gamma = as.character(gamma), method = as.character(method))
box_x <- box_positions %>%
  select(group, x) %>%
  left_join(group_map, by = "group")

group_max_dodge <- corTableAll %>%
  group_by(gamma, method) %>%
  summarise(y_max = max(w.cor, na.rm = TRUE), .groups = "drop") %>%
  mutate(gamma = as.character(gamma), method = as.character(method))

box_lookup <- box_x %>% left_join(group_max_dodge, by = c("gamma", "method"))

sig_labels_dodge <- stat_table %>%
  left_join(box_lookup %>% select(gamma, method, x_method = x, y_max_method = y_max), by = c("gamma", "method")) %>%
  left_join(box_lookup %>% select(gamma, ref = method, x_ref = x, y_max_ref = y_max), by = c("gamma", "ref")) %>%
  mutate(y_bracket_base = pmax(y_max_method, y_max_ref, na.rm = TRUE)) %>%
  group_by(gamma, method) %>%
  mutate(stack = row_number()) %>%
  ungroup() %>%
  mutate(y_bracket = y_bracket_base + 0.1 + (stack - 1) * 0.15)

boxplot.corr.pbmc.cite.stars <- boxplot.corr.pbmc.cite +
  geom_segment(data = sig_labels_dodge, aes(x = x_method, xend = x_ref, y = y_bracket, yend = y_bracket),
               inherit.aes = FALSE) +
  geom_text(data = sig_labels_dodge, aes(x = (x_method + x_ref) / 2, y = y_bracket + 0.08, label = signif),
            inherit.aes = FALSE, size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))

pdf(paste0(plot_output_path, "boxplots_stats_pbmcciteatlas", file_tag, ".pdf"), h = 6, w = 12)
boxplot.corr.pbmc.cite.stars
dev.off()

save(corTableAll, boxplot.corr.pbmc.cite, boxplot.corr.pbmc.cite.stars,
     file = paste0(plot_output_path, "correlation_plot_data_pbmcciteatlas.rdata"))
