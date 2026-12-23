library(stringr)
library(ggplot2)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)
output_path <- if (length(args) >= 1) args[1] else "~/Documents/UNIL/supercellV2/revisions/SuperCellMultiomicsAnalyses"
if (!endsWith(output_path, "/")) output_path <- paste0(output_path, "/")

simplify <- TRUE
file_tag <- "_simplified"

# Cell-type marker feature set ------------

features.ga.rna.hspc <- readRDS(paste0(output_path, "output/hspcMultiomePersad/singlecells_analysis/celltype_markers_ga_rna.rds"))
gene.celltype.map <- readRDS(paste0(output_path, "output/hspcMultiomePersad/singlecells_analysis/celltype_markers_ga_rna_groups.rds"))
cat("n cell-type marker genes with GA_Signac coverage:", length(features.ga.rna.hspc), "\n")
table(gene.celltype.map)

# Load the single cell correlation values ---------------------------------
# No permutations.
w.cor.pearson <- readRDS(paste0(output_path, "output/hspcMultiomePersad/singlecells_analysis/CorrTables.rds"))
w.cor.pearson <- w.cor.pearson$SignacGA.RNA
w.cor.pearson$input <- "Single-cells"
w.cor.pearson$gamma <- 1
w.cor.pearson$gene <- str_split_fixed(w.cor.pearson$feature1, pattern = "_", n = 2)[, 2]
w.cor.pearson <- w.cor.pearson[w.cor.pearson$gene %in% features.ga.rna.hspc, ]

# Single-cell within-cell-type permutation (gamma = 1)
permFile.sc.wct <- paste0(output_path, "output/hspcMultiomePersad/singlecells_analysis/permutation_null_GA_fixedMarkers_withinCelltype.rds")
if (file.exists(permFile.sc.wct)) {
  permRes.sc.wct <- readRDS(permFile.sc.wct)
  nullTable.sc.wct <- permRes.sc.wct$null[, c("feature1", "feature2", "w.cor", "w.pval", "w.qval")]
  nullTable.sc.wct$input <- "Permutation null, within cell type (single-cell)"
  nullTable.sc.wct$gamma <- 1
  nullTable.sc.wct$gene <- str_split_fixed(nullTable.sc.wct$feature1, pattern = "_", n = 2)[, 2]
  nullTable.sc.wct <- nullTable.sc.wct[nullTable.sc.wct$gene %in% features.ga.rna.hspc, ]
  w.cor.pearson <- rbind(w.cor.pearson, nullTable.sc.wct)
} else {
  cat("No single-cell within-cell-type permutation null found at", permFile.sc.wct, "-- skipping\n")
}

# Gamma loop: real methods + permutation -------------------------------------------------

corTableAll <- w.cor.pearson

for (g in c("10", "20", "50", "75", "100", "200")) {
  print(g)
  for (i in c("SuperCellMulti", "randomMetacellsByCelltype")) {
    file <- paste0(output_path, "output/hspcMultiomePersad/", i, "/g", g, "/CorrTables.rds")
    if (file.exists(file)) {
      corTable <- readRDS(file)$SignacGA.RNA
      label <- if (i == "SuperCellMulti") "Metacells" else "Pseudocell"
      corTable$input <- label
      corTable$gamma <- g
      corTable$gene <- str_split_fixed(corTable$feature1, pattern = "_", n = 2)[, 2]
      corTable <- corTable[corTable$gene %in% features.ga.rna.hspc, ]
      corTableAll <- rbind(corTableAll, corTable)
    } else {
      cat("No CorrTables.rds found at", file, "-- skipping\n")
    }
  }

  # Pseudocell's within-cell-type permutation.
  permFile.rgct.wct <- paste0(output_path, "output/hspcMultiomePersad/randomMetacellsByCelltype/g", g, "/permutation_null_GA_fixedMarkers_withinCelltype.rds")
  if (file.exists(permFile.rgct.wct)) {
    permRes.rgct.wct <- readRDS(permFile.rgct.wct)
    nullTable.rgct.wct <- permRes.rgct.wct$null[, c("feature1", "feature2", "w.cor", "w.pval", "w.qval")]
    nullTable.rgct.wct$input <- "Pseudocell (permutations)"
    nullTable.rgct.wct$gamma <- g
    nullTable.rgct.wct$gene <- str_split_fixed(nullTable.rgct.wct$feature1, pattern = "_", n = 2)[, 2]
    nullTable.rgct.wct <- nullTable.rgct.wct[nullTable.rgct.wct$gene %in% features.ga.rna.hspc, ]
    corTableAll <- rbind(corTableAll, nullTable.rgct.wct)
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
write.csv(stat_table, paste0(output_path, "output/tables/GA_RNA_permutation_wilcoxon_comparisons_hspc", file_tag, ".csv"), row.names = FALSE)

boxplot.corr.hspc <- ggplot(corTableAll, aes(x = gamma, y = w.cor, fill = method)) +
  theme_bw() + geom_boxplot(position = position_dodge2(preserve = "single")) +
  ylab("Weighted pearson r") + xlab(paste0("Graining level (γ)")) +
  scale_fill_manual(values = color.methods) + theme(legend.position = "bottom") +
  guides(fill = guide_legend(ncol = 2)) + theme(legend.title = element_blank()) +
  ggtitle("ATAC-RNA correlations (HSPC multiome)") +
  theme(axis.text = element_text(size = 14), axis.title = element_text(size = 16),
        plot.title = element_text(size = 18), legend.text = element_text(size = 14))

plot_output_path <- paste0(output_path, "pdf_files/revisions/rna_atac_cor_hspc/")
dir.create(plot_output_path, recursive = TRUE, showWarnings = FALSE)
pdf(paste0(plot_output_path, "boxplots_hspc", file_tag, ".pdf"), h = 6, w = 12)
boxplot.corr.hspc
dev.off()

# --- Same plot, with significance stars -------------------------------------------------
box_positions <- ggplot_build(boxplot.corr.hspc)$data[[1]]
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

boxplot.corr.hspc.stars <- boxplot.corr.hspc +
  geom_segment(data = sig_labels_dodge, aes(x = x_method, xend = x_ref, y = y_bracket, yend = y_bracket),
               inherit.aes = FALSE) +
  geom_text(data = sig_labels_dodge, aes(x = (x_method + x_ref) / 2, y = y_bracket + 0.08, label = signif),
            inherit.aes = FALSE, size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))

pdf(paste0(plot_output_path, "boxplots_stats_hspc", file_tag, ".pdf"), h = 6, w = 12)
boxplot.corr.hspc.stars
dev.off()

save(corTableAll, boxplot.corr.hspc, boxplot.corr.hspc.stars,
     file = paste0(plot_output_path, "correlation_plot_data_hspc.rdata"))
