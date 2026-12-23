library(stringr)
library(ggplot2)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)
output_path <- if (length(args) >= 1) args[1] else "~/Documents/UNIL/supercellV2/revisions/SuperCellMultiomicsAnalyses"
if (!endsWith(output_path, "/")) output_path <- paste0(output_path, "/")

simplify <- TRUE
file_tag <- "_simplified"

# Single-cell baseline (gamma = 1) --------------------------------------------------------

permRes.sc <- readRDS(paste0(output_path, "output/bmCiteSeq/singlecells_analysis/permutation_null_protein_allGenes.rds"))
corTableAll <- permRes.sc$real[, c("feature1", "feature2", "w.cor", "w.pval", "w.qval")]
corTableAll$input <- "Single-cells"
corTableAll$gamma <- 1

# Gamma loop: real methods + Pseudocell's own permutation null ----------------------------

for (g in c("20", "50", "75", "100", "200")) {
  print(g)
  for (i in c("SuperCellMulti", "randomMetacellsByCelltype")) {
    file <- paste0(output_path, "output/bmCiteSeq/", i, "/g", g, "/permutation_null_protein_allGenes.rds")
    if (file.exists(file)) {
      permRes <- readRDS(file)
      label <- if (i == "SuperCellMulti") "Metacells" else "Pseudocell"
      realTable <- permRes$real[, c("feature1", "feature2", "w.cor", "w.pval", "w.qval")]
      realTable$input <- label
      realTable$gamma <- g
      corTableAll <- rbind(corTableAll, realTable)

      if (i == "randomMetacellsByCelltype") {
        nullTable <- permRes$null[, c("feature1", "feature2", "w.cor", "w.pval", "w.qval")]
        nullTable$input <- "Pseudocell (permutations)"
        nullTable$gamma <- g
        corTableAll <- rbind(corTableAll, nullTable)
      }
    } else {
      cat("No permutation_null_protein_allGenes.rds found at", file, "-- skipping\n")
    }
  }
}

corTableAll$gamma <- factor(corTableAll$gamma, level = c("1", "20", "50", "75", "100", "200"))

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
write.csv(stat_table, paste0(output_path, "output/tables/protein_RNA_permutation_wilcoxon_comparisons_bmcite", file_tag, ".csv"), row.names = FALSE)

boxplot.corr.bmcite <- ggplot(corTableAll, aes(x = gamma, y = w.cor, fill = method)) +
  theme_bw() + geom_boxplot(position = position_dodge2(preserve = "single")) +
  ylab("Weighted pearson r") + xlab(paste0("Graining level (γ)")) +
  scale_fill_manual(values = color.methods) + theme(legend.position = "bottom") +
  guides(fill = guide_legend(ncol = 2)) + theme(legend.title = element_blank()) +
  ggtitle("RNA-Protein correlations (BM CITE-seq)") +
  theme(axis.text = element_text(size = 14), axis.title = element_text(size = 16),
        plot.title = element_text(size = 18), legend.text = element_text(size = 14))

plot_output_path <- paste0(output_path, "pdf_files/revisions/rna_protein_cor_bmcite/")
dir.create(plot_output_path, recursive = TRUE, showWarnings = FALSE)
pdf(paste0(plot_output_path, "boxplots_bmcite", file_tag, ".pdf"), h = 6, w = 12)
boxplot.corr.bmcite
dev.off()

# --- Same plot, with significance stars -------------------------------------------------
box_positions <- ggplot_build(boxplot.corr.bmcite)$data[[1]]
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

boxplot.corr.bmcite.stars <- boxplot.corr.bmcite +
  geom_segment(data = sig_labels_dodge, aes(x = x_method, xend = x_ref, y = y_bracket, yend = y_bracket),
               inherit.aes = FALSE) +
  geom_text(data = sig_labels_dodge, aes(x = (x_method + x_ref) / 2, y = y_bracket + 0.08, label = signif),
            inherit.aes = FALSE, size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))

pdf(paste0(plot_output_path, "boxplots_stats_bmcite", file_tag, ".pdf"), h = 6, w = 12)
boxplot.corr.bmcite.stars
dev.off()

save(corTableAll, boxplot.corr.bmcite, boxplot.corr.bmcite.stars,
     file = paste0(plot_output_path, "correlation_plot_data_bmcite.rdata"))
