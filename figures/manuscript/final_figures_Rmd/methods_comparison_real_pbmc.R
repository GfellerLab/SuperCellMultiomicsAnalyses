library(Seurat)
library(Signac)
library(SuperCell)
library(stringr)
library(ggplot2)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)
output_path <- if (length(args) >= 1) args[1] else "~/Documents/UNIL/supercellV2/revisions/SuperCellMultiomicsAnalyses"
if (!endsWith(output_path, "/")) output_path <- paste0(output_path, "/")

# --- Cell-type-marker feature set (same fixed gene list used everywhere else) ----------

features.ga.rna.pbmc <- readRDS(paste0(output_path, "output/pbmcMultiome/singlecells_analysis/celltype_markers_ga_rna.rds"))
cat("n cell-type marker genes with GA_Signac coverage:", length(features.ga.rna.pbmc), "\n")

# --- Single-cell baseline (gamma = 1) ---------------------------------------------------

w.cor.pearson <- readRDS(paste0(output_path, "output/pbmcMultiome/singlecells_analysis/CorrTables.rds"))$SignacGA.RNA
w.cor.pearson$input <- "Single-cells"
w.cor.pearson$gamma <- 1
w.cor.pearson$gene <- str_split_fixed(w.cor.pearson$feature1, pattern = "_", n = 2)[, 2]
w.cor.pearson <- w.cor.pearson[w.cor.pearson$gene %in% features.ga.rna.pbmc, ]

# --- Gamma loop: real correlations only -------------------------------------------------

corTableAll <- w.cor.pearson

for (g in c("10", "20", "50", "75", "100", "200")) {
  for (i in c("SuperCellMulti", "randomMetacellsByCelltype", "seacellsRNA", "MetaCellRNA", "seacellsATAC",
              "metaqRNA", "metaqATAC", "metaqMulti", "seacellsMOFA")) {
    file <- paste0(output_path, "output/pbmcMultiome/", i, "/g", g, "/CorrTables.rds")
    if (file.exists(file)) {
      corTable <- readRDS(file)$SignacGA.RNA
      label <- switch(i,
        "SuperCellMulti" = "Metacells",
        "randomMetacellsByCelltype" = "Pseudocell",
        "seacellsRNA" = "SEACells (RNA)",
        "MetaCellRNA" = "MetaCell2 (RNA)",
        "seacellsATAC" = "SEACells (ATAC)",
        "metaqRNA" = "MetaQ (RNA)",
        "metaqATAC" = "MetaQ (ATAC)",
        "metaqMulti" = "MetaQ (Multi)",
        "seacellsMOFA" = "SEACells (MOFA)"
      )
      corTable$input <- label
      corTable$gamma <- g
      corTable$gene <- str_split_fixed(corTable$feature1, pattern = "_", n = 2)[, 2]
      corTable <- corTable[corTable$gene %in% features.ga.rna.pbmc, ]
      corTableAll <- rbind(corTableAll, corTable)
    } else {
      cat("No CorrTables.rds found at", file, "-- skipping\n")
    }
  }
}

corTableAll$gamma <- factor(corTableAll$gamma, level = c("1", "10", "20", "50", "75", "100", "200"))
corTableAll$method <- factor(corTableAll$input, level = c(
  "Single-cells", "Pseudocell",
  "SEACells (RNA)", "MetaCell2 (RNA)", "SEACells (ATAC)",
  "MetaQ (RNA)", "MetaQ (ATAC)", "MetaQ (Multi)", "SEACells (MOFA)",
  "Metacells"
))

table(corTableAll$input, corTableAll$gamma)

corTableAll$w.cor[is.na(corTableAll$w.cor)] <- 0

# --- Plot -------------------------------------------------------------------------------

color.methods <- c(
  "Single-cells" = "#e7298a",
  "Metacells" = "#0072B2",
  "Pseudocell" = "#66a61e",
  "SEACells (RNA)" = "#d95f02",
  "MetaCell2 (RNA)" = "#7570b3",
  "SEACells (ATAC)" = "#e6ab02",
  "MetaQ (RNA)" = "#1b9e77",
  "MetaQ (ATAC)" = "#a6761d",
  "MetaQ (Multi)" = "#666666",
  "SEACells (MOFA)" = "#e41a1c"
)

# --- Statistical tests: explicit, user-editable (method, reference) pairs --------------
# Real vs real only -- two-sided, no directional assumption about which method should win.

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
  list(method = "Metacells", ref = "Pseudocell", alternative = "two.sided"),
  list(method = "Metacells", ref = "SEACells (RNA)", alternative = "two.sided"),
  list(method = "Metacells", ref = "MetaCell2 (RNA)", alternative = "two.sided"),
  list(method = "Metacells", ref = "SEACells (ATAC)", alternative = "two.sided"),
  list(method = "Metacells", ref = "MetaQ (RNA)", alternative = "two.sided"),
  list(method = "Metacells", ref = "MetaQ (ATAC)", alternative = "two.sided"),
  list(method = "Metacells", ref = "MetaQ (Multi)", alternative = "two.sided"),
  list(method = "Metacells", ref = "SEACells (MOFA)", alternative = "two.sided")
)

stat_table <- run_comparisons(corTableAll, comparisons)
print(stat_table)
dir.create(paste0(output_path, "output/tables/"), recursive = TRUE, showWarnings = FALSE)
write.csv(stat_table, paste0(output_path, "output/tables/methods_comparison_real_wilcoxon_pbmc.csv"), row.names = FALSE)

boxplot.methods.pbmc <- ggplot(corTableAll, aes(x = gamma, y = w.cor, fill = method)) +
  theme_bw() + geom_boxplot(position = position_dodge2(preserve = "single")) +
  ylab("Weighted pearson r") + xlab(paste0("Graining level (γ)")) +
  scale_fill_manual(values = color.methods) + theme(legend.position = "bottom") +
  guides(fill = guide_legend(ncol = 2)) + theme(legend.title = element_blank()) +
  ggtitle("ATAC-RNA correlations across metacell-construction methods")

plot_output_path <- paste0(output_path, "pdf_files/revisions/rna_atac_cor/")
dir.create(plot_output_path, recursive = TRUE, showWarnings = FALSE)
pdf(paste0(plot_output_path, "boxplots_methods_comparison_real_pbmc.pdf"), h = 6, w = 12)
boxplot.methods.pbmc
dev.off()

# --- Same plot, with significance brackets ----------------------------------------------

box_positions <- ggplot_build(boxplot.methods.pbmc)$data[[1]]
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

boxplot.methods.pbmc.stars <- boxplot.methods.pbmc +
  geom_segment(data = sig_labels_dodge, aes(x = x_method, xend = x_ref, y = y_bracket, yend = y_bracket),
               inherit.aes = FALSE) +
  geom_text(data = sig_labels_dodge, aes(x = (x_method + x_ref) / 2, y = y_bracket + 0.08, label = signif),
            inherit.aes = FALSE, size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))

pdf(paste0(plot_output_path, "boxplots_methods_comparison_real_pbmc_stars.pdf"), h = 6, w = 12)
boxplot.methods.pbmc.stars
dev.off()


save(corTableAll, boxplot.methods.pbmc, boxplot.methods.pbmc.stars,
     file = paste0(output_path, "/pdf_files/revisions/rna_atac_cor/correlation_plot_data_method_comp.rdata"))
