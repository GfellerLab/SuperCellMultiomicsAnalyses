library(Seurat)
library(Signac)
library(SuperCell)
library(stringr)
library(ggplot2)
library(dplyr)


args <- commandArgs(trailingOnly = TRUE)
output_path <- if (length(args) >= 1) args[1] else "~/Documents/UNIL/supercellV2/revisions/SuperCellMultiomicsAnalyses"
if (!endsWith(output_path, "/")) output_path <- paste0(output_path, "/")

simplify <- TRUE
file_tag <- "_simplified"

# Single-cell baseline + cell-type-marker feature set -------------------------------

pbmc.sc <- readRDS(paste0(output_path, "output/pbmcMultiome/singlecells_analysis/seurat.multiome.activities.rds"))
addCellTypePBMC <- function(pbmc) {
  pbmc$celltype <- pbmc$seurat_annotations
  
  pbmc$celltype[grepl(pattern = "CD8 TEM",x = pbmc$celltype)] <- "CD8 Mem"
  
  pbmc$celltype[grepl(pattern = "CD4 TEM",x = pbmc$celltype)] <- "CD4 Mem"
  pbmc$celltype[grepl(pattern = "CD4 TCM",x = pbmc$celltype)] <- "CD4 Mem"
  
  pbmc$celltype[grepl(pattern = "CD8 TEM",x = pbmc$celltype)] <- "CD8 Mem"
  
  pbmc$celltype[grepl(pattern = "Intermediate B",x = pbmc$celltype)] <- "B Interm"
  pbmc$celltype[grepl(pattern = "Naive B",x = pbmc$celltype)] <- "B Naive"
  pbmc$celltype[grepl(pattern = "Memory B",x = pbmc$celltype)] <- "B Mem"
  pbmc$celltype <- factor(pbmc$celltype,levels = c( "B Interm",  "B Mem"   ,
                                                    "B Naive" ,  "CD14 Mono",
                                                    "CD16 Mono" ,"CD4 Mem" ,
                                                    "CD4 Naive" ,"CD8 Mem"  ,
                                                    "CD8 Naive", "cDC"   ,
                                                    "gdT"  ,     "HSPC"  ,
                                                    "MAIT",      "NK" ,
                                                    "pDC" , "Plasma",     "Treg"  ))
  
  Idents(pbmc) <- "celltype"
  return(pbmc)
}
pbmc.sc <- addCellTypePBMC(pbmc.sc)
DefaultAssay(pbmc.sc) <- "RNA"
pbmc.sc <- NormalizeData(pbmc.sc)


# Load cell type markers --------------------------------------------------

features.ga.rna.pbmc <- readRDS(paste0(output_path, "output/pbmcMultiome/singlecells_analysis/celltype_markers_ga_rna.rds"))
gene.celltype.map <- readRDS(paste0(output_path, "output/pbmcMultiome/singlecells_analysis/celltype_markers_ga_rna_groups.rds"))
cat("n cell-type marker genes with GA_Signac coverage:", length(features.ga.rna.pbmc), "\n")
table(gene.celltype.map)
DefaultAssay(pbmc.sc) <- "GA_Signac"

# Load the single cell correlation values ---------------------------------
# No perputations
w.cor.pearson <- readRDS(paste0(output_path, "output/pbmcMultiome/singlecells_analysis/CorrTables.rds"))
w.cor.pearson <- w.cor.pearson$SignacGA.RNA
w.cor.pearson$input <- "Single-cells"
w.cor.pearson$gamma <- 1
w.cor.pearson$gene <- str_split_fixed(w.cor.pearson$feature1, pattern = "_", n = 2)[, 2]
w.cor.pearson <- w.cor.pearson[w.cor.pearson$gene %in% features.ga.rna.pbmc, ]

# Single-cell within-cell-type permutation (gamma = 1): only
# shuffles a gene's GA partner among other markers of the same cell type.
permFile.sc.wct <- paste0(output_path, "/output/pbmcMultiome/singlecells_analysis/permutation_null_GA_fixedMarkers_withinCelltype.rds")
if (file.exists(permFile.sc.wct)) {
  permRes.sc.wct <- readRDS(permFile.sc.wct)
  nullTable.sc.wct <- permRes.sc.wct$null[, c("feature1", "feature2", "w.cor", "w.pval", "w.qval")]
  nullTable.sc.wct$input <- "Permutation null, within cell type (single-cell)"
  nullTable.sc.wct$gamma <- 1
  nullTable.sc.wct$gene <- str_split_fixed(nullTable.sc.wct$feature1, pattern = "_", n = 2)[, 2]
  nullTable.sc.wct <- nullTable.sc.wct[nullTable.sc.wct$gene %in% features.ga.rna.pbmc, ]
  w.cor.pearson <- rbind(w.cor.pearson, nullTable.sc.wct)
} else {
  cat("No single-cell within-cell-type permutation null found at", permFile.sc.wct, "-- skipping\n")
}

# Gamma loop: real methods + permutation  ----------------------

corTableAll <- w.cor.pearson

for (g in c("10", "20", "50", "75", "100", "200")) {
  print(g)
  for (i in c('SuperCellMulti', "randomMetacellsByCelltype")) {  #, "SuperCellMultiShuffledRNA", "randomMetacells", 
    file <- paste0(output_path, "/output/pbmcMultiome/", i, "/g", g, "/CorrTables.rds")
    if (file.exists(file)) {
      corTable <- readRDS(file)$SignacGA.RNA
      if (i == 'SuperCellMulti') { i <- "Metacells" }
      # if (i == 'randomMetacells') { i <- "Random-grouping" }
      if (i == 'randomMetacellsByCelltype') { i <- "Pseudocell" }
      # if (i == 'SuperCellMultiShuffledRNA') { i <- "Metacells (shuffled RNA)" }
      corTable$input <- i
      print(i)
      corTable$gamma <- g
      corTable$gene <- str_split_fixed(corTable$feature1, pattern = "_", n = 2)[, 2]
      corTable <- corTable[corTable$gene %in% features.ga.rna.pbmc, ]
      corTableAll <- rbind(corTable, corTableAll)
      print(head(corTableAll))
    }
  }
  
  # # Permutation pool (only one permutation kept in this version)
  # permFile <- paste0(output_path, "/output/pbmcMultiome/SuperCellMulti/g", g, "/permutation_null_GA_fixedMarkers.rds")
  # if (file.exists(permFile)) {
  #   permRes <- readRDS(permFile)
  #   nullTable <- permRes$null[, c("feature1", "feature2", "w.cor", "w.pval", "w.qval")]
  #   nullTable$input <- "Permutation null (Metacells)"
  #   nullTable$gamma <- g
  #   nullTable$gene <- str_split_fixed(nullTable$feature1, pattern = "_", n = 2)[, 2]
  #   nullTable <- nullTable[nullTable$gene %in% features.ga.rna.pbmc, ]
  #   corTableAll <- rbind(corTableAll, nullTable)
  # } else {
  #   cat("No permutation null found at", permFile, "for g =", g, "-- skipping\n")
  # }
  
  # # Within-cell-type permutation pool.
  # permFile.wct <- paste0(output_path, "/output/pbmcMultiome/SuperCellMulti/g", g, "/permutation_null_GA_fixedMarkers_withinCelltype.rds")
  # if (file.exists(permFile.wct)) {
  #   permRes.wct <- readRDS(permFile.wct)
  #   nullTable.wct <- permRes.wct$null[, c("feature1", "feature2", "w.cor", "w.pval", "w.qval")]
  #   nullTable.wct$input <- "Permutation null, within cell type (Metacells)"
  #   nullTable.wct$gamma <- g
  #   nullTable.wct$gene <- str_split_fixed(nullTable.wct$feature1, pattern = "_", n = 2)[, 2]
  #   nullTable.wct <- nullTable.wct[nullTable.wct$gene %in% features.ga.rna.pbmc, ]
  #   corTableAll <- rbind(corTableAll, nullTable.wct)
  # } else {
  #   cat("No within-cell-type permutation null found at", permFile.wct, "for g =", g, "-- skipping\n")
  # }
  # 
  # # Same two permutation cases, but computed from randomMetacellsByCelltype metacells
  # permFile.rgct <- paste0(output_path,"/output/pbmcMultiome/randomMetacellsByCelltype/g", g, "/permutation_null_GA_fixedMarkers.rds")
  # if (file.exists(permFile.rgct)) {
  #   permRes.rgct <- readRDS(permFile.rgct)
  #   nullTable.rgct <- permRes.rgct$null[, c("feature1", "feature2", "w.cor", "w.pval", "w.qval")]
  #   nullTable.rgct$input <- "Permutation null (random grouping in cell type)"
  #   nullTable.rgct$gamma <- g
  #   nullTable.rgct$gene <- str_split_fixed(nullTable.rgct$feature1, pattern = "_", n = 2)[, 2]
  #   nullTable.rgct <- nullTable.rgct[nullTable.rgct$gene %in% features.ga.rna.pbmc, ]
  #   corTableAll <- rbind(corTableAll, nullTable.rgct)
  # } else {
  #   cat("No randomMetacellsByCelltype permutation null found at", permFile.rgct, "for g =", g, "-- skipping\n")
  # }
  
  
  # Feature permutations in the pseudocell built within each cell type
  permFile.rgct.wct <- paste0(output_path, "/output/pbmcMultiome/randomMetacellsByCelltype/g", g, "/permutation_null_GA_fixedMarkers_withinCelltype.rds")
  if (file.exists(permFile.rgct.wct)) {
    permRes.rgct.wct <- readRDS(permFile.rgct.wct)
    nullTable.rgct.wct <- permRes.rgct.wct$null[, c("feature1", "feature2", "w.cor", "w.pval", "w.qval")]
    nullTable.rgct.wct$input <- "Pseudocell (permutations)"
    nullTable.rgct.wct$gamma <- g
    nullTable.rgct.wct$gene <- str_split_fixed(nullTable.rgct.wct$feature1, pattern = "_", n = 2)[, 2]
    nullTable.rgct.wct <- nullTable.rgct.wct[nullTable.rgct.wct$gene %in% features.ga.rna.pbmc, ]
    corTableAll <- rbind(corTableAll, nullTable.rgct.wct)
  } else {
    cat("No randomMetacellsByCelltype within-cell-type permutation null found at", permFile.rgct.wct, "for g =", g, "-- skipping\n")
  }
  
  ## subsampling
  sub.cells <- sample(colnames(pbmc.sc), size = floor(ncol(pbmc.sc) / as.numeric(g)), replace = FALSE)
  pbmc.sub <- subset(pbmc.sc, cells = sub.cells)
  pbmc.sub$size <- 1
  w.cor <- FeatureFeaturePlot.SuperCell(seurat.obj = pbmc.sub,
                                        feature.x = features.ga.rna.pbmc,
                                        feature.y = features.ga.rna.pbmc,
                                        assays = c("GA_Signac", "RNA"),
                                        is.normalized = FALSE,
                                        cluster = "celltype",
                                        plot = FALSE)
  w.cor$gene <- str_split_fixed(w.cor$feature1, pattern = "_", n = 2)[, 2]
  w.cor$input <- "Down-sampling"
  w.cor$gamma <- g
  corTableAll <- rbind(corTableAll, w.cor)
  print(head(corTableAll))
}

corTableAll$gamma <- factor(corTableAll$gamma, level = c("1", "10", "20", "50", "75", "100", "200"))

# # method renaming
# old_method_levels <- c(
#   "Single-cells",
#   "Permutation null, within cell type (random grouping in cell type)",
#   "Random-grouping (in cell type)",
#   "Metacells"
# )
# corTableAll <- corTableAll[corTableAll$input %in% old_method_levels, ]
# rename_map <- c(
#   "Random-grouping (in cell type)" = "Pseudocell",
#   "Permutation null, within cell type (random grouping in cell type)" = "Pseudocell (permutations)"
# )
# corTableAll$input <- dplyr::recode(corTableAll$input, !!!rename_map)
table(corTableAll$input)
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
  list(method = "Pseudocell",
       ref = "Pseudocell (permutations)",
       alternative = "greater"),
  list(method = "Metacells", ref = "Pseudocell", alternative = "two.sided"),
  list(method = "Metacells", ref = "Pseudocell (permutations)", alternative = "greater")
)


stat_table <- run_comparisons(corTableAll, comparisons)
print(stat_table)
write.csv(stat_table, paste0(output_path, "/output/tables/GA_RNA_permutation_wilcoxon_comparisons", file_tag, ".csv"), row.names = FALSE)

# Boxplots no stats
boxplot.corr.rna.atac.pbmc <- ggplot(corTableAll, aes(x = gamma, y = w.cor, fill = method)) +
  theme_bw() + geom_boxplot(position = position_dodge2(preserve = "single")) +
  ylab("Weighted pearson r") + xlab(paste0("Graining level (γ)")) +
  scale_fill_manual(values = color.methods) + theme(legend.position = "bottom") +
  guides(fill = guide_legend(ncol = 2)) + theme(legend.title = element_blank()) +
  ggtitle(paste0("ATAC-RNA correlations", if (simplify) " (simplified)" else "")) +
  theme(axis.text = element_text(size = 14), axis.title = element_text(size = 16),
        plot.title = element_text(size = 18), legend.text = element_text(size = 14))

dir.create(paste0(output_path, "/pdf_files/revisions/rna_atac_cor/"), recursive = T)
pdf(paste0(output_path, "/pdf_files/revisions/rna_atac_cor/boxplots_pbmc10x_markers", file_tag, ".pdf"), h=6, w=12)
boxplot.corr.rna.atac.pbmc
dev.off()


# --- Same plot, with significance stars -------------------------------------------------
box_positions <- ggplot_build(boxplot.corr.rna.atac.pbmc)$data[[1]]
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

# add the starts
sig_labels_dodge <- stat_table %>%
  left_join(box_lookup %>% select(gamma, method, x_method = x, y_max_method = y_max), by = c("gamma", "method")) %>%
  left_join(box_lookup %>% select(gamma, ref = method, x_ref = x, y_max_ref = y_max), by = c("gamma", "ref")) %>%
  mutate(y_bracket_base = pmax(y_max_method, y_max_ref, na.rm = TRUE)) %>%
  group_by(gamma, method) %>%
  mutate(stack = row_number()) %>%
  ungroup() %>%
  mutate(y_bracket = y_bracket_base + 0.1 + (stack - 1) * 0.15)

boxplot.corr.rna.atac.pbmc.stars <- boxplot.corr.rna.atac.pbmc +
  geom_segment(data = sig_labels_dodge, aes(x = x_method, xend = x_ref, y = y_bracket, yend = y_bracket),
               inherit.aes = FALSE) +
  geom_text(data = sig_labels_dodge, aes(x = (x_method + x_ref) / 2, y = y_bracket + 0.08, label = signif),
            inherit.aes = FALSE, size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))

pdf(paste0(output_path, "/pdf_files/revisions/rna_atac_cor/boxplots_stats_pbmc10x_markers", file_tag, ".pdf"), h=6, w=12)
boxplot.corr.rna.atac.pbmc.stars
dev.off()


save(corTableAll, boxplot.corr.rna.atac.pbmc, boxplot.corr.rna.atac.pbmc.stars, 
     file = paste0(output_path, "/pdf_files/revisions/rna_atac_cor/correlation_plot_data.rdata"))
