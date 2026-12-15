library(dplyr)
library(getopt)

# Derives the gene->primary-celltype group map for the RNA~
# chromVAR motif permutation-null analysis from the multimodal marker
# table (MultimodalMarkers_mainCelltypes_sc rule's output, FindMultimodalMarkers.SuperCell2()
# in R/AtacRnaCorrAnalysis_mainCellTypes.R)

spec = matrix(c(
  'help',           'h', 0, "logical",   "Help about the program",
  'multimodalMarkers', 'i', 1, "character", "REQUIRED: multimodalMarkers_mainCellTypes_wilcoxonAUC.rds (or _ttest.rds) -- data.frame with columns gene, RNA.group, avg_auc (or equivalent ranking column)",
  'outdir',         'o', 1, "character", "Outdir path (default ./)",
  'rankCol',        'r', 1, "character", "column used to pick each gene's single primary group when it markers more than one (default avg_auc)"
), byrow=TRUE, ncol=5)

opt = getopt(spec)
if (is.null(opt$outdir)) opt$outdir <- "./"
if (is.null(opt$rankCol)) opt$rankCol <- "avg_auc"

markers <- readRDS(opt$multimodalMarkers)

motif_marker_genes <- unique(markers$gene)
cat("n multimodal marker genes:", length(motif_marker_genes), "\n")

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
saveRDS(motif_marker_genes, paste0(opt$outdir, "/motif_markers_genes.rds"))

gene.celltype.map <- markers %>%
  group_by(gene) %>%
  slice_max(order_by = .data[[opt$rankCol]], n = 1, with_ties = FALSE) %>%
  ungroup()
gene.celltype.map <- setNames(as.character(gene.celltype.map$RNA.group), gene.celltype.map$gene)
table(gene.celltype.map)

saveRDS(gene.celltype.map, paste0(opt$outdir, "/motif_markers_groups.rds"))
