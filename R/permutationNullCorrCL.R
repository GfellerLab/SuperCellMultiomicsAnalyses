library(Seurat)
library(Signac)
library(SuperCell)
library(getopt)
library(dplyr)

# opt$inputSeurat = "output/pbmcMultiome/SuperCellMulti/g20/seurat.multiome.activities.rds"

spec = matrix(c(
  'help',        'h', 0, "logical",   "Help",
  'inputSeurat', 'i', 1, "character", "REQUIRED: seurat.multiome.activities.rds (single-cell or metacell)",
  'outdir',      'o', 1, "character", "Outdir path (default ./)",
  'pairType',    't', 1, "character", "'GA' (gene activity ~ RNA, default), 'motif' (chromVAR motif ~ TF RNA), or 'protein' (ADT ~ RNA, CITE-seq -- requires --geneProteinMap)",
  'geneProteinMap', 'm', 1, "character", "path to a gene_protein.csv (columns gene.name, X.protein) -- REQUIRED for --pairType protein, e.g. input/bmCiteSeq/gene_protein.csv",
  'nPerm',       'n', 1, "numeric",   "number of gene-label permutations",
  'useWeights',  'w', 0, "logical",   "use metacell size as the correlation weight",
  'markersOnly', 'k', 0, "logical",   "restrict to cell-type marker genes only",
  'geneList',    'g', 1, "character", "path to .rds holding a fixed character vector of genes ",
  'geneGroups',  'c', 1, "character", "path to .rds with the cell type specific markers",
  'seed',        's', 1, "numeric",   "random seed (default 2026)",
  'tag',         'T', 1, "character", "custom output-filename tag "
), byrow=TRUE, ncol=5)

opt = getopt(spec)

if (is.null(opt$outdir))     opt$outdir <- "./"
if (is.null(opt$pairType))   opt$pairType <- "GA"
if (is.null(opt$nPerm))      opt$nPerm <- 200
if (is.null(opt$useWeights)) opt$useWeights <- FALSE
if (is.null(opt$markersOnly)) opt$markersOnly <- FALSE
if (is.null(opt$seed))       opt$seed <- 2026

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
print(opt)

seurat.obj <- readRDS(opt$inputSeurat)

DefaultAssay(seurat.obj) <- "RNA"
seurat.obj <- NormalizeData(seurat.obj)

if (opt$pairType == "GA") {
  assays_use <- c("RNA", "GA_Signac")
  gene_set <- rownames(seurat.obj[["GA_Signac"]])[rownames(seurat.obj[["GA_Signac"]]) %in% rownames(seurat.obj[["RNA"]])]
  length(gene_set)
  feature_x_all <- gene_set  # RNA side
  feature_y_all <- gene_set  # GA side 
} else if (opt$pairType == "motif") {
  DefaultAssay(seurat.obj) <- "ATAC"
  detectedMotifs <- rownames(seurat.obj[["chromvar"]])
  relatedTFs <- ConvertMotifID(seurat.obj, id = detectedMotifs)
  keep <- relatedTFs %in% rownames(seurat.obj[["RNA"]])
  detectedMotifs <- detectedMotifs[keep]
  relatedTFs <- relatedTFs[keep]
  assays_use <- c("RNA", "chromvar")
  gene_set <- relatedTFs
  feature_x_all <- relatedTFs   # RNA side
  feature_y_all <- detectedMotifs  # chromvar side 
} else if (opt$pairType == "protein") {
  if (is.null(opt$geneProteinMap)) {
    stop("--pairType protein requires --geneProteinMap (e.g. input/bmCiteSeq/gene_protein.csv)")
  }
  
  DefaultAssay(seurat.obj) <- "ADT"
  seurat.obj <- NormalizeData(seurat.obj, normalization.method = "CLR", margin = 2)
  genes.to.prot <- read.csv(opt$geneProteinMap, header = TRUE)
  assays_use <- c("RNA", "ADT")
  gene_set <- genes.to.prot$gene.name
  feature_x_all <- genes.to.prot$gene.name   # RNA side
  feature_y_all <- genes.to.prot$X.protein   # ADT side (same row order -- curated 1:1 panel, not a shared-name lookup like GA/motif)
} else {
  stop("pairType must be 'GA', 'motif', or 'protein'")
}

if (!is.null(opt$geneList)) {

  fixed_genes <- readRDS(opt$geneList)
  keep <- feature_x_all %in% fixed_genes
  feature_x_all <- feature_x_all[keep]
  feature_y_all <- feature_y_all[keep]
  cat("Using fixed external gene list (", opt$geneList, "): ", length(feature_x_all),
      "/", length(fixed_genes), "genes present in this object's", opt$pairType, "candidate set\n")
} else if (opt$markersOnly) {
  Idents(seurat.obj) <- seurat.obj$celltype
  markers <- FindAllMarkers(seurat.obj, assay = "RNA", only.pos = TRUE)
  head(markers)
  markers <- markers[markers$p_val_adj < 0.05, ]
  summary(markers$p_val_adj)
  keep <- feature_x_all %in% unique(markers$gene)
  feature_x_all <- feature_x_all[keep]
  length(feature_x_all)
  feature_y_all <- feature_y_all[keep]
}

cat("n feature pairs for correlation (", opt$pairType, "):", length(feature_x_all), "\n")

gene_groups <- NULL
if (!is.null(opt$geneGroups)) {
  gene_groups <- readRDS(opt$geneGroups)
  n_grouped <- sum(feature_x_all %in% names(gene_groups))
  cat("Using within-group permutation (", opt$geneGroups, "): ", n_grouped, "/", length(feature_x_all),
      "genes have a group assignment;", length(unique(gene_groups)), "groups\n")
}

permute_within_groups <- function(feature_y, feature_x, groups) {
  if (is.null(groups)) {
    return(sample(feature_y))
  }
  grp <- groups[feature_x]
  out <- feature_y
  for (g in unique(grp)) {
    idx <- which(grp == g)
    out[idx] <- sample(feature_y[idx])
  }
  out
}

# Real (correctly-paired) correlations 
real_cor <- FeatureFeaturePlot.SuperCell(
  seurat.obj = seurat.obj,
  is.normalized = TRUE,
  cluster = "celltype",
  assays = assays_use,
  feature.x = feature_x_all,
  feature.y = feature_y_all,
  use.size = opt$useWeights,
  plot = FALSE
)
real_cor$permutation <- 0L
real_cor$is_null <- FALSE
head(real_cor)

# Permutation: same function, same feature.x, feature.y order permuted so each gene's
# RNA is compared against a randomly different gene's GA/motif score each time.
set.seed(opt$seed)
null_list <- vector("list", opt$nPerm)
for (p in seq_len(opt$nPerm)) {
  perm_y <- permute_within_groups(feature_y_all, feature_x_all, gene_groups)
  null_cor <- FeatureFeaturePlot.SuperCell(
    seurat.obj = seurat.obj,
    is.normalized = TRUE,
    cluster = "celltype",
    assays = assays_use,
    feature.x = feature_x_all,
    feature.y = perm_y,
    use.size = opt$useWeights,
    plot = FALSE
  )
  null_cor$permutation <- p
  null_cor$is_null <- TRUE
  null_list[[p]] <- null_cor
  if (p %% 20 == 0) cat("permutation", p, "/", opt$nPerm, "done\n")
}
null_cor_all <- dplyr::bind_rows(null_list)
head(null_cor_all)

if (!is.null(opt$tag)) {
  out_tag <- paste0(opt$pairType, "_", opt$tag)
} else {
  out_tag <- paste0(opt$pairType, if (!is.null(opt$geneList)) "_fixedMarkers" else if (opt$markersOnly) "_markersOnly" else "_allGenes")
}
out_tag <- paste0(out_tag, if (!is.null(opt$geneGroups)) "_withinCelltype" else "")
saveRDS(
  list(real = real_cor, null = null_cor_all, feature_x = feature_x_all, feature_y = feature_y_all, opt = opt),
  paste0(opt$outdir, "/permutation_null_", out_tag, ".rds")
)
write.csv(real_cor, paste0(opt$outdir, "/permutation_null_", out_tag, "_real.csv"), row.names = FALSE)
