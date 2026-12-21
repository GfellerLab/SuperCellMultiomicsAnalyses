library(Seurat)
library(dplyr)
library(getopt)

spec = matrix(c(
  'help',          'h', 0, "logical",   "Help about the program",
  'inputSeurat',    'i', 1, "character", "REQUIRED: single-cell seurat object (seuratWNN.rds) with RNA assay + cell type labels",
  'geneProteinMap', 'z', 1, "character", "REQUIRED: gene_protein.csv (columns gene.name, X.protein) ",
  'celltypeCol',    'l', 1, "character", "metadata column holding cell type labels ",
  'outdir',         'o', 1, "character", "Outdir path (default ./)",
  'logfcThresh',    'f', 1, "numeric",   "FindAllMarkers logfc.threshold "
), byrow=TRUE, ncol=5)

opt = getopt(spec)
if (is.null(opt$outdir)) opt$outdir <- "./"
if (is.null(opt$celltypeCol)) opt$celltypeCol <- "celltype"
if (is.null(opt$logfcThresh)) opt$logfcThresh <- 0.25

seurat.obj <- readRDS(opt$inputSeurat)
seurat.obj$celltype <- seurat.obj@meta.data[[opt$celltypeCol]]
Idents(seurat.obj) <- seurat.obj$celltype
DefaultAssay(seurat.obj) <- "RNA"
seurat.obj <- NormalizeData(seurat.obj)

genes.to.prot <- read.csv(opt$geneProteinMap, header = TRUE)
panel_genes <- unique(genes.to.prot$gene.name)
cat("n genes in panel:", length(panel_genes), "\n")

markers <- FindAllMarkers(seurat.obj, assay = "RNA", only.pos = TRUE,
                          logfc.threshold = opt$logfcThresh, features = panel_genes)
markers <- markers[markers$p_val_adj < 0.05, ]

gene.celltype.map <- markers %>%
  group_by(gene) %>%
  slice_max(order_by = avg_log2FC, n = 1, with_ties = FALSE) %>%
  ungroup()
gene.celltype.map <- setNames(as.character(gene.celltype.map$cluster), gene.celltype.map$gene)
cat("n genes with a cell-type group assignment:", length(gene.celltype.map), "/", length(panel_genes), "\n")
table(gene.celltype.map)


features.protein.pbmc <- names(gene.celltype.map)
print(length(features.protein.pbmc))

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
saveRDS(features.protein.pbmc, paste0(opt$outdir, "/celltype_markers_protein_genes.rds"))
saveRDS(gene.celltype.map, paste0(opt$outdir, "/celltype_markers_protein_groups.rds"))
