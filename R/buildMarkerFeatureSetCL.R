library(Seurat)
library(Signac)
library(dplyr)
library(getopt)
 
spec = matrix(c(
  'help',        'h', 0, "logical",   "Help about the program",
  'inputSeurat', 'i', 1, "character", "REQUIRED: single-cell seurat.multiome.activities.rds (RNA + GA_Signac)",
  'outdir',      'o', 1, "character", "Outdir path (default ./)",
  'logfcThresh', 'f', 1, "numeric",   "FindAllMarkers logfc.threshold (default 0.5)",
  'topN',        'n', 1, "numeric",   "top-N markers per cluster by avg_log2FC (default 500)",
  'celltypeCol', 'l', 1, "character", "metadata column to use as-is for cell type"
), byrow=TRUE, ncol=5)

opt = getopt(spec)
if (is.null(opt$outdir)) opt$outdir <- "./"
if (is.null(opt$logfcThresh)) opt$logfcThresh <- 0.5
if (is.null(opt$topN)) opt$topN <- 500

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

pbmc.sc <- readRDS(opt$inputSeurat)
if (is.null(opt$celltypeCol)) {
  pbmc.sc <- addCellTypePBMC(pbmc.sc)
} else {
  pbmc.sc$celltype <- pbmc.sc@meta.data[, opt$celltypeCol]
  Idents(pbmc.sc) <- "celltype"
}
DefaultAssay(pbmc.sc) <- "RNA"
pbmc.sc <- NormalizeData(pbmc.sc)

Idents(pbmc.sc) <- pbmc.sc$celltype
celltype.markers.pbmc <- FindAllMarkers(pbmc.sc, assay = "RNA", only.pos = TRUE, logfc.threshold = opt$logfcThresh)
celltype.markers.pbmc <- celltype.markers.pbmc[celltype.markers.pbmc$p_val_adj < 0.05,]
celltype.markers.pbmc.subset <- celltype.markers.pbmc %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = opt$topN) %>%
  ungroup()
table(celltype.markers.pbmc.subset$cluster)
marker.genes.pbmc <- unique(celltype.markers.pbmc.subset$gene)
length(marker.genes.pbmc)

features.ga.rna.pbmc <- marker.genes.pbmc[marker.genes.pbmc %in% rownames(pbmc.sc[["GA_Signac"]])]
cat("n cell-type marker genes with GA_Signac coverage:", length(features.ga.rna.pbmc), "\n")

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
saveRDS(features.ga.rna.pbmc, paste0(opt$outdir, "/celltype_markers_ga_rna.rds"))

gene.celltype.map <- celltype.markers.pbmc.subset %>%
  group_by(gene) %>%
  slice_max(order_by = avg_log2FC, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  filter(gene %in% features.ga.rna.pbmc)
gene.celltype.map <- setNames(as.character(gene.celltype.map$cluster), gene.celltype.map$gene)
table(gene.celltype.map)

saveRDS(gene.celltype.map, paste0(opt$outdir, "/celltype_markers_ga_rna_groups.rds"))
