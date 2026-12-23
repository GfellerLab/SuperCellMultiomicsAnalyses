library(Seurat)
library(Signac)
library(dplyr)
library(parallel)
library(getopt)
library(SuperCell)
library(scIntegrationMetrics) 




spec = matrix(c(
  'help',             'h', 0, "logical",   "Help about the program",
  'input',            'i', 1, "character", "REQUIRED : seurat object (.qs2)",
  "memberships",      "m", 1, "character", "REQUIRED : path to metacell memberships (.qs2)",
  "anno",             "a", 1, "character", "path to single cells h5ad file with annotation",
  'outdir',           'o', 1, "character", 'Outdir path (default ./)',
  'cell_type_col',    'c', 1, "character", 'cell_type col (default cell_type)',
  'batch_col',        'b', 1, "character", 'batch_col (default SampleID)',
  'reduction',        'r', 1, "character", "input reduction to evaluate",
  'assay',            'A', 1, "character", "assay used for saving results (ATAC will trigger depth cor check)",
  'python',           'p', 1, "character", "python path",
  "dims",             "d", 1, "character", "range of dims to consider for metacell integration evaluation (default 1:30)"
), byrow=TRUE, ncol=5)


opt = getopt(spec)

library(reticulate)
use_python(opt$python)
library(anndata)


if (is.null(opt$cell_type_col)) {
  opt$cell_type_col <- "cell_type"
}

if (is.null(opt$batch_col)) {
  opt$batch_col <- "SampleID"
}



if (!is.null(opt$dims)) {
  ci <- as.numeric(strsplit(opt$dims,split = ":")[[1]][1])
  cf <- as.numeric(strsplit(opt$dims,split = ":")[[1]][2])
  opt$dims <- c(ci:cf)
} else {
  opt$dims <- 1:30
}

check_depth_cor <- FALSE

print(opt)

merged.objs <- qs2::qs_read(opt$input)
meta.data.sc.all <- read_h5ad(opt$anno,backed = "r")$obs
cell_type_labels <- unique(meta.data.sc.all$cell_type)
memberships <-  qs2::qs_read(opt$memberships)
names(memberships) <- stringr::str_split_fixed(names(memberships) ,"\\.",2)[,2] 
merged.objs@misc$membership <- memberships

# we keep only ATAC and 2 peaks, no layers per samples easier to subset
DefaultAssay(merged.objs) <- "ATAC" #lighter to subset no layers
merged.objs[["RNA"]] <- NULL
merged.objs <- DietSeurat(merged.objs,
			  assays = "ATAC",
		          dimreducs = opt$reduction,
			  layers = "data",
			  features = c(rownames(merged.objs[["ATAC"]])[1:2]))


if (opt$assay == "ATAC") {
    DefaultAssay(merged.objs) <- "ATAC"
    depth.cor <- DepthCor(merged.objs,n = max(opt$dims),reduction = opt$reduction)
    opt$dims <- which(abs(depth.cor$data$nCount_ATAC)< 0.5)
    print(opt$dims)
}

set.seed((12345))
res_celltype_ASW <- data.frame()
for (s in c(1:5)) {
  set.seed(s)
  
  #metacells.smp <- sample(unique(merged.objs[[opt$batch_col]][,1]),size = as.integer(0.2*length(unique(merged.objs[[opt$batch_col]][,1]))))
    
  #print(head(metacells.smp))
  metacells.sub <- sample(Cells(merged.objs),size = as.integer(0.1*length(Cells(merged.objs))))
  #merged.objs.sub <- merged.objs[,merged.objs[[opt$batch_col]][,1] %in% metacells.smp]
  merged.objs.sub <- merged.objs[,metacells.sub]
  #metacells.sub <- Cells(merged.objs.sub)
  print(head(metacells.sub))
  merged.objs.sub@misc$membership <- merged.objs@misc$membership[merged.objs@misc$membership %in% metacells.sub]

  
  res <- SuperCell:::getIntegrationMetricsMetacells(sobj.mc = merged.objs.sub,
                                           bio.label.col = opt$cell_type_col,
                                           batch.label.col = opt$batch_col,
                                           metricsLabels = unique(meta.data.sc.all[[opt$cell_type_col]]),
                                           dims = opt$dims,metrics = "celltype_ASW",
                                           meta.data.sc =meta.data.sc.all[names(merged.objs.sub@misc$membership),],
                                           reduction.name = opt$reduction)
  res <- data.frame(res)
  print(res)
  res$assay <- opt$assay
  res$reduction <- opt$reduction
  res$replicate <- s
  res_celltype_ASW <- rbind(res_celltype_ASW,res)

}

write.csv(res_celltype_ASW,paste0(opt$outdir,"/",opt$reduction,"_bench_res_asw.csv"),quote = FALSE,row.names = F)

res_CiLISI <- SuperCell:::getIntegrationMetricsMetacells(sobj.mc = merged.objs,
                                                  bio.label.col = opt$cell_type_col,
                                                  batch.label.col = opt$batch_col,
                                                  metricsLabels = unique(meta.data.sc.all[[opt$cell_type_col]]),
                                                  dims = opt$dims,metrics = "CiLISI",
                                                  meta.data.sc =meta.data.sc.all[names(merged.objs@misc$membership),],
                                                  reduction.name = opt$reduction)

res_CiLISI <- data.frame(res_CiLISI)
res_CiLISI$replicate <- 1
res_CiLISI$assay <- opt$assay
res_CiLISI$reduction <- opt$reduction
res_CiLISI$replicate <- s

write.csv(res_CiLISI,paste0(opt$outdir,"/",opt$reduction,"_bench_res_cilisi.csv"),quote = FALSE,row.names = F)

res_CiLISI$metric <- "CiLISI"
res_CiLISI$value <- res_CiLISI$CiLISI
res_celltype_ASW$metric <- "celltype_ASW"
res_celltype_ASW$value <- res_celltype_ASW$celltype_ASW

cn <- c("metric","value","assay","reduction","replicate")
res_final <- rbind(res_celltype_ASW[,cn],res_CiLISI[,cn])
write.csv(res_final,paste0(opt$outdir,"/",opt$reduction,"_bench_res.csv"),quote = FALSE,row.names = F)






















