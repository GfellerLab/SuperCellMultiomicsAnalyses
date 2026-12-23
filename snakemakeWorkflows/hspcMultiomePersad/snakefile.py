#################################################################################################
#################### hspc 10X multiome dataset ##################################################
#################################################################################################


urlsPersad = list(config["urlHspcMultiomePersad"].values())


rule download_data_from_zenodo:
  output: "input/hspcMultiomePersad/BM_CD34_Rep1_atac_fragments.tsv.gz",
          "input/hspcMultiomePersad/BM_CD34_Rep1_atac_fragments.tsv.gz.tbi",
          "input/hspcMultiomePersad/BM_CD34_Rep2_atac_fragments.tsv.gz",
          "input/hspcMultiomePersad/BM_CD34_Rep2_atac_fragments.tsv.gz.tbi",
          "input/hspcMultiomePersad/cd34_multiome_atac.h5ad",
          "input/hspcMultiomePersad/cd34_multiome_rna.h5ad"
  params: file_urls = urlsPersad
  shell: "cd input/hspcMultiomePersad/;\
          wget {params.file_urls}"

rule singlecells_rna_pca_analysis_hspc_multiome:
  input:
    adata = "input/hspcMultiomePersad/cd34_multiome_rna.h5ad"
  output: "output/hspcMultiomePersad/singlecells_analysis/seurat.RNA.h5ad"
  singularity: config["sif_file"]
  benchmark: "benchmark/hspcMultiomePersad/singlecells_analysis/seurat.RNA.txt"
  shell: "Rscript snakemakeWorkflows/hspcMultiomePersad/R/RNA_pca_hspcMultiomeCL.R -i {input.adata} \
          -o output/hspcMultiomePersad/singlecells_analysis"

rule preprocessing_supercell_hspc_multiome:
  input: fragment_rep1 = "input/hspcMultiomePersad/BM_CD34_Rep1_atac_fragments.tsv.gz",
         fragment_rep2 = "input/hspcMultiomePersad/BM_CD34_Rep2_atac_fragments.tsv.gz",
         index_rep1 = "input/hspcMultiomePersad/BM_CD34_Rep1_atac_fragments.tsv.gz.tbi",
         index_rep2 = "input/hspcMultiomePersad/BM_CD34_Rep2_atac_fragments.tsv.gz.tbi",
         atac = "input/hspcMultiomePersad/cd34_multiome_atac.h5ad",
         rna = "input/hspcMultiomePersad/cd34_multiome_rna.h5ad"
  output: "output/hspcMultiomePersad/singlecells_analysis/seurat_multimodal.rds"
  singularity: config["sif_file"]
  benchmark: "benchmark/hspcMultiomePersad/singlecells_analysis/seurat_multimodal.txt"
  shell: "Rscript snakemakeWorkflows/hspcMultiomePersad/R/preprocessing_seurat_for_SuperCell_hspcMultiomeCL.R -i {input.rna}\
          -j {input.atac} -f {input.fragment_rep1}+{input.fragment_rep2} \
          -o output/hspcMultiomePersad/singlecells_analysis"

rule wnn_single_cell_hspc_multiome:
  input: fragment_rep1 = "input/hspcMultiomePersad/BM_CD34_Rep1_atac_fragments.tsv.gz",
         fragment_rep2 = "input/hspcMultiomePersad/BM_CD34_Rep2_atac_fragments.tsv.gz",
         index_rep1 = "input/hspcMultiomePersad/BM_CD34_Rep1_atac_fragments.tsv.gz.tbi",
         index_rep2 = "input/hspcMultiomePersad/BM_CD34_Rep2_atac_fragments.tsv.gz.tbi",
         atac = "input/hspcMultiomePersad/cd34_multiome_atac.h5ad",
         rna = "input/hspcMultiomePersad/cd34_multiome_rna.h5ad"
  output: "output/hspcMultiomePersad/singlecells_analysis/seuratWNN.rds","output/hspcMultiomePersad/singlecells_analysis/selectedGenes.txt"
  singularity: config["sif_file"]
  benchmark: "benchmark/hspcMultiomePersad/singlecells_analysis/seuratWNN.txt"
  resources:
        mem_mb = 100000
  shell: "Rscript snakemakeWorkflows/hspcMultiomePersad/R/wnnAnalysis10xMultiomeCL.R -i {input.rna}\
          -j {input.atac} -f {input.fragment_rep1}+{input.fragment_rep2} \
          -p 1:50 -q 2:50 \
          -o output/hspcMultiomePersad/singlecells_analysis -t {threads}"

rule metacell_identification_hspc_multiome:
  input:
        singlecells = "output/hspcMultiomePersad/singlecells_analysis/seurat_multimodal.rds"
  output: "output/hspcMultiomePersad/SuperCellMulti/g{gamma}/SuperCellMemberships.csv"
  singularity: config["sif_file"]
  params: workdir = wdir
  benchmark :  "benchmark/hspcMultiomePersad/SuperCellMulti/g{gamma}/seurat.multiome.mc.txt"
  resources:
        mem_mb = 100000
  shell: "export PATH={params.workdir}/config/bin/htslib-1.16/bin:$PATH;\
          Rscript R/SCimplify10xMultiome_v5_CL.R -i {input.singlecells} \
          -o output/hspcMultiomePersad/SuperCellMulti/g{wildcards.gamma}/ \
          -p 1:50 -q 2:50 -e TRUE -k 30 -g {wildcards.gamma} -b"

rule data_aggregation_hspc_SuperCellMulti:
  input:
        singlecells = "output/hspcMultiomePersad/singlecells_analysis/seuratWNN.rds",
        memberships = "output/hspcMultiomePersad/SuperCellMulti/g{gamma}/SuperCellMemberships.csv"
  output: "output/hspcMultiomePersad/SuperCellMulti/g{gamma}/seurat.multiome.mc.rds"
  singularity: config["sif_file"]
  params: workdir = wdir
  resources:
        mem_mb = 100000
  shell: "export PATH={params.workdir}/config/bin/htslib-1.16/bin:$PATH;\
          Rscript R/SCimplify10xMultiome_v5_CL.R -i {input.singlecells} -c {input.memberships} \
          -o output/hspcMultiomePersad/SuperCellMulti/g{wildcards.gamma}/ \
          -f -g {wildcards.gamma} -y {params.workdir}/input/hspcMultiomePersad/combined_fragments.tsv.gz"

rule random_metacell_hspc_multiome:
  input:
        singlecells = "output/hspcMultiomePersad/singlecells_analysis/seuratWNN.rds"
  output: "output/hspcMultiomePersad/randomMetacells/g{gamma}/seurat.multiome.mc.rds"
  singularity: config["sif_file"]
  params: workdir = wdir
  shell: "export PATH={params.workdir}/config/bin/htslib-1.16/bin:$PATH;\
          Rscript R/SCimplify10xMultiome_v5_CL.R -i {input.singlecells} -d TRUE \
          -o output/hspcMultiomePersad/randomMetacells/g{wildcards.gamma}/ \
          -f -g {wildcards.gamma} -y {params.workdir}/input/hspcMultiomePersad/combined_fragments.tsv.gz"

# random grouping restricted within each cell type 
rule random_metacell_by_celltype_hspc_multiome:
  input:
        singlecells = "output/hspcMultiomePersad/singlecells_analysis/seuratWNN.rds"
  output: "output/hspcMultiomePersad/randomMetacellsByCelltype/g{gamma}/seurat.multiome.mc.rds"
  singularity: config["sif_file"]
  params: workdir = wdir
  shell: "export PATH={params.workdir}/config/bin/htslib-1.16/bin:$PATH;\
          Rscript R/SCimplify10xMultiome_v5_CL.R -i {input.singlecells} -d TRUE -t TRUE -l celltype \
          -o output/hspcMultiomePersad/randomMetacellsByCelltype/g{wildcards.gamma}/ \
          -f -g {wildcards.gamma} -y {params.workdir}/input/hspcMultiomePersad/combined_fragments.tsv.gz"

rule GA_computation_sc_hspc:
  input:
        singlecells = "output/hspcMultiomePersad/singlecells_analysis/seuratWNN.rds",
        motifs =  "input/H13CORE_human_pfm.rds"
  output: "output/hspcMultiomePersad/singlecells_analysis/seurat.multiome.activities.rds"
  singularity: config["sif_file"]
  params: genome = config["hspcMultiomePersad"]["genome"]
  resources:
        mem_mb = 100000
  shell: "Rscript R/compute_activities.R -i {input.singlecells} \
          -o output/hspcMultiomePersad/singlecells_analysis/ \
          -w {threads} -g {params.genome} -u 2000 -d 100 -a ATAC -r -c -p {input.motifs}"


rule GA_computation_mc_hspc:
  input:
        metacells = "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/seurat.multiome.mc.rds",
        motifs =  "input/H13CORE_human_pfm.rds"
  output: "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/seurat.multiome.activities.rds"
  singularity: config["sif_file"]
  params:
        genome = config["hspcMultiomePersad"]["genome"]
  resources:
        mem_mb = 100000
  shell: "Rscript R/compute_activities.R -i {input.metacells} \
          -o output/hspcMultiomePersad/{wildcards.inputMetacells}/g{wildcards.gamma}/ \
          -w {threads} -g {params.genome} -u 2000 -d 100 -a ATAC -r -c -p {input.motifs}"


rule mc_metrics_computation_hspc:
  input:
        singlecells = "output/hspcMultiomePersad/singlecells_analysis/seurat.multiome.activities.rds",
        metacells = "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/seurat.multiome.activities.rds"
  output: "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/seurat.multiome.mcMetrics.rds"
  singularity: config["sif_file"]
  params:
        outdir = "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/",
        python = "/opt/conda/envs/MetacellAnalysisToolkit/bin/python"
  shell: "Rscript R/compute_MC_metrics.R -s {input.singlecells} -o {params.outdir} -m {input.metacells} -n 1:50 -q 2:50 -e {params.python}"


####################################################################################################################################
########################################## Benchmark and Correlations  #############################################################
####################################################################################################################################

rule atacRnaSinglecellAnalysis_hspc:
    input:
        singlecells = "output/hspcMultiomePersad/singlecells_analysis/seurat.multiome.activities.rds",
        motifs =  "input/H13CORE_human_pfm.rds"
    output:
        "output/hspcMultiomePersad/singlecells_analysis/wilcox_rna.rds",
        "output/hspcMultiomePersad/singlecells_analysis/wilcox_motifs.rds",
        "output/hspcMultiomePersad/singlecells_analysis/multimodalMarkers_ttest.rds",
        "output/hspcMultiomePersad/singlecells_analysis/multimodalMarkers_wilcoxonAUC.rds",
        "output/hspcMultiomePersad/singlecells_analysis/CorrTables.rds"
    params:
        outdir = "output/hspcMultiomePersad/singlecells_analysis/",
        genome = config["hspcMultiomePersad"]["genome"],
        python = "/opt/conda/envs/MetacellAnalysisToolkit/bin/python"
    resources:
        mem_mb = 196000
    singularity: config["sif_file"]
    shell: "Rscript R/AtacRnaCorrAnalysis.R -i {input.singlecells} -o {params.outdir} -s {input.singlecells}"

rule atacRnaMetacellAnalysis_hspc:
    input:
        singlecells = "output/hspcMultiomePersad/singlecells_analysis/seurat.multiome.activities.rds",
        metacells = "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/seurat.multiome.activities.rds",
        motifs =  "input/H13CORE_human_pfm.rds"
    output:
        "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/multimodalMarkers_surveyweightedt.rds",
        "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/CorrTables.rds"
    params:
        outdir = "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/",
        genome = config["hspcMultiomePersad"]["genome"]
    resources:
        mem_mb = 100000
    singularity: config["sif_file"]
    shell: "Rscript R/AtacRnaCorrAnalysis.R -i {input.metacells} -o {params.outdir} -s {input.singlecells}"

####################################################################################################################################
################################################ Permutation-null empirical FDR  ###################################################
####################################################################################################################################

rule build_ga_marker_feature_set_hspc:
    input:
        singlecells = "output/hspcMultiomePersad/singlecells_analysis/seurat.multiome.activities.rds"
    output:
        "output/hspcMultiomePersad/singlecells_analysis/celltype_markers_ga_rna.rds",
        "output/hspcMultiomePersad/singlecells_analysis/celltype_markers_ga_rna_groups.rds"
    params:
        outdir = "output/hspcMultiomePersad/singlecells_analysis/"
    singularity: config["sif_file"]
    shell: "Rscript R/buildMarkerFeatureSetCL.R -i {input.singlecells} -o {params.outdir} -l celltype"

rule permutation_null_ga_hspc_sc:
    input:
        singlecells = "output/hspcMultiomePersad/singlecells_analysis/seurat.multiome.activities.rds",
        geneList = "output/hspcMultiomePersad/singlecells_analysis/celltype_markers_ga_rna.rds"
    output:
        "output/hspcMultiomePersad/singlecells_analysis/permutation_null_GA_fixedMarkers.rds",
        "output/hspcMultiomePersad/singlecells_analysis/permutation_null_GA_fixedMarkers_real.csv"
    params:
        outdir = "output/hspcMultiomePersad/singlecells_analysis/"
    singularity: config["sif_file"]
    shell: "Rscript R/permutationNullCorrCL.R -i {input.singlecells} -o {params.outdir} \
            -t GA -n 200 -g {input.geneList} -s 2026"

rule permutation_null_ga_within_celltype_hspc_sc:
    input:
        singlecells = "output/hspcMultiomePersad/singlecells_analysis/seurat.multiome.activities.rds",
        geneList = "output/hspcMultiomePersad/singlecells_analysis/celltype_markers_ga_rna.rds",
        geneGroups = "output/hspcMultiomePersad/singlecells_analysis/celltype_markers_ga_rna_groups.rds"
    output:
        "output/hspcMultiomePersad/singlecells_analysis/permutation_null_GA_fixedMarkers_withinCelltype.rds",
        "output/hspcMultiomePersad/singlecells_analysis/permutation_null_GA_fixedMarkers_withinCelltype_real.csv"
    params:
        outdir = "output/hspcMultiomePersad/singlecells_analysis/"
    singularity: config["sif_file"]
    shell: "Rscript R/permutationNullCorrCL.R -i {input.singlecells} -o {params.outdir} \
            -t GA -n 200 -g {input.geneList} -c {input.geneGroups} -s 2026"

rule permutation_null_ga_hspc:
    input:
        singlecells = "output/hspcMultiomePersad/singlecells_analysis/seurat.multiome.activities.rds",
        metacells = "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/seurat.multiome.activities.rds",
        geneList = "output/hspcMultiomePersad/singlecells_analysis/celltype_markers_ga_rna.rds"
    output:
        "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/permutation_null_GA_fixedMarkers.rds",
        "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/permutation_null_GA_fixedMarkers_real.csv"
    params:
        outdir = "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/"
    singularity: config["sif_file"]
    shell: "Rscript R/permutationNullCorrCL.R -i {input.metacells} -o {params.outdir} \
            -t GA -n 200 -w -g {input.geneList} -s 2026"

rule permutation_null_ga_within_celltype_hspc:
    input:
        singlecells = "output/hspcMultiomePersad/singlecells_analysis/seurat.multiome.activities.rds",
        metacells = "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/seurat.multiome.activities.rds",
        geneList = "output/hspcMultiomePersad/singlecells_analysis/celltype_markers_ga_rna.rds",
        geneGroups = "output/hspcMultiomePersad/singlecells_analysis/celltype_markers_ga_rna_groups.rds"
    output:
        "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/permutation_null_GA_fixedMarkers_withinCelltype.rds",
        "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/permutation_null_GA_fixedMarkers_withinCelltype_real.csv"
    params:
        outdir = "output/hspcMultiomePersad/{inputMetacells}/g{gamma}/"
    singularity: config["sif_file"]
    shell: "Rscript R/permutationNullCorrCL.R -i {input.metacells} -o {params.outdir} \
            -t GA -n 200 -w -g {input.geneList} -c {input.geneGroups} -s 2026"


####################################################################################################################################
########################################## Figures #################################################################################
####################################################################################################################################

rule generate_figures_from_figure3:
  input: "figures/manuscript/final_figures_Rmd/figure_3_intermodality_v2.Rmd",
        "output/pbmcMultiome/singlecells_analysis/seurat.multiome.activities.rds",
        "output/pbmcMultiome/singlecells_analysis/CorrTables.rds",
        "output/hspcMultiomePersad/singlecells_analysis/CorrTables.rds",
        expand("output/pbmcMultiome/{inputMetacells}/g{gamma}/seurat.multiome.activities.rds", gamma = GAMMA, inputMetacells = ["SuperCellMulti","randomMetacells"]),
        expand("output/pbmcMultiome/{inputMetacells}/g{gamma}/CorrTables.rds", gamma = GAMMA, inputMetacells = ['SuperCellMulti',"randomMetacells"]),
        expand("output/hspcMultiomePersad/{inputMetacells}/g{gamma}/seurat.multiome.activities.rds", gamma = GAMMA, inputMetacells = ['SuperCellMulti',"randomMetacells"]),
        expand("output/hspcMultiomePersad/{inputMetacells}/g{gamma}/CorrTables.rds", gamma = GAMMA, inputMetacells = ['SuperCellMulti',"randomMetacells"]),
        expand("output/pbmcMultiome/{inputMetacells}/g{gamma}/multimodalMarkers_surveyweightedt.rds", gamma = GAMMA, inputMetacells = ['SuperCellMulti',"randomMetacells"]),
        "output/pbmcMultiome/singlecells_analysis/multimodalMarkers_mainCellTypes_ttest.rds",
        "output/pbmcMultiome/SuperCellMulti/pando_metrics_summary_p_thresh0.1.RData",
        "output/pbmcMultiome/SuperCellMulti/pando_metrics_summary_p_thresh0.05.RData",
        expand("output/pbmcCiteSeqAtlas/P1_0/{inputMetacells}/g{gamma}/corrTablePearson.csv", gamma = GAMMA, inputMetacells = ["randomMetacells"]),
        expand("output/bmCiteSeq/{inputMetacells}/g{gamma}/corrTablePearson.csv", gamma = GAMMA, inputMetacells = ['SuperCellMulti',"randomMetacells"])
  output: "figures/manuscript/final_figures_Rmd/figure_3_intermodality_v2.html"
  singularity: config["sif_file"]
  shell: "Rscript -e 'rmarkdown::render(\"{input[0]}\")'"

rule generate_figures_from_figureS4:
  input: "figures/manuscript/final_figures_Rmd/figure_S4_intermodality.Rmd",
        "output/hspcMultiomePersad/singlecells_analysis/seurat.multiome.activities.rds",
        expand("output/pbmcCiteSeqAtlas/P1_0/{inputMetacells}/g{gamma}/corrTablePearson.csv", gamma = GAMMA, inputMetacells = ["randomMetacells"]),
        expand("output/hspcMultiomePersad/{inputMetacells}/g{gamma}/CorrTables.rds", gamma = GAMMA, inputMetacells = ['SuperCellMulti',"randomMetacells"]),
        expand("output/hspcMultiomePersad/{inputMetacells}/g{gamma}/seurat.multiome.activities.rds", gamma = GAMMA, inputMetacells = ["SuperCellMulti","randomMetacells"])
  output: "figures/manuscript/final_figures_Rmd/figure_S4_intermodality.html"
  singularity: config["sif_file"]
  shell: "Rscript -e 'rmarkdown::render(\"{input[0]}\")'"

# Updated correlation boxplots (Single-cells / Metacells / Pseudocell /
# Pseudocell's within-cell-type permutations), HSPC multiome.
rule revisions_correlation_boxplot_hspc:
  input:
        markers = "output/hspcMultiomePersad/singlecells_analysis/celltype_markers_ga_rna.rds",
        markerGroups = "output/hspcMultiomePersad/singlecells_analysis/celltype_markers_ga_rna_groups.rds",
        singlecellCorr = "output/hspcMultiomePersad/singlecells_analysis/CorrTables.rds",
        singlecellNull = "output/hspcMultiomePersad/singlecells_analysis/permutation_null_GA_fixedMarkers_withinCelltype.rds",
        metacellsCorr = expand("output/hspcMultiomePersad/SuperCellMulti/g{gamma}/CorrTables.rds", gamma=["10","20","50","75","100","200"]),
        pseudocellCorr = expand("output/hspcMultiomePersad/randomMetacellsByCelltype/g{gamma}/CorrTables.rds", gamma=["10","20","50","75","100","200"]),
        pseudocellNull = expand("output/hspcMultiomePersad/randomMetacellsByCelltype/g{gamma}/permutation_null_GA_fixedMarkers_withinCelltype.rds", gamma=["10","20","50","75","100","200"])
  output:
        stats = "output/tables/GA_RNA_permutation_wilcoxon_comparisons_hspc_simplified.csv",
        boxplot = "pdf_files/revisions/rna_atac_cor_hspc/boxplots_hspc_simplified.pdf",
        boxplot_stats = "pdf_files/revisions/rna_atac_cor_hspc/boxplots_stats_hspc_simplified.pdf",
        rdata = "pdf_files/revisions/rna_atac_cor_hspc/correlation_plot_data_hspc.rdata"
  singularity: config["sif_file"]
  params: workdir = wdir
  shell: "Rscript figures/manuscript/final_figures_Rmd/revisions_correlation_plots_figures_hspc.r {params.workdir}"
