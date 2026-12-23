INPUT_DIR = config["prefrontalCortexMultiome"]["input_dir"]
OUTPUT_DIR = config["prefrontalCortexMultiome"]["output_dir"]

rule download_data:
    output: 
        rna_h5ad = INPUT_DIR + "/final_rna_data.h5ad",
        atac_h5ad =  INPUT_DIR + "/final_atac_data.h5ad"
    params: 
        rna_url = config["prefrontalCortexMultiome"]["url_rna"],
        atac_url = config["prefrontalCortexMultiome"]["url_atac"]
    shell: 
        "cd {params.input_dir} && wget {params.rna_url} && wget {params.atac_url}"
        
rule run_multiome_supercell2_unsup:
    input: 
        script = "snakemakeWorkflows/prefrontalCortexMultiome/R/run_multiome_supercell2.R",
        functions = "snakemakeWorkflows/prefrontalCortexMultiome/R/functions/tools.r",
        rna_h5ad = INPUT_DIR + "/final_rna_data.h5ad",
        atac_h5ad =  INPUT_DIR + "/final_atac_data.h5ad"
    params: 
        outdir = OUTPUT_DIR + "/{n_smps}_samples/metacells/",
        python = config["prefrontalCortexMultiome"]["python"],
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    output: 
        OUTPUT_DIR + "/{n_smps}_samples/metacells/multiome_membership.qs2",
        OUTPUT_DIR + "/{n_smps}_samples/metacells/multiome_sample_ids.qs2",
        OUTPUT_DIR + "/{n_smps}_samples/metacells/multiome_keep_peaks.qs2",
        OUTPUT_DIR + "/{n_smps}_samples/metacells/multiome_atac_feature_counts.qs2"
    benchmark:
        OUTPUT_DIR + "/{n_smps}_samples/metacells/run_multiome_supercell2.txt"
    shell:
        """
        Rscript {input.script}  \
            --rna-h5ad {input.rna_h5ad} --atac-h5ad {input.atac_h5ad} \
            --output-dir {params.outdir} \
            --python {params.python} \
            --functions {input.functions} \
            --n-samples {wildcards.n_smps} \
            --min-peak-fraction 0.05 \
            --cache-threads 6
        """

rule run_multiome_integration_RNA_STACAS_unsup:
    input:
        sample_ids = OUTPUT_DIR + "/{n_smps}_samples/metacells/multiome_sample_ids.qs2",
        script = "snakemakeWorkflows/prefrontalCortexMultiome/R/run_multiome_integration_RNA_STACAS.R",
        functions = "snakemakeWorkflows/prefrontalCortexMultiome/R/functions/tools.r",
        integration_functions = "snakemakeWorkflows/prefrontalCortexMultiome/R/integration_method_functions.r"
    params:
        outdir = OUTPUT_DIR + "/{n_smps}_samples/RNA/",
        metacell_dir = OUTPUT_DIR + "/{n_smps}_samples/metacells/sample_cache" 
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    output:
        OUTPUT_DIR + "/{n_smps}_samples/RNA/multiome_RNA_integrated.qs2"
    resources:  
        mem_mb=lambda wildcards: 6000 + 0.25 * int(wildcards.n_smps) * 1000
    benchmark:
        OUTPUT_DIR + "/{n_smps}_samples/RNA/run_multiome_integration_RNA_STACAS.txt"
    shell:
        """
        Rscript {input.script}  \
           --input-metacell-dir {params.metacell_dir} \
           --output-dir {params.outdir} --samples {input.sample_ids} \
           --n-core-samples 10 \
           --cache-threads 6 \
           --functions {input.functions} \
           --integration-r-fun {input.integration_functions}
       """


rule run_multiome_integration_ATAC_SignacRLSI_unsup:
    input:
        sample_ids = OUTPUT_DIR + "/{n_smps}_samples/metacells/multiome_sample_ids.qs2",
        script = "snakemakeWorkflows/prefrontalCortexMultiome/R/run_multiome_integration_ATAC_SignacRLSI.R",
        functions = "snakemakeWorkflows/prefrontalCortexMultiome/R/functions/tools.r",
        memb = OUTPUT_DIR + "/{n_smps}_samples/metacells/multiome_membership.qs2",
        peak_sc_csv=OUTPUT_DIR + "/single_cells/peak_statistics.csv"
    params:
        outdir = OUTPUT_DIR + "/{n_smps}_samples/ATAC/",
        metacell_dir = OUTPUT_DIR + "/{n_smps}_samples/metacells/sample_cache"
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    output:
        OUTPUT_DIR + "/{n_smps}_samples/ATAC/multiome_ATAC_integrated.qs2"
    resources:
                mem_mb=lambda wildcards: 48000+ 0.25 * int(wildcards.n_smps) * 1000
    benchmark:
        OUTPUT_DIR + "/{n_smps}_samples/ATAC/run_multiome_integration_ATAC_SignacRLSI.txt"
    shell:
        """
        Rscript {input.script}  \
           --input-metacell-dir {params.metacell_dir} \
           --memberships {input.memb} --min-peak-fraction 0.05 \
           --sc-features {input.peak_sc_csv} \
           --output-dir {params.outdir} --samples {input.sample_ids} \
           --n-core-samples 10 \
           --cache-threads 6 \
           --functions {input.functions} 
       """



rule run_multiome_integration_WNN_final_unsup:
    input:
        rna_integrated = OUTPUT_DIR + "/{n_smps}_samples/RNA/multiome_RNA_integrated.qs2",
        atac_integrated = OUTPUT_DIR + "/{n_smps}_samples/ATAC/multiome_ATAC_integrated.qs2",
        script = "snakemakeWorkflows/prefrontalCortexMultiome/R/run_multiome_integration_WNN_final.R",
        functions = "snakemakeWorkflows/prefrontalCortexMultiome/R/functions/tools.r"
    params:
        outdir = OUTPUT_DIR + "/{n_smps}_samples/WNN/",
        rna_reduc = "unsup_STACAS",
        atac_reduc= "unsup_SignacRLSI"
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    output:
        OUTPUT_DIR + "/{n_smps}_samples/WNN/multiome_integrated.qs2"
    resources:
        mem_mb=lambda wildcards: 16000 +  int(wildcards.n_smps) * 500
    benchmark:
        OUTPUT_DIR + "/{n_smps}_samples/WNN/run_multiome_integration_WNN_final.txt"
    shell:
       """
       Rscript {input.script} \
          --rna-integrated {input.rna_integrated} \
          --atac-integrated {input.atac_integrated} \
          --rna-reduc {params.rna_reduc} \
          --atac-reduc {params.atac_reduc} \
          --output-dir {params.outdir} \
          --functions {input.functions} 
       """




rule compute_peak_statistics:
    input:
        h5ad=INPUT_DIR + "/final_atac_data.h5ad"
    output:
        csv=OUTPUT_DIR + "/single_cells/peak_statistics.csv"
    params:
        python = config["prefrontalCortexMultiome"]["python"]
    log:
        "logs/compute_peak_statistics.log"
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    benchmark:
        OUTPUT_DIR + "/compute_peak_statistics.txt"
    script:
        "python/compute_peak_statistics.py" 


rule run_multiome_supercell2_sup:
    input: 
        script = "snakemakeWorkflows/prefrontalCortexMultiome/R/run_multiome_supercell2.R",
        functions = "snakemakeWorkflows/prefrontalCortexMultiome/R/functions/tools.r",
        rna_h5ad = INPUT_DIR + "/final_rna_data.h5ad",
        atac_h5ad =  INPUT_DIR + "/final_atac_data.h5ad"
    params: 
        outdir = OUTPUT_DIR + "/{n_smps}_samples_sup/metacells/",
        python = config["prefrontalCortexMultiome"]["python"],
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    output: 
        OUTPUT_DIR + "/{n_smps}_samples_sup/metacells/multiome_membership.qs2",
        OUTPUT_DIR + "/{n_smps}_samples_sup/metacells/multiome_sample_ids.qs2",
        OUTPUT_DIR + "/{n_smps}_samples_sup/metacells/multiome_keep_peaks.qs2",
        OUTPUT_DIR + "/{n_smps}_samples_sup/metacells/multiome_atac_feature_counts.qs2"
    benchmark:
        OUTPUT_DIR + "/{n_smps}_samples_sup/metacells/run_multiome_supercell2.txt"
    shell:
        """
        Rscript {input.script}  \
            --rna-h5ad {input.rna_h5ad} --atac-h5ad {input.atac_h5ad} \
            --output-dir {params.outdir} \
            --label-col cell_type \
            --python {params.python} \
            --functions {input.functions} \
            --n-samples {wildcards.n_smps} \
            --min-peak-fraction 0.05 \
            --cache-threads 6
        """

rule run_multiome_integration_RNA_STACAS_sup:
    input:
        sample_ids = OUTPUT_DIR + "/{n_smps}_samples_sup/metacells/multiome_sample_ids.qs2",
        script = "snakemakeWorkflows/prefrontalCortexMultiome/R/run_multiome_integration_RNA_STACAS.R",
        functions = "snakemakeWorkflows/prefrontalCortexMultiome/R/functions/tools.r",
        integration_functions = "snakemakeWorkflows/prefrontalCortexMultiome/R/integration_method_functions.r"
    params:
        outdir = OUTPUT_DIR + "/{n_smps}_samples_sup/RNA/",
        metacell_dir = OUTPUT_DIR + "/{n_smps}_samples_sup/metacells/sample_cache" 
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    output:
        OUTPUT_DIR + "/{n_smps}_samples_sup/RNA/multiome_RNA_integrated.qs2"
    resources:  
        mem_mb=lambda wildcards: 6000 + 0.25 * int(wildcards.n_smps) * 1000
    benchmark:
        OUTPUT_DIR + "/{n_smps}_samples_sup/RNA/run_multiome_integration_RNA_STACAS.txt"
    shell:
        """
        Rscript {input.script}  \
           --input-metacell-dir {params.metacell_dir} \
           --output-dir {params.outdir} --samples {input.sample_ids} \
           --label-col cell_type \
           --n-core-samples 10 \
           --cache-threads 6 \
           --functions {input.functions} \
           --integration-r-fun {input.integration_functions}
       """


rule run_multiome_integration_ATAC_SignacRLSI_sup:
    input:
        sample_ids = OUTPUT_DIR + "/{n_smps}_samples_sup/metacells/multiome_sample_ids.qs2",
        script = "snakemakeWorkflows/prefrontalCortexMultiome/R/run_multiome_integration_ATAC_SignacRLSI.R",
        functions = "snakemakeWorkflows/prefrontalCortexMultiome/R/functions/tools.r",
        memb = OUTPUT_DIR + "/{n_smps}_samples_sup/metacells/multiome_membership.qs2",
        peak_sc_csv=OUTPUT_DIR + "/single_cells/peak_statistics.csv"
    params:
        outdir = OUTPUT_DIR + "/{n_smps}_samples_sup/ATAC/",
        metacell_dir = OUTPUT_DIR + "/{n_smps}_samples_sup/metacells/sample_cache"
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    output:
        OUTPUT_DIR + "/{n_smps}_samples_sup/ATAC/multiome_ATAC_integrated.qs2"
    resources:
                mem_mb=lambda wildcards: 48000+ 0.25 * int(wildcards.n_smps) * 1000
    benchmark:
        OUTPUT_DIR + "/{n_smps}_samples_sup/ATAC/run_multiome_integration_ATAC_SignacRLSI.txt"
    shell:
        """
        Rscript {input.script}  \
           --input-metacell-dir {params.metacell_dir} \
           --memberships {input.memb} --min-peak-fraction 0.05 \
           --sc-features {input.peak_sc_csv} \
           --output-dir {params.outdir} --samples {input.sample_ids} \
           --label-col cell_type \
           --n-core-samples 10 \
           --cache-threads 6 \
           --functions {input.functions} 
       """


rule run_multiome_integration_WNN_final_sup:
    input:
        rna_integrated = OUTPUT_DIR + "/{n_smps}_samples_sup/RNA/multiome_RNA_integrated.qs2",
        atac_integrated = OUTPUT_DIR + "/{n_smps}_samples_sup/ATAC/multiome_ATAC_integrated.qs2",
        script = "snakemakeWorkflows/prefrontalCortexMultiome/R/run_multiome_integration_WNN_final.R",
        functions = "snakemakeWorkflows/prefrontalCortexMultiome/R/functions/tools.r"
    params:
        outdir = OUTPUT_DIR + "/{n_smps}_samples_sup/WNN/",
        rna_reduc = "semisup_STACAS",
        atac_reduc= "sup_SignacRLSI"
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    output:
        OUTPUT_DIR + "/{n_smps}_samples_sup/WNN/multiome_integrated.qs2"
    resources:
        mem_mb=lambda wildcards: 16000 +  int(wildcards.n_smps) * 500
    benchmark:
        OUTPUT_DIR + "/{n_smps}_samples_sup/WNN/run_multiome_integration_WNN_final.txt"
    shell:
       """
       Rscript {input.script} \
          --rna-integrated {input.rna_integrated} \
          --atac-integrated {input.atac_integrated} \
          --rna-reduc {params.rna_reduc} \
          --atac-reduc {params.atac_reduc} \
          --output-dir {params.outdir} \
          --functions {input.functions} 
       """

###############################################################################
######################### Benchmark ###########################################
 ##############################################################################
rule run_multiome_ATAC_baseline_benchmark:
    input:
        sc_anno = INPUT_DIR + "/final_rna_data.h5ad",
        atac_integrated = OUTPUT_DIR + "/{n_smps}_{mode}/WNN/multiome_integrated.qs2",
        script = "snakemakeWorkflows/prefrontalCortexMultiome/R/Benchmark_atlas_metacells.R",
        memberships = OUTPUT_DIR + "/{n_smps}_{mode}/metacells/multiome_membership.qs2",
    params:
        outdir = OUTPUT_DIR + "/{n_smps}_{mode}/ATAC/",
        atac_reduc= "lsi",
        python = config["prefrontalCortexMultiome"]["python"],
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    output:
        OUTPUT_DIR + "/{n_smps}_{mode}/ATAC/lsi_bench_res.csv"

    benchmark:
        OUTPUT_DIR + "/{n_smps}_{mode}/ATAC/lsi_bench_res.txt"
    shell:
       """
       Rscript {input.script} \
          --input {input.atac_integrated} \
          --memberships {input.memberships} \
          --anno {input.sc_anno} \
          --reduction {params.atac_reduc} \
          --outdir {params.outdir} \
          --assay ATAC \
          --python {params.python}
       """
       
rule run_multiome_ATAC_integration_benchmark_sup:
    input:
        sc_anno = INPUT_DIR + "/final_rna_data.h5ad",
        atac_integrated = OUTPUT_DIR + "/{n_smps}_samples_sup/WNN/multiome_integrated.qs2",
        script = "snakemakeWorkflows/prefrontalCortexMultiome/R/Benchmark_atlas_metacells.R",
        memberships = OUTPUT_DIR + "/{n_smps}_samples_sup/metacells/multiome_membership.qs2"
    params:
        outdir = OUTPUT_DIR + "/{n_smps}_samples_sup/ATAC/",
        atac_reduc= "sup_SignacRLSI",
        python = config["prefrontalCortexMultiome"]["python"],
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    output:
        OUTPUT_DIR + "/{n_smps}_samples_sup/ATAC/sup_SignacRLSI_bench_res.csv"

    benchmark:
        OUTPUT_DIR + "/{n_smps}_samples_sup/ATAC/sup_SignacRLSI_bench_res.txt"
    shell:
       """
       Rscript {input.script} \
          --input {input.atac_integrated} \
          --memberships {input.memberships} \
          --anno {input.sc_anno} \
          --reduction {params.atac_reduc} \
          --outdir {params.outdir} \
          --assay ATAC \
          --python {params.python}
       """
       
rule run_multiome_ATAC_integration_benchmark_unsup:
    input:
        sc_anno = INPUT_DIR + "/final_rna_data.h5ad",
        atac_integrated = OUTPUT_DIR + "/{n_smps}_samples/WNN/multiome_integrated.qs2",
        script = "snakemakeWorkflows/prefrontalCortexMultiome/R/Benchmark_atlas_metacells.R",
        memberships = OUTPUT_DIR + "/{n_smps}_samples/metacells/multiome_membership.qs2"
    params:
        outdir = OUTPUT_DIR + "/{n_smps}_samples/ATAC/",
        atac_reduc= "unsup_SignacRLSI",
        python = config["prefrontalCortexMultiome"]["python"],
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    output:
        OUTPUT_DIR + "/{n_smps}_samples/ATAC/unsup_SignacRLSI_bench_res.csv"

    benchmark:
        OUTPUT_DIR + "/{n_smps}_samples/ATAC/unsup_SignacRLSI_bench_res.txt"
    shell:
       """
       Rscript {input.script} \
          --input {input.atac_integrated} \
          --memberships {input.memberships} \
          --anno {input.sc_anno} \
          --reduction {params.atac_reduc} \
          --outdir {params.outdir} \
          --assay ATAC \
          --python {params.python}
       """
       
###############################################################################       
      
rule run_multiome_RNA_baseline_benchmark:
    input:
        sc_anno = INPUT_DIR + "/final_rna_data.h5ad",
        rna_integrated = OUTPUT_DIR + "/{n_smps}_{mode}/WNN/multiome_integrated.qs2",
        script = "snakemakeWorkflows/prefrontalCortexMultiome/R/Benchmark_atlas_metacells.R",
        memberships = OUTPUT_DIR + "/{n_smps}_{mode}/metacells/multiome_membership.qs2"
    params:
        outdir = OUTPUT_DIR + "/{n_smps}_{mode}/RNA/",
        rna_reduc= "pca",
        python = config["prefrontalCortexMultiome"]["python"],
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    output:
        OUTPUT_DIR + "/{n_smps}_{mode}/RNA/pca_bench_res.csv"

    benchmark:
        OUTPUT_DIR + "/{n_smps}_{mode}/RNA/pca_bench_res.txt"
    shell:
       """
       Rscript {input.script} \
          --input {input.rna_integrated} \
          --memberships {input.memberships} \
          --anno {input.sc_anno} \
          --reduction {params.rna_reduc} \
          --outdir {params.outdir} \
          --assay RNA \
          --python {params.python}
       """
       
rule run_multiome_RNA_integration_benchmark_sup:
    input:
        sc_anno = INPUT_DIR + "/final_rna_data.h5ad",
        rna_integrated = OUTPUT_DIR + "/{n_smps}_samples_sup/WNN/multiome_integrated.qs2",
        script = "snakemakeWorkflows/prefrontalCortexMultiome/R/Benchmark_atlas_metacells.R",
        memberships = OUTPUT_DIR + "/{n_smps}_samples_sup/metacells/multiome_membership.qs2"
    params:
        outdir = OUTPUT_DIR + "/{n_smps}_samples_sup/RNA/",
        rna_reduc= "semisup_STACAS",
        python = config["prefrontalCortexMultiome"]["python"],
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    output:
        OUTPUT_DIR + "/{n_smps}_samples_sup/RNA/semisup_STACAS_bench_res.csv"

    benchmark:
        OUTPUT_DIR + "/{n_smps}_samples_sup/RNA/semisup_STACAS_bench_res.txt"
    shell:
       """
       Rscript {input.script} \
          --input {input.rna_integrated} \
          --memberships {input.memberships} \
          --anno {input.sc_anno} \
          --reduction {params.rna_reduc} \
          --outdir {params.outdir} \
          --assay RNA \
          --python {params.python}
       """
       
rule run_multiome_RNA_integration_benchmark_unsup:
    input:
        sc_anno = INPUT_DIR + "/final_rna_data.h5ad",
        rna_integrated = OUTPUT_DIR + "/{n_smps}_samples/WNN/multiome_integrated.qs2",
        script = "snakemakeWorkflows/prefrontalCortexMultiome/R/Benchmark_atlas_metacells.R",
        memberships = OUTPUT_DIR + "/{n_smps}_samples/metacells/multiome_membership.qs2"
    params:
        outdir = OUTPUT_DIR + "/{n_smps}_samples/RNA/",
        rna_reduc= "unsup_STACAS",
        python = config["prefrontalCortexMultiome"]["python"],
    singularity:
        config["prefrontalCortexMultiome"]["sif"]
    output:
        OUTPUT_DIR + "/{n_smps}_samples/RNA/unsup_STACAS_bench_res.csv"

    benchmark:
        OUTPUT_DIR + "/{n_smps}_samples/RNA/unsup_STACAS_bench_res.txt"
    shell:
       """
       Rscript {input.script} \
          --input {input.rna_integrated} \
          --memberships {input.memberships} \
          --anno {input.sc_anno} \
          --reduction {params.rna_reduc} \
          --outdir {params.outdir} \
          --assay RNA \
          --python {params.python}
       """



rule report:
    input:
            expand(OUTPUT_DIR+"/{n_smps}_samples/WNN/multiome_integrated.qs2",n_smps = [357,200,100,50,10]),
            expand(OUTPUT_DIR+"/{n_smps}_samples_sup/WNN/multiome_integrated.qs2",n_smps = [357,200,100,50,10]),
            expand(OUTPUT_DIR + "/{n_smps}_{mode}/RNA/{reduc}_bench_res.csv",n_smps = [357],reduc = ["pca"],mode = ["samples","samples_sup"]),
            expand(OUTPUT_DIR + "/{n_smps}_{mode}/ATAC/{reduc}_bench_res.csv",
                    n_smps = [357],reduc = ["lsi"],mode = ["samples","samples_sup"]),
            OUTPUT_DIR + "/357_samples/RNA/unsup_STACAS_bench_res.csv",
            OUTPUT_DIR + "/357_samples_sup/RNA/semisup_STACAS_bench_res.csv",
            OUTPUT_DIR + "/357_samples/ATAC/unsup_SignacRLSI_bench_res.csv",
            OUTPUT_DIR + "/357_samples_sup/ATAC/sup_SignacRLSI_bench_res.csv"
    output: "reports/prefrontalCortexMultiome/prefrontalCortexMultiome_analysis.html"
    shell:
        """
        touch {output}
        """





