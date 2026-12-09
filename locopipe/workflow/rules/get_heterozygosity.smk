# This rule calls a two-step process in ANGSD. It first uses "doSaf" method to outputs 4 filetypes listed in 
# the "ext" for each sample across all chromosomes. It then runs the "realSFS" sub-module with the newly generated 
# .saf.idx file to estimate the site frequency spectrum (SFS), which is outputted in the .sfs file. 
# The global estimate of heterozygosity for each sample can be easily calculated from the SFS according to this webpage:
# http://www.popgen.dk/angsd/index.php/Heterozygosity.
rule get_heterozygosity:
    input:
        ref = REFERENCE,
        fai = REFERENCE + ".fai",
        bam = lambda wildcards: BAM_DICT[wildcards.id],
        site_list = "angsd/get_depth_global/combined.site_list",
        site_list_idx = "angsd/get_depth_global/combined.site_list.idx",
        chr_list = "workflow/chr_list.txt",
    output:
        dosaf = expand("angsd/heterozygosity/{{id}}.{ext}", ext = ["saf.pos.gz", "saf.idx", "saf.gz", "arg"]),
        realsfs = "angsd/heterozygosity/{id}.sfs",
        done =touch("angsd/heterozygosity/{id}.done")
    params:
        outdir =  lambda wc: f"angsd/heterozygosity/{wc.id}",
        gl_model = "-GL " + str(config["gl_model"]),
        minq = f"-minQ {MINQ}",
        minmapq = f"-minmapq {MINMAPQ}",
        static = "-doSaf 1 -remove_bads 1 -only_proper_pairs 1",
        dosaf_extra = config["get_heterozygosity"]["dosaf_extra"],
        ref_type = config["ref_type"],
        realsfs_extra = config["get_heterozygosity"]["realsfs_extra"],
    threads: THREADS
    log: 
        dosaf = "angsd/heterozygosity/dosaf_{id}.log",
        realsfs = "angsd/heterozygosity/realsfs_{id}.log"
    conda: "../envs/angsd.yaml"
    shell:
        '''
        mkdir -p {params.outdir}
        cd {params.outdir}
        
        ## Get saf file
        angsd -P {threads} -i {input.bam} -anc {input.ref} -ref {input.ref} -sites {input.site_list}  -rf {input.chr_list} \
        {params.static} -out {params.outdir} {params.gl_model} {params.minq} {params.minmapq} {params.dosaf_extra} &> {log.dosaf}
        
        ## Get SFS from saf
        realSFS -out {params.outdir}.saf.idx -cores {threads} -fold {params.ref_type} {params.realsfs_extra} > {output.realsfs} 2> {log.realsfs}
        '''

rule plot_heterozygosity:
    input:
        done=expand("angsd/heterozygosity/{id}.done", id=ALL_SAMPLES),
    output:
        table="angsd/heterozygosity/heterozygosity.tsv",
        plot="figures/heterozygosity/heterozygosity.png",
        done=touch("figures/heterozygosity/heterozygosity.done"),
    params:
        rscript=config["scriptdir"] + "/plot_heterozygosity.R",
        indir="angsd/heterozygosity",
        outdir="figures/heterozygosity",
        sample_table_path="workflow/" + config["sample_table"],
        color_by=POP_L1_COLNAME
    threads: 1
    log: "angsd/heterozygosity/plot_heterozygosity.log"
    conda:
        "../envs/r.yaml" 
    shell:
        '''
        mkdir -p {params.outdir}
        Rscript --vanilla {params} &> {log}
        '''
