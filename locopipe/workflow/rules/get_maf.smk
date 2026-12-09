# This rule takes in population-specific bamlists and then estimate allele frequencies at each SNP location without subsetting. It will also output population-specific genotype likelihood in Beagle format and site allele frequency likelihoods.
rule get_maf:
    input:
        ref= REFERENCE,
        fai= REFERENCE+".fai",
        bamlist="bamlists/{population}.list",
        site_list="angsd/snp_calling_global/{chr}.snp_list"
    output:
        expand("angsd/get_maf/{{population}}.{{chr}}.{ext}",
               ext=[ "arg", "beagle.gz", "covMat", "ibs.gz", "ibsMat", "mafs.gz", "pos.gz", "saf.gz", "saf.idx", "saf.pos.gz" ]),
        touch("angsd/get_maf/{population}.{chr}.done")
    threads:
        THREADS
    params:
        outdir = lambda wc: f"angsd/get_maf/{wc.population}.{wc.chr}",
        gl_model ="-GL " + str(config["gl_model"]),
        minq = f"-minQ {MINQ}",
        minmapq = f"-minMapQ {MINMAPQ}",
        minind = f"-minInd {MININD}",
        mindepthind = f"-setMinDepthInd {MINDEPTHIND}",
        static = "-doCounts 1 -dumpCounts 1 -doGlf 2 -doMaf 1 -doSaf 1 -doMajorMinor 3 -doIBS 1 -makematrix 1 -doCov 1 -remove_bads 1 -only_proper_pairs 1",
        extra = config["get_maf"]["extra"]
    log: "angsd/get_maf/{population}.{chr}.log"
    conda: "../envs/angsd.yaml"
    shell:
        '''
        mkdir -p {params.outdir}
        angsd -bam {input.bamlist} -anc {input.ref} -P {threads} -sites {input.site_list} -r {wildcards.chr} {params} 2> {log}
        '''
