# This function returns all the index files for the input bam files.
# It is used in the "input" of the following rule.
def get_input_bai(lists):
    bai = expand("{list}.bai", list = lists)
    return bai

# This rule involves two separate steps from ANGSD. First, it accomplishes SNP Calling with the bam files,
# and then uses the "sites" method to output the snp indices for each chromosome (i.e. snp_list.idx).
# Detailed description on SNP Calling in ANGSD could be found on this webpage: http://www.popgen.dk/angsd/index.php/SNP_calling.
# Detailed description on "sites" method in ANGSD could be found on this webpage: http://www.popgen.dk/angsd/index.php/Sites.
rule snp_calling_global:
    input:
        ref = REFERENCE,
        fai = REFERENCE + ".fai",
        bamlist = "bamlists/all.list",
        bai = get_input_bai(ALL_BAMS),
        depth_filter = "angsd/get_depth_global/depth_filter.tsv"
    output:
        expand("angsd/snp_calling_global/{{chr}}.{ext}",
               ext = [ "arg", "beagle.gz", "covMat", "depthGlobal", "depthSample", "ibs.gz", "ibsMat", "mafs.gz", "pos.gz", "snp_list", "snp_list.idx", "snp_list.bin" ]),
        touch("angsd/snp_calling_global/{chr}.done")
    threads:
        8
    params:
        outprefix = lambda wc: "angsd/snp_calling_global/{wc.chr}",
        gl_model = "-GL " + str(config["gl_model"]),
        static= "-doGlf 2 -doMaf 1 -doMajorMinor 1 -doDepth 1 -doCounts 1 -maxDepth 100000 -dumpCounts 1 -doIBS 1 -makematrix 1 -doCov 1 -remove_bads 1 -only_proper_pairs 1",
        minq = f"-minQ {MINQ}",
        minmapq = f"-minMapQ {MINMAPQ}",
        minind_proportion = config["snp_calling_global"]["minind_proportion"],
        mindepthind = "-setMinDepthInd {MINDEPTHIND}",
        minmaf = f"-minMaf {MINMAF}",
        pval = "-SNP_pval " + str(config["snp_calling_global"]["pval"]),
        extra = config["snp_calling_global"]["extra"]
    log: "angsd/snp_calling_global/{chr}.log"
    conda: "../envs/angsd.yaml"
    shell:
        '''
        MINDP=`cat {input.depth_filter} | tail -n 1 | cut -f 1`
        MAXDP=`cat {input.depth_filter} | tail -n 1 | cut -f 2`
        NIND=`cat {input.bamlist} | wc -l`
        MININD_PROPORTION={params.minind_proportion}
        MININD=`awk -v x="$NIND" -v y="$MININD_PROPORTION" 'BEGIN {{ z = int(x * y); print z }}'`
        mkdir -p angsd/snp_calling_global/
        angsd \
            -bam {input.bamlist} -ref {input.ref} -P {threads} -out {params.outprefix} -r {wildcards.chr} \
            {params.gl_model} -setMinDepth $MINDP -setMaxDepth $MAXDP -minInd $MININD {params.mindepthind} \
            {params.pval} {params.minmaf} {params.minq} {params.minmapq} {params.static} {params.extra} 2> {log}
        gunzip -c {params.outprefix}.mafs.gz | cut -f 1,2,3,4 | tail -n +2 > {params.outprefix}.snp_list
        angsd sites index {params.outprefix}.snp_list
        '''
