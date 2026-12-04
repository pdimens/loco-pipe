# This rule is to create a global bamlist from the sample table. (By "global", we mean every sample listed in the sample table is being included) 
rule get_bamlist_global:
  input: 
    tsv_file = SAMPLE_TABLE_PATH
  output: 
    outfile = "bamlists/all.list"
  params:
    basedir = BASEDIR
  run:
    import pandas as pd
    # Read the TSV file into a DataFrame
    df = pd.read_csv(input.tsv_file, sep='\t')
        # Access the 'bam' column
    bam_column = df['bam']
    # Write the 'bam' column to a text file
    with open(output.outfile, 'w') as txt_file:
        for value in bam_column:
            txt_file.write(str(value) + '\n')

# This rule is to create a bamlist per population from the sample table. (By "local", we mean that we separate samples by population) 
rule get_bamlist_local:
  input: 
    tsv_file = SAMPLE_TABLE_PATH
  params:
    basedir = BASEDIR,
    grouping = POP_L1_COLNAME
  output:
    expand("bamlists/{population}.list", population = POP_L1)
  run:
    import pandas as pd
    df = pd.read_csv(input.tsv_file, sep='\t')
    for i in pd.unique(pd.Series(df[params.grouping])):
        new_df = df[df[params.grouping]==i]["bam"]
        with open(f"bamlists/{i}.list", "w") as txt_file:
            for each_row in new_df:
                txt_file.write( str(each_row) + '\n')

rule index_bam:
  input: 
    "{bam}"
  output: 
    "{bam}.bai"
  conda:
    "../envs/samtools.yaml"
  shell:
    "samtools index {input}"
  
# This rule extract the first column of the chromosome table to form a chromosome list. The resulting chromosome list is used to 
# restrict analyses to a predetermined set of chromosomes for certain analyses (e.g. heterozygosity estimation)
rule get_chr_list:
  input: 
      CHR_TABLE_PATH
  output:
      "workflow/chr_list.txt",
  shell:
      "cut -f 1 {input} > {output}"
