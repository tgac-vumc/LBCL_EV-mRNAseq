###Snakefile for the paired end RNAseq processing of DLBCL samples
## hg 38 was used from https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/latest/hg38.fa.gz &
## https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/genes/hg38.knownGene.gtf.gz
#STAR --runMode genomeGenerate --runThreadN 20 --genomeDir hg38/star --genomeFastaFiles hg38/hg38.fa --sjdbGTFfile hg38/hg38.refGene.gtf
THREADS = 20 # set number of threads to use

## Get sample IDs
import os
run = 'run3'
files = os.listdir('data/' + run)
samples = list()
for file in files:
    ##skip non fastq.gz files and pick only first of paired end
    if run == 'run2' or run == 'run3':
        if file.endswith('_R1.fastq.gz'): #run2&3
            samples.append(file.split('_R1')[0])
    elif run == 'run4':
        if file.endswith('_R1_001.fastq.gz'):
            samples.append(file.split('_R1')[0])

## Define samples with two sequencing runs (only in run2&3)
double_ids = list()
for file in samples:
    if run == 'run3':
        ##Only take L004 samples as they are duplicates
        if file.endswith('L004'):
            double_ids.append((file.split('X7_')[1]).split('_')[0])
    elif run == 'run2':
        print(file)
        ##Only take L003 samples as they are duplicates
        if file.endswith('L003'):
            double_ids.append((file.split('X5_')[1]).split('_')[0])

## remove double samples from samples
single_samples = list()
for file in samples:
    id = (file.split('X7_')[1]).split('_')[0]
    ##Only take sample which don't have multiple seq runs
    if id not in double_ids:
        single_samples.append(file)

## Rule all
rule all:
    input:
        expand('trimmed/{run}/{sample}_trimmed_R2.fastq.gz', sample = samples, run = run),
        expand('umiExtract/{run}/{sample}_umiExtract_R1.fastq.gz', sample = samples, run = run),
        expand('featureCounts/{run}/{sample}_DLBCL_mRNA.counts', sample = single_samples, run = run),
        expand('result/{run}/mRNA_DLBCL_{run}.txt', run = run)

#++++++++++++++++++++++++++++++++++++++++++++++++ 1 Cut adapters  +++++++++++++++++++++++++++++++++++++++++++++++++
## Adapters according to comment from jleehan https://www.biostars.org/p/463741/
rule cutadapters:
    input:
        fastq = 'data/{run}/{sample}_R1.fastq.gz'
    output:
        trimmed_fastq1 = 'trimmed/{run}/{sample}_trimmed_R1.fastq.gz',
        trimmed_fastq2 = 'trimmed/{run}/{sample}_trimmed_R2.fastq.gz'
    params:
        output = 'trimmed/{run}/{sample}_trimmed_R2.fastq.gz data/{run}/{sample}_R1.fastq.gz data/{run}/{sample}_R2.fastq.gz'
    threads: THREADS
    conda:
        'envs/RNAseq.yaml'
    shell:
        """
        cutadapt -m 20 -j {threads} -q 20 -a AGATCGGAAGAG -A AGATCGGAAGAG \
	      -o {output.trimmed_fastq1} \
        -p {params.output}
        """

#++++++++++++++++++++++++++++++++++++++++++++++++ 2 Extract Umis ++++++++++++++++++++++++++++++++++++++++++++++++++
## umi's according to https://www.biostars.org/p/9521670/ & https://nf-co.re/rnaseq/3.18.0/docs/usage/#unique-molecular-identifiers-umi
## Extra { added due to snakemake parsing
rule umiExtract:
    input:
        trimmed_fastq1 = 'trimmed/{run}/{sample}_trimmed_R1.fastq.gz',
        trimmed_fastq2 = 'trimmed/{run}/{sample}_trimmed_R2.fastq.gz'
    output:
        umiExtract_fastq1 = 'umiExtract/{run}/{sample}_umiExtract_R1.fastq.gz',
        umiExtract_fastq2 = 'umiExtract/{run}/{sample}_umiExtract_R2.fastq.gz'
    conda:
        'envs/RNAseq.yaml'
    shell:
        """
        umi_tools extract -I {input.trimmed_fastq1} \
        --extract-method=regex --bc-pattern2='(?P<umi_1>.{{8}})(?P<discard_1>.{{6}})' \
        --read2-in={input.trimmed_fastq2} \
        --stdout={output.umiExtract_fastq1} \
        --read2-out={output.umiExtract_fastq2}
        """

#++++++++++++++++++++++++++++++++++++++++++++++++ 3 STAR alignment ++++++++++++++++++++++++++++++++++++++++++++++++
rule STAR_alignment_single:
    input:
        umiExtract_fastq1 = 'umiExtract/{run}/{sample}_umiExtract_R1.fastq.gz',
        umiExtract_fastq2 = 'umiExtract/{run}/{sample}_umiExtract_R2.fastq.gz'
    output:
        output = 'aligned/{run}/{sample}_Aligned.out.sam'
    threads: THREADS
    params:
        umiExtract_fastq = 'umiExtract/{run}/{sample}_umiExtract_R1.fastq.gz umiExtract/{run}/{sample}_umiExtract_R2.fastq.gz',
        output_dir = 'aligned/{run}/{sample}_',
        tmp_dir = '/tmp/temp_star/temp'
    conda:
        'envs/RNAseq.yaml'
    shell:
        """
        STAR --runThreadN {threads} --genomeDir hg38/star \
        --readFilesIn  {params.umiExtract_fastq} \
        --readFilesCommand zcat \
        --outFileNamePrefix {params.output_dir} \
        --outTmpDir {params.tmp_dir}
        """

#++++++++++++++++++++++++++++++++++++++++++++++++ 4 SAM to sorted indexed BAM ++++++++++++++++++++++++++++++++++++++++++++++++++++
rule SAM_to_BAM:
    input:
        aligned = 'aligned/{run}/{sample}_Aligned.out.sam'
    output:
        aligned_compressed = 'aligned/{run}/{sample}_aligned.bam'
    threads: THREADS
    conda:
        'envs/RNAseq.yaml'
    shell:
        """
        samtools view -@ {threads} -S -b {input.aligned} > {output.aligned_compressed}
        """

rule BAM_to_sorted_BAM:
    input:
        aligned_compressed = 'aligned/{run}/{sample}_aligned.bam'
    output:
        aligned_sorted = 'aligned_sorted/{run}/{sample}_aligned_sorted.bam'
    threads: THREADS
    conda:
        'envs/RNAseq.yaml'
    shell:
        """
        samtools sort -@ {threads} {input.aligned_compressed} \
        -o {output.aligned_sorted}
        """

rule index_sorted_BAM:
    input:
        aligned_sorted = 'aligned_sorted/{run}/{sample}_aligned_sorted.bam'
    output:
        aligned_sorted_indices = 'aligned_sorted/{run}/{sample}_aligned_sorted.bam.bai'
    threads: THREADS
    conda:
        'envs/RNAseq.yaml'
    shell:
        """
        samtools index -@ {threads} -b {input.aligned_sorted}
        """


#++++++++++++++++++++++++++++++++++++++++++++++++ 5 UMI deduplication +++++++++++++++++++++++++++++++++++++++++++++
rule umi_deduplication:
    input:
        aligned_sorted = 'aligned_sorted/{run}/{sample}_aligned_sorted.bam',
        aligned_sorted_indices = 'aligned_sorted/{run}/{sample}_aligned_sorted.bam.bai',
    output:
        aligned_sorted_deduplicated = 'aligned_sorted_dedup/{run}/{sample}_aligned_sorted_dedup.bam'
    conda:
        'envs/RNAseq.yaml'
    shell:
        """
        umi_tools dedup -I {input.aligned_sorted} \
        --paired \
        -S {output.aligned_sorted_deduplicated}
        """

#++++++++++++++++++++++++++++++++++++++++++++++++ 6 Feature counts ++++++++++++++++++++++++++++++++++++++++++++++++
rule featurecounts:
    input:
        aligned_sorted_deduplicated = 'aligned_sorted_dedup/{run}/{sample}_aligned_sorted_dedup.bam'
    output:
        featurecounts = 'featureCounts/{run}/{sample}_DLBCL_mRNA.counts'
    threads: THREADS
    conda:
        'envs/RNAseq.yaml'
    shell:
        """
        featureCounts -F GTF -s2 -p --countReadPairs  -T {threads} -g gene_name -a hg38/hg38.refGene.gtf \
        -o {output.featurecounts} {input.aligned_sorted_deduplicated}
        """

#++++++++++++++++++++++++++++++++++++++++++++++++ 7 Combine counts ++++++++++++++++++++++++++++++++++++++++++++++++
rule Combine_counts:
    input:
        featurecounts_dir = 'featureCounts/{run}/',
        renaming_table = 'result/{run}/Project_report_DLBCL_Sequencing.csv'
    output:
        count_table = 'result/{run}/mRNA_DLBCL_{run}.txt'
    shell:
        """
        Rscript scripts/Combine_counts.R \
        -i {input.featurecounts_dir} \
        -r {input.renaming_table} \
        -o {output.count_table}
        """
