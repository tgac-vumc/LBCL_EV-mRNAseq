###Snakefile for the paired end RNAseq processing of DLBCL samples
## hg 38 was used from https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/latest/hg38.fa.gz &
## https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/genes/hg38.knownGene.gtf.gz
#STAR --runMode genomeGenerate --runThreadN 20 --genomeDir hg38/star --genomeFastaFiles hg38/hg38.fa --sjdbGTFfile hg38/hg38.refGene.gtf
import os
import re
from collections import defaultdict

## functions to get correct lane/read combinations for each sample
## NOTE: these must return real lists of individual file paths (not
## comma-joined strings) so Snakemake can resolve each one as a distinct
## input file in the DAG. The comma-joining for STAR's --readFilesIn is
## done separately in `params`, only for the shell command itself.
def get_star_reads_r1(wildcards):
    lanes = samples[wildcards.sample]
    return [
        "umiExtract/" + wildcards.run + "/" + lanes[l] + "_umiExtract_R1.fastq.gz"
        for l in sorted(lanes)
    ]

def get_star_reads_r2(wildcards):
    lanes = samples[wildcards.sample]
    return [
        "umiExtract/" + wildcards.run + "/" + lanes[l] + "_umiExtract_R2.fastq.gz"
        for l in sorted(lanes)
    ]

THREADS = 20 # set number of threads to use
run = 'run4'

## Get sample IDs
# sample_id -> lane -> prefix
samples = defaultdict(dict)
for f in os.listdir("data/" + run):
  if not f.endswith("_R1.fastq.gz"):
    continue
  basename = f[:-len("_R1.fastq.gz")]
  parts = basename.split("_")
  if run == 'run4':
    # Example:
    # ERG-851_S422_L007_R1.fastq
    sample = parts[0]
    lane = parts[1]
    samples[sample][lane] = basename
  else:
    # Example:
    # HVFTHDSX7_105923-001-050_AGTTATGC-AAGTAATC_L002
    prefix = parts[0]
    sample = "_".join(parts[1:3])
    lane = parts[-1]
    samples[sample][lane] = basename

sample_ids = sorted(samples.keys())

## Get all fastqs for cutadapt and umiextract
all_fastqs = []

for sample in samples.values():
    all_fastqs.extend(sample.values())

## Wildcard constraints:
## - `lane_sample` only ever matches a lane-level basename (rules 1-2, per fastq file)
## - `sample` only ever matches an actual sample id from the dict (rules 3-7, per merged sample)
## Keeping these as two distinct wildcard names (instead of both being called
## `{sample}`) means Snakemake can never confuse a lane-level file for a
## sample-level one, even if the two happened to collide as strings.
wildcard_constraints:
    lane_sample = "|".join(re.escape(x) for x in all_fastqs),
    sample = "|".join(re.escape(x) for x in sample_ids)

## Rule all
rule all:
    input:
      expand('umiExtract/{run}/{lane_sample}_umiExtract_R1.fastq.gz',
      run = run, lane_sample = all_fastqs),
      expand("featureCounts/{run}/{sample}_DLBCL_mRNA.counts",
      run=run, sample=sample_ids),
      "result/{}/mRNA_DLBCL_{}.txt".format(run, run)

#++++++++++++++++++++++++++++++++++++++++++++++++ 1 Cut adapters  +++++++++++++++++++++++++++++++++++++++++++++++++
## Adapters according to comment from jleehan https://www.biostars.org/p/463741/
rule cutadapters:
    input:
        fastq = 'data/{run}/{lane_sample}_R1.fastq.gz'
    output:
        trimmed_fastq1 = 'trimmed/{run}/{lane_sample}_trimmed_R1.fastq.gz',
        trimmed_fastq2 = 'trimmed/{run}/{lane_sample}_trimmed_R2.fastq.gz'
    params:
        output = 'trimmed/{run}/{lane_sample}_trimmed_R2.fastq.gz data/{run}/{lane_sample}_R1.fastq.gz data/{run}/{lane_sample}_R2.fastq.gz'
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
        trimmed_fastq1 = 'trimmed/{run}/{lane_sample}_trimmed_R1.fastq.gz',
        trimmed_fastq2 = 'trimmed/{run}/{lane_sample}_trimmed_R2.fastq.gz'
    output:
        umiExtract_fastq1 = 'umiExtract/{run}/{lane_sample}_umiExtract_R1.fastq.gz',
        umiExtract_fastq2 = 'umiExtract/{run}/{lane_sample}_umiExtract_R2.fastq.gz'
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
rule STAR_alignment:
    input:
        r1 = get_star_reads_r1,
        r2 = get_star_reads_r2
    output:
        "aligned/{run}/{sample}_Aligned.out.sam"
    params:
        outdir="aligned/{run}/{sample}_",
        r1 = lambda wc, input: ",".join(input.r1),
        r2 = lambda wc, input: ",".join(input.r2)
    threads: THREADS
    conda:
        "envs/RNAseq.yaml"
    shell:
        """
        STAR \
            --runThreadN {threads} \
            --genomeDir hg38/star \
            --readFilesIn {params.r1} {params.r2} \
            --readFilesCommand zcat \
            --outFileNamePrefix {params.outdir}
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
        renaming_table = 'result/{run}/Project_report_DLBCL_Sequencing.csv'
    output:
        count_table = 'result/{run}/mRNA_DLBCL_{run}.txt'
    params:
        featurecounts_dir = 'featureCounts/{run}/',
    conda:
        'envs/Combine_counts.yaml'
    shell:
        """
        Rscript scripts/Combine_counts.R \
        -i {params.featurecounts_dir} \
        -r {input.renaming_table} \
        -o {output.count_table}
        """
