#!/usr/bin/env bash
## ---------------------------------------------------------------------------
##  bisulfite_preprocessing.sh
##  Targeted bisulfite sequencing: reads to methylation calls.
##
##  This is the step before the methylation chunks of Analysis.Rmd.
##  It turns the paired-end FASTQ files of the 55 amplicons into the per-base
##  methylKit tables and the CHG bedGraph files the R scripts read:
##
##      data/methylkits/<sample>_sorted_CpG.methylKit
##      data/bedgraphs/<sample>_sorted_CHG.bedGraph
##
##  Versions used: Trim Galore 0.6.10, Bismark 0.25.1, Bowtie2 2.4.4,
##  SAMtools 1.22.1, MethylDackel 0.6.1, reference GRCh38/hg38.
##
##  Usage:  bash shell/bisulfite_preprocessing.sh <fastq_dir> <genome_dir> [threads]
##  The genome directory is a Bismark-prepared hg38 folder
##  (bismark_genome_preparation) that also holds the hg38 FASTA.
## ---------------------------------------------------------------------------
set -euo pipefail

fastq_dir=${1:?usage: bisulfite_preprocessing.sh <fastq_dir> <genome_dir> [threads]}
genome_dir=${2:?usage: bisulfite_preprocessing.sh <fastq_dir> <genome_dir> [threads]}
threads=${3:-8}

genome_fa="${genome_dir}/hg38.fa"
work=results/bisulfite
mkdir -p "${work}/trimmed" "${work}/bam" data/methylkits data/bedgraphs

for r1 in "${fastq_dir}"/*_R1*.fastq.gz; do
  r2=${r1/_R1/_R2}
  sample=$(basename "${r1}" | sed 's/_R1.*//')
  echo "=== ${sample}"

  ## adapter and quality trimming
  trim_galore --paired --cores "${threads}" --output_dir "${work}/trimmed" "${r1}" "${r2}"

  ## alignment, non-directional libraries, otherwise default parameters
  bismark --genome "${genome_dir}" --non_directional --parallel "${threads}" \
          --output_dir "${work}/bam" \
          -1 "${work}/trimmed/${sample}_R1_val_1.fq.gz" \
          -2 "${work}/trimmed/${sample}_R2_val_2.fq.gz"

  bam="${work}/bam/${sample}_R1_val_1_bismark_bt2_pe.bam"
  sorted="${work}/bam/${sample}_sorted.bam"
  samtools sort -@ "${threads}" -o "${sorted}" "${bam}"
  samtools index "${sorted}"

  ## methylation calls
  ## CpG context, methylKit format -> the methylation chunks of Analysis.Rmd
  MethylDackel extract --methylKit -@ "${threads}" -o "data/methylkits/${sample}_sorted" \
               "${genome_fa}" "${sorted}"
  ## CHG context, bedGraph -> the table-s5 chunk (bisulfite conversion efficiency)
  MethylDackel extract --CHG --noCpG -@ "${threads}" -o "data/bedgraphs/${sample}_sorted" \
               "${genome_fa}" "${sorted}"
done

echo "done: methylKit tables in data/methylkits, CHG bedGraphs in data/bedgraphs"
