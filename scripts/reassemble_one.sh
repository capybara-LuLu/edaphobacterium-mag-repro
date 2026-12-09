#!/usr/bin/env bash
# Illustrative upstream reconstruction for one soil sample. See the handbook for assumptions.
set -euo pipefail
if (( $# < 3 || $# > 4 )); then
  echo 'Usage: bash reassemble_one.sh SRA_RUN ADAPTER_FASTA NEW_OUTPUT_DIR [THREADS]' >&2
  exit 2
fi
run=$1; adapter=$2; out=$3; threads=${4:-8}
case "$run" in SRR32466021|SRR32466022|SRR32466025|SRR32466031|SRR32466052) ;; *) echo 'Choose a run from study_mags.tsv' >&2; exit 2;; esac
[[ -s $adapter && $threads =~ ^[1-9][0-9]*$ ]] || { echo 'Check adapter FASTA and thread count' >&2; exit 2; }
adapter=$(cd "$(dirname "$adapter")" && pwd -P)/$(basename "$adapter")
for p in prefetch fasterq-dump trimmomatic megahit seqkit bowtie2-build bowtie2 samtools jgi_summarize_bam_contig_depths metabat2; do
 command -v "$p" >/dev/null || { echo "Missing: $p" >&2; exit 1; }
done
mkdir -p "$(dirname "$out")"
mkdir "$out"
cd "$out"
mkdir sra fastq tmp qc bins
prefetch "$run" --output-directory sra
fasterq-dump "sra/$run" --split-files -e "$threads" -t tmp -O fastq
trimmomatic PE -threads "$threads" "fastq/${run}_1.fastq" "fastq/${run}_2.fastq" \
 qc/R1.paired.fq.gz qc/R1.unpaired.fq.gz qc/R2.paired.fq.gz qc/R2.unpaired.fq.gz \
 "ILLUMINACLIP:$adapter:2:30:10" SLIDINGWINDOW:4:20 MINLEN:50
megahit -1 qc/R1.paired.fq.gz -2 qc/R2.paired.fq.gz -t "$threads" -o assembly
seqkit seq -m 501 assembly/final.contigs.fa > scaffolds.gt500.fa
bowtie2-build scaffolds.gt500.fa assembly_index
bowtie2 -p "$threads" -x assembly_index -1 qc/R1.paired.fq.gz -2 qc/R2.paired.fq.gz \
 | samtools sort -o depth.bam -
jgi_summarize_bam_contig_depths --outputDepth depth.tsv depth.bam
metabat2 -i scaffolds.gt500.fa -a depth.tsv -o bins/bin -t "$threads"
echo "Review assembly/final.contigs.fa, depth.tsv and bins/ before comparing with the deposited assembly."
