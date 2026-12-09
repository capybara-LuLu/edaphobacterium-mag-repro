#!/usr/bin/env bash
# Generic 16S rRNA discovery from any directory of .fa/.fna/.fasta genomes,
# implementing the Barrnap + SeqKit (>=400 bp, longest copy per genome) pipeline
# from V1/16s（返修全改）.pdf and V2（返修）/16S_tree.pdf.
# Outputs both short MAFFT-safe IDs (S01, S02, ...) and a complete ID map so
# MAFFT CLUSTAL 10-character truncation never breaks downstream iTOL mapping.
set -euo pipefail

usage() {
  echo "Usage: bash extract_16s_barrnap.sh GENOMES_DIR NEW_OUTPUT_DIR [MIN_LEN_BP]"
  echo "Default MIN_LEN_BP is 400. Requires barrnap and seqkit."
}
die() { printf 'Error: %s\n' "$*" >&2; exit 1; }
if [[ ${1:-} == --help || ${1:-} == -h ]]; then usage; exit 0; fi
if [[ $# -lt 2 || $# -gt 3 ]]; then usage >&2; exit 2; fi

genomes=$1
output=$2
min_len=${3:-400}
[[ -d $genomes ]] || die "Genome directory not found: $genomes"
[[ $min_len =~ ^[1-9][0-9]*$ ]] || die "MIN_LEN_BP must be a positive integer."
for program in barrnap seqkit; do
  command -v "$program" >/dev/null || die "Missing executable: $program"
done

genomes=$(cd -- "$genomes" && pwd -P)
shopt -s nullglob
files=("$genomes"/*.fna "$genomes"/*.fa "$genomes"/*.fasta)
(( ${#files[@]} > 0 )) || die "No uncompressed .fna/.fa/.fasta genomes found in $genomes"

mkdir -p -- "$(dirname "$output")"
mkdir -- "$output" || die "Choose a new output directory."
output=$(cd -- "$output" && pwd -P)

: > "$output/all_16S_seqs.fasta"
: > "$output/all_16S_seqs.full_headers.fasta"
printf 'sequence_id\tgenome\toriginal_header\tlength_bp\tstatus\n' > "$output/sequence_id_map.tsv"

tmp_rrna="$output/.tmp_rrna.fa"
trap 'rm -f "$tmp_rrna"' EXIT

count=0
too_short=0
missing=0

# Sort files deterministically for reproducible S01..SN numbering.
IFS=$'\n' sorted_files=($(printf '%s\n' "${files[@]}" | LC_ALL=C sort))
unset IFS

for file in "${sorted_files[@]}"; do
  base=$(basename -- "$file")
  genome_id=${base%.*}
  : > "$tmp_rrna"
  barrnap --quiet --kingdom bac --outseq "$tmp_rrna" - < "$file" >/dev/null 2>&1 || true

  if grep -q '^>16S_rRNA' "$tmp_rrna"; then
    extracted=$(seqkit grep -r -p '^16S_rRNA' "$tmp_rrna" 2>/dev/null \
      | seqkit seq -m "$min_len" 2>/dev/null \
      | seqkit sort -l -r 2>/dev/null \
      | seqkit head -n 1 2>/dev/null || true)
    if [[ -n $extracted ]]; then
      count=$((count + 1))
      seq_id=$(printf 'S%02d' "$count")
      orig_hdr=$(printf '%s\n' "$extracted" | head -n 1 | sed 's/^>//')
      seq_len=$(printf '%s\n' "$extracted" | seqkit fx2tab -l -n | awk -F '\t' '{print $NF}')
      printf '%s\n' "$extracted" | sed "1s/^>.*/>${seq_id}/" >> "$output/all_16S_seqs.fasta"
      printf '%s\n' "$extracted" | sed "1s/^>/>${genome_id}_/" >> "$output/all_16S_seqs.full_headers.fasta"
      printf '%s\t%s\t%s\t%s\textracted\n' "$seq_id" "$genome_id" "${genome_id}_${orig_hdr}" "$seq_len" >> "$output/sequence_id_map.tsv"
    else
      too_short=$((too_short + 1))
      printf 'NA\t%s\tNA\t0\ttoo_short_lt_%sbp\n' "$genome_id" "$min_len" >> "$output/sequence_id_map.tsv"
    fi
  else
    missing=$((missing + 1))
    printf 'NA\t%s\tNA\t0\tno_16s_detected\n' "$genome_id" >> "$output/sequence_id_map.tsv"
  fi
done

printf 'total_genomes\t%d\nextracted_ge_%dbp\t%d\ntoo_short\t%d\nno_16s\t%d\n' \
  "${#sorted_files[@]}" "$min_len" "$count" "$too_short" "$missing" > "$output/summary.tsv"
cat "$output/summary.tsv"
echo "Upload $output/all_16S_seqs.fasta to MAFFT Q-INS-i web server, save as xly.aln,"
echo "then run scripts/phylogeny.sh 16s and scripts/itol_from_new_tree.R --map $output/sequence_id_map.tsv"
