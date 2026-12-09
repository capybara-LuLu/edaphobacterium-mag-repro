#!/usr/bin/env bash
# Per-genome RNA predictions (5S, 16S, 23S rRNA + tRNA for MIMAG evaluation).
# The 400 bp rule is the historical 16S extraction rule and applies only to the
# representative FASTA, never to the copy counts.
set -euo pipefail

usage() {
  echo "Usage: bash rna.sh GENOME_FASTA NEW_OUTPUT_DIR"
  echo "Requires Barrnap 0.9 and tRNAscan-SE 2.x (bacterial mode)."
}
if [[ ${1:-} == --help || ${1:-} == -h ]]; then usage; exit 0; fi
if [[ $# != 2 ]]; then usage >&2; exit 2; fi
genome=$1
output=$2
[[ -f $genome && -s $genome ]] || { echo "Missing or empty genome: $genome" >&2; exit 1; }
for program in barrnap tRNAscan-SE; do
  command -v "$program" >/dev/null || { echo "Missing executable: $program" >&2; exit 1; }
done
mkdir -p "$(dirname "$output")"
mkdir "$output" || { echo "Use a new output directory." >&2; exit 1; }
tRNAscan-SE -B -Q -o "$output/trnascan.out" "$genome"

# Running Barrnap on stdin prevents its sequence index from being written
# alongside the original genome. Barrnap handles strand orientation in --outseq.
(cd "$output" && barrnap --quiet --kingdom bac --outseq rrna.fasta -) < "$genome" > "$output/rrna.gff3"
cd "$output"
awk -F '\t' '
  BEGIN {OFS="\t"; print "contig","gene","start","end","strand","length_bp"}
  $3 == "rRNA" && $9 ~ /(^|;)Name=(5S|16S|23S)_rRNA(;|$)/ {
    if ($9 ~ /(^|;)Name=5S_rRNA(;|$)/) gene = "5S"
    else if ($9 ~ /(^|;)Name=16S_rRNA(;|$)/) gene = "16S"
    else gene = "23S"
    print $1,gene,$4,$5,$7,$5-$4+1
  }
' rrna.gff3 > rrna_lengths.tsv

# Column 5 of a tRNAscan-SE data row holds its type label. Two genes with
# the same label add two calls but only one distinct type. A type label may
# also be a special label rather than one of the 20 standard amino acids.
awk '
  BEGIN {OFS="\t"; print "metric","value"}
  $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $4 ~ /^[0-9]+$/ {
    total++
    pseudo=0
    for (i=10; i<=NF; i++) if (tolower($i) ~ /^pseudo/) pseudo=1
    if (!pseudo) { nonpseudo++; types[$5]=1 }
  }
  END {
    for (t in types) n++
    print "tRNA_calls_total",total+0
    print "tRNA_calls_excluding_pseudo",nonpseudo+0
    print "tRNA_distinct_type_labels_excluding_pseudo",n+0
  }
' trnascan.out > counts.tsv
awk -F '\t' '
  NR>1 {n[$2]++}
  END {printf "5S_rRNA_calls\t%d\n16S_rRNA_calls\t%d\n23S_rRNA_calls\t%d\n",n["5S"],n["16S"],n["23S"]}
' rrna_lengths.tsv >> counts.tsv

# Check Barrnap FASTA extraction against the GFF and select one 16S sequence per
# genome. Equal lengths retain the first FASTA record. No eligible hit gives
# an empty representative FASTA and still preserves the counts.
genome_id=$(basename "$genome")
genome_id=${genome_id%.*}
genome_id=${genome_id//[[:space:]]/_}
touch rrna.fasta
awk -v genome="$genome_id" -F '\t' '
  FILENAME == "rrna_lengths.tsv" {if (FNR>1) expected[$2]++; next}
  function finish() {
    if (gene == "") return
    found[gene]++
    if (gene == "16S" && length(seq)>=400 && length(seq)>length(best)) {
      best=seq; best_header=header
    }
  }
  /^>/ {
    finish(); header=substr($0,2); gene=""; seq=""
    if (header ~ /^5S_rRNA([:[:space:]]|$)/) gene="5S"
    if (header ~ /^16S_rRNA([:[:space:]]|$)/) gene="16S"
    if (header ~ /^23S_rRNA([:[:space:]]|$)/) gene="23S"
    next
  }
  {gsub(/[[:space:]]/,""); seq=seq $0}
  END {
    finish()
    if (expected["5S"]+0 != found["5S"]+0 || expected["16S"]+0 != found["16S"]+0 || expected["23S"]+0 != found["23S"]+0) {
      print "Barrnap FASTA and GFF counts differ; check the extraction." > "/dev/stderr"
      exit 1
    }
    if (best != "") print ">" genome "_" best_header "\n" best
  }
' rrna_lengths.tsv rrna.fasta > longest_16s.notes.fasta
