#!/usr/bin/env bash
# Reconstruct the independent type-MAG run in the revised notes.
set -euo pipefail
usage() {
  echo "Usage: bash type_genome.sh TYPE_GENOME_FASTA EGGNOG_DB NEW_OUTPUT_DIR [CPUS]"
  echo "Supply the verified SRR32466021_bin.8 assembly. Output gene IDs use this MAG label."
}
die() { printf 'Error: %s\n' "$*" >&2; exit 1; }
if [[ ${1:-} == --help || ${1:-} == -h ]]; then usage; exit 0; fi
if [[ $# -lt 3 || $# -gt 4 ]]; then usage >&2; exit 2; fi
genome=$1
database=$2
output=$3
cpus=${4:-1}
type_id=SRR32466021_bin.8
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
[[ -f $genome && -s $genome && -d $database ]] || die "Check genome FASTA and database directory."
[[ $cpus =~ ^[1-9][0-9]*$ ]] || die "CPUS must be a positive integer."
for program in prodigal emapper.py diamond python3; do
  command -v "$program" >/dev/null || die "Missing executable: $program"
done
mkdir -p "$(dirname "$output")"
mkdir "$output" || die "Choose a new output directory."
printf 'genome_id\tinput_filename\n%s\t%s\n' "$type_id" "${genome##*/}" > "$output/input_files.tsv"

prodigal -i "$genome" -p single -q -f gff -o "$output/genes.gff" \
  -a "$output/prodigal.faa" -d "$output/prodigal.fna"
grep -q '^>' "$output/prodigal.faa" || die "No predicted proteins."
# Prodigal lists CDS and proteins in the same order. Keep original identifiers
# for tracing the numbered IDs back to the Prodigal files and GFF coordinates.
awk '/^>/ {print substr($1,2)}' "$output/prodigal.faa" > "$output/protein_ids.txt"
awk '/^>/ {print substr($1,2)}' "$output/prodigal.fna" > "$output/cds_ids.txt"
cmp "$output/protein_ids.txt" "$output/cds_ids.txt" || die "Protein and CDS identifiers differ."
awk -v id="$type_id" 'BEGIN {print "gene_id\tprodigal_id"} {print id "_gene" NR "\t" $0}' \
  "$output/protein_ids.txt" > "$output/gene_ids.tsv"
for ext in faa fna; do
  awk -v id="$type_id" '/^>/ {print ">" id "_gene" ++n; next} {print}' \
    "$output/prodigal.$ext" > "$output/$type_id.single.$ext"
done

emapper.py -i "$output/$type_id.single.faa" -o "$type_id.type" --output_dir "$output" \
  --cpu "$cpus" -m diamond --data_dir "$database"
annotations="$output/$type_id.type.emapper.annotations"
python3 "$script_dir/extract_ko.py" --format gene-summary "$annotations" "$output/annotation_summary.tsv"
python3 "$script_dir/extract_ko.py" "$annotations" "$output/gene_to_ko.tsv"
printf 'prodigal_mode\tsingle\ngenome_id\t%s\n' "$type_id" > "$output/complete"
