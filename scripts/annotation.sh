#!/usr/bin/env bash
# Reconstructed from the functional-annotation notes. Requires Prodigal 2,
# eggNOG-mapper v2, DIAMOND, Python 3, and a locally installed eggNOG database.
set -euo pipefail

usage() {
  echo "Usage: bash annotation.sh [--mode single] GENOMES_DIR TARGET_LIST EGGNOG_DB NEW_OUTPUT_DIR [CPUS]"
  echo "Prodigal uses single mode for each genome, as in the revised run."
  echo "Target IDs must match an uncompressed .fa/.fna file stem, or precede an underscore in it."
}

die() { printf 'Error: %s\n' "$*" >&2; exit 1; }
if [[ ${1:-} == --help || ${1:-} == -h ]]; then usage; exit 0; fi
if [[ ${1:-} == --mode ]]; then
  [[ ${2:-} == single ]] || die "The revised functional annotation uses single mode."
  shift 2
fi
if [[ $# -lt 4 || $# -gt 5 ]]; then usage >&2; exit 2; fi
genomes=$1
targets=$2
database=$3
output=$4
cpus=${5:-1}
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
[[ -d $genomes && -d $database && -s $targets ]] || die "Check genome directory, database and target list."
[[ $cpus =~ ^[1-9][0-9]*$ ]] || die "CPUS must be a positive integer."
for program in prodigal emapper.py diamond python3; do
  command -v "$program" >/dev/null || die "Missing executable: $program"
done

shopt -s nullglob
ids=()
files=()
while IFS= read -r id || [[ -n $id ]]; do
  id=${id%$'\r'}
  [[ -n $id ]] || continue
  [[ $id =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || die "Invalid target ID: $id"
  if (( ${#ids[@]} )); then
    for previous in "${ids[@]}"; do
      [[ $previous != "$id" ]] || die "Duplicate target ID: $id"
    done
  fi
  matches=()
  for ext in fa fna; do
    exact="$genomes/$id.$ext"
    if [[ -f $exact ]]; then matches+=("$exact"); fi
    for candidate in "$genomes/${id}_"*."$ext"; do
      if [[ -f $candidate ]]; then matches+=("$candidate"); fi
    done
  done
  [[ ${#matches[@]} == 1 ]] || die "$id has ${#matches[@]} matching files; exactly one required."
  ids+=("$id")
  files+=("${matches[0]}")
done < "$targets"
[[ ${#ids[@]} -gt 0 ]] || die "Empty target list."

# Reserve the directory before writing. 'complete' appears only after all steps succeed.
mkdir -p "$(dirname "$output")"
mkdir "$output" || die "Choose a new output directory. Previous results are preserved."
mkdir "$output/proteins"
printf 'genome_id\tinput_filename\n' > "$output/input_files.tsv"
for index in "${!ids[@]}"; do
  id=${ids[$index]}
  file=${files[$index]}
  printf '%s\t%s\n' "$id" "${file##*/}" >> "$output/input_files.tsv"
  prodigal -i "$file" -a "$output/proteins/$id.faa" -p single -q > "$output/proteins/$id.gbk"
  grep -q '^>' "$output/proteins/$id.faa" || die "Prodigal returned no proteins for $id."
  filename=${file##*/}
  awk -v prefix="${filename%.*}" '/^>/ {print ">" prefix "_" substr($0,2); next} {print}' \
    "$output/proteins/$id.faa" >> "$output/all_proteins.faa"
done
emapper.py -i "$output/all_proteins.faa" -o annotation --output_dir "$output" \
  -m diamond --cpu "$cpus" --data_dir "$database"
python3 "$script_dir/extract_ko.py" "$output/annotation.emapper.annotations" "$output/gene_to_ko.tsv"
printf 'prodigal_mode\tsingle\ntargets\t%s\n' "${#ids[@]}" > "$output/complete"
