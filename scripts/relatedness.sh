#!/usr/bin/env bash
# All-vs-all comparisons adapted from the author's ANI/AAI notes.
set -euo pipefail

usage() {
  echo "Usage: bash relatedness.sh ani|aai GENOMES_DIR NEW_OUTPUT_DIR [THREADS]"
  echo "One uncompressed genome per .fa, .fna or .fasta file. Threads default to 1."
  echo "ANI: fastANI. AAI: prodigal and ezaai, with their runtime dependencies."
}
die() { printf 'Error: %s\n' "$*" >&2; exit 1; }
if [[ ${1:-} == --help || ${1:-} == -h ]]; then usage; exit 0; fi
if [[ $# -lt 3 || $# -gt 4 ]]; then usage >&2; exit 2; fi
mode=$1
out=$3
threads=${4:-1}
[[ -d $2 ]] || die "Genome directory not found."
genomes=$(cd -- "$2" && pwd -P)
[[ $threads =~ ^[1-9][0-9]*$ ]] || die "THREADS must be a positive integer."
case $mode in
  ani) programs=(fastANI) ;;
  aai) programs=(prodigal ezaai) ;;
  *) usage >&2; exit 2 ;;
esac
for program in "${programs[@]}"; do
  command -v "$program" >/dev/null || die "Missing executable: $program"
done

shopt -s nullglob
files=("$genomes"/*.fa "$genomes"/*.fna "$genomes"/*.fasta)
(( ${#files[@]} >= 2 )) || die "At least two input genomes are required."
for file in "${files[@]}"; do
  [[ -f $file && -r $file && -s $file ]] || die "Empty or unreadable input: $file"
  name=${file##*/}
  [[ $name =~ ^[a-zA-Z0-9][a-zA-Z0-9._-]*$ ]] || die "Use letters, digits, dots, underscores or hyphens in genome filenames: $name"
done

mkdir -p -- "$(dirname "$out")"
mkdir -- "$out" || die "Choose a new output directory."
cd -- "$out"
if [[ $mode == ani ]]; then
  # Relative names in the raw FastANI output keep machine-specific paths out of the table.
  ln -s "$genomes" genomes
  trap 'unlink genomes' EXIT
  for file in "${files[@]}"; do
    printf 'genomes/%s\n' "${file##*/}"
  done > genome_list.txt
  fastANI --ql genome_list.txt --rl genome_list.txt -t "$threads" -o fastani.tsv
  # FastANI omits comparisons without an estimate. Preserve that distinction in the raw table.
  [[ -f fastani.tsv ]] || die "FastANI did not create the output table."
else
  mkdir proteins db tmp
  for file in "${files[@]}"; do
    name=${file##*/}
    id=${name%.*}
    [[ ! -e proteins/$id.faa ]] || die "More than one genome has the stem $id."
    prodigal -i "$file" -a "proteins/$id.faa" -p single -q -o "proteins/$id.gbk"
    grep -q '^>' "proteins/$id.faa" || die "Prodigal produced no proteins for $id."
    ezaai convert -i "proteins/$id.faa" -s prot -o "db/$id.db" -tmp tmp
  done
  ezaai calculate -i db -j db -o aai.tsv -t "$threads" -tmp tmp
  [[ -s aai.tsv ]] || die "EzAAI did not produce a result table."
fi
printf 'mode\t%s\ngenomes\t%s\n' "$mode" "${#files[@]}" > complete
