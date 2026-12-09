#!/usr/bin/env bash
# Reconstructed from the revision notes and published Methods.
set -euo pipefail

usage() {
  echo "Usage: bash phylogeny.sh 16s MAFFT_WEB_ALIGNMENT NEW_OUTPUT_DIR [CPUS]"
  echo "       bash phylogeny.sh bac120 GENOMES_DIR NEW_OUTPUT_DIR [CPUS]"
  echo "GTDBTK_DATA_PATH must point to an installed reference package for bac120."
}
die() { printf '%s\n' "$*" >&2; exit 1; }
if [[ ${1:-} == --help || ${1:-} == -h ]]; then usage; exit 0; fi
if [[ $# -lt 3 || $# -gt 4 ]]; then usage >&2; exit 2; fi
mode=$1
metadata_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../metadata" && pwd -P)
input=$2
out=$3
cpus=${4:-8}
[[ $cpus =~ ^[1-9][0-9]*$ ]] || die "CPUS must be a positive integer."
case $mode in
  16s)
    [[ -f $input && -s $input ]] || die "Supply the downloaded Q-INS-i alignment."
    programs=(trimal seqkit python3)
    input=$(cd -- "$(dirname "$input")" && pwd -P)/$(basename -- "$input")
    expected_model=TIM+F+R3
    ;;
  bac120)
    [[ -d $input && -d ${GTDBTK_DATA_PATH:-} ]] || die "Check GENOMES_DIR and GTDBTK_DATA_PATH."
    input=$(cd -- "$input" && pwd -P)
    export GTDBTK_DATA_PATH=$(cd -- "$GTDBTK_DATA_PATH" && pwd -P)
    programs=(gtdbtk seqkit python3)
    expected_model=Q.insect+F+I+R10
    ;;
  *) usage >&2; exit 2 ;;
esac
if command -v iqtree2 >/dev/null; then iq=iqtree2; else iq=iqtree; fi
for program in "${programs[@]}" "$iq"; do
  command -v "$program" >/dev/null || die "Missing executable: $program"
done
mkdir -p -- "$(dirname "$out")"
mkdir -- "$out" || die "Choose a new output directory."
cd -- "$out"

if [[ $mode == 16s ]]; then
  trimal -in "$input" -out converted.fasta -fasta
  # Keep full input headers in converted.fasta. Number the first FASTA token
  # so a description after whitespace cannot hide the suffix from IQ-TREE.
  awk '/^>/ {print $1; next} {print}' converted.fasta |
    seqkit replace -p '$' -r '_{nr}' > unique.fasta
  seqkit seq -n -i converted.fasta > original_ids.txt
  seqkit seq -n -i unique.fasta > tree_ids.txt
  {
    printf 'original_id\ttree_id\n'
    paste original_ids.txt tree_ids.txt
  } > tip_map.tsv
  trimal -in unique.fasta -out trimmed.fasta -strict
  alignment=trimmed.fasta
  seqtype=DNA
  expected_rows=46
else
  # GTDB-Tk takes one extension per directory. Link each uncompressed genome
  # under its original stem so mixed .fa/.fna/.fasta inputs are included.
  mkdir genomes
  shopt -s nullglob
  files=("$input"/*.fa "$input"/*.fna "$input"/*.fasta)
  (( ${#files[@]} )) || die "No uncompressed .fa/.fna/.fasta genomes found."
  printf 'input_filename\ttree_id\n' > tip_map.tsv
  for file in "${files[@]}"; do
    name=${file##*/}
    id=${name%.*}
    [[ -s $file && -f $file ]] || die "Empty or invalid genome file: $name"
    [[ $id =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || die "Use unique accession-style filenames: $name"
    [[ ! -e genomes/$id.fna ]] || die "Duplicate genome ID: $id"
    ln -s "$file" "genomes/$id.fna"
    printf '%s\t%s\n' "$name" "$id" >> tip_map.tsv
  done
  gtdbtk identify --genome_dir genomes --extension fna --out_dir gtdb_out --cpus "$cpus"
  gtdbtk align --identify_dir gtdb_out --out_dir gtdb_out --skip_trimming --cpus "$cpus"
  alignment=gtdb_out/align/gtdbtk.bac120.user_msa.fasta.gz
  seqtype=AA
  # The main figure and the full supplementary tree have different tip sets.
  # Determine which archived set was supplied using the actual IDs.
  expected_rows=unreported
  for n in 117 186; do
    if [[ $n == 117 ]]; then list=selected_117.txt; else list=genomes_186.txt; fi
    if cmp -s <(tail -n +2 tip_map.tsv | cut -f2 | LC_ALL=C sort) <(LC_ALL=C sort "$metadata_dir/$list"); then
      expected_rows=$n
      break
    fi
  done
fi

# Validate alignment dimensions and tip membership before inference.
seqkit fx2tab -n -i -l "$alignment" > alignment_lengths.tsv
python3 - "$mode" "$expected_rows" <<'PY'
import csv
import sys
from pathlib import Path

mode, expected_rows = sys.argv[1:]
with open("tip_map.tsv") as source:
    tip_ids = [row["tree_id"] for row in csv.DictReader(source, delimiter="\t")]
with open("alignment_lengths.tsv") as source:
    aligned = list(csv.reader(source, delimiter="\t"))
if not aligned or any(len(row) != 2 for row in aligned):
    sys.exit("Invalid alignment ID/length table. Inspect alignment_lengths.tsv.")
ids = [row[0] for row in aligned]
if len(set(ids)) != len(ids) or sorted(ids) != sorted(tip_ids):
    sys.exit("Input tips differ from alignment tips. Compare tip_map.tsv and alignment_lengths.tsv.")
widths = {int(row[1]) for row in aligned}
if len(widths) != 1 or min(widths) <= 0:
    sys.exit("All aligned sequences must have the same positive length.")
width = widths.pop()
expected_width = 1247 if mode == "16s" else None
rows_check = "unreported" if expected_rows == "unreported" else ("match" if len(ids) == int(expected_rows) else "differs")
width_check = "unreported" if expected_width is None else ("match" if width == expected_width else "differs")
Path("paper_check.tsv").write_text(
    "metric\tobserved\tpublished\tcomparison\n"
    f"sequences\t{len(ids)}\t{expected_rows}\t{rows_check}\n"
    f"alignment_sites\t{width}\t{expected_width or 'unreported'}\t{width_check}\n"
)
PY
# BNNI is explicit in the revised 16S block and reported for both published trees.
"$iq" -s "$alignment" -st "$seqtype" -m MFP -B 1000 -alrt 1000 --bnni \
  -T "$cpus" --prefix tree
[[ -s tree.treefile && -s tree.iqtree ]] || die "IQ-TREE did not produce a tree and report."
model=$(awk '/Best-fit model according to BIC:/ {print $NF; exit}' tree.iqtree)
comparison=unread
if [[ -n $model ]]; then
  if [[ $model == "$expected_model" ]]; then comparison=match; else comparison=differs; fi
fi
printf 'BIC_model\t%s\t%s\t%s\n' "${model:-see tree.iqtree}" "$expected_model" "$comparison" >> paper_check.tsv
cat paper_check.tsv
