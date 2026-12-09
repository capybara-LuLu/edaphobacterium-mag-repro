#!/usr/bin/env python3
"""Verify published Table 1 metrics from archived tables or rebuild Table 1 from Section 8 outputs."""
import argparse
import csv
from pathlib import Path
import sys
from _xlsx_io import iter_xlsx_dicts as xlsx_rows


def run_archive(raw_dir: Path, out_tsv: Path | None):
    meta_dir = Path(__file__).resolve().parent.parent / "metadata"
    supp = raw_dir / "5.27提交的" / "Supplementary materials"
    with (meta_dir / "table1_summary.tsv").open(encoding="utf-8") as f:
        t1_rows = list(csv.DictReader(f, delimiter="\t"))
    with (meta_dir / "五份FASTA实查.tsv").open(encoding="utf-8") as f:
        fasta_map = {r["genome_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    s1 = {r["accession"].removesuffix(".fa"): r for r in xlsx_rows(next(supp.glob("S1-*.xlsx"))) if r["accession"]}
    s8 = {r["Genome"]: r for r in xlsx_rows(next(supp.glob("S8-*.xlsx"))) if r["Genome"]}

    header = (
        f"{'MAG':20s} {'Comp%':>6s} {'Cont%':>5s} {'Size(bp)':>10s} {'GC%':>5s} "
        f"{'Scaf':>4s} {'N50':>6s} {'CDS':>5s} {'AvgLen':>6s} {'5S/16S/23S':>11s} {'tRNA':>4s} {'GUNC':>5s} {'MIMAG':>6s}"
    )
    print(header)
    print("-" * len(header))
    verified_rows = []
    for row in t1_rows:
        gid = row["genome_id"]
        q = s1[gid]
        g = s8[gid]
        fa = fasta_map[gid]
        if abs(float(q["checkm2_completeness"]) - float(row["completeness_pct"])) > 1e-6:
            raise ValueError(f"CheckM2 completeness mismatch for {gid}")
        if abs(float(q["checkm2_contamination"]) - float(row["contamination_pct"])) > 1e-6:
            raise ValueError(f"CheckM2 contamination mismatch for {gid}")
        if int(fa["scaffolds"]) != int(row["scaffolds"]) or int(fa["bp"]) != int(row["genome_size_bp"]):
            raise ValueError(f"FASTA stats mismatch for {gid}")
        if str(g["pass.GUNC"]).lower() != "true":
            raise ValueError(f"GUNC did not pass for {gid}")
        rrna_str = f"{'Y' if row['rrna_5s_mimag']=='present' else 'N'}/{row['rrna_16s']}/{row['rrna_23s']}"
        print(
            f"{gid:20s} {float(row['completeness_pct']):6.2f} {float(row['contamination_pct']):5.2f} "
            f"{int(row['genome_size_bp']):10,d} {float(row['gc_pct']):5.1f} {int(row['scaffolds']):4d} "
            f"{int(row['n50_bp']):6,d} {int(row['total_cds']):5,d} {int(row['avg_gene_length_bp']):6d} "
            f"{rrna_str:>11s} {int(row['trnas']):4d} {str(g['pass.GUNC']):>5s} {row['mimag_quality']:>6s}"
        )
        merged = dict(row)
        merged["gunc_css"] = f"{float(g['clade_separation_score']):.2f}"
        merged["gunc_pass"] = str(g["pass.GUNC"])
        verified_rows.append(merged)

    print("Table 1 archive check passed: S1 CheckM2, S8 GUNC, and local FASTA scaffold/bp counts all match.")
    if out_tsv:
        out_tsv.parent.mkdir(parents=True, exist_ok=True)
        with out_tsv.open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(verified_rows[0].keys()), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(verified_rows)
        print(f"Wrote {out_tsv}")


def run_recomputed(checkm2_tsv: Path, gunc_tsv: Path, rna_dir: Path, out_tsv: Path):
    with checkm2_tsv.open(encoding="utf-8") as f:
        cm_rows = {r["Name"].removesuffix(".fna").removesuffix(".fa"): r for r in csv.DictReader(f, delimiter="\t")}
    with gunc_tsv.open(encoding="utf-8") as f:
        gunc_rows = {r["genome"].removesuffix(".fna").removesuffix(".fa"): r for r in csv.DictReader(f, delimiter="\t")}

    fields = [
        "genome_id", "completeness_pct", "contamination_pct", "genome_size_bp", "gc_pct",
        "scaffolds", "n50_bp", "total_cds", "coding_density_pct", "avg_gene_length_bp",
        "rrna_5s", "rrna_16s", "rrna_23s", "trna_calls_nonpseudo", "trna_distinct_types",
        "gunc_css", "gunc_pass", "mimag_quality",
    ]
    out_rows = []
    for gid in sorted(cm_rows):
        cm = cm_rows[gid]
        g = gunc_rows.get(gid, {})
        counts_file = rna_dir / gid / "counts.tsv"
        if not counts_file.is_file():
            raise FileNotFoundError(f"Missing RNA counts file: {counts_file}")
        with counts_file.open(encoding="utf-8") as f:
            rna = {r["metric"]: int(r["value"]) for r in csv.DictReader(f, delimiter="\t")}
        comp = float(cm["Completeness"])
        cont = float(cm["Contamination"])
        gc_raw = float(cm["GC_Content"])
        gc_pct = gc_raw * 100.0 if gc_raw <= 1.0 else gc_raw
        cd_raw = float(cm["Coding_Density"])
        cd_pct = cd_raw * 100.0 if cd_raw <= 1.0 else cd_raw
        avg_bp = round(float(cm["Average_Gene_Length"]) * 3)
        r5 = rna.get("5S_rRNA_calls", 0)
        r16 = rna.get("16S_rRNA_calls", 0)
        r23 = rna.get("23S_rRNA_calls", 0)
        trna_types = rna.get("tRNA_distinct_type_labels_excluding_pseudo", 0)
        trna_calls = rna.get("tRNA_calls_excluding_pseudo", 0)
        if comp > 90.0 and cont < 5.0 and r5 >= 1 and r16 >= 1 and r23 >= 1 and trna_types >= 18:
            mimag = "High"
        elif comp >= 50.0 and cont < 10.0:
            mimag = "Medium"
        else:
            mimag = "Low"
        out_rows.append({
            "genome_id": gid,
            "completeness_pct": f"{comp:.2f}",
            "contamination_pct": f"{cont:.2f}",
            "genome_size_bp": str(int(float(cm["Genome_Size"]))),
            "gc_pct": f"{gc_pct:.1f}",
            "scaffolds": str(int(float(cm["Total_Contigs"]))),
            "n50_bp": str(int(float(cm["Contig_N50"]))),
            "total_cds": str(int(float(cm["Total_Coding_Sequences"]))),
            "coding_density_pct": f"{cd_pct:.1f}",
            "avg_gene_length_bp": str(avg_bp),
            "rrna_5s": str(r5),
            "rrna_16s": str(r16),
            "rrna_23s": str(r23),
            "trna_calls_nonpseudo": str(trna_calls),
            "trna_distinct_types": str(trna_types),
            "gunc_css": g.get("clade_separation_score", "NA"),
            "gunc_pass": g.get("pass.GUNC", "NA"),
            "mimag_quality": mimag,
        })

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)
    print(f"Built recomputed Table 1 ({len(out_rows)} genomes) -> {out_tsv}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    p_arch = sub.add_parser("archive", help="Verify archived Table 1 against S1, S8, and FASTA stats")
    p_arch.add_argument("raw", type=Path)
    p_arch.add_argument("output", type=Path, nargs="?")

    p_rec = sub.add_parser("recomputed", help="Assemble Table 1 from newly run CheckM2, GUNC, and rna.sh outputs")
    p_rec.add_argument("checkm2_tsv", type=Path)
    p_rec.add_argument("gunc_tsv", type=Path)
    p_rec.add_argument("rna_dir", type=Path)
    p_rec.add_argument("output", type=Path)

    args = parser.parse_args()
    if args.mode == "archive":
        run_archive(args.raw, args.output)
    else:
        run_recomputed(args.checkm2_tsv, args.gunc_tsv, args.rna_dir, args.output)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError) as exc:
        sys.exit(f"Error: {exc}")
