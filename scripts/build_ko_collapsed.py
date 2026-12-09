#!/usr/bin/env python3
"""Build S2 Sheet 2 (KO_collapsed) from type_genome.sh's annotation_summary.tsv, or verify archived S2."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path
import re
import sys
import pandas as pd
from _xlsx_io import read_xlsx_dataframe


def dedup_join(values):
    seen = []
    for val in values:
        v = str(val).strip()
        if not v or v == "-" or v.lower() == "nan":
            continue
        if v not in seen:
            seen.append(v)
    return "; ".join(seen)


def load_pathway_table(path: Path) -> pd.DataFrame:
    if path.suffix.lower() in {".xlsx", ".xls"}:
        df = read_xlsx_dataframe(path, sheet_name="Clean_mypath")
    else:
        df = pd.read_csv(path)
    if "KO" not in df.columns:
        raise ValueError(f"Pathway table lacks 'KO' column: {path}")
    return df


def run_build(summary_tsv: Path, pathway_path: Path, output_tsv: Path):
    ann = pd.read_csv(summary_tsv, sep="\t", dtype=str).fillna("")
    required = [
        "Gene_ID", "Preferred_name", "Description", "EC", "KEGG_ko",
        "KEGG_Pathway", "KEGG_Module", "KEGG_Reaction", "PFAMs", "COG_category",
    ]
    missing = [c for c in required if c not in ann.columns]
    if missing:
        raise ValueError(f"annotation_summary.tsv missing columns: {', '.join(missing)}")

    by_ko = defaultdict(list)
    for _, row in ann.iterrows():
        raw_kos = row["KEGG_ko"].strip()
        if not raw_kos or raw_kos == "-":
            continue
        seen_gene_ko = set()
        for tok in raw_kos.split(","):
            ko = tok.strip()
            if ko.startswith("ko:"):
                ko = ko[3:]
            if re.fullmatch(r"K[0-9]{5}", ko) and ko not in seen_gene_ko:
                seen_gene_ko.add(ko)
                by_ko[ko].append(row)

    pathways = load_pathway_table(pathway_path)
    sub_col = "Subunit" if "Subunit" in pathways.columns else ("亚基" if "亚基" in pathways.columns else None)
    name_col = "Name" if "Name" in pathways.columns else ("名称" if "名称" in pathways.columns else None)

    out_rows = []
    for _, prow in pathways.iterrows():
        ko = str(prow["KO"]).strip()
        hits = by_ko.get(ko)
        if not hits:
            continue
        pfams = dedup_join(h["PFAMs"] for h in hits)
        note = (
            "KEGG and Pfam both present in eggNOG output"
            if pfams
            else "KEGG present in eggNOG output (no Pfam hit)"
        )
        out_rows.append({
            "pathway": str(prow.get("pathway", "")),
            "KO": ko,
            "Subunit": str(prow.get(sub_col, "")) if sub_col else "",
            "Name": str(prow.get(name_col, "")) if name_col else "",
            "reaction": str(prow.get("reaction", "")),
            "Gene_ID": dedup_join(h["Gene_ID"] for h in hits),
            "Preferred_name": dedup_join(h["Preferred_name"] for h in hits),
            "Description": dedup_join(h["Description"] for h in hits),
            "EC": dedup_join(h["EC"] for h in hits),
            "KEGG_Pathway": dedup_join(h["KEGG_Pathway"] for h in hits),
            "KEGG_Module": dedup_join(h["KEGG_Module"] for h in hits),
            "KEGG_Reaction": dedup_join(h["KEGG_Reaction"] for h in hits),
            "PFAMs": pfams,
            "COG_category": dedup_join(h["COG_category"] for h in hits),
            "Support_note": note,
        })

    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(out_rows).to_csv(output_tsv, sep="\t", index=False)
    print(f"Built KO_collapsed table: {len(out_rows)} pathway-KO rows ({len({r['KO'] for r in out_rows})} unique KOs) -> {output_tsv}")


def run_verify(supplements_dir: Path, output_tsv: Path | None):
    s2 = supplements_dir / "S2-KEGG_mypath.xlsx"
    clean = read_xlsx_dataframe(s2, sheet_name="Clean_mypath")
    coll = read_xlsx_dataframe(s2, sheet_name="KO_collapsed")
    clean_kos = set(clean["KO"].astype(str).str.strip())
    coll_kos = set(coll["KO"].astype(str).str.strip())
    extra = coll_kos - clean_kos
    if extra:
        raise ValueError(f"KO_collapsed contains KOs absent from Clean_mypath: {sorted(extra)[:5]}")
    all_genes = set()
    for cell in coll["Gene_ID"].dropna().astype(str):
        for g in cell.split(";"):
            g = g.strip()
            if g:
                if not g.startswith("SRR32466021_bin.8_gene"):
                    raise ValueError(f"Unexpected type-genome gene ID in KO_collapsed: {g}")
                all_genes.add(g)
    pfam_ok = coll["PFAMs"].notna() & (coll["PFAMs"].astype(str).str.strip() != "") & (coll["PFAMs"].astype(str).str.strip() != "-")
    print(
        f"S2 KO_collapsed check: {len(coll)} pathway-KO rows ({len(coll_kos)} unique KOs, "
        f"{len(all_genes)} unique SRR32466021_bin.8 genes, {int(pfam_ok.sum())}/{len(coll)} with Pfam hits)."
    )
    if output_tsv:
        output_tsv.parent.mkdir(parents=True, exist_ok=True)
        coll.to_csv(output_tsv, sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    pb = sub.add_parser("build", help="Collapse type_genome.sh annotation_summary.tsv by pathway KO")
    pb.add_argument("annotation_summary", type=Path)
    pb.add_argument("pathway_table", type=Path, help="S2-KEGG_mypath.xlsx or Clean_mypath.csv")
    pb.add_argument("output", type=Path)

    pv = sub.add_parser("verify", help="Verify submitted S2-KEGG_mypath.xlsx Sheet 2 (KO_collapsed)")
    pv.add_argument("supplements_dir", type=Path)
    pv.add_argument("output", type=Path, nargs="?")

    args = parser.parse_args()
    if args.mode == "build":
        run_build(args.annotation_summary, args.pathway_table, args.output)
    else:
        run_verify(args.supplements_dir, args.output)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as exc:
        sys.exit(f"Error: {exc}")
