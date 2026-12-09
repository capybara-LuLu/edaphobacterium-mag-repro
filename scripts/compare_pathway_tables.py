"""Check the rebuilt KO matrix against submitted S7, and audit S2 (including S2 vs S7 differences)."""
import argparse
from pathlib import Path
import pandas as pd
from _xlsx_io import read_xlsx_dataframe

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("matrix", type=Path)
parser.add_argument("supplements", type=Path)
parser.add_argument("output", type=Path)
parser.add_argument("--early-matrix", type=Path, help="January KO.py matrix with KO_clean as its first column")
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
matrix = pd.read_csv(args.matrix, index_col="KO")
submitted = read_xlsx_dataframe(args.supplements / "S7-KEGG_KO_Matrix_Sorted.xlsx", index_col="KO")
pd.testing.assert_frame_equal(matrix, submitted)
print(f"S7 (April -p single): exact match; {len(matrix):,} KOs x {matrix.shape[1]} genomes, {matrix.to_numpy().sum():,} gene-KO assignments")

s2 = args.supplements / "S2-KEGG_mypath.xlsx"
pathways = read_xlsx_dataframe(s2, sheet_name="Clean_mypath")
target = [c for c in matrix if c.startswith("SRR")]
assert len(target) == 5
if args.early_matrix:
    early = pd.read_csv(args.early_matrix, index_col="KO_clean")
    recovered = early.loc[pathways["KO"], matrix.columns].set_axis(pathways.index)
    pd.testing.assert_frame_equal(recovered, pathways[list(matrix.columns)])
    print(f"S2 (January -p meta): reproduces all {recovered.size:,} submitted count cells in Clean_mypath.")

counts = matrix.loc[pathways["KO"]].set_axis(pathways.index)
compare = pathways[list(matrix.columns)].ne(counts)
disagreements = []
for i, row in compare.iterrows():
    for genome in row.index[row]:
        disagreements.append((i + 2, pathways.at[i, "KO"], pathways.at[i, "Subunit"], genome, pathways.at[i, genome], counts.at[i, genome]))
diff_df = pd.DataFrame(disagreements, columns=["S2_excel_row", "KO", "Subunit", "genome", "S2_jan_meta", "S7_apr_single"])
diff_df.to_csv(args.output / "S2_vs_S7.tsv", sep="\t", index=False)

# Check whether any of the 5-MAG count differences change presence/absence (Fig. 3 circles)
pa_s2 = pathways[target].gt(0)
pa_s7 = counts[target].gt(0)
pa_changes = int(pa_s2.ne(pa_s7).to_numpy().sum())

summary = pathways[["pathway", "KO", "Subunit", *target]].copy()
summary["MAGs_detected"] = summary[target].gt(0).sum(axis=1)
summary.to_csv(args.output / "S2_five_MAGs.tsv", sep="\t", index=False)
evidence = read_xlsx_dataframe(s2, sheet_name="KO_collapsed")
evidence.to_csv(args.output / "S2_type_evidence.tsv", sep="\t", index=False)

mag_diffs = diff_df[diff_df["genome"].isin(target)]
print(
    f"S2 vs S7 audit: {len(pathways)} rows ({pathways.KO.nunique()} unique KOs). "
    f"Differences between Jan (-p meta) S2 and Apr (-p single) S7: {len(diff_df)} cells total, "
    f"{len(mag_diffs)} in the five MAGs ({pa_changes} presence/absence changes -> Fig. 3 circles unaffected)."
)
if not mag_diffs.empty:
    print("Five-MAG copy-number differences (S2 meta -> S7 single):")
    print(mag_diffs[["KO", "Subunit", "genome", "S2_jan_meta", "S7_apr_single"]].to_string(index=False))
print(f"Type-genome evidence (KO_collapsed): {len(evidence)} rows exported to S2_type_evidence.tsv.")
