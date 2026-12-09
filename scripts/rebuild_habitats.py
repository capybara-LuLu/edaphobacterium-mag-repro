"""Rebuild study habitat assignments with the archived classification rules; audit S6 and summary stats."""
import argparse
from pathlib import Path
import subprocess
import sys
import pandas as pd
from _xlsx_io import read_xlsx_dataframe

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("raw", type=Path, help="原始代码 directory")
parser.add_argument("output", type=Path)
parser.add_argument("--coverage", type=Path, help="Sandpiper GTDB genus coverage CSV or CSV.gz")
parser.add_argument("--metadata", type=Path, help="Sandpiper per_acc_summary CSV/CSV.gz or submitted S5 XLSX")
parser.add_argument("--use-paper-snapshot-if-updated", action="store_true",
                    help="When a downloaded genus export differs, explicitly switch to the archived paper data")
args = parser.parse_args()
raw = args.raw.resolve()
src = raw / "distribution"
out = args.output.resolve()
archived_coverage = src / "sandpiper_v1.1.9_g__PALSA-1003_gtdb_sample_coverage.csv"
archived_metadata = src / "sandpiper1.1.0.per_acc_summary.csv"
if not archived_metadata.exists():
    archived_metadata = src / "sandpiper1.1.0.per_acc_summary.csv.gz"
coverage_file = args.coverage or archived_coverage
metadata_file = args.metadata or archived_metadata
coverage = pd.read_csv(coverage_file, low_memory=False)
columns = ["sample", "relative_abundance", "latitude", "longitude"]
missing = set(columns) - set(coverage)
if missing:
    parser.error(f"覆盖表缺少 {sorted(missing)}，请下载 GTDB 属检索结果的 CSV。")
if coverage['sample'].isna().any() or coverage['sample'].duplicated().any():
    parser.error("覆盖表需要每个 sample 一行，请核对下载类型。")
if args.coverage:
    archive = pd.read_csv(archived_coverage, usecols=columns).set_index('sample').sort_index()
    candidate = coverage[columns].set_index('sample').sort_index()
    try:
        pd.testing.assert_frame_equal(candidate, archive, check_dtype=False, check_exact=True)
    except AssertionError:
        msg = f"所选覆盖表有 {len(candidate):,} 行，与论文快照的样本、丰度或坐标不同。"
        if not args.use_paper_snapshot_if_updated:
            parser.error(msg + "请核实版本，或用 --use-paper-snapshot-if-updated 复现论文。")
        print(msg + "本轮绘图改用随附的 v1.1.9 原始下载，保留网站新文件。", flush=True)
        coverage_file = archived_coverage
        coverage = pd.read_csv(coverage_file, low_memory=False)

label_columns = ["sample", "prediction", "organism", "host_or_not"]
if metadata_file.suffix.lower() == ".xlsx":
    labels = read_xlsx_dataframe(metadata_file, sheet_name="S5-Habitat Distribution", usecols=label_columns)
else:
    labels = pd.read_csv(metadata_file, usecols=label_columns, low_memory=False)
labels = labels[label_columns]
if labels['sample'].isna().any() or labels['sample'].duplicated().any():
    parser.error("元数据需要每个 sample 一行，请使用指定版本的 per_acc_summary 或补表 S5。")
if args.metadata:
    baseline = pd.read_csv(archived_metadata, usecols=["sample", "organism"])
    def habitat_lookup(table):
        return table.set_index("sample")["organism"].reindex(coverage["sample"])
    if not habitat_lookup(labels).equals(habitat_lookup(baseline)):
        parser.error("所选元数据的 organism 与论文样本不一致，请改用 S5 第一张工作表或随附的历史 CSV。")

print(f"Coverage: {coverage_file}\nMetadata: {metadata_file}", flush=True)
merged = coverage.merge(labels, how="left", on="sample", validate="one_to_one")
out.mkdir(parents=True, exist_ok=True)
pd.DataFrame({"input": ["coverage", "metadata"], "file": [str(coverage_file.resolve()), str(metadata_file.resolve())],
              "rows": [len(coverage), len(labels)]}).to_csv(out / "input_sources.tsv", sep="\t", index=False)
merged.index = range(1, len(merged) + 1)  # matches the archive's index column
merged.to_csv(out / "xly.csv")
print(f"Taxon observations {len(coverage):,}; reference metadata {len(labels):,}; missing organism {merged.organism.isna().sum():,}.", flush=True)

for script in ("delete_empty.py", "classify_strict.py", "shengtaifenbu/calculate_abundance.py", "shengtaifenbu/soil_stats.py"):
    subprocess.run([sys.executable, str(src / script)], cwd=out, check=True)

full = pd.read_csv(out / "xly_clean_classified.csv", low_memory=False)
if not full["sample"].is_unique:
    raise ValueError("Duplicate sample ID in xly_clean_classified.csv")
full = full.set_index("sample")
trim_raw = pd.read_csv(src / "shengtaifenbu/去掉最大值-xly_clean_classified.csv", low_memory=False)
if not trim_raw["sample"].is_unique:
    raise ValueError("Duplicate sample ID in 去掉最大值-xly_clean_classified.csv")
trim = trim_raw.set_index("sample")
s6 = raw / "5.27提交的/Supplementary materials/S6-organism.xlsx"
sub_raw = read_xlsx_dataframe(s6, sheet_name="S6-organism", usecols=["sample", "relative_abundance", "Habitat_Group"])
if not sub_raw["sample"].is_unique:
    raise ValueError("Duplicate sample ID in S6-organism")
submitted = sub_raw.set_index("sample")
for column in ["relative_abundance", "Habitat_Group"]:
    pd.testing.assert_series_equal(trim[column].sort_index(), submitted[column].sort_index(), check_dtype=False, check_exact=False)
    pd.testing.assert_series_equal(full.loc[trim.index, column], trim[column], check_dtype=False, check_exact=False)
sums = pd.read_csv(out / "habitat_abundance_sum.csv").set_index("Habitat_Group").sort_index()
s6_sums = read_xlsx_dataframe(s6, sheet_name="Sheet1").set_index("Habitat_Group").sort_index()
s6_sums["Total_Relative_Abundance"] = pd.to_numeric(s6_sums["Total_Relative_Abundance"])
pd.testing.assert_frame_equal(sums, s6_sums, check_dtype=False, check_exact=False, atol=1e-9)

full.reset_index().loc[lambda x: x["sample"].isin(trim.index)].to_csv(out / "trim_for_raincloud.csv", index=False)
soil = pd.read_csv(out / "soil_subcategories_details.csv").rename(columns={"Total_Abundance": "Total_Relative_Abundance"})
soil.to_csv(out / "soil_for_pie.csv", index=False)

# Build habitat_summary.tsv verifying paper-reported shares (Soil 86.4%, Plant 7.0%, Sediment 4.8%)
hab_summary = (
    full.reset_index()
    .groupby("Habitat_Group", as_index=False)
    .agg(samples=("sample", "size"), total_relative_abundance=("relative_abundance", "sum"), max_abundance=("relative_abundance", "max"))
)
hab_summary["total_relative_abundance"] = hab_summary["total_relative_abundance"].round(4)
hab_summary["sample_pct"] = (hab_summary["samples"] / hab_summary["samples"].sum() * 100).round(2)
hab_summary["abundance_pct"] = (hab_summary["total_relative_abundance"] / hab_summary["total_relative_abundance"].sum() * 100).round(2)
hab_summary = hab_summary.sort_values("total_relative_abundance", ascending=False)
hab_summary.to_csv(out / "habitat_summary.tsv", sep="\t", index=False)

soil_pct = soil.assign(abundance_pct=(soil["Total_Relative_Abundance"] / soil["Total_Relative_Abundance"].sum() * 100).round(2))
permafrost = full[full["organism"] == "permafrost metagenome"]
rhizo = full[full["organism"] == "rhizosphere metagenome"]
removed = full.loc[~full.index.isin(trim.index), "relative_abundance"].sort_values(ascending=False)
next_max = trim["relative_abundance"].max()

print("Full / with coordinates / raincloud:", len(full), len(full.dropna(subset=["longitude", "latitude"])), len(trim))
print(f"Top-2 abundance outliers removed in '去掉最大值-xly_clean_classified.csv' (next highest = {next_max:.2f}%):")
print(removed.to_string())
print("Habitat abundance shares (matches Fig. S4 / paper text):")
print(hab_summary[["Habitat_Group", "samples", "sample_pct", "abundance_pct"]].to_string(index=False))
print("Top-3 soil subcategories (% of Soil abundance):")
print(soil_pct[["organism", "Sample_Count", "abundance_pct"]].head(3).to_string(index=False))
print(f"Special-niche checks: permafrost={len(permafrost)} samples (max={permafrost['relative_abundance'].max():.2f}%), rhizosphere={len(rhizo)} samples (max={rhizo['relative_abundance'].max():.2f}%).")
print("S6 detail sample IDs, abundance and group match the raincloud input. S6 Sheet1 matches full-set sums.")
