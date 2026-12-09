import csv
import re
from collections import defaultdict

input_file = "gene_to_KO_45.txt"
output_file = "KEGG_KO_Matrix_Sorted.csv"

def extract_genome(gene_id):
    m1 = re.match(r"^(GCA_\d+\.\d+)", gene_id)
    if m1:
        return m1.group(1)

    m2 = re.match(r"^(SRR\d+_bin\.\d+)", gene_id)
    if m2:
        return m2.group(1)

    return None

# KO -> Genome -> count
ko_genome_counts = defaultdict(lambda: defaultdict(int))
genomes_found = set()
unmatched = []

with open(input_file, "r", encoding="utf-8") as f:
    reader = csv.reader(f, delimiter="\t")
    for row in reader:
        if len(row) < 2:
            continue

        gene_id = row[0].strip()
        ko_field = row[1].strip()

        if not ko_field or ko_field == "-":
            continue

        genome = extract_genome(gene_id)
        if genome is None:
            unmatched.append(gene_id)
            continue

        genomes_found.add(genome)

        kos = [x.strip().replace("ko:", "") for x in ko_field.split(",") if x.strip()]
        for ko in kos:
            if ko:
                ko_genome_counts[ko][genome] += 1

# 列排序：SRR 在前，GCA 在后
srr_cols = sorted([g for g in genomes_found if g.startswith("SRR")])
gca_cols = sorted([g for g in genomes_found if g.startswith("GCA")])
ordered_genomes = srr_cols + gca_cols

# 行排序：KO 升序
ordered_kos = sorted(ko_genome_counts.keys())

with open(output_file, "w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow(["KO"] + ordered_genomes)

    for ko in ordered_kos:
        row = [ko] + [ko_genome_counts[ko].get(genome, 0) for genome in ordered_genomes]
        writer.writerow(row)

print(f"处理完成：{output_file}")
print(f"识别到 genome 数量: {len(ordered_genomes)}")
print("Genome 列表：")
for g in ordered_genomes:
    print(g)

print(f"KO 数量: {len(ordered_kos)}")

if unmatched:
    print(f"警告：有 {len(unmatched)} 条 GeneID 无法识别 genome，前10条如下：")
    for x in unmatched[:10]:
        print(x)

if len(ordered_genomes) < 45:
    print("警告：当前输入文件包含的 genome 少于 45 个，说明 gene_to_KO_45.txt 可能不完整。")