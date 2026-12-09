import pandas as pd

# 1. 定义基因组名单 (用于从基因ID中提取基因组名)
genomes = [
    "GCA_003153475.1", "GCA_005882995.1", "GCA_005883655.1", "GCA_005888865.1",
    "GCA_005888955.1", "GCA_005889025.1", "GCA_017880805.1", "GCA_030854785.1",
    "GCA_030948305.1", "GCA_030948365.1", "GCA_035262745.1", "GCA_035280325.1",
    "GCA_035499135.1", "GCA_035501215.1", "GCA_035501595.1", "GCA_035515295.1",
    "GCA_035543635.1", "GCA_035937235.1", "GCA_035568975.1", "GCA_035544935.1",
    "GCA_035607385.1", "GCA_035623155.1", "GCA_035937415.1", "GCA_035939595.1",
    "GCA_035996965.1", "GCA_036269335.1", "GCA_036270955.1", "GCA_036380055.1",
    "GCA_036382945.1", "GCA_036395475.1", "GCA_036491495.1", "GCA_036491555.1",
    "GCA_036493675.1", "GCA_036506975.1", "GCA_036786505.1", "GCA_039933695.1",
    "GCA_039934835.1", "GCA_040005035.1", "GCA_040005975.1", "GCA_041493285.1",
    "SRR32466021_bin.8", "SRR32466022_bin.6", "SRR32466025_bin.17",
    "SRR32466031_bin.1", "SRR32466052_bin.2"
]

# 2. 读取数据 (请确保文件名一致)
file_path = 'gene_to_KO_45.txt'
df = pd.read_csv(file_path, sep='\t', header=None, names=['GeneID', 'KO'])

# 3. 辅助函数：匹配基因ID属于哪个基因组
def get_genome(gene_id):
    for genome in genomes:
        if gene_id.startswith(genome):
            return genome
    return None

# 4. 数据清洗与转换
df['Genome'] = df['GeneID'].apply(get_genome)
df_clean = df.dropna(subset=['Genome'])  # 去掉匹配不到基因组的行
df_clean = df_clean[df_clean['KO'] != '-']  # 去掉没有KO注释的行

# 拆分逗号分隔的 KO 号 (例如 "ko:K001,ko:K002" -> 两行)
df_clean['KO_list'] = df_clean['KO'].apply(lambda x: x.split(','))
df_exploded = df_clean.explode('KO_list')
df_exploded['KO_clean'] = df_exploded['KO_list'].str.replace('ko:', '') # 去掉 ko: 前缀

# 5. 生成矩阵 (透视表)
# 行是 KO，列是 Genome，值是出现次数 (Count)
ko_matrix = df_exploded.groupby(['KO_clean', 'Genome']).size().unstack(fill_value=0)

# 6. 重新排列列顺序 (SRR 在前)
all_cols = ko_matrix.columns.tolist()
srr_cols = sorted([c for c in all_cols if c.startswith('SRR')])
gca_cols = sorted([c for c in all_cols if c.startswith('GCA')])

ordered_cols = srr_cols + gca_cols
ko_matrix_sorted = ko_matrix[ordered_cols]

# 7. 保存结果
output_filename = 'KEGG_KO_Matrix_Sorted.csv'
ko_matrix_sorted.to_csv(output_filename)

print(f"处理完成！文件已保存为 {output_filename}")
print(f"矩阵大小: {ko_matrix_sorted.shape}")
print("前5个列名 (验证顺序):", ko_matrix_sorted.columns[:5].tolist())