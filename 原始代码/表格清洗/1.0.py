import re
import pandas as pd
import os

# 1. 设置文件路径 (确保这两个文件在你的 PyCharm 项目文件夹里)
tree_file = 'sedi_bac_new3_final.treefile'
csv_file = 'xly2_filter.csv'

print(f"🚀 开始执行数据清洗任务...\n")

# ==================== 1. 强力清洗树文件 (Tree) ====================
try:
    with open(tree_file, 'r') as f:
        tree_content = f.read()

    # 正则规则：保留 GCA/GCF_数字.版本，删掉后面直到分隔符(:或,)前的所有乱码
    pattern_gca = r'(GC[AF]_\d+\.\d+)[^:,)]*'
    tree_clean = re.sub(pattern_gca, r'\1', tree_content)

    # 去除 .fa / .fasta 后缀
    tree_clean = re.sub(r'\.fa', '', tree_clean)
    tree_clean = re.sub(r'\.fasta', '', tree_clean)

    with open('cleaned_tree.treefile', 'w') as f:
        f.write(tree_clean)
    print(f"✅ [1/3] 树文件清洗完成 -> 已生成 'cleaned_tree.treefile'")

except FileNotFoundError:
    print(f"❌ 错误：找不到文件 '{tree_file}'，请确认文件就在当前文件夹里！")
    exit()

# ==================== 2. 同步清洗表格 (CSV) ====================
try:
    df = pd.read_csv(csv_file)


    def clean_id_v2(x):
        x = str(x).strip()
        # 提取 GCA 核心编号
        match = re.search(r'(GC[AF]_\d+\.\d+)', x)
        if match:
            return match.group(1)
        # 去除文件后缀
        if x.endswith('.fa'):
            return x[:-3]
        if x.endswith('.fasta'):
            return x[:-6]
        return x


    if 'accession' in df.columns:
        df['accession'] = df['accession'].apply(clean_id_v2)
        # 保存为 txt 给 table2itol 使用
        df.to_csv('cleaned_metadata.txt', sep='\t', index=False)
        print(f"✅ [2/3] 表格清洗完成 -> 已生成 'cleaned_metadata.txt'")
    else:
        print("❌ 错误：CSV里没找到 'accession' 列，请检查表头拼写！")
        exit()

except FileNotFoundError:
    print(f"❌ 错误：找不到文件 '{csv_file}'")
    exit()

# ==================== 3. 智能结果分析 (看这里！) ====================
# 提取清洗后的 ID
tree_ids = set(re.findall(r'([A-Za-z0-9_\.]+):', tree_clean))
# 过滤掉纯数字的 Bootstrap 值（防止干扰统计）
tree_ids = {x for x in tree_ids if not (x.isdigit() or (x.replace('.', '', 1).isdigit()))}

csv_ids = set(df['accession'].unique())
overlap = tree_ids.intersection(csv_ids)

print("\n" + "=" * 40)
print(f"📊 最终结果统计报告")
print("=" * 40)
print(f"1. 树文件里的 ID 总数:   {len(tree_ids)}  (即进化树上有多少个树枝)")
print(f"2. 表格文件里的 ID 总数: {len(csv_ids)}  (即你有多少行元数据)")
print(f"3. 成功匹配的 ID 数量:   {len(overlap)}  (关键指标！)")
print("-" * 40)

#