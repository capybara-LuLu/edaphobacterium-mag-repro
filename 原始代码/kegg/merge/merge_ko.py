import pandas as pd

# 1. 读取两个文件
# 读取含有基因数量的矩阵文件
df_kegg = pd.read_csv("KEGG_KO_Matrix_Sorted.csv")

# 读取待合并的文件（因为该文件没有表头，所以必须加上 header=None）
df_target = pd.read_csv("to be merge.csv", header=None)

# 2. 对齐 KO 列名
# to be merge.csv 的第 2 列（Python索引为1）是 KO 号
# 我们将其重命名为 'KO_clean'，这样两个表格就有了相同的连接键（Key）
df_target = df_target.rename(columns={1: 'KO_clean'})

# 3. 按照 KO 号进行合并 (Merge)
# how='left' 表示以 target 文件的行为准，只合并能匹配上 KO 号的数据
merged_df = pd.merge(df_target, df_kegg, on='KO_clean', how='left')

# （可选优化）如果某些 KO 号在 KEGG 矩阵里找不到对应，会产生 NaN(空值)
# 你可以用下面的代码将空值填充为 0
merged_df = merged_df.fillna(0)

# 4. 导出合并后的结果
# 结果会保存到当前目录下
merged_df.to_csv("merged_result.csv", index=False)

print("合并完成！请在左侧项目目录中查看 merged_result.csv 文件。")