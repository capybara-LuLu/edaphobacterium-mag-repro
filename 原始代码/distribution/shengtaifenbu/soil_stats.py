import pandas as pd

# 1. 读取已经分类好的文件
input_file = "xly_clean_classified.csv"
try:
    df = pd.read_csv(input_file)
except FileNotFoundError:
    print(f"找不到文件 {input_file}，请确认文件名正确。")
    exit()

# 2. 筛选出 Habitat_Group 为 "Soil" 的所有行
soil_df = df[df['Habitat_Group'] == 'Soil']

# 3. 按 'organism' (小类) 分组统计
#agg函数可以同时计算多个指标：
# 'organism': 'count' -> 计算有多少行（样本数）
# 'relative_abundance': 'sum' -> 计算丰度之和
stats = soil_df.groupby('organism').agg({
    'organism': 'count',
    'relative_abundance': 'sum'
}).rename(columns={'organism': 'Sample_Count', 'relative_abundance': 'Total_Abundance'})

# 4. 整理结果
# 把 organism 从索引变成一列，并按样本数从多到少排序
stats = stats.reset_index().sort_values(by='Sample_Count', ascending=False)

# 5. 打印预览
print("="*40)
print("     Soil 生境下各小类统计")
print("="*40)
print(stats)
print("="*40)
print(f"Soil 类总样本数: {stats['Sample_Count'].sum()}")
print(f"Soil 类总丰度: {stats['Total_Abundance'].sum():.2f}")

# 6. 保存为单独的 CSV 文件
output_file = "soil_subcategories_details.csv"
stats.to_csv(output_file, index=False)
print(f"\n结果已保存至: {output_file}")