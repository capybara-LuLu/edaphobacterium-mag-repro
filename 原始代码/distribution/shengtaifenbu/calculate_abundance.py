import pandas as pd

# 1. 读取已经分类好的文件
input_file = "xly_clean_classified.csv"
df = pd.read_csv(input_file)

# 2. 按 'Habitat_Group' 分组，并对 'relative_abundance' 列求和
# groupby: 分组
# ['relative_abundance'].sum(): 取这一列的数值进行累加
result = df.groupby('Habitat_Group')['relative_abundance'].sum().reset_index()

# 3. 给结果列起个好听的名字
result.columns = ['Habitat_Group', 'Total_Relative_Abundance']

# 4. 打印结果
print("="*30)
print("各生境相对丰度总和统计")
print("="*30)
print(result)

# 5. 如果你想保存这个统计结果到新表格
result.to_csv("habitat_abundance_sum.csv", index=False)
print(f"\n统计结果已保存为: habitat_abundance_sum.csv")