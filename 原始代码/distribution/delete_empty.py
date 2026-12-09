import pandas as pd

# 1. 读取你的文件
input_file = "xly.csv"
df = pd.read_csv(input_file)

print(f"处理前总行数: {len(df)}")

# 2. 删除 organism 这一列为空值 (NaN) 的行
# subset 参数指定了只检查 'organism' 这一列
df_clean = df.dropna(subset=['organism'])

# 额外保险：防止有的是“空字符串”而不是真正的空值
# 这行代码会把那些看起来是空的（比如只有空格）也删掉
df_clean = df_clean[df_clean['organism'].astype(str).str.strip() != '']

print(f"处理后总行数: {len(df_clean)}")
print(f"一共删除了 {len(df) - len(df_clean)} 行")

# 3. 保存为新文件 (推荐保存为新文件，防止误删覆盖)
output_file = "xly_clean.csv"
df_clean.to_csv(output_file, index=False)

print(f"成功！已保存为: {output_file}")