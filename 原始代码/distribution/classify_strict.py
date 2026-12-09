import pandas as pd

# 1. 读取文件
input_file = "xly_clean.csv"
try:
    df = pd.read_csv(input_file)
    print(f"成功读取文件，共 {len(df)} 行数据。")
except FileNotFoundError:
    print(f"错误：找不到文件 {input_file}，请确保文件在同一目录下。")
    exit()

# 2. 定义严格的映射字典 (全称匹配，不使用关键字检索)
# 根据 xly_clean.csv 中的实际内容制定
organism_map = {
    # === Soil (土壤) ===
    "soil metagenome": "Soil",
    "peat metagenome": "Soil",
    "permafrost metagenome": "Soil",
    "rice paddy metagenome": "Soil",      # 稻田土
    "outdoor metagenome": "Soil",         # 户外环境通常指地表
    "biocrust metagenome": "Soil",
    "urban metagenome": "Soil",           # 城市土壤/环境
    "terrestrial metagenome": "Soil",
    "subsurface metagenome": "Soil",      # 地下/深层土壤
    "beach sand metagenome": "Soil",      # 沙滩沙土

    # === Plant (植物) ===
    "rhizosphere metagenome": "Plant",
    "root metagenome": "Plant",
    "plant metagenome": "Plant",
    "leaf litter metagenome": "Plant",    # 枯枝落叶层
    "wood decay metagenome": "Plant",
    "rhizoplane metagenome": "Plant",
    "leaf metagenome": "Plant",
    "moss metagenome": "Plant",
    "root nodule metagenome": "Plant",
    "lichen metagenome": "Plant",

    # === Water (淡水/一般水体) ===
    "freshwater metagenome": "Water",
    "groundwater metagenome": "Water",
    "aquatic metagenome": "Water",
    "riverine metagenome": "Water",
    "drinking water metagenome": "Water",
    "pond metagenome": "Water",
    "lake water metagenome": "Water",
    "hot springs metagenome": "Water",
    "watershed metagenome": "Water",
    "glacier metagenome": "Water",
    "runoff metagenome": "Water",         # 径流

    # === Sediment (沉积物) ===
    "sediment metagenome": "Sediment",
    "freshwater sediment metagenome": "Sediment",
    "wetland metagenome": "Sediment",     # 湿地通常归为沉积环境
    "marine sediment metagenome": "Sediment",
    "bog metagenome": "Sediment",

    # === Marine (海洋) ===
    "marine metagenome": "Marine",
    "estuary metagenome": "Marine",       # 河口/咸淡水
    "mangrove metagenome": "Marine",      # 红树林
    "marine plankton metagenome": "Marine",
    "seawater metagenome": "Marine",

    # === Engineered (工程/人工环境) ===
    "wastewater metagenome": "Engineered",
    "sludge metagenome": "Engineered",
    "aquaculture metagenome": "Engineered", # 水产养殖
    "activated sludge metagenome": "Engineered",
    "plastic metagenome": "Engineered",
    "biofilm metagenome": "Engineered",
    "anaerobic digester metagenome": "Engineered",
    "biofilter metagenome": "Engineered",
    "compost metagenome": "Engineered",
    "bioreactor metagenome": "Engineered",
    "biofloc metagenome": "Engineered",
    "manure metagenome": "Engineered",
    "bioreactor sludge metagenome": "Engineered",
    "mixed culture metagenome": "Engineered",
    "biogas fermenter metagenome": "Engineered",
    "solid waste metagenome": "Engineered",
    "microbial fuel cell metagenome": "Engineered",
    "plastisphere metagenome": "Engineered",
    "landfill metagenome": "Engineered",

    # === Host (宿主) ===
    "gut metagenome": "Host",
    "invertebrate metagenome": "Host",
    "feces metagenome": "Host",
    "chicken gut metagenome": "Host",
    "skin metagenome": "Host",
    "termitarium metagenome": "Host",     # 白蚁巢
    "fish gut metagenome": "Host",

    # === Other (其他/极端/特殊) ===
    "mine metagenome": "Other",
    "mine drainage metagenome": "Other",
    "cave metagenome": "Other",
    "rock metagenome": "Other",
    "fungus metagenome": "Other",
    "oil metagenome": "Other",
    "mine tailings metagenome": "Other",
    "food production metagenome": "Other",
    "food metagenome": "Other",
    "food fermentation metagenome": "Other",
    "hydrothermal vent metagenome": "Other",
    "microbial mat metagenome": "Other",  # 微生物席
    "factory metagenome": "Other",
    "indoor metagenome": "Other",
    "salt mine metagenome": "Other"
}

# 3. 执行映射 (创建 Habitat_Group 列)
# map 函数进行严格匹配，匹配不上的会变成 NaN (空值)
df['Habitat_Group'] = df['organism'].map(organism_map)

# 检查是否有未匹配的内容 (兜底检查)
unmapped = df[df['Habitat_Group'].isna()]['organism'].unique()
if len(unmapped) > 0:
    print(f"警告：发现未分类的生境：{unmapped}，将自动归类为 'Other'")
    df['Habitat_Group'] = df['Habitat_Group'].fillna('Other')

# 4. 计算各分类的样本数 (创建 Group_Count 列)
# transform('count') 会计算该组的总数，并填入每一行
df['Group_Count'] = df.groupby('Habitat_Group')['Habitat_Group'].transform('count')

# 5. 生成报告并打印
print("\n" + "="*30)
print("     分类统计报告 (Report)")
print("="*30)
summary = df['Habitat_Group'].value_counts()
print(summary)
print(f"\n总计样本数: {summary.sum()}")
print("="*30)

# 6. 保存结果 (包含新增的最后两列)
output_file = "xly_clean_classified.csv"
df.to_csv(output_file, index=False)
print(f"\n结果已保存至: {output_file}")