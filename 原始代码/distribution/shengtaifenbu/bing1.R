# ==============================================================================
# 代码一：8大生境相对丰度环形图
# ==============================================================================
library(ggplot2)
library(dplyr)

# 1. 读取数据 (使用您上传的汇总文件)
csv_file <- "habitat_abundance_sum.csv" 
if(file.exists(csv_file)) {
  df <- read.csv(csv_file)
} else {
  stop("找不到文件 habitat_abundance_sum.csv，请检查文件名！")
}

# 2. 处理数据 (直接计算百分比)
plot_data <- df %>%
  mutate(
    # 计算百分比
    percentage = Total_Relative_Abundance / sum(Total_Relative_Abundance) * 100,
    # 按照丰度大小排序(可选)，或者按固定顺序
    Habitat_Group = factor(Habitat_Group, levels = c("Soil", "Plant", "Water", "Marine", "Sediment", "Engineered", "Host", "Other"))
  ) %>%
  arrange(desc(Habitat_Group)) %>% # 排序以匹配绘图顺序
  mutate(
    ymax = cumsum(percentage),
    ymin = c(0, head(ymax, n = -1)),
    label_position = (ymax + ymin) / 2,
    label_text = paste0(Habitat_Group, "\n", round(percentage, 1), "%")
  )

# 3. 颜色配置 (保持统一)
my_colors <- c(
  "Soil"       = "#8B4513", "Plant"      = "#228B22", "Water"      = "#1E90FF",
  "Marine"     = "#00BFFF", "Sediment"   = "#000080", "Engineered" = "#FFA500", 
  "Host"       = "#DC143C", "Other"      = "grey70"
)

# 4. 绘图
p1 <- ggplot(plot_data, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = Habitat_Group)) +
  geom_rect(color = "white", size = 0.5) +
  # 指引线
  geom_segment(aes(x = 4, xend = 4.5, y = label_position, yend = label_position), color = "black", size = 0.5) +
  # 末端圆点
  geom_point(aes(x = 4.5, y = label_position), color = "black", size = 0.8) +
  # 标签
  geom_text(aes(x = 4.7, y = label_position, label = label_text), size = 3.5, fontface = "bold", color = "black", lineheight = 0.8) +
  
  coord_polar(theta = "y") +
  xlim(c(0, 6)) + # 0-3为空洞，3-4为环
  scale_fill_manual(values = my_colors) +
  theme_void() +
  theme(legend.position = "right", plot.title = element_text(hjust = 0.5, face = "bold", size = 16)) +
  labs(title = "Habitat Distribution (8 Groups)")

print(p1)
ggsave("PieChart_Habitat_8Groups.pdf", width = 8, height = 6)