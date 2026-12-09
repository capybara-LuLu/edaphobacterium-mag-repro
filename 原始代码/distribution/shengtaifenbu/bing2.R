# ==============================================================================
# 代码二：Soil 生境子类详细分布环形图
# ==============================================================================
library(ggplot2)
library(dplyr)
library(RColorBrewer) # 加载颜色包

# 1. 读取数据
csv_file <- "soil_subcategories_details.csv" 
if(file.exists(csv_file)) {
  df_sub <- read.csv(csv_file)
} else {
  stop("找不到文件 soil_subcategories_details.csv，请检查文件名！")
}

# 2. 处理数据
plot_data_sub <- df_sub %>%
  # 过滤掉相对丰度为0的行(如果有)
  filter(Total_Relative_Abundance > 0) %>%
  mutate(
    percentage = Total_Relative_Abundance / sum(Total_Relative_Abundance) * 100
  ) %>%
  # 按照百分比从大到小排序，这样饼图会很顺畅
  arrange(desc(percentage)) %>%
  mutate(
    # 设置因子水平，保证画图顺序一致
    organism = factor(organism, levels = organism), 
    ymax = cumsum(percentage),
    ymin = c(0, head(ymax, n = -1)),
    label_position = (ymax + ymin) / 2,
    # 标签：如果是非常小的类别(<1%)，可以选择不显示文字，避免重叠
    label_text = ifelse(percentage > 1, paste0(organism, "\n", round(percentage, 1), "%"), "")
  )

# 3. 颜色配置 (因为类别不固定，使用自动扩展的调色板)
# 使用 Set3 或 Paired 色板，并扩展颜色数量
color_count <- nrow(plot_data_sub)
getPalette <- colorRampPalette(brewer.pal(9, "Set3")) # 或者用 "Paired"

# 4. 绘图
p2 <- ggplot(plot_data_sub, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = organism)) +
  geom_rect(color = "white", size = 0.5) +
  
  # 指引线 (只给大于1%的画线，防止密密麻麻)
  geom_segment(aes(x = 4, xend = 4.5, y = label_position, yend = label_position), 
               color = ifelse(plot_data_sub$percentage > 1, "black", NA), size = 0.5) +
  
  geom_point(aes(x = 4.5, y = label_position), 
             color = ifelse(plot_data_sub$percentage > 1, "black", NA), size = 0.8) +
  
  geom_text(aes(x = 4.7, y = label_position, label = label_text), 
            size = 3, fontface = "bold", color = "black", lineheight = 0.8) +
  
  coord_polar(theta = "y") +
  xlim(c(0, 6)) +
  
  # 自动填充颜色
  scale_fill_manual(values = getPalette(color_count)) +
  
  theme_void() +
  theme(legend.position = "right", plot.title = element_text(hjust = 0.5, face = "bold", size = 16)) +
  labs(title = "Soil Subcategories Distribution")

print(p2)
ggsave("PieChart_Soil_Subcategories.pdf", width = 9, height = 7)
ggsave("PieChart_Soil_Subcategories.png", width = 9, height = 7)