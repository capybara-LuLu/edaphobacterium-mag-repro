# ==============================================================================
# 1. 加载包
# ==============================================================================
library(ggplot2)
library(dplyr)

# ==============================================================================
# 2. 读取数据
# ==============================================================================
csv_file <- "去掉最大值-xly_clean_classified.csv" 
if(file.exists(csv_file)) {
  df <- read.csv(csv_file)
} else {
  stop("找不到文件，请检查文件名！")
}

# 确保生境列顺序
levels_order <- c("Soil", "Plant", "Water", "Marine", "Sediment", "Engineered", "Host", "Other")
df_plot <- df %>% 
  filter(!is.na(Habitat_Group)) %>%
  mutate(Habitat_Group = factor(Habitat_Group, levels = levels_order))

# ==============================================================================
# 3. 颜色配置
# ==============================================================================
my_colors <- c(
  "Soil"       = "#8B4513", "Plant"      = "#228B22", "Water"      = "#1E90FF",
  "Marine"     = "#00BFFF", "Sediment"   = "#000080", "Engineered" = "#FFA500", 
  "Host"       = "#DC143C", "Other"      = "grey70"
)

# ==============================================================================
# 4. 绘图：黑框全包 + 无网格 + 大字体 + 线性坐标轴
# ==============================================================================
p_final_linear <- ggplot(df_plot, aes(fill = Habitat_Group, color = Habitat_Group)) +
  
  # --- 1. 左边的“雨” (散点) ---
  geom_jitter(
    aes(x = as.numeric(Habitat_Group) - 0.1, y = relative_abundance), 
    width = 0.15, 
    height = 0,   
    size = 0.3,
    alpha = 0.4
  ) +
  
  # --- 2. 右边的“云” (小提琴) ---
  {
    if("gghalves" %in% loadedNamespaces()) {
      gghalves::geom_half_violin(
        aes(x = as.numeric(Habitat_Group), y = relative_abundance),
        side = "r",
        position = position_nudge(x = 0.1),
        alpha = 0.6,
        color = NA,
        trim = FALSE,
        scale = "width"
      )
    } else {
      geom_violin(
        aes(x = as.numeric(Habitat_Group) + 0.1, y = relative_abundance, group = Habitat_Group),
        alpha = 0.6,
        color = NA,
        trim = FALSE,
        scale = "width",
        width = 1.2 
      )
    }
  } +
  
  # --- 3. 定制 Y 轴刻度 (【修改点】改为线性等间距) ---
  scale_y_continuous(
    # trans = "sqrt",  <-- 【已删除】这行代码，恢复默认的线性坐标轴
    breaks = c(0, 1, 2, 3), # 保持您想要的刻度数值
    labels = c("0", "1", "2", "3")
  ) +
  
  # --- 4. 修复 X 轴 ---
  scale_x_continuous(
    breaks = 1:8, 
    labels = levels_order, 
    limits = c(0.5, 8.5)   
  ) +
  
  # --- 5. 美化 ---
  scale_fill_manual(values = my_colors) +
  scale_color_manual(values = my_colors) +
  
  labs(x = "Habitat Group", y = "Relative Abundance (%)") +
  
  # 使用 theme_bw 主题作为基础
  theme_bw() + 
  
  theme(
    legend.position = "none", 
    
    # 字体设置：统一并放大为原来的2倍
    axis.text.x = element_text(angle = 45, hjust = 1, size = 15, color = "black"),
    axis.text.y = element_text(size = 15, color = "black"),
    axis.title = element_text(size = 15, face = "bold"),    
    
    # 黑框全包 (四面封闭)
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    
    # 去掉背景网格线
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(), 
    
    # 去掉背景色，保持白色
    panel.background = element_rect(fill = "white"),
    
    plot.margin = margin(20, 20, 20, 20)
  )

# ==============================================================================
# 5. 保存
# ==============================================================================
print(p_final_linear)
ggsave("Raincloud_Final_Linear.pdf", width = 12, height = 10)
ggsave("Raincloud_Final_Linear.png", width = 12, height = 10, dpi = 300)