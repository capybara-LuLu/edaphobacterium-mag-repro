# ==============================================================================
# 1. 自动检查并安装缺失的包
# ==============================================================================
my_packages <- c("ggplot2", "sf", "rnaturalearth", "rnaturalearthdata", "dplyr", "stringr")
new_packages <- my_packages[!(my_packages %in% installed.packages()[,"Package"])]
if(length(new_packages) > 0) install.packages(new_packages)
sapply(my_packages, require, character.only = TRUE)

# ==============================================================================
# 2. 读取与清洗数据
# ==============================================================================
# 请确保使用您新上传的文件名
csv_file <- "xly_clean_classified.csv" 

if(file.exists(csv_file)) {
  df <- read.csv(csv_file)
} else {
  stop("找不到文件，请检查文件名！")
}

# 过滤经纬度为空的行
df_clean <- df %>% filter(!is.na(longitude) & !is.na(latitude))

# ==============================================================================
# 3. 设置分类因子顺序
# ==============================================================================
df_classified <- df_clean
levels_order <- c("Soil", "Plant", "Water", "Marine", "Sediment", "Engineered", "Host", "Other")
df_classified$Habitat_Group <- factor(df_classified$Habitat_Group, levels = levels_order)

# ==============================================================================
# 4. 准备数据 (sf 对象)
# ==============================================================================
sites_sf <- st_as_sf(df_classified, coords = c("longitude", "latitude"), crs = 4326)
world <- ne_countries(scale = "medium", returnclass = "sf")

# ==============================================================================
# 5. 颜色配置
# ==============================================================================
main_colors <- c(
  "Soil"       = "#8B4513",   # 棕色
  "Plant"      = "#228B22",   # 绿色
  "Water"      = "#1E90FF",   # 亮蓝 
  "Marine"     = "#00BFFF",   # 深天蓝 
  "Sediment"   = "#000080",   # 深蓝
  "Engineered" = "#FFA500",   # 橙色
  "Host"       = "#DC143C",   # 红色 
  "Other"      = "grey70"     # 灰色
)

# ==============================================================================
# 6. 绘图 (超细轮廓版)
# ==============================================================================
p <- ggplot() +
  # --- 1. 世界地图底图 ---
  geom_sf(data = world, fill = "grey90", color = "white", size = 0.3) +
  
  # --- 2. 样本点 (空心 + 细轮廓) ---
  geom_sf(data = sites_sf, 
          aes(size = relative_abundance, 
              color = Habitat_Group), 
          fill = NA,                  # 空心
          shape = 21,                 # 圆圈
          alpha = 0.8,                # 透明度
          
          # 【关键修改 1】轮廓变细 (原代码是 1，现在改为 0.2)
          stroke = 0.2) +             
  
  # --- 3. 坐标轴与范围 ---
  coord_sf(expand = FALSE, xlim = c(-180, 180), ylim = c(-90, 90)) +
  scale_x_continuous(breaks = c(-100, 0, 100)) +
  scale_y_continuous(breaks = c(-50, 0, 50)) +
  
  # --- 4. 颜色与大小设置 ---
  scale_color_manual(values = main_colors, name = "Habitat Type") +
  scale_size_area(max_size = 8, breaks = c(2, 4, 6), name = "Relative Abundance") +
  
  # --- 5. 布局与美化 ---
  labs(x = NULL, y = NULL) + 
  
  theme_minimal() + 
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    panel.border = element_rect(fill = NA, color = "black", size = 0.5),
    panel.grid.major = element_line(color = "grey90", linetype = "dashed", size = 0.3),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 9, color = "grey50"), 
    legend.position = "bottom",
    legend.box = "vertical",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9),
    plot.margin = margin(10, 10, 10, 10)
  ) + 
  
  # --- 6. 图例样式 ---
  guides(
    # 【关键修改 2】图例轮廓也变细 (改为 0.5，太细了图例看不清颜色，0.5 刚好)
    color = guide_legend(override.aes = list(size = 5, shape = 21, fill = NA, stroke = 0.5)),
    
    # 【保持修复】nrow 必须是整数
    size = guide_legend(nrow = 1) 
  )

print(p)
ggsave("Global_Map_Thin_Stroke.pdf", plot = p, width = 12, height = 7)
ggsave("Global_Map_Thin_Stroke.png", plot = p, width = 12, height = 7, dpi = 300)