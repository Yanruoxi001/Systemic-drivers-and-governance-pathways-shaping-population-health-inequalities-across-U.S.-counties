# ==============================================================================
# 三维度健康结构解构 (Ternary Health Structure - 35聚类全要素精修版)
# 核心逻辑：1. SKATER K=35 聚类 2. 全样本中心判定 3. 手动重构精修绘图
# ==============================================================================

# 1. 环境准备
if (!require("pacman")) install.packages("pacman")
pacman::p_load(sf, spdep, dplyr, tidyr, ggplot2, ggtern, RColorBrewer, purrr)

# 路径设置
data_path <- "E:/USA Health Assessment/HealthIndex/Cluster/Sanwei/Index_order.csv"
shp_path  <- "E:/USA Health Assessment/HealthIndex/Cluster/Sanwei/USA/USA.shp"
out_dir   <- "E:/USA Health Assessment/HealthIndex/Cluster/Sanwei/Result/"
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 2. 数据处理与得分计算
print("--- 步骤 1: 计算维度得分与去重处理 ---")
df <- read.csv(data_path, check.names = FALSE)
indices <- names(df)[3:18]

eco_vars <- c("Air_Envir", "Water_Envir", "Soil_Envir", "Built_Envir", "Mete_Envir")
soc_vars <- c("Healthcare", "Service", "Poverty", "Energy", "Transportation")
pop_vars <- c("Language", "Age", "Race", "Occupational", "Education", "Lifestyle")

# 标准化与时间稳定性加权
df_z <- df %>% group_by(Year) %>% mutate(across(all_of(indices), ~ as.numeric(scale(.x)))) %>% ungroup()
s_base <- df_z %>% group_by(CountyFIPS) %>% 
  summarise(across(all_of(indices), list(mean = ~mean(.x, na.rm=TRUE), sd = ~sd(.x, na.rm=TRUE))))

# 构建矩阵并统一格式
score_raw <- data.frame(CountyFIPS = sprintf("%05.0f", as.numeric(as.character(s_base$CountyFIPS))))
for(idx in indices) {
  m <- s_base[[paste0(idx, "_mean")]]; s <- s_base[[paste0(idx, "_sd")]]
  s[is.na(s)] <- 0; m[is.na(m)] <- 0
  w <- 1 / (1 + (s / (abs(m) + 0.01)))
  score_raw[[idx]] <- m * w
}

# 解决 3109 报错，保留 3108 行
score_matrix <- score_raw %>%
  mutate(temp_sum = rowSums(across(all_of(indices), abs))) %>%
  group_by(CountyFIPS) %>%
  slice_max(order_by = temp_sum, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(-temp_sum)

# 聚合三大维度原始得分
sanwei_score <- score_matrix %>%
  mutate(
    Ecology = rowMeans(select(., all_of(eco_vars))),
    Socioeconomic = rowMeans(select(., all_of(soc_vars))),
    Population = rowMeans(select(., all_of(pop_vars)))
  ) %>%
  select(CountyFIPS, Ecology, Socioeconomic, Population)

# 3. 空间准备与匹配深度核查
print("--- 步骤 2: 构建空间邻接关系与 ID 匹配核查 ---")
usa_shp_full <- st_read(shp_path, quiet = TRUE) %>% 
  mutate(MATCH_ID = sprintf("%05.0f", as.numeric(as.character(ID))))

matched_ids <- intersect(sanwei_score$CountyFIPS, usa_shp_full$MATCH_ID)
count_matched <- length(matched_ids)

cat("\n==========================================")
cat("\n【县代码匹配深度核查报告】")
cat("\n1. CSV 处理后唯一县数:     ", nrow(score_matrix))
cat("\n2. 地图文件总县数:         ", nrow(usa_shp_full))
cat("\n3. 成功匹配县数:           ", count_matched)
cat("\n4. 匹配失败流失数:         ", nrow(score_matrix) - count_matched)
cat("\n==========================================\n")

if(count_matched < 3000) stop("匹配成功数显著不足！")

usa_shp <- usa_shp_full %>% filter(MATCH_ID %in% matched_ids) %>% arrange(MATCH_ID)
sanwei_score <- sanwei_score %>% filter(CountyFIPS %in% matched_ids) %>% arrange(CountyFIPS)

# 构建空间权重
mat_3d <- as.matrix(sanwei_score[, c("Ecology", "Socioeconomic", "Population")])
nb <- poly2nb(usa_shp, queen = TRUE)
if(any(card(nb) == 0)){
  knn <- knearneigh(st_centroid(usa_shp), k = 6); nb_knn <- knn2nb(knn)
  for(i in which(card(nb) == 0)) nb[[i]] <- nb_knn[[i]]
}

# 4. 执行 SKATER 聚类 (锁定 K = 35)
print("--- 步骤 3: 正在执行 K=35 的空间约束聚类 ---")
set.seed(42)
lcosts <- nbcosts(nb, mat_3d)
listw  <- nb2listw(nb, lcosts, style = "W", zero.policy = TRUE)
mst    <- mstree(listw)

final_k <- 35 
res_skater <- skater(mst[,1:2], mat_3d, ncuts = final_k - 1)
sanwei_score$Cluster_ID <- res_skater$groups

# 5. 基于聚类中心点进行 9 大类划分
print("--- 步骤 4: 基于 35 个聚类中心进行 9 大类判定 ---")
cluster_centers <- sanwei_score %>%
  group_by(Cluster_ID) %>%
  summarise(across(c(Ecology, Socioeconomic, Population), mean, na.rm = TRUE))

# 参考分位数
Q1_E <- quantile(sanwei_score$Ecology, 0.25); Q3_E <- quantile(sanwei_score$Ecology, 0.75)
Q1_S <- quantile(sanwei_score$Socioeconomic, 0.25); Q3_S <- quantile(sanwei_score$Socioeconomic, 0.75)
Q1_P <- quantile(sanwei_score$Population, 0.25); Q3_P <- quantile(sanwei_score$Population, 0.75)

# 对中心点进行归类逻辑
cluster_classified <- cluster_centers %>%
  mutate(
    E_norm = (Ecology - min(Ecology)) / (max(Ecology) - min(Ecology)) + 0.001,
    S_norm = (Socioeconomic - min(Socioeconomic)) / (max(Socioeconomic) - min(Socioeconomic)) + 0.001,
    P_norm = (Population - min(Population)) / (max(Population) - min(Population)) + 0.001,
    Sum_N  = E_norm + S_norm + P_norm,
    wE_center = E_norm / Sum_N, wS_center = S_norm / Sum_N, wP_center = P_norm / Sum_N
  ) %>%
  mutate(class = case_when(
    Ecology > Q3_E & Socioeconomic > Q3_S & Population > Q3_P ~ "Integrated Advantage",
    Ecology < Q1_E & Socioeconomic < Q1_S & Population < Q1_P ~ "Integrated Disadvantage",
    wE_center > 0.45 ~ "Ecology-Dominant",
    wS_center > 0.45 ~ "Socioeconomic-Dominant",
    wP_center > 0.45 ~ "Population-Dominant",
    wE_center > 0.35 & wS_center > 0.35 ~ "Ecology–Socioeconomic Synergy",
    wE_center > 0.35 & wP_center > 0.35 ~ "Ecology–Population Synergy",
    wS_center > 0.35 & wP_center > 0.35 ~ "Socioeconomic–Population Synergy",
    TRUE ~ "Transition Region"
  ))

# 6. 数据合并与坐标计算
target_order <- c("Integrated Advantage", "Integrated Disadvantage", "Ecology-Dominant", 
                  "Socioeconomic-Dominant", "Population-Dominant", "Ecology–Socioeconomic Synergy", 
                  "Ecology–Population Synergy", "Socioeconomic–Population Synergy", "Transition Region")

sanwei_final <- sanwei_score %>%
  mutate(
    E_norm = (Ecology - min(Ecology)) / (max(Ecology) - min(Ecology)) + 0.001,
    S_norm = (Socioeconomic - min(Socioeconomic)) / (max(Socioeconomic) - min(Socioeconomic)) + 0.001,
    P_norm = (Population - min(Population)) / (max(Population) - min(Population)) + 0.001,
    Sum_N  = E_norm + S_norm + P_norm,
    wE = E_norm / Sum_N, wS = S_norm / Sum_N, wP = P_norm / Sum_N
  ) %>%
  left_join(select(cluster_classified, Cluster_ID, class), by = "Cluster_ID")

sanwei_final$class <- factor(sanwei_final$class, levels = target_order)
write.csv(sanwei_final, paste0(out_dir, "Sanwei_K35_FullSample_Results.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 7. 三元相图可视化 (终极精修定稿版)
# ------------------------------------------------------------------------------
print("--- 步骤 5: 正在生成精修三元相图 ---")

# 颜色与网格配置
C_ECO <- "#769E84" # 绿色 (Top, 横向线)
C_SOC <- "#698BB8" # 蓝色 (Left, 左上->右下线)
C_POP <- "#E35959" # 红色 (Right, 左下->右上线)
C_GRAY <- "grey90" # 极浅灰色

my_colors <- c(
  "Integrated Advantage" = "#E35959", "Integrated Disadvantage" = "#698BB8",
  "Ecology-Dominant" = "#ECF0BD", "Socioeconomic-Dominant" = "#FCC690",
  "Population-Dominant" = "#F7A372", "Ecology–Socioeconomic Synergy" = "#AABBBD",
  "Ecology–Population Synergy" = "#ED7B55", "Socioeconomic–Population Synergy" = "#AABBBD",
  "Transition Region" = "#D3D3D3"
)

# 生成手动网格数据 (0.2 主网格, 0.1 次网格)
ticks_major <- seq(0.2, 0.8, by = 0.2)
ticks_minor <- seq(0.1, 0.9, by = 0.1)

gen_grid <- function(ticks) {
  t_grid <- data.frame(x=1-ticks, y=ticks, z=0, xend=0, yend=ticks, zend=1-ticks)
  r_grid <- data.frame(x=0, y=1-ticks, z=ticks, xend=1-ticks, yend=0, zend=ticks)
  l_grid <- data.frame(x=ticks, y=0, z=1-ticks, xend=ticks, yend=1-ticks, zend=0)
  list(T=t_grid, R=r_grid, L=l_grid)
}

grid_major <- gen_grid(ticks_major)
grid_minor <- gen_grid(ticks_minor)

# 绘图逻辑
ternary_p <- ggtern(data = sanwei_final, aes(x = wS, y = wE, z = wP)) + 
  
  # --- 第一层：灰色细分背景网格 ---
  geom_segment(data = grid_minor$T, aes(x=x,y=y,z=z,xend=xend,yend=yend,zend=zend), color=C_GRAY, size=0.2, inherit.aes=F) +
  geom_segment(data = grid_minor$R, aes(x=x,y=y,z=z,xend=xend,yend=yend,zend=zend), color=C_GRAY, size=0.2, inherit.aes=F) +
  geom_segment(data = grid_minor$L, aes(x=x,y=y,z=z,xend=xend,yend=yend,zend=zend), color=C_GRAY, size=0.2, inherit.aes=F) +
  
  # --- 第二层：物理色彩主格网 (1343 虚线) ---
  geom_segment(data = grid_major$T, aes(x=x,y=y,z=z,xend=xend,yend=yend,zend=zend), 
               color = C_ECO, linetype = "1343", size = 0.6, inherit.aes = FALSE) +
  geom_segment(data = grid_major$R, aes(x=x,y=y,z=z,xend=xend,yend=yend,zend=zend), 
               color = C_POP, linetype = "1343", size = 0.6, inherit.aes = FALSE) +
  geom_segment(data = grid_major$L, aes(x=x,y=y,z=z,xend=xend,yend=yend,zend=zend), 
               color = C_SOC, linetype = "1343", size = 0.6, inherit.aes = FALSE) +
  
  # --- 第三层：散点 ---
  geom_point(aes(color = class), alpha = 0.6, size = 1.2) +
  limit_tern(1, 1, 1) + 
  scale_color_manual(values = my_colors) +
  
  # --- 第四层：样式微调 ---
  theme_bw() + 
  theme_nogrid() + 
  theme_hidearrows() + 
  
  labs(T = "Ecology", 
       L = "                                                                                                                                                           Socioeconomic", 
       R = "Population                          ") +
  
  theme(
    text = element_text(family = "serif", face = "bold"),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.margin = margin(t = -25, r = 0, b = 0, l = 0, unit = "pt"), 
    legend.text = element_text(size = 16, family = "serif", face = "bold"),
    
    panel.background = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1.5),
    
    # 轴标题与刻度标签字体优化
    tern.axis.title.T = element_text(color = C_ECO, size = 20), 
    tern.axis.title.L = element_text(color = C_SOC, size = 20), 
    tern.axis.title.R = element_text(color = C_POP, size = 20), 
    tern.axis.line.T  = element_line(color = C_ECO, size = 2), 
    tern.axis.line.L  = element_line(color = C_SOC, size = 2), 
    tern.axis.line.R  = element_line(color = C_POP, size = 2), 
    tern.axis.text.T  = element_text(color = C_ECO, size = 18),
    tern.axis.text.L  = element_text(color = C_SOC, size = 18),
    tern.axis.text.R  = element_text(color = C_POP, size = 18)
  ) +
  guides(color = guide_legend(title = NULL, ncol = 3, byrow = TRUE))

# 保存图片 (高分辨率)
ggsave(paste0(out_dir, "Sanwei_Ternary_K35_Final_Clean.png"), ternary_p, width = 10, height = 11, dpi = 800)

cat("\n>>> 任务圆满完成！已生成全样本结果 CSV 与精修三元图。\n")