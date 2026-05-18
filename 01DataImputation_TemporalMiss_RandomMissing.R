# 1. 环境准备与字体设置
library(tidyverse)
library(lme4)      # 高效实现层级/混合效应模型
library(Metrics)   # 精度评价指标 (MAE, RMSE等)
library(showtext)  # 字体管理
library(gridExtra)
library(cowplot)
library(sf)        # 处理空间数据
library(spdep)     # 计算莫兰指数

# 设置 Times New Roman 字体
font_add("Times New Roman", "times.ttf")
showtext_auto()

# 2. 数据读取与空间权重准备
yuan_path  <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/03Temporal/02RandomMissing/AirPollution/RandomMiss_Air_YuanData.csv"
fuzhu_path <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/03Temporal/02RandomMissing/AirPollution/RandomMiss_Air_Fuzhu.csv"
shp_path   <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/04Second/Shapefile/USA.shp"

yuan_raw <- read.csv(yuan_path)
fuzhu_raw <- read.csv(fuzhu_path)

# --- 重要：统一所有数据的 CountyFIPS 格式为 5 位字符串 (处理前导零) ---
yuan_raw$CountyFIPS  <- sprintf("%05d", as.numeric(yuan_raw$CountyFIPS))
fuzhu_raw$CountyFIPS <- sprintf("%05d", as.numeric(fuzhu_raw$CountyFIPS))

# 加载矢量图并统一 ID 格式
usa_map <- st_read(shp_path, quiet = TRUE)
# 假设 shp 中的 ID 字段为 GEOID (请根据实际 shp 修改字段名)
usa_map$CountyFIPS <- sprintf("%05d", as.numeric(usa_map$GEOID))

# 建立空间邻接权重 (Queen 邻接)
nb <- poly2nb(usa_map, queen = TRUE)
listw <- nb2listw(nb, style = "W", zero.policy = TRUE)

# 合并数据
full_data <- left_join(yuan_raw, fuzhu_raw, by = c("Year", "CountyFIPS"))

# 3. 变量定义与配置
targets <- c("Benzene", "HCHO", "CH3CHO", "CCl4", "BTD13", "Naphthalene", "EO", "DieselPM")

formulas <- list(
  DieselPM    = "DieselPM ~ BC + NO2 + PM25 + Prcp + (1|CountyFIPS) + (1|Year)",
  Benzene     = "Benzene ~ NO2 + BC + MeanT + (1|CountyFIPS) + (1|Year)",
  BTD13       = "BTD13 ~ NO2 + PM25 + (1|CountyFIPS) + (1|Year)",
  HCHO        = "HCHO ~ O3 + Sunlight + MaxT + (1|CountyFIPS) + (1|Year)",
  CH3CHO      = "CH3CHO ~ O3 + Sunlight + MaxT + (1|CountyFIPS) + (1|Year)",
  Naphthalene = "Naphthalene ~ BC + PM25 + MaxT + (1|CountyFIPS) + (1|Year)",
  CCl4        = "CCl4 ~ Year + VP + Prcp + (1|CountyFIPS)",
  EO          = "EO ~ PM25 + VP + MeanT + (1|CountyFIPS) + (1|Year)"
)

# 准备存储对象
yuce_df <- yuan_raw[, c("Year", "CountyFIPS")]
eval_results <- data.frame()
plot_list <- list()

# 4. 循环建模、预测与评估
for (v in targets) {
  message(paste("Modeling latent exposure for:", v))
  
  # 准备建模数据 (排除目标变量为空的行)
  train_data <- full_data[!is.na(full_data[[v]]), ]
  
  # 运行层级模型 (REML = FALSE 适合预测)
  fit <- lmer(as.formula(formulas[[v]]), data = train_data, REML = FALSE)
  
  # 执行全序列预测
  pred_col <- paste0(v, "_pred")
  full_data[[pred_col]] <- predict(fit, newdata = full_data, allow.new.levels = TRUE)
  
  # (1) 存储预测结果
  yuce_df[[v]] <- full_data[[pred_col]]
  
  # (3) 精度评价 (基于观测年份真实值 vs 拟合值)
  actuals <- train_data[[v]]
  preds_train <- predict(fit)
  
  r2_val <- cor(actuals, preds_train)^2
  nrmse_val <- rmse(actuals, preds_train) / mean(actuals, na.rm = TRUE)
  mae_val <- mae(actuals, preds_train) # 新增指标 1: MAE
  
  # --- 新增指标 2: 莫兰指数差绝对值 (针对观测年份进行空间验证) ---
  obs_years <- unique(train_data$Year)
  moran_diffs <- c()
  
  for (yr in obs_years) {
    # 提取当前年份的地图数据
    # 注意：此处 left_join 时 CountyFIPS 均已为 character
    year_map <- usa_map %>%
      left_join(full_data %>% filter(Year == yr) %>% select(CountyFIPS, !!sym(v), !!sym(pred_col)), 
                by = "CountyFIPS")
    
    # 确保该年份有足够的观测值点用于计算空间统计量
    if(sum(!is.na(year_map[[v]])) > 30) {
      m_obs <- moran.test(year_map[[v]], listw, zero.policy = TRUE, na.action = na.exclude)$estimate[1]
      m_pre <- moran.test(year_map[[pred_col]], listw, zero.policy = TRUE, na.action = na.exclude)$estimate[1]
      moran_diffs <- c(moran_diffs, abs(m_pre - m_obs))
    }
  }
  avg_moran_diff <- if(length(moran_diffs) > 0) mean(moran_diffs, na.rm = TRUE) else NA
  
  # 将结果汇总到精度表
  eval_results <- rbind(eval_results, data.frame(
    Variable = v, 
    R2 = round(r2_val, 4), 
    nRMSE = round(nrmse_val, 4),
    MAE = round(mae_val, 4),
    Moran_AbsDiff = round(avg_moran_diff, 4)
  ))
  
  # (4) 绘图准备：全国年度趋势
  p_data <- full_data %>%
    group_by(Year) %>%
    summarise(
      Observed = mean(get(v), na.rm = TRUE),
      Predicted = mean(get(pred_col), na.rm = TRUE)
    ) %>%
    pivot_longer(cols = c(Observed, Predicted), names_to = "Type", values_to = "Value")
  
  plot_list[[v]] <- ggplot(p_data, aes(x = Year, y = Value, color = Type, linetype = Type)) +
    geom_line(linewidth = 1.2) +
    geom_point(aes(shape = Type), size = 2.5) +
    scale_color_manual(values = c("Observed" = "black", "Predicted" = "red")) +
    scale_linetype_manual(values = c("Observed" = "solid", "Predicted" = "dashed")) +
    labs(subtitle = v) +
    theme_bw() +
    theme(
      text = element_text(family = "Times New Roman", size = 15),
      plot.subtitle = element_text(hjust = 0.5, size = 18, face = "bold"),
      legend.position = "none",
      axis.title = element_blank(),
      panel.grid.minor = element_blank()
    )
}

# (2) 生成“真值保存”的插补文件 (Baozhen)
baozhen_df <- yuan_raw
for (v in targets) {
  miss_idx <- is.na(baozhen_df[[v]])
  baozhen_df[[v]][miss_idx] <- yuce_df[[v]][miss_idx]
}

# 5. 文件输出
output_base <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/03Temporal/02RandomMissing/AirPollution/"
write.csv(yuce_df, paste0(output_base, "RandomMiss_Air_Yuce.csv"), row.names = FALSE)
write.csv(baozhen_df, paste0(output_base, "RandomMiss_Air_Baozhen.csv"), row.names = FALSE)
write.csv(eval_results, paste0(output_base, "RandomMiss_Air_Jingdu.csv"), row.names = FALSE)

# 6. 排版绘图输出
legend_plot <- plot_list[[1]] + theme(legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size=18))
common_legend <- get_legend(legend_plot)

g_row1 <- grid.arrange(grobs = plot_list[1:3], ncol = 3)
g_row2 <- grid.arrange(grobs = plot_list[4:6], ncol = 3)
g_row3 <- grid.arrange(plot_list[["EO"]], plot_list[["DieselPM"]], common_legend, ncol = 3)

final_fig <- grid.arrange(g_row1, g_row2, g_row3, ncol = 1)

ggsave(paste0(output_base, "Comparison_Plot.png"), 
       final_fig, width = 16, height = 15, dpi = 300)

cat("\n[任务完成] 精度评价报告已包含 MAE 和 Moran's I 差值。")