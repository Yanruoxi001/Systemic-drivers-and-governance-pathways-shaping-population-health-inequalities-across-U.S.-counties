# =============================================================
# 任务：伪历史验证版 (80/20 留出法) + 空间精度评价 + 8x9 布局
# 输出：Jingdu.csv (含测试集 MAE/Moran), Prediction_True.csv
# =============================================================

if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(tidyverse, lme4, performance, progress, gridExtra, showtext, sf, spdep, Metrics, cowplot)
showtext_auto()

# --- 1. 数据与地理准备 ---
path_pca    <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/03Temporal/01ConsecutiveMissing/3StruImpact/HSSM/PopSocial_Predicted_PCA.csv"
path_target <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/03Temporal/01ConsecutiveMissing/3StruImpact/HSSM/StruImpact_YuanData.csv"
path_shp    <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/04Second/Shapefile/USA.shp"
out_dir     <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/03Temporal/01ConsecutiveMissing/3StruImpact/HSSM/"

# 读取地图并格式化 FIPS
usa_map <- st_read(path_shp, quiet = TRUE) %>% 
  mutate(GEOID = sprintf("%05d", as.numeric(GEOID)))

# 预建空间邻接权重 (用于 Moran's I 计算)
nb <- poly2nb(usa_map, queen = TRUE)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

df_pca    <- read_csv(path_pca) %>% mutate(CountyFIPS = sprintf("%05d", as.numeric(CountyFIPS)))
df_target <- read_csv(path_target) %>% mutate(CountyFIPS = sprintf("%05d", as.numeric(CountyFIPS)))
df_all    <- df_pca %>% 
  left_join(df_target, by = c("Year", "CountyFIPS")) %>%
  mutate(StateFIPS = as.factor(substr(CountyFIPS, 1, 2)))

target_vars <- names(df_target)[3:ncol(df_target)]
factors     <- names(df_pca)[3:ncol(df_pca)]

df_prediction_all <- df_all %>% select(Year, CountyFIPS, StateFIPS) 
accuracy_report <- list()
plot_list <- list()

pb <- progress_bar$new(total = length(target_vars), format = "  Validation [:bar] :percent :var")

# --- 2. 伪历史验证循环 ---
for (v in target_vars) {
  pb$tick(tokens = list(var = v))
  
  # 提取当前变量所有非空观测
  v_obs_full <- df_all %>% filter(!is.na(!!sym(v)))
  if(nrow(v_obs_full) < 50) next
  
  # 【伪历史验证核心】：随机划分 80% 训练集, 20% 测试集
  set.seed(42)
  test_indices <- sample(1:nrow(v_obs_full), floor(nrow(v_obs_full) * 0.2))
  train_df <- v_obs_full[-test_indices, ]
  test_df  <- v_obs_full[test_indices, ]
  
  # 建模 (仅基于训练集)
  f_formula <- as.formula(paste(v, "~", paste(factors, collapse=" + "), "+ Year + (1 | StateFIPS)"))
  fit <- try(lmer(f_formula, data = train_df, control = lmerControl(optimizer = "bobyqa")), silent = TRUE)
  
  if (inherits(fit, "try-error") || isSingular(fit)) {
    fit_final <- lm(as.formula(paste(v, "~", paste(factors, collapse=" + "), "+ Year")), data = train_df)
    r2_train <- summary(fit_final)$r.squared
  } else {
    r2_train <- performance::r2(fit)$R2_conditional
    fit_final <- fit
  }
  
  # 【测试集评价】：在从未见过的数据上做预测
  test_preds <- predict(fit_final, newdata = test_df, allow.new.levels = TRUE)
  actuals_test <- test_df[[v]]
  
  # (1) MAE 计算
  mae_test <- Metrics::mae(actuals_test, test_preds)
  
  # (2) Moran's I 差值绝对值计算 (仅在测试集上对比)
  # 选择测试集中数据最丰富的年份
  eval_year <- test_df %>% count(Year) %>% slice_max(n, n=1) %>% pull(Year) %>% head(1)
  
  moran_diff_test <- NA
  spatial_obs <- test_df %>% filter(Year == eval_year) %>% select(CountyFIPS, val = !!sym(v))
  spatial_pre <- tibble(CountyFIPS = spatial_obs$CountyFIPS, 
                        val = test_preds[test_df$Year == eval_year])
  
  # 对齐地图
  map_obs <- usa_map %>% left_join(spatial_obs, by = c("GEOID" = "CountyFIPS"))
  map_pre <- usa_map %>% left_join(spatial_pre, by = c("GEOID" = "CountyFIPS"))
  
  if(sum(!is.na(map_obs$val)) > 15) {
    m_obs <- moran.test(map_obs$val, lw, zero.policy = TRUE, na.action = na.exclude)$estimate[1]
    m_pre <- moran.test(map_pre$val, lw, zero.policy = TRUE, na.action = na.exclude)$estimate[1]
    moran_diff_test <- abs(m_obs - m_pre)
  }
  
  # 全量预测 (用于后续生成填补文件)
  p_all <- predict(fit_final, newdata = df_all, allow.new.levels = TRUE)
  v_min <- min(v_obs_full[[v]], na.rm=T); v_max <- max(v_obs_full[[v]], na.rm=T)
  df_prediction_all[[v]] <- pmin(pmax(p_all, v_min), v_max * 1.2)
  
  # 精度报告记录
  nrmse_test <- sqrt(mean((actuals_test - test_preds)^2)) / (max(actuals_test) - min(actuals_test))
  
  accuracy_report[[v]] <- tibble(
    Variable = v, 
    R2_Train = round(r2_train, 4), 
    nRMSE_Test = round(nrmse_test, 4), 
    MAE_Test = round(mae_test, 4), 
    Moran_Diff_Test = round(as.numeric(moran_diff_test), 4),
    Validation = "80/20 Hold-out"
  )
}

# --- 3. 结果保存 ---
write_csv(bind_rows(accuracy_report), paste0(out_dir, "StruImpact_Jingdu_Validation.csv"))
write_csv(df_prediction_all, paste0(out_dir, "StruImpact_Prediction.csv"))

# 物理填补版保存
df_prediction_true <- df_target %>% mutate(CountyFIPS = sprintf("%05d", as.numeric(CountyFIPS)))
for (v in target_vars) {
  if(!(v %in% names(df_prediction_all))) next
  na_idx <- which(is.na(df_prediction_true[[v]]))
  df_prediction_true[[v]][na_idx] <- df_prediction_all[[v]][na_idx]
}
write_csv(df_prediction_true, paste0(out_dir, "StruImpact_Prediction_True.csv"))

# --- 4. 绘图部分 (8x9 布局) ---
for (v in target_vars) {
  if(!(v %in% names(df_prediction_all))) next
  d_plot <- tibble(Year = df_all$Year, Obs = df_all[[v]], Pre = df_prediction_all[[v]]) %>% 
    filter(Year <= 2020) %>% 
    group_by(Year) %>% 
    summarise(Obs_M = mean(Obs, na.rm=T), Pre_M = mean(Pre, na.rm=T), .groups="drop")

  p <- ggplot(d_plot, aes(x = Year)) +
    geom_line(aes(y = Pre_M, color = "Predicted"), linewidth = 3, linetype = "dashed") +
    geom_line(aes(y = Obs_M, color = "Observed"), linewidth = 3, na.rm = TRUE) +
    geom_point(data = filter(d_plot, !is.na(Obs_M)), aes(y = Obs_M, color = "Observed"), size = 3) +
    scale_color_manual(values = c("Observed" = "#457B9D", "Predicted" = "#E63946")) +
    scale_x_continuous(breaks = seq(2000, 2020, by = 5), limits = c(2000, 2020)) +
    labs(title = v, x = NULL, y = NULL) +
    theme_bw(base_family = "serif") +
    theme(legend.position = "none",
          plot.title = element_text(size = 60, family="Times New Roman", face = "bold", hjust = 0.5), 
          axis.text = element_text(size = 20), panel.grid.minor = element_blank())
  plot_list[[v]] <- p
}

# 图例提取与大图保存
get_legend <- function(p){
  tmp <- ggplot_gtable(ggplot_build(p))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  return(tmp$grobs[[leg]])
}
tmp_p <- ggplot(tibble(x=1, y=1, Type=c("Observed", "Predicted")), aes(x, y, color=Type, linetype=Type)) +
  geom_line(linewidth = 3) + geom_point(size = 6) +
  scale_color_manual(values = c("Observed" = "#457B9D", "Predicted" = "#E63946")) +
  scale_linetype_manual(values = c("Observed" = "solid", "Predicted" = "dashed")) +
  theme(legend.position = "bottom", legend.text = element_text(size = 80, face = "bold"),
        legend.key.width = unit(6, "cm"), legend.title = element_blank())

main_grid <- grid.arrange(do.call(arrangeGrob, c(plot_list, ncol = 8, nrow = 9)),
                          get_legend(tmp_p), ncol = 1, heights = c(20, 1))

ggsave(paste0(out_dir, "StruImpact_Compair.jpg"), main_grid, width = 60, height = 65, dpi = 150, limitsize = FALSE)

cat("\n[任务完成] 伪历史验证已结束。请检查 Jingdu_Validation.csv。")