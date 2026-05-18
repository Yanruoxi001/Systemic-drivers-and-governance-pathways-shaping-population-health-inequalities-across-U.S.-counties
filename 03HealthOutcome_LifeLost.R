# 1. 加载/安装必要的包
if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, sf, randomForest, fastshap, ggplot2, readr, slider)

# 2. 设置路径
life_lost_path <- "E:/USA Health Assessment/HealthOutcome/01LifeLost/LifeLost.csv"
index_path     <- "E:/USA Health Assessment/HealthOutcome/Index_order.csv"
shp_path       <- "E:/USA Health Assessment/HealthIndex/USA/USA.shp"
output_dir     <- "E:/USA Health Assessment/HealthOutcome/01LifeLost/"

# 3. 读取数据
life_lost <- read_csv(life_lost_path, show_col_types = FALSE) %>%
  mutate(CountyFIPS = as.numeric(as.character(CountyFIPS)))
indexes <- read_csv(index_path, show_col_types = FALSE) %>%
  mutate(CountyFIPS = as.numeric(as.character(CountyFIPS)))
usa_shp <- st_read(shp_path, quiet = TRUE)

vars <- c("AEHI", "WEHI", "SEHI", "BEHI", "MEHI", "HCHI", "SFHI", "EPHI", 
          "HEHI", "TPHI", "ASHI", "RSHI", "ELHI", "LLHI", "OSHI", "LSHI")

# 4. 定义通用的 GeoSHAP 工作流
run_geoshap_replacement <- function(target_year, exposure_window, label) {
  message("\n>>> 正在启动分析：", label)
  
  # A. 滑动平均与标准化
  env_smooth <- indexes %>%
    group_by(CountyFIPS) %>%
    arrange(Year) %>%
    mutate(across(all_of(vars), ~ slide_dbl(.x, mean, .before = exposure_window-1, .complete=T))) %>%
    filter(Year == target_year) %>%
    ungroup()
  
  final_df <- env_smooth %>%
    inner_join(life_lost %>% filter(Year == target_year), by = c("CountyFIPS", "Year")) %>%
    drop_na(all_of(vars), LifeLost) %>%
    mutate(across(all_of(vars), ~ as.numeric(scale(.)))) # 标准化
  
  geo_final <- usa_shp %>%
    mutate(GEOID_num = as.numeric(as.character(GEOID))) %>%
    inner_join(final_df, by = c("GEOID_num" = "CountyFIPS"))
  
  if(nrow(geo_final) < 50) return(NULL)

  # B. 运行全局随机森林 (作为 GeoSHAP 的基础解释模型)
  # 虽然我们有地理属性，但 SHAP 全局解释通常基于一个稳健的集成模型
  set.seed(123)
  cat("正在拟合随机森林模型...\n")
  rf_model <- randomForest(
    formula = as.formula(paste("LifeLost ~", paste(vars, collapse = "+"))),
    data = st_drop_geometry(geo_final),
    ntree = 500,
    importance = TRUE
  )

  # C. 计算 SHAP 值
  cat("正在计算 SHAP 解释值...\n")
  p_func <- function(object, newdata) { predict(object, newdata) }
  X_matrix <- as.matrix(st_drop_geometry(geo_final)[, vars])
  
  shap_res <- fastshap::explain(
    rf_model, 
    X = X_matrix, 
    nsim = 20, 
    pred_wrapper = p_func
  )
  
  # D. 绘图
  importance_df <- as.data.frame(shap_res) %>%
    summarise(across(everything(), ~ mean(abs(.)))) %>%
    pivot_longer(everything(), names_to = "Variable", values_to = "Importance") %>%
    arrange(desc(Importance))

  p <- ggplot(importance_df, aes(x = reorder(Variable, Importance), y = Importance)) +
    geom_col(fill = "#16a085") +
    coord_flip() +
    labs(title = paste("Geo-Interpretation:", label),
         subtitle = paste("Outcome: LifeLost | Window:", exposure_window, "yr"),
         x = "16 Health Indices", y = "Mean Absolute SHAP Value") +
    theme_minimal()
  
  ggsave(paste0(output_dir, "GeoSHAP_", label, ".png"), p, width = 10, height = 7)
  message(">>> [完成]：", label)
}

# 执行
try(run_geoshap_replacement(2019, 1, "1yr_Lag0"))
try(run_geoshap_replacement(2019, 3, "3yr_Lag2"))
try(run_geoshap_replacement(2019, 5, "5yr_Lag4"))