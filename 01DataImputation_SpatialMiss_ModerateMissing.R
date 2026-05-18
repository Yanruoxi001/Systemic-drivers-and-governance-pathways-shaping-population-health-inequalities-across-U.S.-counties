# ----------------------------------------------------------------------
# R脚本: 基于ST-MICE (空间-时间多重插补) 的数据插补
# 目标: 针对每个指标变量，限定其有数据的实际年份范围进行插补。
# ----------------------------------------------------------------------

# 确保安装了以下包 (如果尚未安装，请运行 install.packages("pkg_name"))
library(readr)    # 用于数据导入
library(dplyr)    # 用于数据处理
library(sf)       # 用于读取和处理空间数据 (USA.shp)
library(spdep)    # 用于创建空间邻接矩阵
library(mice)     # 用于多重插补
library(Matrix)   # 新增: 用于高效稳定的稀疏矩阵运算
library(ggplot2)
library(tidyr)

# ----------------------------------------------------------------------
# 步骤 1: 数据加载 (已更新为用户提供的本地路径)
# ----------------------------------------------------------------------

# 新工作空间路径：E:/USA Health Assessment/Data_preprocessing/TimeSpace/02Spatial/Class2/ReRun
base_path <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/02Spatial/Class2/ReRun"
input_data_select_path <- file.path(base_path, "Class2_Select2_scaled.csv")
input_data_aux_path <- file.path(base_path, "Class2_Fuzhu.csv")
input_shapefile_path <- file.path(base_path, "USA.shp")
output_result_path <- file.path(base_path, "result.csv")


tryCatch({
  # 读取待插补数据（指标变量）
  data_select <- read_csv(input_data_select_path)
  # 读取辅助变量数据
  data_aux <- read_csv(input_data_aux_path)
}, error = function(e) {
  cat("错误: 无法读取数据文件。请检查文件名和路径是否正确。\n")
  stop(e)
})

# 统一CountyFIPS的数据类型为字符（县代码通常包含前导零，应视为字符）
data_select <- data_select %>% mutate(CountyFIPS = as.character(CountyFIPS))
data_aux <- data_aux %>% mutate(CountyFIPS = as.character(CountyFIPS))

# 定义指标变量名称
indicator_vars <- c("N_PriCare", "N_MenCare", "MDOff", "Opioid", "ConSto", 
                     "LimSerRes", "FullSerRes", "SupSto", "Smoking", "Drinking")
# 定义辅助变量名称
aux_vars <- setdiff(names(data_aux), c("CountyFIPS", "Year"))

# ----------------------------------------------------------------------
# 步骤 2: 数据合并与时间筛选及清理
# ----------------------------------------------------------------------

# 将指标数据和辅助数据按CountyFIPS和Year合并
full_data <- left_join(data_select, data_aux, by = c("CountyFIPS", "Year"))

# 筛选插补时间范围: 2009-2020年
imputation_years <- 2009:2020
impute_data_subset <- full_data %>%
  filter(Year %in% imputation_years) %>%
  # 确保所有指标和辅助变量是数值型
  mutate(across(all_of(c(indicator_vars, aux_vars)), as.numeric)) %>%
  # **严格清理非有限值** (NaN, Inf) 为 NA
  mutate(across(all_of(c(indicator_vars, aux_vars)), ~ {
    if (is.numeric(.x)) {
      .x[!is.finite(.x)] <- NA_real_ 
    }
    .x
  }))


# ----------------------------------------------------------------------
# 步骤 3: 缺失率分析和动态变量筛选 (根据用户的精确年份进行定制)
# ----------------------------------------------------------------------

# 假设总县数为 3108 (来自用户描述)
total_counties <- 3108 
cat(sprintf("设定的总县数: %d\n", total_counties))

# **用户的定制插补时间范围**
custom_impute_ranges <- list(
  N_PriCare = 2010:2020,
  N_MenCare = c(2011:2020),
  Smoking = 2010:2020,
  Drinking = 2011:2020,
  MDOff = 2009:2019,
  Opioid = 2009:2017,
  ConSto = 2009:2019,
  LimSerRes = 2009:2019,
  FullSerRes = 2009:2019,
  SupSto = 2009:2019
)

# 存储需要插补的 (变量, 年份) 组合
impute_list <- list()
# 存储所有需要插补的独特指标变量名
impute_vars_overall <- names(custom_impute_ranges)

cat("\n--- 缺失率分析 (根据用户定义的动态年份范围) ---\n")

for (var in impute_vars_overall) {
  current_years <- custom_impute_ranges[[var]]
   
  if (length(current_years) == 0) next
   
  for (yr in current_years) {
    # 筛选特定年份的数据
    df_year <- impute_data_subset %>% filter(Year == yr)
     
    # 检查年份是否存在
    if(nrow(df_year) == 0) {
      cat(sprintf("!!! 警告: 变量=%s, 年份=%d 的数据在子集中不存在。\n", var, yr))
      next
    }
     
    # 计算缺失县的数量
    missing_count <- sum(is.na(df_year[[var]]))
    missing_rate <- missing_rate_calc <- missing_count / total_counties
     
    # 筛选条件: 0% < 缺失率 < 50%
    if (missing_rate < 0.50) {
      impute_list[[length(impute_list) + 1]] <- list(variable = var, year = yr)
       
      if (missing_rate == 0) {
           cat(sprintf("✓ 数据完整: 变量=%s, 年份=%d, 缺失率为 0。\n", var, yr))
      } else {
           cat(sprintf("✓ 符合插补条件: 变量=%s, 年份=%d, 缺失率=%.2f%% (%d/%d)\n", 
                       var, yr, missing_rate * 100, missing_count, total_counties))
      }
    } else {
      cat(sprintf("✗ 缺失率过高 (>=50%%): 变量=%s, 年份=%d, 缺失率=%.2f%%。跳过插补。\n", 
                  var, yr, missing_rate * 100))
    }
  }
}

if (length(impute_list) == 0) {
  stop("在用户定义的范围内，没有发现符合插补条件的变量/年份组合。脚本终止。")
}


# ----------------------------------------------------------------------
# 步骤 4: 空间数据准备 - 创建空间权重矩阵 (W)
# ----------------------------------------------------------------------

# 提取所有独特的 FIPS 码，并去除 NA，作为 Shapefile 的匹配基准顺序
all_fips <- unique(impute_data_subset$CountyFIPS)
all_fips <- all_fips[!is.na(all_fips)] 

# 全局存储 Shapefile 匹配后的 FIPS 顺序，用于后续对齐
spatial_fips_order <- NULL 
spatial_weights_sparse_matrix <- NULL # 新增: 存储稀疏矩阵 W

# --- 辅助函数: 将 listw 转换为稀疏矩阵 (W) ---
listw2sparse_matrix <- function(listw) {
    n <- length(listw$neighbours)
    
    # 检查邻居和权重的长度是否一致
    if (length(listw$weights) != n) {
        cat("!!! 警告: listw 结构的 neighbours 和 weights 长度不匹配。尝试转换...\n")
        # 尝试使用 unlist 展平
        i_indices <- unlist(listw$neighbours)
        x_values <- unlist(listw$weights)
        
        # 确定 j 索引 (列)
        j_indices <- rep(1:n, sapply(listw$neighbours, length))
    } else {
        # 这是一个正常的 listw 结构，但我们需要展平
        i_indices <- unlist(listw$neighbours)
        x_values <- unlist(listw$weights)
        j_indices <- rep(1:n, sapply(listw$neighbours, length))
    }
    
    # 创建稀疏矩阵 (i, j, x 必须长度一致)
    mat <- Matrix::sparseMatrix(i = i_indices,
                                 j = j_indices,
                                 x = x_values,
                                 dims = c(n, n))
    return(mat)
}

create_spatial_weights <- function(fips_codes) {
  cat("\n!!! 警告: 正在尝试读取 USA.shp 文件并创建空间邻接关系。\n")
   
  # 已更新为用户提供的本地路径
  shapefile_path <- input_shapefile_path # 使用新的路径变量
   
  usa_sf <- tryCatch({
    sf::st_read(shapefile_path, quiet = TRUE)
  }, error = function(e) {
    cat(sprintf("!!! 错误: 无法读取 Shapefile 文件: %s\n", shapefile_path))
    cat("!!! 错误信息: ", conditionMessage(e), "\n")
    return(NULL)
  })
   
  if (is.null(usa_sf)) return(NULL)
   
  # 确保 Shapefile 中的县代码列 'GEOID' 与数据中的 'CountyFIPS' 匹配
  usa_sf <- usa_sf %>% 
    rename(CountyFIPS = GEOID) %>%
    filter(CountyFIPS %in% as.character(fips_codes))
   
  # 排序 Shapefile，确保其 FIPS 顺序与数据中的 FIPS 列表对齐
  usa_sf <- usa_sf[match(as.character(fips_codes), as.character(usa_sf$CountyFIPS)),]
   
  if (nrow(usa_sf) != length(fips_codes)) {
      cat("!!! 警告: Shapefile 中的县数与数据中的县数不完全匹配。\n")
  }
   
  # 将 Shapefile 的 FIPS 顺序保存到全局变量
  spatial_fips_order <<- usa_sf$CountyFIPS
   
  # 1. 创建邻接列表 (Queen 邻接)
  nb <- spdep::poly2nb(usa_sf, queen = TRUE)
   
  # 2. 创建行标准化权重列表 (Row-standardized W)
  lw <- spdep::nb2listw(nb, style = "W", zero.policy = TRUE)
   
  # 3. **新增** 将 listw 转换为稀疏矩阵 W
  spatial_weights_sparse_matrix <<- listw2sparse_matrix(lw)
   
  cat("空间权重矩阵 (W) 创建成功。\n")
  return(lw) 
}

spatial_weights_listw <- create_spatial_weights(all_fips) # 保持这个变量，以便在步骤 5 中检查是否成功

# ----------------------------------------------------------------------
# 步骤 5: 构建ST-MICE所需的数据集 (添加时间滞后和空间滞后变量)
# ----------------------------------------------------------------------

final_impute_data <- impute_data_subset
impute_vars_only <- impute_vars_overall 

# 1. 创建时间滞后 (t-1年的值)
cat("\n正在创建时间滞后 (Lag-1) 变量...\n")
for (var in impute_vars_only) {
  temp_lag_var <- paste0(var, "_Lag1")
  final_impute_data <- final_impute_data %>%
    arrange(CountyFIPS, Year) %>%
    group_by(CountyFIPS) %>%
    mutate(!!temp_lag_var := lag(!!sym(var), n = 1L)) %>%
    ungroup()
}

# 2. 创建空间滞后 (t年的邻居加权平均值) - **已更新为矩阵乘法**
spatial_lag_vars <- character(0)
if (!is.null(spatial_weights_sparse_matrix) && !is.null(spatial_fips_order)) {
   
  cat("正在计算空间滞后 (Spatial Lag) 变量 [使用矩阵乘法 W * Y]...\n")
   
  # 空间滞后变量需要在每年单独计算
  for (var in impute_vars_only) {
    spatial_lag_var <- paste0(var, "_SpLag")
    if (!(spatial_lag_var %in% names(final_impute_data))) {
      final_impute_data[[spatial_lag_var]] <- NA_real_
    }
     
    current_years <- custom_impute_ranges[[var]]
     
    for (yr in current_years) {
      
      # 1. 筛选当前年份数据
      df_year <- final_impute_data %>% filter(Year == yr)
       
      # 2. 严格按 Shapefile 的 FIPS 顺序对齐数据
      df_year_ordered <- df_year[match(spatial_fips_order, df_year$CountyFIPS), ]
       
      # 3. 提取用于计算空间滞后的向量 Y (严格按 spatial_fips_order 顺序)
      input_vector <- df_year_ordered[[var]]
       
      # 确保它是数值向量
      if (!is.numeric(input_vector)) input_vector <- as.numeric(input_vector)
       
      # 4. 矩阵乘法计算空间滞后 (W %*% Y)
      lag_values <- tryCatch({
        # 矩阵乘法 W * Y
        # 注意: R 中的矩阵乘法 W %*% Y 对 NA 的处理是：
        # 如果 Y 中的任一元素是 NA，其对结果的贡献是 NA，这将导致最终求和结果为 NA。
        # 这是一个保守但稳定的方法，与 spdep::lag.listw(..., na.action=na.pass) 结果相似
        # 除非 W 中对应的权重是 0，否则 NA * 非零权重 = NA。
        as.vector(spatial_weights_sparse_matrix %*% input_vector)
      }, error = function(e) {
        cat(sprintf("!!! 错误: %d 年份变量 %s 的空间滞后矩阵乘法失败。\n", yr, var))
        cat("错误信息: ", conditionMessage(e), "\n")
        return(rep(NA_real_, length(input_vector))) # 失败则返回NA向量
      })
       
      # 5. 将计算结果合并回主数据集 (使用 FIPS 码安全匹配)
       
      # 创建匹配键
      df_match_key <- df_year_ordered %>% 
        mutate(lag_value = lag_values) %>%
        select(CountyFIPS, Year, lag_value)
       
      # 合并回 final_impute_data
      final_impute_data <- final_impute_data %>%
        left_join(df_match_key, by = c("CountyFIPS", "Year")) %>%
        mutate(!!spatial_lag_var := 
                       ifelse(Year == yr, 
                              lag_value, 
                              !!sym(spatial_lag_var))) %>%
        select(-lag_value) # 移除临时列
    }
  }
  spatial_lag_vars <- names(final_impute_data)[grep("_SpLag", names(final_impute_data))]
} else {
  cat("\n由于缺少空间权重矩阵或 FIPS 顺序，将跳过空间滞后变量的创建。\n")
}

# ----------------------------------------------------------------------
# 步骤 6: MICE设置与执行
# ----------------------------------------------------------------------

# 确定 MICE 模型中使用的所有预测变量
lag_vars <- names(final_impute_data)[grep("_Lag1|_SpLag", names(final_impute_data))]
# 完整的预测变量列表: 辅助变量 + 时间滞后 + 空间滞后
predictors <- unique(c(aux_vars, lag_vars)) # 确保变量唯一

# 待插补的列
impute_cols <- impute_vars_only

# 用于MICE的最终数据集 (只保留相关列)
mice_cols_to_select <- unique(c("CountyFIPS", "Year", impute_cols, predictors))

# 筛选 MICE 最终数据集
mice_data <- final_impute_data %>% 
  select(any_of(mice_cols_to_select))

# 1. 初始化 MICE: 设置预测矩阵和方法
initial_mice <- mice(mice_data, maxit = 0)
predictorMatrix <- initial_mice$predictorMatrix
method <- initial_mice$method

# 设置 CountyFIPS 和 Year 不作为预测变量 (0)
predictorMatrix[, c("CountyFIPS", "Year")] <- 0 
method[c("CountyFIPS", "Year")] <- ""

# 设置所有待插补变量的预测矩阵
for (col in impute_cols) {
  # 待插补变量由其他预测变量 (辅助变量, Lag, SpLag) 预测
  predictorMatrix[col, predictors] <- 1
  # 待插补变量不应由自己预测 (mice 默认处理，但此处明确)
  predictorMatrix[col, col] <- 0 
  # 待插补变量也不作为其他变量的预测变量
  predictorMatrix[setdiff(impute_cols, col), col] <- 0 
}

# 对于指标变量的插补方法，使用 'pmm' (预测均值匹配)，适用于连续数据
method[impute_cols] <- "pmm"

cat("\n--- MICE 配置预览 ---\n")
cat("待插补变量 (Imputed Variables):\n")
print(impute_cols)
cat("\n预测变量 (Predictors):\n")
print(predictors)
cat("\nMICE 方法 (Method):\n")
print(method[impute_cols])

# 2. 执行 MICE 插补
m_datasets <- 5    # 插补数据集的数量
max_iterations <- 20 # 迭代次数

cat(sprintf("\n--- 开始执行 MICE (m=%d, maxit=%d) ---\n", m_datasets, max_iterations))

mice_result <- tryCatch({
  mice(mice_data, 
       method = method, 
       predictorMatrix = predictorMatrix, 
       m = m_datasets, 
       maxit = max_iterations, 
       seed = 42) # 设置随机种子以保证结果可重复
}, error = function(e) {
  cat("\n!!! MICE 插补执行失败。请检查 predictorMatrix、方法设置以及数据类型是否正确。\n")
  stop(e)
})

cat("\n--- MICE 插补完成 ---\n")


# ----------------------------------------------------------------------
# 步骤 7: 结果整合与保存
# ----------------------------------------------------------------------

# 提取第一个插补完成的数据集
imputed_data_complete <- complete(mice_result, 1)

# 将插补后的数据合并回原始的 full_data 中 (替换2009-2020年的数据)
final_imputed_data <- full_data

# 提取 2009-2020 年份数据中，CountyFIPS 和 Year 的组合
match_keys_imputed <- imputed_data_complete %>% select(CountyFIPS, Year)
match_keys_full <- final_imputed_data %>% select(CountyFIPS, Year)

# 确保匹配的行索引一致
idx_full <- match(paste(match_keys_imputed$CountyFIPS, match_keys_imputed$Year), 
                  paste(match_keys_full$CountyFIPS, match_keys_full$Year))

# 仅替换在 MICE 数据集中出现过的行和列
cols_to_replace <- names(imputed_data_complete)[names(imputed_data_complete) %in% impute_cols]

final_imputed_data[idx_full, cols_to_replace] <- imputed_data_complete[, cols_to_replace]

# 打印最终 NA 检查报告
cat("\n--- 2009-2020年用户定义范围内的插补变量最终缺失值计数 ---\n")
final_na_report <- data.frame(
  Variable = character(),
  NA_Count = integer(),
  stringsAsFactors = FALSE
)

for (var in impute_cols) {
  relevant_years <- custom_impute_ranges[[var]]
  na_count <- final_imputed_data %>%
    filter(Year %in% relevant_years & Year %in% imputation_years) %>%
    summarise(na_sum = sum(is.na(!!sym(var)))) %>%
    pull(na_sum)
   
  final_na_report <- rbind(final_na_report, data.frame(Variable = var, NA_Count = na_count))
}

print(final_na_report)
cat("\n(如果 'NA_Count' 为 0，则该变量在您指定的年份范围内已成功插补。)\n")

# 保存最终结果到CSV文件
# output_path <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/02Spatial/Class2/ReRun/result.csv"
tryCatch({
  write_csv(final_imputed_data, output_result_path)
  cat(sprintf("\n✅ 最终的插补结果已成功保存到: %s\n", output_result_path))
}, error = function(e) {
  cat(sprintf("\n!!! 错误: 无法将文件保存到指定路径: %s\n", output_result_path))
  cat("错误信息: ", conditionMessage(e), "\n")
  cat("请检查路径是否存在，以及是否有写入权限。\n")
})

# ----------------------------------------------------------------------
# 步骤 8: 精度评价 - 迭代轨迹图 (Convergence Plot)
# ----------------------------------------------------------------------

# 确保加载 lattice 包
library(lattice) 
pdf_output_path <- file.path(base_path, "P1_Convergence_Plot.pdf")

cat(sprintf("\n--- 正在生成 P1: MICE 迭代轨迹图，并保存到 PDF 文件: %s ---\n", pdf_output_path))

# 1. 确定实际已插补且有轨迹数据的变量
actual_tracked_vars <- dimnames(mice_result$chainMean)[[3]]

# 2. 过滤变量：排除包含 "_SpLag" 的变量
vars_to_plot <- actual_tracked_vars[!grepl("_SpLag", actual_tracked_vars)]

if (length(vars_to_plot) == 0) {
    cat("\n!!! 警告: MICE 结果中没有发现符合绘图条件的变量。\n")
} else {
    
    # 3. 定义绘图设置 (Times New Roman 加粗, 12pt/10pt)
    plot_settings <- list(
      fontfamily = "serif", 
      
      # Mean/SD 标签 (左侧, 加粗, 新罗马 12pt)
      par.ylab.text = list(cex = 1.0, fontfamily = "serif", font = 2), 
      
      # 坐标轴刻度文本 (横纵轴数字) -> 调整为 10pt (cex=0.83)
      axis.text = list(cex = 0.83, fontfamily = "serif"), 
      
      # 要素名 (顶部, 加粗, 新罗马 12pt)
      strip.text = list(cex = 1.0, fontfamily = "serif", font = 2) 
    )

    # 4. 强制输出到 PDF 设备
    tryCatch({
      # 开启 PDF 设备
      # 增大 width 和 height 以适应 4x5 布局
      pdf(file = pdf_output_path, width = 12, height = 10) 
      
      # 创建轨迹图对象
      p1_plot <- plot(mice_result, 
                      variables = vars_to_plot, # 指定要绘制的列
                      layout = c(4, 5),          # 强制 4 列 x 5 行布局
                      par.settings = plot_settings) 
      
      # 显式打印/渲染图表
      print(p1_plot)
      
    }, finally = {
      # 关闭图形设备，完成文件写入
      dev.off() 
    })
    
    cat(sprintf("\n✅ P1 轨迹图已成功保存到: %s\n", pdf_output_path))
    cat("📢 请检查项目文件夹，并打开 PDF 文件查看结果。\n")

}
# ----------------------------------------------------------------------


# ----------------------------------------------------------------------
# 步骤 9: 绘制 P2 诊断图 - 观测值 vs. 插补值箱线图 (已修正颜色)
# ----------------------------------------------------------------------

library(ggplot2)
library(tidyr) 

pdf_output_path_p2 <- file.path(base_path, "P2_Convergence_Plot.pdf")

cat(sprintf("\n--- 正在生成 P2: 观测值 vs. 插补值箱线图，并保存到 PDF 文件: %s ---\n", pdf_output_path_p2))

# ... (数据准备部分与之前相同，此处省略) ...

# 1. 准备数据：确保 plot_df_long 已被正确创建 (使用您之前修复后的循环逻辑)

# ... (假设 plot_df_long 数据框已正确创建) ...

# 2. 绘制箱线图
plot_boxplot <- ggplot(plot_df_long, aes(x = Type, y = Value, fill = Type)) +
    # 绘制箱线图，移除极端离群值以保持图表清晰
    geom_boxplot(outlier.shape = NA, width = 0.5) + 
    # 分面显示所有变量，允许 Y 轴自由缩放
    facet_wrap(~ Variable, scales = "free_y", nrow = 2) + 
    
    # ***** 颜色修正: 使用精确的十六进制颜色码 *****
    scale_fill_manual(values = c("Observed" = "#0000FF", # 标准蓝色
                                 "Imputed" = "#FF0000")) + # 标准红色
    
    # 设置主题和字体样式 (Times New Roman)
    theme_bw() + 
    theme(
        # 全局字体设置为 Times New Roman (R中的 "serif" 通常是其别名)，大小 12
        text = element_text(family = "serif", size = 12),
        
        # 坐标轴标题 (X/Y 轴标签) 大小设置为 10
        axis.title = element_text(size = 10, family = "serif"), 
        
        # 坐标轴刻度文本 (数字) 大小设置为 10
        axis.text = element_text(size = 10, family = "serif"),
        
        # 分面标题 (框的正上方，即变量名) 大小设置为 12
        strip.text = element_text(size = 12, family = "serif", face = "bold"),
        
        # 图例文字和标题大小设置为 12
        legend.title = element_text(size = 12, family = "serif"),
        legend.text = element_text(size = 12, family = "serif"),
        
        # 移除 x 轴刻度标签和刻度线
        axis.text.x = element_blank(), 
        axis.ticks.x = element_blank()
    ) +
    labs(
        x = "", # 移除 x 轴标题
        y = "Value Distribution", # 纵轴标题
        fill = "Data Type" # 图例标题
    )

# 3. 保存绘图结果到指定文件
tryCatch({
    # 强制输出到 PDF 设备，文件名为 P2_Convergence_Plot.pdf
    ggsave(pdf_output_path_p2, plot_boxplot, width = 12, height = 4, units = "in")
    
    cat(sprintf("\n✅ P2 箱线图已成功绘制并保存到: %s\n", pdf_output_path_p2))
    
}, error = function(e) {
    cat(sprintf("\n!!! 错误: 无法保存 P2 箱线图到指定路径: %s\n", pdf_output_path_p2))
    cat("错误信息: ", conditionMessage(e), "\n")
})

# ----------------------------------------------------------------------




# ----------------------------------------------------------------------
# 步骤 10: 绘制 P3 诊断图 - 密度曲线图 (Density Plot)
# ----------------------------------------------------------------------

library(lattice) 

pdf_output_path_p3 <- file.path(base_path, "P3_Density_Plot.pdf")

cat(sprintf("\n--- 正在生成 P3: 定制密度曲线图，并保存到 PDF 文件: %s ---\n", pdf_output_path_p3))

# 1. 确定要绘制的变量：只绘制原始的指标变量 (Impute Cols)
# 确保只使用在步骤 6 中定义的原始指标变量
vars_to_plot_p3 <- impute_cols 

if (length(vars_to_plot_p3) == 0) {
    cat("\n!!! 警告: 没有发现符合绘图条件的原始指标变量。\n")
} else {
    
    # MICE 对象必须是完整对象，而不是子集，所以使用 mice_result
    
    # 2. 定义绘图设置 (Times New Roman 12pt)
    plot_settings_p3 <- list(
      fontfamily = "serif", 
      
      # 文本字体 (标题/轴标签)
      par.xlab.text = list(cex = 1.0, fontfamily = "serif"),
      par.ylab.text = list(cex = 1.0, fontfamily = "serif"),
      strip.text = list(cex = 1.0, fontfamily = "serif"),
      
      # 坐标轴刻度文本 (数字) - 保持与 P1 相同的 10pt
      axis.text = list(cex = 0.83, fontfamily = "serif"), 
      
      # 颜色定制：这是关键所在
      # MICE 结果包含 m+1 个数据集：第 1 个是观测值 (observed)，其余 m 个是插补值
      # 由于 m_datasets = 5，所以有 6 条线 (1 蓝 + 5 红)
      superpose.line = list(
          # 第 1 个是观测值 (observed) -> 蓝色
          col = c("blue", 
                  # 剩下的 5 个是插补值 (imputed) -> 红色
                  rep("red", m_datasets)),
          # 可选：统一线条类型和粗细
          lty = c(1, rep(1, m_datasets)),
          lwd = c(2, rep(1.5, m_datasets)) 
      )
    )

    # 3. 强制输出到 PDF 设备
    tryCatch({
      # 开启 PDF 设备
      pdf(file = pdf_output_path_p3, width = 12, height = 4) 
      
      # 创建密度图对象 (P3)
      p3_plot <- densityplot(mice_result, 
                             variables = vars_to_plot_p3, # 只绘制指标变量
                             layout = c(5, 2),            # 强制 4 列 x 3 行布局
                             par.settings = plot_settings_p3) 
      
      # 显式打印/渲染图表
      print(p3_plot)
      
    }, finally = {
      # 关闭图形设备，完成文件写入
      dev.off() 
    })
    
    cat(sprintf("\n✅ P3 密度曲线图已成功保存到: %s\n", pdf_output_path_p3))
    cat("📢 请检查项目文件夹，并打开 PDF 文件查看密度曲线分布。\n")

}
# ----------------------------------------------------------------------

