# ---------------------------------------------------------------------------- #
# Spatial KNN Imputation for County Health Assessment Data (R Script)
# Author: Gemini
# Date: December 2025
# ---------------------------------------------------------------------------- #

# 1. 库加载和环境设置
# 确保安装了所需的包：
# install.packages(c("readxl", "dplyr", "tidyr", "sf", "spdep", "writexl"))
library(readxl)
library(dplyr)
library(tidyr)
library(sf)     # 用于处理空间数据 (shapefile)
library(spdep)  # 用于构建空间邻接关系和权重
# stringr 库不再需要，因为我们使用更鲁棒的 read_excel 列类型指定

# ---------------------------- CONFIGURATION --------------------------------- #

# !!! 替换为您的实际文件路径 !!!
health_data_path <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/01Data/PopHealth_all.xlsx"
shapefile_path   <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/01Data/USA.shp"
output_data_path <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/01Data/PopHealth_imputed_low_missing.xlsx"

# 县总数 (用于计算缺失率)
TOTAL_COUNTIES <- 3108

# 缺失率阈值
MISSING_RATE_THRESHOLD <- 0.03 # 3%

# ---------------------------------------------------------------------------- #


# 2. 数据加载和清洗

# 加载健康评估数据
message("Step 2: Loading health data with explicit column types for stability...")
tryCatch({
  
  # 1. 尝试读取数据的前几行以获取列名和变量列表
  # 获取原始列名 (read_excel的col_types参数需要基于原始列名)
  col_names_original <- names(read_excel(health_data_path, n_max = 0))
  
  # 确定所有列的类型：Year为数值, CountyFIPS为文本, 其他指标为数值
  col_types_for_read <- rep("numeric", length(col_names_original))
  
  # 找到 'CountyFIPS' 列的位置
  fips_col_index <- which(col_names_original == "CountyFIPS")
  
  if(length(fips_col_index) > 0) {
    # FIPS码最好读成文本，避免数值溢出或丢失前导零
    col_types_for_read[fips_col_index] <- "text" 
  }
  # Year列可以保持 numeric
  
  # 2. 使用明确的列类型重新加载整个数据
  # 这将强制所有指标为数值 (numeric)，大大提高数据读取的稳定性。
  health_data <- read_excel(health_data_path, col_types = col_types_for_read)
  
  # 3. 重新设置列名（使用清理后的版本）
  names(health_data) <- make.names(col_names_original, unique = TRUE)
  
  # 统一县代码列名以便后续连接
  health_data <- health_data %>%
    rename(FIPS = CountyFIPS) %>%
    mutate(FIPS = as.character(FIPS)) # 确保FIPS作为字符串处理
    
  # 获取指标变量名称（排除Year和FIPS）
  indicator_vars <- setdiff(names(health_data), c("Year", "FIPS"))
  
  # 最终确保所有指标为双精度浮点数 (double)，虽然 read_excel 已经强制，但再次转换更安全
  health_data <- health_data %>%
    mutate(across(all_of(indicator_vars), ~as.double(.)))
  
  # --- FIX 1: 针对UV问题，添加诊断性检查 ---
  for (var in indicator_vars) {
    if (all(is.na(health_data[[var]])) && var != "UV") { # 排除UV，如果它就是应该全NA
       warning(paste("Variable '", var, "' is entirely NA after loading. Check the raw Excel data format for this column."))
    } else if (all(is.na(health_data[[var]])) && var == "UV") {
       message("NOTE: Variable 'UV' is entirely NA after loading. This usually means the column contains non-numeric text in the source data.")
    }
  }
  # ------------------------------------------
  
}, error = function(e) {
  stop(paste("Error loading health data:", e$message))
})


# 加载空间数据 (Shapefile)
message("Step 2: Loading spatial data...")
tryCatch({
  # 使用sf包加载shapefile
  counties_sf <- st_read(shapefile_path)
  
  # 统一县代码列名：您提到字段是“GEOID”
  # 确保GEOID与PopHealth_all中的CountyFIPS (现为FIPS) 格式一致
  counties_sf <- counties_sf %>%
    rename(FIPS = GEOID) %>%
    mutate(FIPS = as.character(FIPS))
    
  # 简化几何图形以加快邻居计算（可选，但推荐）
  counties_sf <- st_simplify(counties_sf, preserveTopology = TRUE, dTolerance = 0.001)
  
}, error = function(e) {
  stop(paste("Error loading shapefile:", e$message))
})


# 3. 缺失率计算与筛选

message("Step 3: Calculating and filtering missing rates...")

# 计算每个 (Year, Variable) 组合的缺失率
missing_summary <- health_data %>%
  # 转换成长格式，方便按 Year 和 Indicator 统计缺失值
  pivot_longer(
    cols = all_of(indicator_vars),
    names_to = "Indicator",
    values_to = "Value"
  ) %>%
  group_by(Year, Indicator) %>%
  summarise(
    Missing_Count = sum(is.na(Value)),
    Total_Count = n_distinct(FIPS), # 确保是3108，理论上应等于TOTAL_COUNTIES
    # FIX: Use !! to explicitly resolve the global variable TOTAL_COUNTIES inside the pipe
    Missing_Rate = Missing_Count / !!TOTAL_COUNTIES, 
    .groups = 'drop'
  )

# 筛选出满足插补条件的 (Year, Indicator) 组合: 0% < Missing Rate <= 3%
imputation_targets <- missing_summary %>%
  filter(Missing_Rate > 0, Missing_Rate <= MISSING_RATE_THRESHOLD)

# 检查是否有需要插补的目标
if(nrow(imputation_targets) == 0) {
  message("No data points meet the criteria (0 < Missing Rate <= 3%) for imputation. Exiting.")
  # 如果没有需要插补的，保存原始数据并结束
  writexl::write_xlsx(health_data, output_data_path)
  stop("Script completed without imputation.")
}

message(paste(nrow(imputation_targets), "unique (Year, Indicator) pairs identified for spatial imputation."))


# 4. 空间邻接关系和权重矩阵建立

# 确保空间数据和健康数据中的FIPS码能够完全匹配
valid_fips <- intersect(health_data$FIPS, counties_sf$FIPS)

if(length(valid_fips) < TOTAL_COUNTIES) {
  warning("Some FIPS codes are missing in the shapefile or health data. Using only valid intersection.")
}

# 筛选出需要处理的县（仅保留在两份数据中都存在的县）
counties_sf_filtered <- counties_sf %>% filter(FIPS %in% valid_fips)

# 转换几何对象为sp对象（spdep包兼容）
counties_sp <- as(counties_sf_filtered, "Spatial")

# 基于Queen原则构建邻居列表 (nb)
message("Step 4: Building spatial neighbor list (Queen contiguity)...")
nb_list <- poly2nb(counties_sp, queen = TRUE)

# 构建空间权重矩阵 (W): 采用行标准化 (row-standardized, style="W")
# 这种权重方式意味着每个邻居的权重是 1 / (邻居总数)
listw <- nb2listw(nb_list, style = "W", zero.policy = TRUE)

# 5. KNN 空间加权均值插补函数

#' Perform KNN Spatial Weighted Average Imputation
#'
#' @param data_year_sub The subset data for a specific year and all counties.
#' @param variable_name The name of the variable to impute.
#' @param listw The spatial weights object (listw).
#' @return The data_year_sub dataframe with the imputed variable.
perform_spatial_imputation <- function(data_year_sub, variable_name, listw) {
  
  # 1. 提取当前年份、指标的观测值，并按FIPS码排序，使其与listw的顺序一致
  # 注意：必须确保数据的顺序与空间权重矩阵的顺序一致。
  
  # 首先确保空间对象的FIPS是数据中FIPS的子集并排序 (这是进行空间操作的FIPS顺序)
  counties_order_fips <- counties_sf_filtered$FIPS
  
  # --- 最终修复 (FIX 4 强化): 确保提取的 data_vector 是正确的连续数值，并与 listw 顺序一致 ---
  
  # 诊断 1: 检查原始列的数据类型
  col_class <- class(data_year_sub[[variable_name]])
  message(paste0("    [DEBUG] Original column class for ", variable_name, ": ", col_class))
  
  # 找到 data_year_sub 中 FIPS 对应 counties_order_fips 的行索引
  match_indices <- match(counties_order_fips, data_year_sub$FIPS)
  
  # 提取数据，并显式确保它是双精度浮点数 (double)。data_vector 的顺序现在与 listw 完全一致。
  data_vector <- as.double(data_year_sub[[variable_name]][match_indices])
  
  # 诊断 2: 检查提取后的数据向量类型和前5个值
  message(paste0("    [DEBUG] Extracted vector class: ", class(data_vector)))
  message(paste0("    [DEBUG] First 5 values of data_vector: ", 
                 paste(head(data_vector, 5), collapse = ", ")))
  # --------------------------------------------------------------------------------------
    
  
  # --- FIX 1: Clean up any non-finite values (Inf, -Inf, NaN) ---
  data_vector[!is.finite(data_vector)] <- NA
  # -----------------------------------------------------------------
  
  # 2. 识别缺失值的索引 (现在包含原始NA和新标记的Inf/NaN)
  missing_indices <- which(is.na(data_vector))
  
  if (length(missing_indices) == 0) {
    return(data_year_sub)
  }
  
  # --- FIX 2: Robust manual spatial weighted average calculation ---
  
  # 3a. 创建二元观测值向量 (1 = 观测, 0 = 缺失)
  # observed_vector 用于计算有效邻居的权重总和
  observed_vector <- as.double(!is.na(data_vector)) # 确保这里也是 double
  
  # 3b. 零填充：将缺失值临时设置为0，用于计算加权和的分子 (W * x_filled)
  data_vector_filled <- data_vector
  data_vector_filled[is.na(data_vector_filled)] <- 0
  
  # 3c. 计算加权和 (分子): 邻居观测值的加权和
  numerator <- lag.listw(listw, data_vector_filled, zero.policy = TRUE)
  
  # 3d. 计算有效邻居权重和 (分母): 邻居观测状态的加权和，即权重总和
  denominator <- lag.listw(listw, observed_vector, zero.policy = TRUE)
  
  # 4. 计算插补值 (加权平均值 = 分子 / 分母)
  # 使用 suppressWarnings 处理分母为0的情况 (即孤立县或邻居全缺失)
  lagged_values <- suppressWarnings(numerator / denominator)
  
  # -------------------------------------------------------------
  
  # 5. 生成最终的、已插补的连续数据向量
  imputed_data_vector <- data_vector # 从原始连续数据开始
  
  # 仅替换缺失值
  for (i in missing_indices) {
    imputed_value <- lagged_values[i]
    
    # 检查插补值是否有效 (非 NA/NaN/Inf)
    if (is.finite(imputed_value)) {
      imputed_data_vector[i] <- imputed_value
    } else {
      # 无法插补的保持 NA
      warning(paste("Could not impute FIPS", counties_order_fips[i], "for", variable_name, "in year", data_year_sub$Year[1], ": non-finite lag value (isolated county or all neighbors missing)."))
    }
  }
  
  # --- FIX 3: 使用 Base R 索引匹配和赋值进行安全的数据合并 ---
  
  # 1. 找到在 data_year_sub 中 FIPS 匹配 counties_order_fips 的行索引
  # match_indices 在 FIX 4 中已经计算，这里重用。
  
  # 2. 创建一个新列向量，它从原始数据开始
  new_full_column <- data_year_sub[[variable_name]]
  
  # 3. 执行替换：
  # 将 'imputed_data_vector' (包含正确的原始值和新的插补值)
  # 赋给 'new_full_column' 中 'match_indices' 对应的行。
  # 确保赋值的是双精度浮点数
  new_full_column[match_indices] <- as.double(imputed_data_vector)
  
  # 4. 将新列向量赋值回原始数据框中
  data_year_sub[[variable_name]] <- new_full_column

  return(data_year_sub)
}


# 6. 主循环：逐年逐变量进行插补 (FIX: 避免使用 split/list 结构)

message("Step 6: Starting spatial imputation loop...")

# 复制原始数据用于插补
imputed_health_data <- health_data

# 获取所有年份
all_years <- unique(imputation_targets$Year)

# 遍历所有目标年份，确保在每次迭代中都使用最新的 imputed_health_data
for(current_year in all_years) {
    
    # 筛选出当前年份需要插补的指标
    targets_for_year <- imputation_targets %>% filter(Year == current_year)
    
    # 提取当前年份的数据 (使用 filter 确保数据类型稳定)
    data_for_year <- imputed_health_data %>% filter(Year == current_year)
    
    for (i in 1:nrow(targets_for_year)) {
        
        target <- targets_for_year[i, ]
        current_var <- target$Indicator
        
        message(paste0("  Processing: Year=", current_year, ", Variable=", current_var, 
                       " (Missing=", target$Missing_Count, ")"))
        
        # 执行插补
        data_imputed <- perform_spatial_imputation(data_for_year, current_var, listw)
        
        # 更新该年份的数据
        data_for_year <- data_imputed
    }
    
    # 将处理完成的年份数据重新合并回主数据框
    # 找到主数据框中当前年份的行索引
    year_indices <- which(imputed_health_data$Year == current_year)
    
    # 用处理后的数据替换原数据 (保证FIPS顺序一致，安全替换)
    imputed_health_data[year_indices, ] <- data_for_year[match(imputed_health_data$FIPS[year_indices], data_for_year$FIPS), ]
    
    # 释放内存
    rm(targets_for_year, data_for_year)
}

# 7. 合并结果并保存

# 还原列名 (如果需要，可以将 'FIPS' 重新命名为 'CountyFIPS')
final_imputed_data <- imputed_health_data %>%
    rename(CountyFIPS = FIPS)

message("Step 7: Imputation complete. Saving final data...")
# 保存结果到新的Excel文件
writexl::write_xlsx(final_imputed_data, output_data_path)

message(paste("Process finished. Imputed data saved to:", output_data_path))

# 8. 缺失率验证和详细报告

# 8a. 重新计算最终数据的缺失率，验证插补是否生效
final_missing_check <- final_imputed_data %>%
  pivot_longer(
    cols = all_of(indicator_vars),
    names_to = "Indicator",
    values_to = "Value"
  ) %>%
  group_by(Year, Indicator) %>%
  summarise(
    New_Missing_Count = sum(is.na(Value)),
    .groups = 'drop'
  ) %>%
  left_join(imputation_targets %>% select(Year, Indicator, Missing_Count), by = c("Year", "Indicator")) %>%
  filter(!is.na(Missing_Count))

message("\n8b. Detailed report of successfully reduced missing counts:")
print(final_missing_check %>% 
        select(Year, Indicator, Missing_Count, New_Missing_Count) %>%
        filter(New_Missing_Count < Missing_Count) # 只展示成功减少缺失值的行
      )

# 8c. 识别并列出所有未成功插补的 FIPS 县代码
unimputed_details <- final_imputed_data %>%
  # 转换成长格式
  pivot_longer(
    cols = all_of(indicator_vars),
    names_to = "Indicator",
    values_to = "Value"
  ) %>%
  # 仅保留原本需要插补的目标行
  semi_join(imputation_targets, by = c("Year", "Indicator")) %>%
  # 筛选出仍然是缺失值的行
  filter(is.na(Value)) %>%
  # FIX: Change FIPS to CountyFIPS since the data frame was renamed in Step 7
  select(Year, Indicator, CountyFIPS) # 提取年份、变量和FIPS码

if (nrow(unimputed_details) > 0) {
  message("\n8c. Detailed Report of Values that FAILED Imputation (Still Missing):")
  print(unimputed_details, n = 100) # 打印最多100行详细信息
  message(paste0("\nTotal ", nrow(unimputed_details), " missing values remain among imputation targets."))
  message("Failure reason is likely: isolated county (no neighbors) or all neighbors are also missing.")
} else {
  message("\n8c. All targeted missing values (<= 3% rate) were successfully imputed!")
}

message("\nNOTE: Variables with Missing Rate > 3% or 0% were not imputed and retain their original missing values.")