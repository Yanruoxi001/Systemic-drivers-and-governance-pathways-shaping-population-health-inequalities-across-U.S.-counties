# ==============================================================================
# 0. 环境设置与文件路径定义 (保持不变)
# ==============================================================================
packages <- c("readxl", "dplyr", "tidyr", "lightgbm", "sf", "Metrics", "writexl", 
              "purrr", "randomForest", "xgboost")
if(length(setdiff(packages, rownames(installed.packages()))) > 0){
  install.packages(setdiff(packages, rownames(installed.packages())))
}
lapply(packages, require, character.only = TRUE)

input_dir <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/02Spatial/Class3/CWS/YuanData"
file_path_cws <- file.path(input_dir, "Class3_Select_CWS.xlsx") 
file_path_fuzhu <- file.path(input_dir, "Fuzhu.xlsx")
file_path_shp <- file.path(input_dir, "USA.shp")

OUTPUT_BASE_DIR <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/02Spatial/Class3/CWS/Independent_Model_Outputs_FeatureImputed_FullMetrics" 
if (!dir.exists(OUTPUT_BASE_DIR)) {
  dir.create(OUTPUT_BASE_DIR, recursive = TRUE)
}

target_vars_all <- c("As_CWS", "Atrazine_CWS", "DEHP_CWS", "HAA_CWS", "TTHM_CWS", "NO3_CWS", "Ra_CWS", "PCE_CWS", "TCE_CWS", "U_CWS")
target_vars_log <- c("Atrazine_CWS", "DEHP_CWS", "PCE_CWS", "TCE_CWS")
START_YEAR <- 2000
END_YEAR <- 2020
CONSTANT_C <- 1e-05 

lgb_params <- list(objective = "regression", metric = "rmse", learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 10, verbose = -1)
NROUNDS_LGB <- 500
xgb_params <- list(objective = "reg:squarederror", eta = 0.05, max_depth = 6, min_child_weight = 10, subsample = 1, colsample_bytree = 1, nthread = 4)
NROUNDS_XGB <- 500
rf_mtry_default <- 15 
rf_ntree_default <- 500 

# ==============================================================================
# 0.5 辅助函数：计算所有指标 (仅添加 nRMSE)
# ==============================================================================
calculate_metrics_full <- function(actual, predicted) {
    predicted[predicted < 0] <- 0
    errors <- actual - predicted
    
    r2_denominator <- sum((actual - mean(actual))^2)
    R2 <- ifelse(r2_denominator == 0, 1, 1 - (sum(errors^2) / r2_denominator))
    
    RMSE <- rmse(actual = actual, predicted = predicted) 
    
    # --- 新增：基于极差的 nRMSE ---
    actual_range <- max(actual, na.rm = TRUE) - min(actual, na.rm = TRUE)
    nRMSE <- if (actual_range > 0) RMSE / actual_range else NA
    
    MAE <- mean(abs(errors))
    mape_subset <- actual != 0
    MAPE <- if (sum(mape_subset) > 0) mean(abs(errors[mape_subset] / actual[mape_subset])) * 100 else NA
    ME <- mean(errors) 
    MBE <- mean(errors) 
    
    return(data.frame(R2 = R2, RMSE = RMSE, nRMSE = nRMSE, MAE = MAE, MAPE = MAPE, ME = ME, MBE = MBE))
}

# ==============================================================================
# 1. 数据加载与预处理 (保持不变)
# ==============================================================================
cat("--- 1. 数据加载与预处理开始 ---\n")
cws_original <- read_excel(file_path_cws) %>% rename(FIPS = CountyFIPS) %>% mutate(FIPS = as.character(FIPS)) %>% filter(Year >= START_YEAR & Year <= END_YEAR) 
fuzhu_data <- read_excel(file_path_fuzhu) %>% rename(FIPS = CountyFIPS) %>% mutate(FIPS = as.character(FIPS)) %>% filter(Year >= START_YEAR & Year <= END_YEAR) 
usa_shp <- st_read(file_path_shp, quiet = TRUE) %>% rename(FIPS = GEOID) %>% mutate(FIPS = as.character(FIPS))
county_centroids <- st_centroid(usa_shp)
centroids_coords <- st_coordinates(county_centroids) %>% as.data.frame() %>% rename(X_coord = X, Y_coord = Y) %>% mutate(FIPS = usa_shp$FIPS)
fuzhu_data <- fuzhu_data %>% left_join(centroids_coords, by = "FIPS")
combined_data <- cws_original %>% full_join(fuzhu_data, by = c("Year", "FIPS"))
for (target in target_vars_log) {
  log_var <- paste0("Log_", target)
  combined_data <- combined_data %>% mutate(!!log_var := log(!!sym(target) + CONSTANT_C))
}

feature_vars_initial <- names(fuzhu_data) %>% setdiff(c("FIPS", "Year")) 
feature_vars <- c("Year", feature_vars_initial) 

feature_medians <- combined_data %>% summarise(across(all_of(feature_vars_initial), median, na.rm = TRUE)) 
for (feat in feature_vars_initial) {
  median_val <- feature_medians[[feat]]
  if (!is.na(median_val)) {
    combined_data <- combined_data %>% mutate(!!sym(feat) := replace_na(!!sym(feat), median_val))
  }
}

train_data <- combined_data %>% drop_na(all_of(target_vars_all)) %>% drop_na(all_of(feature_vars)) 
impute_data_rows <- combined_data %>% anti_join(train_data %>% select(Year, FIPS), by = c("Year", "FIPS"))

update_combined_data <- function(combined_data, imputed_values_list, target_vars_all) {
  model_combined_data <- combined_data %>% mutate(Key = paste(Year, FIPS, sep="_"))
  for (target in target_vars_all) {
    imputed_df <- imputed_values_list[[target]]
    if (!is.null(imputed_df) && nrow(imputed_df) > 0) {
        imputed_df <- imputed_df %>% mutate(Key = paste(Year, FIPS, sep="_"))
        original_data_target_na <- model_combined_data %>% select(Year, FIPS, !!sym(target), Key) %>% filter(is.na(!!sym(target))) 
        impute_for_merge <- imputed_df %>% filter(Key %in% original_data_target_na$Key) %>% select(Key, Imputed_Val = !!sym(target))
        merged_data <- left_join(model_combined_data, impute_for_merge, by = "Key")
        replace_indices <- which(is.na(model_combined_data[[target]]) & !is.na(merged_data$Imputed_Val))
        if (length(replace_indices) > 0) { model_combined_data[replace_indices, target] <- merged_data$Imputed_Val[replace_indices] }
    }
  }
  return(model_combined_data %>% select(-Key))
}

# ==============================================================================
# 2A. LightGBM 模型 (仅添加 nRMSE)
# ==============================================================================
MODEL_NAME_LGB <- "LightGBM"
output_dir_lgb <- file.path(OUTPUT_BASE_DIR, MODEL_NAME_LGB)
if (!dir.exists(output_dir_lgb)) dir.create(output_dir_lgb, recursive = TRUE)

final_imputed_values_list_lgb <- list()
cv_results_list_lgb <- data.frame(Target = character(), Model_Type = character(), 
                                  R2 = numeric(), RMSE = numeric(), nRMSE = numeric(), MAE = numeric(), 
                                  MAPE = numeric(), ME = numeric(), MBE = numeric(), 
                                  stringsAsFactors = FALSE) 

for (target in target_vars_all) {
  model_type <- if (target %in% target_vars_log) "Log_Transformed" else "Raw_Scale"
  train_label_var <- if (target %in% target_vars_log) paste0("Log_", target) else target
  
  current_train <- combined_data %>% drop_na(!!sym(target)) 
  if (nrow(current_train) == 0) next
  
  lgb_train_data <- lgb.Dataset(data = as.matrix(current_train[, feature_vars]), label = current_train[[train_label_var]])
  lgb_model <- lgb.train(params = lgb_params, data = lgb_train_data, nrounds = NROUNDS_LGB)
  
  current_impute_rows <- impute_data_rows %>% filter(is.na(!!sym(target))) 
  impute_matrix <- as.matrix(current_impute_rows %>% select(all_of(feature_vars)))
  
  if (nrow(impute_matrix) > 0) {
    predicted_values <- predict(lgb_model, impute_matrix)
    imputed_values <- if (model_type == "Log_Transformed") exp(predicted_values) - CONSTANT_C else predicted_values
    imputed_values[imputed_values < 0] <- 0
    final_imputed_values_list_lgb[[target]] <- current_impute_rows %>% select(Year, FIPS) %>% mutate(!!target := imputed_values)
  } 
  
  set.seed(42)
  current_train$fold <- sample(cut(seq(1, nrow(current_train)), breaks = 5, labels = FALSE))
  cv_metrics_list <- list()
  for (j in 1:5) {
    cv_train <- current_train %>% filter(fold != j); cv_test <- current_train %>% filter(fold == j)
    lgb_cv_model <- lgb.train(params = lgb_params, data = lgb.Dataset(data = as.matrix(cv_tr <- cv_train[, feature_vars]), label = cv_train[[train_label_var]]), nrounds = NROUNDS_LGB)
    pred_cv <- predict(lgb_cv_model, as.matrix(cv_test[, feature_vars]))
    cv_pred <- if (model_type == "Log_Transformed") exp(pred_cv) - CONSTANT_C else pred_cv
    cv_metrics_list[[j]] <- calculate_metrics_full(actual = cv_test[[target]], predicted = cv_pred)
  }
  
  cv_res <- bind_rows(cv_metrics_list) %>% summarise(across(everything(), mean, na.rm = TRUE))
  cv_results_list_lgb <- rbind(cv_results_list_lgb, data.frame(Target = target, Model_Type = model_type, cv_res))
  cat(sprintf("变量 %s (LGB) 完成。\n", target))
}

write_xlsx(update_combined_data(combined_data, final_imputed_values_list_lgb, target_vars_all) %>% select(Year, FIPS, all_of(target_vars_all)), file.path(output_dir_lgb, paste0("CWS_Class3_", MODEL_NAME_LGB, "_Complete_2000_2020.xlsx")))
write_xlsx(cv_results_list_lgb, file.path(output_dir_lgb, paste0("CWS_Class3_", MODEL_NAME_LGB, "_CV_Report.xlsx")))

# ==============================================================================
# 2B. RandomForest 模型 (仅添加 nRMSE)
# ==============================================================================
MODEL_NAME_RF <- "RandomForest"
output_dir_rf <- file.path(OUTPUT_BASE_DIR, MODEL_NAME_RF)
if (!dir.exists(output_dir_rf)) dir.create(output_dir_rf, recursive = TRUE)

final_imputed_values_list_rf <- list()
cv_results_list_rf <- data.frame(Target = character(), Model_Type = character(), 
                                  R2 = numeric(), RMSE = numeric(), nRMSE = numeric(), MAE = numeric(), 
                                  MAPE = numeric(), ME = numeric(), MBE = numeric(), 
                                  stringsAsFactors = FALSE) 

for (target in target_vars_all) {
  model_type <- if (target %in% target_vars_log) "Log_Transformed" else "Raw_Scale"
  train_label_var <- if (target %in% target_vars_log) paste0("Log_", target) else target
  current_train <- combined_data %>% drop_na(!!sym(target)) 
  if (nrow(current_train) == 0) next
  
  formula <- as.formula(paste(train_label_var, "~ ."))
  rf_model <- randomForest(formula, data = current_train %>% select(all_of(feature_vars), all_of(train_label_var)), ntree = rf_ntree_default, mtry = rf_mtry_default)
  
  current_impute_rows <- impute_data_rows %>% filter(is.na(!!sym(target))) 
  if (nrow(current_impute_rows) > 0) {
    pred_vals <- predict(rf_model, current_impute_rows %>% select(all_of(feature_vars)))
    imputed_values <- if (model_type == "Log_Transformed") exp(pred_vals) - CONSTANT_C else pred_vals
    imputed_values[imputed_values < 0] <- 0
    final_imputed_values_list_rf[[target]] <- current_impute_rows %>% select(Year, FIPS) %>% mutate(!!target := imputed_values)
  } 
  
  set.seed(42)
  current_train$fold <- sample(cut(seq(1, nrow(current_train)), breaks = 5, labels = FALSE))
  cv_metrics_list <- list()
  for (j in 1:5) {
    cv_tr <- current_train %>% filter(fold != j); cv_te <- current_train %>% filter(fold == j)
    rf_cv <- randomForest(formula, data = cv_tr %>% select(all_of(feature_vars), all_of(train_label_var)), ntree = rf_ntree_default, mtry = rf_mtry_default)
    pred_cv <- predict(rf_cv, cv_te[, feature_vars])
    cv_pred <- if (model_type == "Log_Transformed") exp(pred_cv) - CONSTANT_C else pred_cv
    cv_metrics_list[[j]] <- calculate_metrics_full(actual = cv_te[[target]], predicted = cv_pred)
  }
  cv_res <- bind_rows(cv_metrics_list) %>% summarise(across(everything(), mean, na.rm = TRUE))
  cv_results_list_rf <- rbind(cv_results_list_rf, data.frame(Target = target, Model_Type = model_type, cv_res))
  cat(sprintf("变量 %s (RF) 完成。\n", target))
}
write_xlsx(update_combined_data(combined_data, final_imputed_values_list_rf, target_vars_all) %>% select(Year, FIPS, all_of(target_vars_all)), file.path(output_dir_rf, paste0("CWS_Class3_", MODEL_NAME_RF, "_Complete_2000_2020.xlsx")))
write_xlsx(cv_results_list_rf, file.path(output_dir_rf, paste0("CWS_Class3_", MODEL_NAME_RF, "_CV_Report.xlsx")))

# ==============================================================================
# 2C. XGBoost 模型 (添加 nRMSE + 修复 character 矩阵报错)
# ==============================================================================
MODEL_NAME_XGB <- "XGBoost"
output_dir_xgb <- file.path(OUTPUT_BASE_DIR, MODEL_NAME_XGB)
if (!dir.exists(output_dir_xgb)) dir.create(output_dir_xgb, recursive = TRUE)

final_imputed_values_list_xgb <- list()
cv_results_list_xgb <- data.frame(Target = character(), Model_Type = character(), 
                                  R2 = numeric(), RMSE = numeric(), nRMSE = numeric(), MAE = numeric(), 
                                  MAPE = numeric(), ME = numeric(), MBE = numeric(), 
                                  stringsAsFactors = FALSE) 

for (target in target_vars_all) {
  model_type <- if (target %in% target_vars_log) "Log_Transformed" else "Raw_Scale"
  train_label_var <- if (target %in% target_vars_log) paste0("Log_", target) else target
  current_train <- combined_data %>% drop_na(!!sym(target)) 
  if (nrow(current_train) == 0) next
  
  # 修复 Character 报错：转为 numeric 矩阵
  train_mat <- as.matrix(current_train[, feature_vars]); storage.mode(train_mat) <- "numeric"
  xgb_train <- xgb.DMatrix(data = train_mat, label = current_train[[train_label_var]])
  xgb_model <- xgb.train(params = xgb_params, data = xgb_train, nrounds = NROUNDS_XGB, verbose = 0)
  
  current_impute_rows <- impute_data_rows %>% filter(is.na(!!sym(target))) 
  if (nrow(current_impute_rows) > 0) {
    impute_mat <- as.matrix(current_impute_rows %>% select(all_of(feature_vars))); storage.mode(impute_mat) <- "numeric"
    pred_vals <- predict(xgb_model, xgb.DMatrix(impute_mat))
    imputed_values <- if (model_type == "Log_Transformed") exp(pred_vals) - CONSTANT_C else pred_vals
    imputed_values[imputed_values < 0] <- 0
    final_imputed_values_list_xgb[[target]] <- current_impute_rows %>% select(Year, FIPS) %>% mutate(!!target := imputed_values)
  } 

  set.seed(42)
  current_train$fold <- sample(cut(seq(1, nrow(current_train)), breaks = 5, labels = FALSE))
  cv_metrics_list <- list()
  for (j in 1:5) {
    cv_tr <- current_train %>% filter(fold != j); cv_te <- current_train %>% filter(fold == j)
    cv_tr_mat <- as.matrix(cv_tr[, feature_vars]); storage.mode(cv_tr_mat) <- "numeric"
    cv_te_mat <- as.matrix(cv_te[, feature_vars]); storage.mode(cv_te_mat) <- "numeric"
    m <- xgb.train(params = xgb_params, data = xgb.DMatrix(cv_tr_mat, label = cv_tr[[train_label_var]]), nrounds = NROUNDS_XGB, verbose = 0)
    pred_cv <- predict(m, cv_te_mat)
    cv_pred <- if (model_type == "Log_Transformed") exp(pred_cv) - CONSTANT_C else pred_cv
    cv_metrics_list[[j]] <- calculate_metrics_full(actual = cv_te[[target]], predicted = cv_pred)
  }
  cv_res <- bind_rows(cv_metrics_list) %>% summarise(across(everything(), mean, na.rm = TRUE))
  cv_results_list_xgb <- rbind(cv_results_list_xgb, data.frame(Target = target, Model_Type = model_type, cv_res))
}
write_xlsx(update_combined_data(combined_data, final_imputed_values_list_xgb, target_vars_all) %>% select(Year, FIPS, all_of(target_vars_all)), file.path(output_dir_xgb, paste0("CWS_Class3_", MODEL_NAME_XGB, "_Complete_2000_2020.xlsx")))
write_xlsx(cv_results_list_xgb, file.path(output_dir_xgb, paste0("CWS_Class3_", MODEL_NAME_XGB, "_CV_Report.xlsx")))

cat("\n--- 流程结束，nRMSE 已添加。 ---\n")