# ==============================================================================
# ST-GART 终极全防御版：环境自修复 + 动态特征增强 + 异常跳过逻辑
# ==============================================================================
if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, data.table, sf, torch, ggplot2, extrafont, Metrics, spdep)

loadfonts(device = "win", quiet = TRUE)

# --- 0. 环境自修复：手动构建底层损失函数 (避开损坏的 C++ 接口) ---
manual_huber <- function(pred, target, delta = 1.0, reduction = "mean") {
  err <- pred - target
  abs_err <- torch_abs(err)
  loss <- torch_where(abs_err <= delta, 0.5 * torch_pow(err, 2), delta * (abs_err - 0.5 * delta))
  if (reduction == "mean") return(loss$mean())
  if (reduction == "none") return(loss)
  return(loss$sum())
}

manual_bce <- function(pred, target, reduction = "mean") {
  loss <- -(target * torch_log(pred + 1e-7) + (1 - target) * torch_log(1 - pred + 1e-7))
  if (reduction == "mean") return(loss$mean())
  return(loss)
}

weighted_huber_loss <- function(pred, target, weight_non_zero = 5.0) {
  res <- manual_huber(pred, target, reduction = "none")
  weights <- torch_where(target > 0, weight_non_zero, 1.0)
  return((res * weights)$mean())
}

# --- 1. 路径与分类定义 ---
base_path <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/04Second/ST_GART"
shp_path  <- "E:/USA Health Assessment/Data_preprocessing/TimeSpace/04Second/Shapefile/USA.shp"

groups <- list(
  Weather  = c("NTE", "NHAE", "NHTSE", "NWFE"),
  Medical  = c("NHBeds", "NHAmb", "NHChemo", "NHICU", "NHADA", "NHPsy", "CMHC", "SAMed"),
  Access   = c("Dist_ED", "Dist_Clinic", "EAHC", "N_MenCare", "N_OtherCare", "Opioid"),
  Envi     = c("EO", "DWQV", "PLINGS"),
  Energy   = c("H_NoFuel", "H_Coal", "H_Other", "H_Solar", "Trans_Other"),
  Demo_Emp = c("Poverty_Near", "Age_10_14", "Age_15_17", "Race_NHPI", "Emp_Infor", "Emp_OtherServ", "Emp_Retail", "Emp_TransUtili", "Emp_Wholesale")
)
all_indicators <- unlist(groups)
stubborn_targets <- c("NTE", "NHAE", "NWFE", "EO", "NHAmb")

# --- 2. 数据读取与预处理 ---
df_yuan  <- fread(file.path(base_path, "PoorData_Yuan.csv"))
df_yuce  <- fread(file.path(base_path, "PoorData_Yuce.csv"))
df_fuzhu <- fread(file.path(base_path, "PoorData_Fuzhu.csv"))

prepare_data <- function(df) {
  setnames(df, 1:2, c("Year", "CountyFIPS"))
  df[, CountyFIPS := sprintf("%05d", as.numeric(CountyFIPS))]
  df[, id_key := paste0(Year, "_", CountyFIPS)]
  return(df)
}
df_yuan <- prepare_data(df_yuan); df_yuce <- prepare_data(df_yuce); df_fuzhu <- prepare_data(df_fuzhu)

usa_shp <- st_read(shp_path, quiet = TRUE) %>% arrange(GEOID)
coords <- st_coordinates(st_centroid(usa_shp))
df_coords <- data.table(CountyFIPS = usa_shp$GEOID, Lat = coords[,2], Lon = coords[,1])
nb <- poly2nb(usa_shp, queen = TRUE)
listw <- nb2listw(nb, style = "W", zero.policy = TRUE)
W_ts <- torch_tensor(listw2mat(listw), dtype = torch_float())

config_lines <- readLines(file.path(base_path, "Model_Feature_Selection.txt"), warn = FALSE)
feature_config <- list()
for (line in config_lines) {
  if (grepl("=", line)) {
    p <- strsplit(line, "=")[[1]]
    feature_config[[trimws(p[1])]] <- eval(parse(text = gsub(",\\s*$", "", trimws(p[2]))))
  }
}

# --- 3. 核心精度函数 ---
get_safe_r2 <- function(a, b) {
  mask <- !is.na(a) & !is.na(b); a <- a[mask]; b <- b[mask]
  if(length(a) < 10 || sd(a) == 0 || sd(b) == 0) return(0)
  return(cor(a, b)^2)
}
calc_nrmse <- function(actual, predicted) {
  mask <- !is.na(actual) & !is.na(predicted); act <- actual[mask]; pre <- predicted[mask]
  if(length(act) < 2) return(NA)
  rmse_val <- sqrt(mean((act - pre)^2))
  return(rmse_val / pmax(max(act) - min(act), 0.0001))
}
calc_moran_diff <- function(obs, pre) {
  mask <- !is.na(obs) & !is.na(pre)
  if(sum(mask) < 50) return(0)
  resid <- obs[mask] - pre[mask]
  m_test <- moran.test(resid[1:min(length(resid), nrow(usa_shp))], listw, zero.policy = TRUE, randomisation = FALSE)
  return(abs(m_test$estimate[1]))
}

# --- 4. 增强模型定义 ---
ST_GART_Final <- nn_module(
  "ST_GART_Final",
  initialize = function(in_dim, n_counties, category) {
    self$n_counties <- n_counties
    self$category <- category
    if(category == "Medical") {
      self$proj_in <- nn_linear(in_dim, 128)
      self$gat_fc  <- nn_multihead_attention(embed_dim = 128, num_heads = 8)
    } else {
      self$gat_fc  <- nn_linear(in_dim, 128)
    }
    self$res_block <- nn_sequential(nn_linear(128, 256), nn_leaky_relu(), nn_dropout(0.1), nn_linear(256, 128))
    self$gate_fc <- nn_linear(128, 1); self$out_fc  <- nn_linear(128, 1)
  },
  forward = function(x, adj, x_pre) {
    n_years <- x$size(1) / self$n_counties
    h_in <- x$view(c(n_years, self$n_counties, -1))
    if(self$category == "Medical") {
      h_proj <- self$proj_in(h_in); h_sp <- self$gat_fc(h_proj, h_proj, h_proj)[[1]]
    } else {
      h_sp <- torch_matmul(adj, self$gat_fc(h_in)) 
    }
    h_res <- h_sp + self$res_block(h_sp)
    gate  <- torch_sigmoid(self$gate_fc(h_res))$view(c(-1, 1))
    delta <- self$out_fc(nnf_leaky_relu(h_res))$view(c(-1, 1))
    pred <- x_pre + gate * delta
    if(self$category == "Envi_Binary") return(torch_sigmoid(pred))
    return(pred)
  }
)

# --- 5. 循环训练 ---
res_final_yuce <- df_yuce %>% copy()
perf_log <- data.frame()

for (target in all_indicators) {
  curr_cat <- case_when(
    target %in% groups$Weather ~ "Weather", target %in% groups$Medical ~ "Medical",
    target %in% groups$Access ~ "Access", target %in% groups$Envi ~ "Envi",
    target %in% groups$Energy ~ "Energy", target %in% groups$Demo_Emp ~ "Demo_Emp"
  )
  if(target == "DWQV") curr_cat <- "Envi_Binary"
  
  cat("\nProcessing:", target, "[", curr_cat, "]")
  
  # 5.1 数据防御性提取
  cols_x <- feature_config[[target]]
  if(is.null(cols_x) || !(target %in% names(df_yuan))) { cat(" 跳过(配置或数据缺失)"); next }
  
  valid_cols <- intersect(cols_x, names(df_fuzhu))
  work_dt <- df_yuan[, .(id_key, Year, CountyFIPS, Y_obs = get(target))] %>%
    inner_join(df_yuce[, .(id_key, Y_pre = get(target))], by = "id_key") %>%
    inner_join(df_fuzhu[, c("id_key", valid_cols), with = FALSE], by = "id_key") %>%
    inner_join(df_coords, by = "CountyFIPS") %>% .[order(Year, CountyFIPS)]

  if(curr_cat == "Medical") work_dt[, c("Y_obs", "Y_pre") := .(log1p(Y_obs), log1p(Y_pre))]

  # 5.2 特征矩阵构建与增强
  feat_dt <- work_dt[, ..valid_cols]
  if(curr_cat == "Access") feat_dt <- cbind(feat_dt, work_dt[, .(Lat, Lon)])
  if(curr_cat == "Energy") feat_dt <- cbind(feat_dt, work_dt[, .(Lat)])
  
  X_mat <- scale(as.matrix(feat_dt)); X_mat[is.na(X_mat)] <- 0
  
  # Demo_Emp 差分增强 (防御版)
  if(curr_cat == "Demo_Emp") {
    X_diff <- apply(X_mat, 2, function(x) x - shift(x, fill = x[1]))
    X_mat <- cbind(X_mat, X_diff)
  }

  obs_idx <- which(!is.na(work_dt$Y_obs))
  if(length(obs_idx) < 10) { cat(" 跳过(观测不足)"); next }
  set.seed(42); val_idx <- sample(obs_idx, length(obs_idx)*0.2); train_idx <- setdiff(obs_idx, val_idx)

  x_ts <- torch_tensor(X_mat, dtype = torch_float())
  y_ts <- torch_tensor(as.matrix(work_dt$Y_obs), dtype = torch_float())
  pre_ts <- torch_tensor(as.matrix(work_dt$Y_pre), dtype = torch_float())

  # 5.3 训练
  model <- ST_GART_Final(ncol(X_mat), nrow(usa_shp), curr_cat)
  optimizer <- optim_adam(model$parameters, lr = if(target %in% stubborn_targets) 0.0005 else 0.002)
  
  for (epoch in 1:100) {
    model$train(); optimizer$zero_grad()
    pred <- model(x_ts, W_ts, pre_ts)
    loss <- if(curr_cat == "Weather") weighted_huber_loss(pred[train_idx], y_ts[train_idx]) else 
            if(curr_cat == "Envi_Binary") manual_bce(pred[train_idx], y_ts[train_idx]) else 
            manual_huber(pred[train_idx], y_ts[train_idx])
    
    if(curr_cat == "Energy") {
      p_v <- pred$view(c(-1, nrow(usa_shp)))
      loss <- loss + 0.1 * torch_mean(torch_pow(p_v[2:nrow(p_v)] - p_v[1:(nrow(p_v)-1)], 2))
    }
    loss$backward(); optimizer$step()
  }

  # 5.4 评估与插补
  model$eval()
  with_no_grad({
    gart_all <- as.vector(as.array(model(x_ts, W_ts, pre_ts)))
    if(curr_cat == "Medical") gart_all <- expm1(gart_all)
  })
  
  act_e <- if(curr_cat == "Medical") expm1(work_dt$Y_obs) else work_dt$Y_obs
  pre_e <- if(curr_cat == "Medical") expm1(work_dt$Y_pre) else work_dt$Y_pre
  
  perf_log <- rbind(perf_log, data.frame(
    Indicator = target, R2_GAET = get_safe_r2(act_e[val_idx], gart_all[val_idx]), 
    R2_Pre = get_safe_r2(act_e[val_idx], pre_e[val_idx]),
    nRMSE_GAET = calc_nrmse(act_e[val_idx], gart_all[val_idx]),
    nRMSE_Pre = calc_nrmse(act_e[val_idx], pre_e[val_idx]),
    Moran_GAET = calc_moran_diff(act_e, gart_all), Moran_Pre = calc_moran_diff(act_e, pre_e)
  ))
  res_final_yuce[match(work_dt$id_key, id_key), (target) := gart_all]
  cat(" ✔")
}

# --- 6. 导出与绘图 ---
cat("\n[3/4] 导出结果...")
for(t in all_indicators) if(t %in% names(res_final_yuce)) res_final_yuce[[t]] <- pmax(res_final_yuce[[t]], 0)
fwrite(res_final_yuce[, !"id_key"], file.path(base_path, "PoorData_ST_GART_Yuce.csv"))

df_baozhen <- df_yuan %>% copy()
for(t in all_indicators) {
  if(!(t %in% names(res_final_yuce))) next
  na_mask <- is.na(df_baozhen[[t]])
  df_baozhen[na_mask, (t) := res_final_yuce[na_mask, get(t)]]
}
fwrite(df_baozhen[, !"id_key"], file.path(base_path, "PoorData_ST_GART_Baozhen.csv"))
fwrite(perf_log, file.path(base_path, "Accuracy_Metrics_Final.csv"))

cat("\n[4/4] 绘图...")
plot_targets <- intersect(all_indicators, names(res_final_yuce))[1:min(12, length(all_indicators))]
obs_p <- df_yuan[, c("Year", plot_targets), with=F] %>% melt(id.vars="Year") %>% group_by(Year, variable) %>% summarise(v=mean(value, na.rm=T), T="Obs", .groups='drop')
pre_p <- res_final_yuce[, c("Year", plot_targets), with=F] %>% melt(id.vars="Year") %>% group_by(Year, variable) %>% summarise(v=mean(value), T="GART", .groups='drop')
ggplot(rbind(obs_p, pre_p), aes(Year, v, color=T)) + geom_line() + facet_wrap(~variable, scales="free_y") + theme_minimal()
ggsave(file.path(base_path, "ST_GART_Trends.png"), width=12, height=10)

cat("\n[任务全部完成]")