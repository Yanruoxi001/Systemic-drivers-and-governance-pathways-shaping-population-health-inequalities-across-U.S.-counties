# ============================================================
# 0. 路径与环境设置
# ============================================================
base_path <- "E:/USA Health Assessment/HealthIndex/Calculate"
results_path <- file.path(base_path, "Results")
arcgis_dbf_path <- file.path(results_path, "Arcgis")

if (!dir.exists(results_path)) dir.create(results_path)
if (!dir.exists(arcgis_dbf_path)) dir.create(arcgis_dbf_path, recursive = TRUE)

library(data.table)
library(limSolve)
library(foreign)

options(scipen = 999) 

# ============================================================
# 1. 数据读取与分组逻辑
# ============================================================
# 1.1 读取主数据
df <- fread(file.path(base_path, "PopHealth_YuanData.csv"))

# 1.2 读取权重表（作为绝对顺序基准）
sub_weight_dt <- fread(file.path(base_path, "Sub_weight.csv"))
setnames(sub_weight_dt, names(sub_weight_dt)[1], "Indicator")
setnames(sub_weight_dt, names(sub_weight_dt)[3], "Sub_weight")
sub_weight_dt[, Indicator := trimws(Indicator)] # 清除潜在空格
sub_weight_dt[, Sub_weight := as.numeric(Sub_weight)]
# 记录原始顺序索引，确保后续所有合并操作后能还原顺序
sub_weight_dt[, original_order := .I]

# 1.3 解析 Group_ZhengFu.txt (正负极性)
zf_lines <- readLines(file.path(base_path, "Group_ZhengFu.txt"))
neg_inds <- c()
for(line in zf_lines) {
  if(grepl("^Negative:", line)) {
    content <- gsub("^Negative:", "", line)
    neg_inds <- trimws(strsplit(content, ",")[[1]])
  }
}

# 1.4 解析 Group_Index.txt (16组分类)
group_lines <- readLines(file.path(base_path, "Group_Index.txt"))
index_groups <- list()
indicator_to_index <- data.table(Indicator = character(), Index = character())
for (line in group_lines) {
  if (nchar(trimws(line)) == 0) next
  sp <- strsplit(line, ":")[[1]]
  idx <- trimws(sp[1])
  inds <- trimws(strsplit(sp[2], ",")[[1]])
  index_groups[[idx]] <- inds
  indicator_to_index <- rbind(indicator_to_index, data.table(Indicator = inds, Index = idx))
}

# 1.5 合并分组信息并还原原始顺序
sub_weight_dt <- merge(sub_weight_dt, indicator_to_index, by = "Indicator", all.x = TRUE)
setorder(sub_weight_dt, original_order)

# ============================================================
# 2. 全局归一化与极性统计输出
# ============================================================
# 2.1 统计极性识别结果 (按 Sub_weight.csv 顺序)
polarity_check <- data.table(
  Indicator = sub_weight_dt$Indicator,
  Direction = ifelse(sub_weight_dt$Indicator %in% neg_inds, "Negative (-)", "Positive (+)")
)

# 2.2 执行归一化
df_norm <- copy(df[, .(Year, CountyFIPS)])
# 循环遍历顺序锁定为 sub_weight_dt 的顺序
for (ind in sub_weight_dt$Indicator) {
  x <- as.numeric(df[[ind]])
  xmin <- min(x, na.rm = TRUE); xmax <- max(x, na.rm = TRUE)
  rng <- ifelse(xmax - xmin == 0, 1e-9, xmax - xmin)
  
  if (ind %in% neg_inds) {
    df_norm[[ind]] <- (xmax - x) / rng  # 消极
  } else {
    df_norm[[ind]] <- (x - xmin) / rng  # 积极
  }
}

# ============================================================
# 3. 组内权重计算 (保持 Sigmoid 自适应逻辑)
# ============================================================
weight_list <- list()
idx_weight_dt <- df[, .(Year, CountyFIPS)]
idx_order_dt  <- df[, .(Year, CountyFIPS)]

# 按 Group_Index.txt 定义的组顺序计算
for (idx_name in names(index_groups)) {
  inds <- index_groups[[idx_name]]; k <- length(inds)
  # 确保子集指标在当前组内的权重也按 sub_weight_dt 的原始相对顺序提取
  current_sub_weights <- sub_weight_dt[Indicator %in% inds]
  setorder(current_sub_weights, original_order)
  
  X <- as.matrix(df_norm[, ..inds]); X[X <= 0] <- 1e-10
  
  # A. EWM
  p <- sweep(X, 2, colSums(X), "/"); p[p <= 0] <- 1e-10
  e <- -1/log(nrow(X)) * colSums(p * log(p))
  w_ewm <- (1 - e) / sum(1 - e)
  z_ewm <- (w_ewm - mean(w_ewm)) / (sd(w_ewm) + 1e-9)
  if(max(z_ewm) > 2 && k > 2) {
    w_ewm <- log10(w_ewm * 10 + 1.1)
    w_ewm <- w_ewm / sum(w_ewm)
  }

  # B. CRITIC
  sd_j <- apply(X, 2, sd)
  sd_floor <- quantile(sd_j, 0.05, na.rm = TRUE)
  sd_j[sd_j < sd_floor] <- sd_floor
  conflict <- if (k > 1) colSums(1 - cor(X)) else 1
  w_critic <- (sd_j * conflict) / sum(sd_j * conflict)
  
  # C. 主观权重 (已对齐原始顺序)
  w_sub <- current_sub_weights$Sub_weight
  w_sub <- w_sub / sum(w_sub)
  
  # D. 博弈论计算
  W_mat <- cbind(w_sub, w_ewm, w_critic)
  A_mat <- matrix(0, 3, 3)
  for(i in 1:3) for(j in 1:3) A_mat[i,j] <- sum(W_mat[,i] * W_mat[,j])
  B_vec <- c(sum(W_mat[,1]^2), sum(W_mat[,2]^2), sum(W_mat[,3]^2))
  alpha <- lsei(A = A_mat, B = B_vec, G = diag(3), H = c(0,0,0), type = 2)$X
  w_comb <- as.vector(W_mat %*% (alpha / sum(alpha)))
  
  # Sigmoid 自适应回调
  comb_limit <- min(0.45, 1/k + (0.5 / sqrt(k)))
  if(max(w_comb) > comb_limit && k > 3) {
    excess <- (max(w_comb) - comb_limit) / max(w_comb)
    w_anchor <- 0.7 * w_sub + 0.3 * (1/k)
    w_anchor <- w_anchor / sum(w_anchor)
    ratio <- 0.6 * (1 - exp(-5 * excess))
    w_comb <- ratio * w_anchor + (1 - ratio) * w_comb
    w_comb <- w_comb / sum(w_comb)
  }
  
  weight_list[[idx_name]] <- data.table(
    Indicator = inds, 
    Index = idx_name, 
    Sub_weight = w_sub, 
    EWM = w_ewm, 
    CRITIC = w_critic, 
    Game = w_comb,
    original_order = current_sub_weights$original_order
  )
  
  val <- X %*% w_comb
  idx_weight_dt[[idx_name]] <- as.numeric(val) 
  idx_order_dt[[idx_name]]  <- (val - min(val)) / (max(val) - min(val)) 
}

# ============================================================
# 4. 输出与顺序锁定
# ============================================================
ultimate_csv_save <- function(dt, path) {
  df_t <- as.data.frame(dt)
  for(i in seq_along(df_t)) {
    if(is.numeric(df_t[[i]]) && all(na.omit(df_t[1:5, i]) %% 1 == 0)) df_t[1, i] <- df_t[1, i] + 0.00000001
  }
  write.table(df_t, path, sep = ",", row.names = FALSE, quote = FALSE, na = "0", fileEncoding = "UTF-8")
}

# 4.1 输出极性统计文件 (已锁定顺序)
ultimate_csv_save(polarity_check, file.path(results_path, "Indicator_Polarity_Check.csv"))

# 4.2 输出权重表 (强制恢复原始 Sub_weight 顺序)
all_weights <- rbindlist(weight_list)
setorder(all_weights, original_order)
all_weights[, original_order := NULL] # 删掉辅助列
ultimate_csv_save(all_weights, file.path(results_path, "Weight.csv"))

# 4.3 输出归一化表 (按 Sub_weight 顺序重新排列列名)
ordered_cols <- c("Year", "CountyFIPS", sub_weight_dt$Indicator)
ultimate_csv_save(df_norm[, ..ordered_cols], file.path(results_path, "GuiYiHua.csv"))

# 4.4 其他文件
ultimate_csv_save(idx_order_dt, file.path(results_path, "Index_order.csv"))
ultimate_csv_save(idx_weight_dt, file.path(results_path, "Index_weight.csv"))

# 4.5 ArcGIS DBF 输出
for (idx in names(index_groups)) {
  dt_w <- dcast(idx_order_dt, CountyFIPS ~ Year, value.var = idx)
  df_d <- as.data.frame(dt_w)
  df_d$CountyFIPS <- as.integer(as.character(df_d$CountyFIPS))
  ys <- as.character(2000:2020)
  for(y in ys) df_d[[y]] <- as.numeric(as.character(df_d[[y]]))
  colnames(df_d)[colnames(df_d) %in% ys] <- paste0("Y", ys)
  write.dbf(df_d, file.path(arcgis_dbf_path, paste0(substr(gsub("[^A-Za-z0-9]", "_", idx), 1, 8), ".dbf")))
}

cat("\n[任务圆满完成] 
1. 极性识别检查表已生成。
2. 所有输出文件指标顺序已与 Sub_weight.csv 严格对齐。
3. 输入文件已切换为 Group_Index.txt 和 Group_ZhengFu.txt。")