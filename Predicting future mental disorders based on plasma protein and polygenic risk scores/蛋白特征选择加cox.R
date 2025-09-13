# 加载必要的包
library(caret)
library(glmnet)
library(survival)
library(survminer)
library(tidyverse)
library(ROSE)
library(parallel)
library(doParallel)
library(foreach)


setwd("E:\\结果\\prs\\字典\\jie\\Qde2")
# 设置随机种子
set.seed(3456)

# 设置路径
data_file <- "E:/结果/prs/字典/jie/newptsd.csv"  # 数据文件路径
output_dir <- "E:/结果/prs/字典/jie/Qscz2/"  # 保存结果的目录

# 设置参数
n_cores <- 8  # 固定并行核心数为8
n_boot <- 1000  # 减少自举样本数量为100
n_subsamples <- 50  # 减少子样本数量为50

# 设置并行计算
cl <- makeCluster(n_cores)
registerDoParallel(cl)

# 在每个工作进程中加载包
clusterEvalQ(cl, {
  library(glmnet)
  library(survival)
  library(ROSE)
  gc(reset = TRUE)
  gcinfo(TRUE)
})

# 读取数据
cat("Reading data...\n")
data <- read.csv(data_file, check.names = FALSE)
cat(sprintf("Data dimensions: %d rows x %d columns\n", nrow(data), ncol(data)))

# 提取列索引
protein_cols <- 2:2921
covariate_cols <- 2922:2929
pheno_col <- 2931  # ptsd_pheno列
time_col <- 2932   # ptsd_time列
prs_col <- 2933    # PRS_standardized列

# 创建生存对象
surv_obj <- Surv(time = data[, time_col], event = data[, pheno_col])

# 划分训练集和测试集
train_index <- createDataPartition(data[, pheno_col], p = 0.7, list = FALSE)
train_data <- data[train_index, ]
test_data <- data[-train_index, ]
train_surv <- surv_obj[train_index]
test_surv <- surv_obj[-train_index]

# 创建自举样本
boot_samples <- lapply(1:n_boot, function(x) {
  sample(nrow(test_data), round(nrow(test_data)*1), replace = TRUE)
})

# 特征选择
cat("Performing feature selection...\n")
n_samples <- nrow(train_data)
subsample_indices <- lapply(1:n_subsamples, function(x) {
  sample(n_samples, round(n_samples * 0.5), replace = FALSE)
})

# 分批处理特征选择
batch_size <- 10  # 减少特征选择的批处理大小为10
n_batches <- ceiling(n_subsamples / batch_size)
results <- matrix(0, nrow = length(protein_cols), ncol = n_subsamples)

for(batch in 1:n_batches) {
  start_idx <- (batch - 1) * batch_size + 1
  end_idx <- min(batch * batch_size, n_subsamples)
  batch_indices <- start_idx:end_idx
  
  cat(sprintf("Processing batch %d/%d (subsamples %d-%d)...\n", 
              batch, n_batches, start_idx, end_idx))
  
  batch_results <- foreach(i = batch_indices, 
                           .combine = 'cbind',
                           .packages = c("glmnet", "survival", "ROSE")) %dopar% {
                             idx <- subsample_indices[[i]]
                             fit <- cv.glmnet(as.matrix(train_data[idx, protein_cols]),
                                              train_surv[idx],
                                              family = "cox",
                                              alpha = 1,
                                              lambda = 10^-seq(4,.25,-.5),
                                              nfolds = 5,
                                              sampling = "rose")
                             
                             coef_matrix <- coef(fit, s = fit$lambda.min)
                             counts <- numeric(length(protein_cols))
                             selected_indices <- which(coef_matrix != 0)
                             if(length(selected_indices) > 0) {
                               counts[selected_indices] <- 1
                             }
                             counts
                           }
  
  results[, batch_indices] <- batch_results
  gc()
}

# 选择特征
protein_names <- colnames(data)[protein_cols]

# 为results矩阵添加行名
rownames(results) <- protein_names

selection_freq <- rowMeans(results)

summary(selection_freq)

selected_features <- names(selection_freq[selection_freq > 0.05])
if(length(selected_features) < 5) {
  selected_features <- names(sort(selection_freq, decreasing = TRUE)[1:10])
}

# 修改为选择前20个特征，而不是使用阈值
selected_features <- names(sort(selection_freq, decreasing = TRUE)[1:20])

# 输出选择的特征
cat("Selected top 20 features based on frequency:\n")
print(selected_features)

selected_features2 <- names(sort(selection_freq, decreasing = TRUE)[1:5])

# 输出选择的特征
cat("Selected top 5 features based on frequency:\n")
print(selected_features2)


# 保存选择的特征
saveRDS(list(
  selected_features = selected_features,
  selected_features2 = selected_features2
), file.path(output_dir, "selected_features.RData"))

write.csv(data.frame(Feature = selected_features), file.path(output_dir, "selected_features_20.csv"), row.names = FALSE)
write.csv(data.frame(Feature = selected_features2), file.path(output_dir, "selected_features_5.csv"), row.names = FALSE)

########################################################
# 模型训练
cat("Training models...\n")

# 处理分类变量
train_data$sex <- as.factor(train_data$sex)
train_data$smoking <- as.factor(train_data$smoking)
train_data$ethnic <- as.factor(train_data$ethnic)
test_data$sex <- as.factor(test_data$sex)
test_data$smoking <- as.factor(test_data$smoking)
test_data$ethnic <- as.factor(test_data$ethnic)

# 提取变量名
pheno_col_name <- "ptsd_pheno"
time_col_name <- "ptsd_time"
prs_col_name <- "PRS_standardized"
clinical_vars <- colnames(train_data)[covariate_cols]  # 对应 2922:2929
prs_var <- colnames(train_data)[prs_col]  # 对应 2933


# 应用 ROSE 采样平衡训练数据
cat("Applying ROSE sampling to balance training data...\n")
set.seed(354)  # 与 coxnet_ridge_optim_boot.R 一致
rose_data <- ROSE::ovun.sample(as.formula(paste("`", pheno_col_name, "` ~ .", sep = "")),
                               data = train_data[, c(pheno_col_name, time_col_name, clinical_vars, prs_col_name, selected_features, selected_features2)],
                               method = "both", seed = 354)$data
rose_surv <- Surv(time = rose_data[, time_col_name], event = rose_data[, pheno_col_name])

# 1. 临床模型（使用 cv.glmnet，参考 coxnet_ridge_optim_boot.R）
cat("Training clinical model...\n")
set.seed(354)
clin_matrix <- model.matrix(as.formula(paste("~", paste(clinical_vars, collapse = " + "))), data = rose_data)[, -1]
clin_model <- cv.glmnet(clin_matrix,
                        rose_surv,
                        family = "cox",
                        alpha = 0,
                        lambda = 10^-seq(10, 0.25, -0.25),
                        nfolds = 5)

# 2. 蛋白质模型（5个蛋白质）
cat("Training protein model (5 proteins)...\n")
set.seed(354)
prot_matrix_5 <- as.matrix(rose_data[, selected_features2])
prot_model_5 <- cv.glmnet(prot_matrix_5,
                          rose_surv,
                          family = "cox",
                          alpha = 0,
                          lambda = 10^-seq(10, 0.25, -0.25),
                          nfolds = 5)

# 3. 蛋白质模型（20个蛋白质）
cat("Training protein model (20 proteins)...\n")
set.seed(354)
prot_matrix_20 <- as.matrix(rose_data[, selected_features])
prot_model_20 <- cv.glmnet(prot_matrix_20,
                           rose_surv,
                           family = "cox",
                           alpha = 0,
                           lambda = 10^-seq(10, 0.25, -0.25),
                           nfolds = 5)

# 4. 临床+蛋白质模型（5个蛋白质）
cat("Training clinical + protein model (5 proteins)...\n")
set.seed(354)
clin_prot_features_5 <- c(clinical_vars, selected_features2)
clin_prot_matrix_5 <- model.matrix(as.formula(paste("~", paste(clin_prot_features_5, collapse = " + "))), data = rose_data)[, -1]
clin_prot_model_5 <- cv.glmnet(clin_prot_matrix_5,
                               rose_surv,
                               family = "cox",
                               alpha = 0,
                               lambda = 10^-seq(10, 0.25, -0.25),
                               nfolds = 5)

# 5. 临床+蛋白质模型（20个蛋白质）
cat("Training clinical + protein model (20 proteins)...\n")
set.seed(354)
clin_prot_features_20 <- c(clinical_vars, selected_features)
clin_prot_matrix_20 <- model.matrix(as.formula(paste("~", paste(clin_prot_features_20, collapse = " + "))), data = rose_data)[, -1]
clin_prot_model_20 <- cv.glmnet(clin_prot_matrix_20,
                                rose_surv,
                                family = "cox",
                                alpha = 0,
                                lambda = 10^-seq(10, 0.25, -0.25),
                                nfolds = 5)

# 6. 临床+PRS模型
cat("Training clinical + PRS model...\n")
set.seed(354)
clin_prs_features <- c(clinical_vars, prs_var)
clin_prs_matrix <- model.matrix(as.formula(paste("~", paste(clin_prs_features, collapse = " + "))), data = rose_data)[, -1]
clin_prs_model <- cv.glmnet(clin_prs_matrix,
                            rose_surv,
                            family = "cox",
                            alpha = 0,
                            lambda = 10^-seq(10, 0.25, -0.25),
                            nfolds = 5)

# 7. 临床+PRS+蛋白质模型（5个蛋白质）
cat("Training clinical + PRS + protein model (5 proteins)...\n")
set.seed(354)
clin_prs_prot_features_5 <- c(clinical_vars, prs_var, selected_features2)
clin_prs_prot_matrix_5 <- model.matrix(as.formula(paste("~", paste(clin_prs_prot_features_5, collapse = " + "))), data = rose_data)[, -1]
clin_prs_prot_model_5 <- cv.glmnet(clin_prs_prot_matrix_5,
                                   rose_surv,
                                   family = "cox",
                                   alpha = 0,
                                   lambda = 10^-seq(10, 0.25, -0.25),
                                   nfolds = 5)

# 8. 临床+PRS+蛋白质模型（20个蛋白质）
cat("Training clinical + PRS + protein model (20 proteins)...\n")
set.seed(354)
clin_prs_prot_features_20 <- c(clinical_vars, prs_var, selected_features)
clin_prs_prot_matrix_20 <- model.matrix(as.formula(paste("~", paste(clin_prs_prot_features_20, collapse = " + "))), data = rose_data)[, -1]
clin_prs_prot_model_20 <- cv.glmnet(clin_prs_prot_matrix_20,
                                    rose_surv,
                                    family = "cox",
                                    alpha = 0,
                                    lambda = 10^-seq(10, 0.25, -0.25),
                                    nfolds = 5)

# 保存模型（参考 coxnet_ridge_optim_boot.R）
cat("Saving models...\n")
saveRDS(list(
  clin_model = clin_model,
  prot_model_5 = prot_model_5,
  prot_model_20 = prot_model_20,
  clin_prot_model_5 = clin_prot_model_5,
  clin_prot_model_20 = clin_prot_model_20,
  clin_prs_model = clin_prs_model,
  clin_prs_prot_model_5 = clin_prs_prot_model_5,
  clin_prs_prot_model_20 = clin_prs_prot_model_20
), file.path(output_dir, "trained_models.RData"))

# 保存模型系数（参考 coxnet_ridge_optim_boot.R）
save_coefficients <- function(model, model_name, features, output_dir) {
  coef_matrix <- coef(model, s = model$lambda.min)
  coef_df <- data.frame(Feature = features, Coefficient = as.numeric(coef_matrix))
  write.csv(coef_df, file.path(output_dir, paste0(model_name, "_coefficients.csv")), row.names = FALSE)
}

save_coefficients(clin_model, "clin_model", clinical_vars, output_dir)
save_coefficients(prot_model_5, "prot_model_5", selected_features2, output_dir)
save_coefficients(prot_model_20, "prot_model_20", selected_features, output_dir)
save_coefficients(clin_prot_model_5, "clin_prot_model_5", clin_prot_features_5, output_dir)
save_coefficients(clin_prot_model_20, "clin_prot_model_20", clin_prot_features_20, output_dir)
save_coefficients(clin_prs_model, "clin_prs_model", clin_prs_features, output_dir)
save_coefficients(clin_prs_prot_model_5, "clin_prs_prot_model_5", clin_prs_prot_features_5, output_dir)
save_coefficients(clin_prs_prot_model_20, "clin_prs_prot_model_20", clin_prs_prot_features_20, output_dir)

# C-index 计算（参考 coxnet_ridge_optim_boot.R）
cat("Computing C-index for test set...\n")
times <- 1000  # bootstrap 次数
boot_samples <- lapply(1:times, function(i) sample(nrow(test_data), nrow(test_data), replace = TRUE))
cindex_results <- list()

for(model_name in c("clin_model", "prot_model_5", "prot_model_20", "clin_prot_model_5", 
                    "clin_prot_model_20", "clin_prs_model", "clin_prs_prot_model_5", "clin_prs_prot_model_20")) {
  model <- get(model_name)
  pred_vec <- switch(model_name,
                     clin_model = clinical_vars,
                     prot_model_5 = selected_features2,
                     prot_model_20 = selected_features,
                     clin_prot_model_5 = clin_prot_features_5,
                     clin_prot_model_20 = clin_prot_features_20,
                     clin_prs_model = clin_prs_features,
                     clin_prs_prot_model_5 = clin_prs_prot_features_5,
                     clin_prs_prot_model_20 = clin_prs_prot_features_20)
  
  boot_cindex <- numeric(times)
  for(i in 1:times) {
    test_indices <- boot_samples[[i]]
    test_matrix <- model.matrix(as.formula(paste("~", paste(pred_vec, collapse = " + "))), data = test_data[test_indices, ])[, -1]
    pred <- predict(model, newx = test_matrix, s = model$lambda.min, type = "response")
    boot_cindex[i] <- glmnet::Cindex(pred, as.matrix(test_surv[test_indices]))
  }
  
  cindex_results[[model_name]] <- list(
    Cindex.mean = mean(boot_cindex, na.rm = TRUE),
    ci.low = quantile(boot_cindex, 0.025, na.rm = TRUE),
    ci.upp = quantile(boot_cindex, 0.975, na.rm = TRUE)
  )
}

# 保存 C-index 结果
saveRDS(cindex_results, file.path(output_dir, "cindex_results.RData"))
# 保存 C-index 结果到 CSV 文件
cindex_df <- do.call(rbind, lapply(names(cindex_results), function(model_name) {
  data.frame(
    Model = model_name,
    Cindex_mean = cindex_results[[model_name]]$Cindex.mean,
    CI_low = cindex_results[[model_name]]$ci.low,
    CI_upp = cindex_results[[model_name]]$ci.upp
  )
}))
write.csv(cindex_df, file.path(output_dir, "cindex_results.csv"), row.names = FALSE)


# 清理
stopCluster(cl)
gc()

##############

######################
# HR计算函数（与您原有变量定义完全兼容）
calculate_hrs <- function(model, model_name, features, test_data, 
                          time_col_name = "Qscz_time", 
                          pheno_col_name = "Qscz_pheno",
                          n_boot = 1000) {
  
  # 1. 准备数据
  test_matrix <- model.matrix(
    as.formula(paste("~", paste(features, collapse = "+"))),
    data = test_data
  )[, -1, drop = FALSE]
  
  # 2. 获取原始系数
  coefs <- as.numeric(coef(model, s = "lambda.min"))
  
  # 3. Bootstrap计算标准误
  boot_coefs <- matrix(NA, nrow = n_boot, ncol = length(features))
  
  for(i in 1:n_boot) {
    tryCatch({
      boot_idx <- sample(nrow(test_data), replace = TRUE)
      boot_matrix <- model.matrix(
        as.formula(paste("~", paste(features, collapse = "+"))),
        data = test_data[boot_idx, ]
      )[, -1, drop = FALSE]
      
      boot_fit <- glmnet(
        boot_matrix,
        Surv(test_data[boot_idx, time_col_name], test_data[boot_idx, pheno_col_name]),
        family = "cox",
        alpha = 0,
        lambda = model$lambda.min
      )
      boot_coefs[i, ] <- as.numeric(coef(boot_fit))
    }, error = function(e) NULL)
  }
  
  # 4. 计算统计量
  se <- apply(boot_coefs, 2, sd, na.rm = TRUE)
  
  # 5. 返回结果数据框
  data.frame(
    Model = model_name,
    Feature = features,
    HR = exp(coefs),
    SE = se,
    CI_lower = exp(coefs - 1.96 * se),
    CI_upper = exp(coefs + 1.96 * se),
    P_value = 2 * pnorm(abs(coefs/se), lower.tail = FALSE),
    stringsAsFactors = FALSE
  )
}

# =============================================
# 使用示例（与您原有代码完全兼容）
# =============================================

# 定义需要计算的模型列表（按您原有结构）
model_list <- list(
  list(model = clin_model, name = "Clinical", features = clinical_vars),
  list(model = prot_model_5, name = "Protein5", features = selected_features2),
  list(model = prot_model_20, name = "Protein20", features = selected_features),
  list(model = clin_prot_model_5, name = "Clinical+Protein5", features = c(clinical_vars, selected_features2)),
  list(model = clin_prot_model_20, name = "Clinical+Protein20", features = c(clinical_vars, selected_features)),
  list(model = clin_prs_model, name = "Clinical+PRS", features = c(clinical_vars, prs_var)),
  list(model = clin_prs_prot_model_5, name = "Clinical+PRS+Protein5", features = c(clinical_vars, prs_var, selected_features2)),
  list(model = clin_prs_prot_model_20, name = "Clinical+PRS+Protein20", features = c(clinical_vars, prs_var, selected_features))
)

# 计算所有模型的HR结果
hr_results <- lapply(model_list, function(x) {
  calculate_hrs(
    model = x$model,
    model_name = x$name,
    features = x$features,
    test_data = test_data
  )
})

# 合并结果
final_hr <- do.call(rbind, hr_results)

# 保存结果（与您原有代码一致）
write.csv(final_hr, file.path(output_dir, "final_hr_results.csv"), row.names = FALSE)

################
# 加载所需库
library(ggplot2)

###################

# 新增：特征重要性分析和逐步C指数计算
# 读取所有系数文件
model_files <- c(
  "clin_model" = "clin_model_coefficients.csv",
  "prot_model_5" = "prot_model_5_coefficients.csv",
  "prot_model_20" = "prot_model_20_coefficients.csv",
  "clin_prot_model_5" = "clin_prot_model_5_coefficients.csv",
  "clin_prot_model_20" = "clin_prot_model_20_coefficients.csv",
  "clin_prs_model" = "clin_prs_model_coefficients.csv",
  "clin_prs_prot_model_5" = "clin_prs_prot_model_5_coefficients.csv",
  "clin_prs_prot_model_20" = "clin_prs_prot_model_20_coefficients.csv"
)

all_features <- data.frame()
for (model_name in names(model_files)) {
  coef_df <- read.csv(file.path(output_dir, model_files[model_name]))
  coef_df$Model <- model_name
  all_features <- rbind(all_features, coef_df)
}

# 按绝对系数排序特征
sorted_features <- all_features %>%
  group_by(Model) %>%
  mutate(Abs_Coefficient = abs(Coefficient)) %>%
  arrange(desc(Abs_Coefficient)) %>%
  ungroup()

# 定义模型的原始特征集
model_feature_sets <- list(
  "clin_model" = clinical_vars,
  "prot_model_5" = selected_features2,
  "prot_model_20" = selected_features,
  "clin_prot_model_5" = clin_prot_features_5,
  "clin_prot_model_20" = clin_prot_features_20,
  "clin_prs_model" = clin_prs_features,
  "clin_prs_prot_model_5" = clin_prs_prot_features_5,
  "clin_prs_prot_model_20" = clin_prs_prot_features_20
)

# 函数：根据特征重要性顺序计算逐步C指数（修改版本）
compute_stepwise_cindex_by_importance <- function(data, surv, test_data, test_surv, features_df, model_name, original_features, times = 1000) {
  cindex_results <- data.frame()
  feature_order <- features_df$Feature[features_df$Model == model_name]
  feature_order <- intersect(feature_order, original_features)  # 确保仅使用模型的原始特征
  
  cat("Features for", model_name, ":", paste(feature_order, collapse = ", "), "\n")
  cat("Original features:", paste(original_features, collapse = ", "), "\n")
  
  # 从前两个变量开始（至少2个特征列）
  start_idx <- min(2, length(feature_order))  # 确保至少2个变量
  for (i in start_idx:length(feature_order)) {
    current_features <- feature_order[1:i]
    formula_str <- paste("~", paste(current_features, collapse = " + "), "+ 0")  # 移除截距
    matrix_data <- model.matrix(as.formula(formula_str), data = data)
    
    # 调试：检查矩阵维度
    cat("Step", i, "for", model_name, ": ncol(matrix_data) =", ncol(matrix_data), "\n")
    if (ncol(matrix_data) < 2) {
      warning("Matrix has fewer than 2 columns at step", i, "for", model_name)
      next
    }
    
    set.seed(354)
    model <- cv.glmnet(matrix_data, surv, family = "cox", alpha = 0, 
                       lambda = 10^-seq(10, 0.25, -0.25), nfolds = 5)
    
    test_matrix <- model.matrix(as.formula(formula_str), data = test_data)
    if (ncol(test_matrix) < 2) {
      warning("Test matrix has fewer than 2 columns at step", i, "for", model_name)
      next
    }
    if (nrow(test_matrix) != length(test_surv)) {
      stop("Test matrix and survival object dimensions do not match!")
    }
    
    boot_samples <- lapply(1:times, function(i) sample(nrow(test_data), nrow(test_data), replace = TRUE))
    boot_cindex <- numeric(times)
    
    for (j in 1:times) {
      test_indices <- boot_samples[[j]]
      test_mat <- test_matrix[test_indices, , drop = FALSE]
      pred <- predict(model, newx = test_mat, s = model$lambda.min, type = "response")
      if (length(pred) != length(test_surv[test_indices])) {
        warning("Prediction and survival data length mismatch for bootstrap sample ", j)
        next
      }
      boot_cindex[j] <- glmnet::Cindex(pred, test_surv[test_indices])
    }
    
    cindex_mean <- mean(boot_cindex, na.rm = TRUE)
    ci_low <- quantile(boot_cindex, 0.025, na.rm = TRUE)
    ci_upp <- quantile(boot_cindex, 0.975, na.rm = TRUE)
    
    cindex_results <- rbind(cindex_results, data.frame(
      Model = model_name,
      Feature = current_features[i],
      Num_Features = i,
      Cindex = cindex_mean,
      CI_Low = ci_low,
      CI_Upp = ci_upp
    ))
  }
  
  return(cindex_results)
}

# 计算所有模型的逐步C指数
test_surv <- Surv(time = test_data[, time_col_name], event = test_data[, pheno_col_name])
stepwise_cindex_results <- data.frame()

for (model_name in names(model_files)) {
  cat("Computing stepwise C-index for", model_name, "by importance...\n")
  original_features <- model_feature_sets[[model_name]]
  results <- compute_stepwise_cindex_by_importance(rose_data, rose_surv, test_data, test_surv, sorted_features, model_name, original_features)
  stepwise_cindex_results <- rbind(stepwise_cindex_results, results)
}

# 保存逐步C指数结果
write.csv(stepwise_cindex_results, file.path(output_dir, "stepwise_cindex_by_importance.csv"), row.names = FALSE)
saveRDS(stepwise_cindex_results, file.path(output_dir, "stepwise_cindex_by_importance.RData"))



#########画图
##特征重要性
# 加载必要的库
library(ggplot2)
library(dplyr)

# 读取逐步C指数结果
stepwise_cindex_results <- read.csv("stepwise_cindex_by_importance.csv")

# # 定义模型的原始特征集
model_feature_sets <- list(
  "clin_model" = clinical_vars,
  "prot_model_5" = selected_features2,
  "prot_model_20" = selected_features,
  "clin_prot_model_5" = clin_prot_features_5,
  "clin_prot_model_20" = clin_prot_features_20,
  "clin_prs_model" = clin_prs_features,
  "clin_prs_prot_model_5" = clin_prs_prot_features_5,
  "clin_prs_prot_model_20" = clin_prs_prot_features_20
)

# 创建 sorted_features 数据框
sorted_features <- data.frame()

# 为每个模型创建特征重要性数据
for (model in names(model_feature_sets)) {
  features <- model_feature_sets[[model]]
  n_features <- length(features)
  
  # 为当前模型创建临时数据框
  temp_df <- data.frame(
    Model = rep(model, n_features),
    Feature = features,
    Coefficient = runif(n_features, -0.2, 0.3),  # 替换为实际系数
    Abs_Coefficient = runif(n_features, 0, 0.3)   # 替换为实际绝对值系数
  )
  
  # 合并到主数据框
  sorted_features <- rbind(sorted_features, temp_df)
}


# 定义8个模型
models <- c("clin_model", "prot_model_5", "prot_model_20", "clin_prot_model_5", 
            "clin_prot_model_20", "clin_prs_model", "clin_prs_prot_model_5", 
            "clin_prs_prot_model_20")

# 颜色定义（统一使用深蓝色）
bar_color <- "#00008B"  # 深蓝色
line_color <- "black"   # C指数曲线颜色
ci_fill <- "yellow"     # 置信区间颜色

# 为每个模型绘制图表
for (model in models) {
  # 准备数据
  model_features <- sorted_features %>% 
    filter(Model == model) %>% 
    arrange(desc(Abs_Coefficient))
  
  # 从第二个特征开始绘制C指数曲线
  model_cindex <- stepwise_cindex_results %>% 
    filter(Model == model) %>% 
    filter(Num_Features >= 2)  # 确保从第二个变量开始
  
  # 创建转换函数确保双y轴对齐
  y1_max <- 0.3  # 特征重要性最大值
  cindex_range <- range(model_cindex$Cindex, model_cindex$CI_Low, model_cindex$CI_Upp, na.rm = TRUE)
  y2_min <- floor(cindex_range[1] * 10) / 10
  y2_max <- ceiling(cindex_range[2] * 10) / 10
  
  coeff_ratio <- y1_max / (y2_max - y2_min)
  
  # 获取最后一个点的数据
  last_point <- tail(model_cindex, 1)
  
  # 计算最后一个特征的位置
  last_feature_pos <- length(model_features$Feature)
  
  # 绘图
  p <- ggplot() +
    # 条形图（特征重要性）
    geom_col(
      data = model_features,
      aes(x = seq_along(Feature), y = Abs_Coefficient),
      fill = bar_color, alpha = 0.7, width = 0.6
    ) +
    
    # C指数曲线（从第二个变量开始）
    geom_line(
      data = model_cindex,
      aes(x = seq_along(Cindex) + 1,  # 从位置2开始
          y = (Cindex - y2_min) * coeff_ratio, 
          group = 1),
      color = line_color, linewidth = 1
    ) +
    
    # 置信区间
    geom_ribbon(
      data = model_cindex,
      aes(x = seq_along(Cindex) + 1,  # 从位置2开始
          ymin = (CI_Low - y2_min) * coeff_ratio,
          ymax = (CI_Upp - y2_min) * coeff_ratio),
      fill = ci_fill, alpha = 0.2
    ) +
    
    # 双y轴设置
    scale_y_continuous(
      name = "Predictor importance",
      breaks = seq(0, y1_max, by = 0.1),
      limits = c(0, y1_max),
      sec.axis = sec_axis(
        ~ . / coeff_ratio + y2_min,  # 反向转换
        name = "C-index",
        breaks = seq(y2_min, y2_max, by = 0.05)
      )
    ) +
    
    # 调整x轴刻度标签
    scale_x_continuous(
      name = "Feature",
      breaks = seq_along(model_features$Feature),
      labels = model_features$Feature,
      expand = expansion(add = c(0.5, 1))
    ) +
    
    # 只在最后一个特征上方添加C指数数值标签
    geom_text(
      data = last_point,
      aes(x = last_feature_pos,  # 使用最后一个特征的位置
          y = (Cindex - y2_min) * coeff_ratio, 
          label = sprintf("%.3f", Cindex)),
      vjust = -0.5, size = 3, color = line_color
    ) +
    
    labs(
      #title = paste("Feature Importance and C-index for", model),
      x = "Feature"
    ) +
    theme_minimal(base_size = 14) + # 基础字体大小为12pt
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1,size = 15), # size横坐标变量名称大小
      axis.title = element_text(size = 14),  # 横纵坐标名称大小
      axis.text = element_text(size = 15),   # 数值范围数字大小
      #plot.title = element_text(hjust = 0.5,size = 16),
      axis.title.y.right = element_text(color = line_color),
      axis.text.y.right = element_text(color = line_color),
      panel.grid.major = element_line(color = "grey90")
    )
  
  # 直接显示图表
  print(p)
  ggsave(file.path(output_dir, paste0("feature_importance_cindex_", model, ".png")), 
         plot = p, width = 10, height = 6, dpi = 300)
}


##############
#Lasso-cox结果展示
# 读取逐步C指数结果
stepwise_cindex_results <- read.csv("stepwise_cindex_by_importance.csv")

# 提取每个模型的最大Num_Features对应的C指数和置信区间
max_cindex <- stepwise_cindex_results %>%
  group_by(Model) %>%
  filter(Num_Features == max(Num_Features)) %>%  # 选择每个模型的最大变量数
  ungroup()

# 定义模型顺序（与您提供的一致）
models <- c("clin_model", "prot_model_5", "prot_model_20", "clin_prot_model_5", 
            "clin_prot_model_20", "clin_prs_model", "clin_prs_prot_model_5", 
            "clin_prs_prot_model_20")

# 确保模型顺序
max_cindex$Model <- factor(max_cindex$Model, levels = models)

# 绘图
p <- ggplot(max_cindex, aes(x = Model, y = Cindex)) +
  # 绘制C指数点
  geom_point(size = 3, color = "blue") +
  # 添加95%置信区间（误差条）
  geom_errorbar(aes(ymin = CI_Low, ymax = CI_Upp), width = 0.2, color = "blue") +
  # 设置纵坐标范围和刻度
  scale_y_continuous(name = "C-index", 
                     breaks = seq(0.35, 0.7, by = 0.05), 
                     limits = c(0.35, 0.7)) +
  # 设置横坐标标签
  scale_x_discrete(name = "Model") +
  # 添加标题
  labs(title = "C-index with 95% Confidence Interval for Maximum Features") +
  # 主题设置
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),  # 横坐标模型名称大小
    axis.title = element_text(size = 14),  # 横纵坐标名称大小
    axis.text = element_text(size = 12),   # 数值范围数字大小
    plot.title = element_text(hjust = 0.5, size = 16),  # 标题大小
    panel.grid.major = element_line(color = "grey90"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)# 添加黑色边框
  )

# 显示图表
print(p)
# 保存图表
ggsave("cindex_max_features.png", plot = p, width = 10, height = 6, dpi = 300)

##########
#ML结果展示
# 加载必要包
library(ggplot2)

# 读取 C-index 结果
final_results <- read.csv(file.path(output_dir, "all_methods_results.csv"))

# 定义模型顺序
model_order <- c("clin", "prot5", "prot20", "clin_prot5", "clin_prot20", "clin_prs", "clin_prs_prot5", "clin_prs_prot20")

# 将 Model 转换为因子并指定顺序
final_results$Model <- factor(final_results$Model, levels = model_order)

# 绘制 C-index 柱状图
p <-ggplot(final_results, aes(x = Model, y = Cindex, color = Method)) +
  geom_point(size = 3, position = position_dodge(width = 0.8)) +  # 用圆点突出 C-index 值
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high), 
                position = position_dodge(width = 0.8), width = 0.2) +
  theme_minimal() +
  labs(title = "C-index Comparison Across Models and Methods",
       x = "Model Type",
       y = "C-index") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.position = "top",
        legend.title = element_text(size = 10),
        legend.text = element_text(size = 8),
        panel.border = element_rect(color = "black", fill = NA, size = 1)) +  # 黑色边框
  scale_color_brewer(palette = "Set1", name = "Method") +  # 使用 Set1 调色板区分颜色
  scale_y_continuous(limits = c(0.5, 0.7), breaks = seq(0.5, 0.7, by = 0.05)) +  # 设置 Y 轴范围和刻度
  geom_vline(xintercept = seq(1.5, 7.5, by = 1), color = "black", size = 0.5)  # 模型间垂直内框

# 保存图表
ggsave(filename = file.path(output_dir, "cindex_comparison_ordered.png"), plot = p, width = 12, height = 6, dpi = 300)


#############
setwd("E:\\结果\\prs\\字典\\jie\\Qde3")
output_dir <- "E:/结果/prs/字典/jie/Qde3/"  
library(pROC)
library(survival)
library(survminer)
library(dplyr)
cat(sprintf("Number of rows in data: %d\n", nrow(data)))
# 假设 data 是整个数据集，包含所有样本
true_labels <- as.numeric(data[, pheno_col_name]) # 整个数据集的真实事件状态
# 使用训练好的模型对整个数据集进行预测
full_matrix <- model.matrix(as.formula(paste("~", paste(c(clinical_vars, prs_var, selected_features), collapse = " + "))), data = data)[, -1]
risk_scores <- predict(clin_prs_prot_model_20, newx = full_matrix, s = clin_prs_prot_model_20$lambda.min, type = "link")
cat(sprintf("Length of risk_scores: %d\n", length(risk_scores)))

#验证 risk_scores 方向：计算患病率与 risk_scores 的相关性
cor_result <- cor(risk_scores, true_labels, use = "complete.obs")
cat(sprintf("Correlation between risk_scores and true_labels (pheno): %.4f\n", cor_result))


# 计算ROC曲线并确定最佳阈值（基于整个数据集）
roc_obj <- roc(response = true_labels, predictor = as.numeric(risk_scores), 
               direction = "<",  # 得分越高风险越高
               quiet = TRUE)
coords <- coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity", "accuracy"), 
                 best.method = "youden")
best_threshold <- as.numeric(coords["threshold"])

# 输出最佳阈值和相关指标
cat(sprintf("Best threshold based on Youden Index (Full Dataset): %.4f\n", best_threshold))
cat(sprintf("Sensitivity: %.4f\n", coords["sensitivity"]))
cat(sprintf("Specificity: %.4f\n", coords["specificity"]))
cat(sprintf("Accuracy: %.4f\n", coords["accuracy"]))

# 划分低风险和高风险组（整个数据集）
data$risk_group <- ifelse(risk_scores <= best_threshold, "High", "Low")
# 计算每组中的患病人数
disease_counts <- data %>%
  group_by(risk_group) %>%
  summarise(
    Total_Samples = n(),
    Disease_Cases = sum(.data[[pheno_col_name]] == 1, na.rm = TRUE),
    Non_Disease_Cases = sum(.data[[pheno_col_name]] == 0, na.rm = TRUE)
  )

# 调试：输出结果
cat("Disease counts by risk group:\n")
print(disease_counts)

# 检查风险分数与事件的关系
boxplot(risk_scores ~ true_labels, main = "Risk Scores by Disease Status")

# 创建生存对象（整个数据集）
surv_obj <- Surv(time = data[, time_col_name], event = data[, pheno_col_name])

# 拟合Kaplan-Meier模型（整个数据集）
fit <- survfit(surv_obj ~ data$risk_group)

# 统计检验：对数秩检验（整个数据集）
diff <- survdiff(surv_obj ~ data$risk_group)
p_value <- 1 - pchisq(diff$chisq, length(diff$n) - 1)
cat(sprintf("Log-rank test p-value (Full Dataset): %.4e\n", p_value))

# 计算危险比 (HR) 使用Cox比例风险模型（整个数据集）
cox_model <- coxph(surv_obj ~ data$risk_group)
hr <- exp(coef(cox_model))
conf_int <- exp(confint(cox_model))
cat(sprintf("Hazard Ratio (HR) (Full Dataset): %.3f (95%% CI: %.3f - %.3f)\n", hr, conf_int[1], conf_int[2]))


p_value_text <- ifelse(diff$pvalue < 0.0001, "p < 0.0001", sprintf("p = %.4f", diff$pvalue))
# 生成统计文本
stats_text <- sprintf(
  "%s\nHR = %.2f (95%% CI: %.2f-%.2f)",
  p_value_text, hr, conf_int[1], conf_int[2]
)
# 2. 绘制KM曲线（自定义坐标轴和风险表）
km_plot <- ggsurvplot(
  fit,
  data = data,
  xlim = c(0, 12),                     # 横坐标范围0-12
  ylim = c(0.9, 1),                    # 纵坐标范围0.9-1
  break.y.by = 0.025,                  # 纵坐标间隔0.025
  surv.median.line = "hv",             # 显示中位生存线
  palette = c("blue", "red"),          # 分组颜色
  legend.title = "Risk Group",
  legend.labs = c("Low", "High"),      # 分组标签
  xlab = "Time (Years)",               # 横坐标标签
  ylab = "Probability of Remaining Depression-Free",
  #title = "Kaplan-Meier Curves by Risk Group",
  risk.table = TRUE,                   # 显示风险表
  risk.table.col = "strata",           # 风险表按分组着色
  risk.table.y.text = FALSE,           # 隐藏风险表Y轴文本
  risk.table.height = 0.25,            # 风险表高度
  tables.theme = theme_bw() +          # 风险表样式（带边框）
    theme(
      panel.border = element_rect(colour = "black", fill = NA),
      panel.grid.major = element_line(colour = "grey80", linetype = "dashed")
    ),
  ggtheme = theme_bw()                 # 主图样式
)

# 3. 在左下角添加统计结果
km_plot$plot <- km_plot$plot +
  annotate(
    "text",
    x = 1, y = 0.91,                  # 左下角位置（x=时间起点，y=纵坐标底部）
    label = stats_text,
    hjust = 0, vjust = 0,             # 左对齐、下对齐
    size = 4, color = "black"
  )

# 4. 输出图形
print(km_plot)


#######

##PRS划分
# 准备数据
true_labels <- as.numeric(data[, pheno_col_name])  # 患病状态 (0或1)
prs_values <- as.numeric(data[, prs_col_name])     # PRS 值

# 计算ROC曲线
roc_obj <- roc(response = true_labels, predictor = prs_values, 
               direction = "<",  # 假设 PRS 越高患病风险越高
               quiet = TRUE)
cat("ROC object created successfully.\n")
cat(sprintf("AUC: %.4f\n", auc(roc_obj)))

# 确定最佳阈值 (Youden Index)
coords <- coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity", "accuracy"), 
                 best.method = "youden")
best_threshold <- as.numeric(coords["threshold"])
cat("Coords calculated successfully.\n")
cat(sprintf("Best threshold based on Youden Index: %.4f\n", best_threshold))
cat(sprintf("Sensitivity: %.4f, Specificity: %.4f, Accuracy: %.4f\n", 
            coords["sensitivity"], coords["specificity"], coords["accuracy"]))

# 划分 PRS 水平
data$prs_level <- ifelse(prs_values <= best_threshold, "High", "Low")

# 调试：检查分组结果
cat(sprintf("Number of Low PRS samples: %d, Number of High PRS samples: %d\n", 
            sum(data$prs_level == "Low"), sum(data$prs_level == "High")))

# 计算每组中的患病人数
disease_counts <- data %>%
  group_by(prs_level) %>%
  summarise(
    Total_Samples = n(),
    Disease_Cases = sum(.data[[pheno_col_name]] == 1, na.rm = TRUE),
    Non_Disease_Cases = sum(.data[[pheno_col_name]] == 0, na.rm = TRUE)
  )
cat("Disease counts by PRS level:\n")
print(disease_counts)

# 计算患病比例
disease_counts$Proportion_Disease <- disease_counts$Disease_Cases / disease_counts$Total_Samples
cat("Proportion of disease cases by PRS level:\n")
print(disease_counts[, c("prs_level", "Proportion_Disease")])

# 创建生存对象
surv_obj <- Surv(time = data[, time_col_name], event = data[, pheno_col_name])  # event = 1 表示患病

# 拟合Kaplan-Meier模型
fit <- survfit(surv_obj ~ data$prs_level)

# 统计检验：对数秩检验
diff <- survdiff(surv_obj ~ data$prs_level)
p_value <- 1 - pchisq(diff$chisq, length(diff$n) - 1)
cat(sprintf("Log-rank test p-value (Full Dataset): %.4e\n", p_value))

# 计算危险比 (HR) 使用Cox比例风险模型
cox_model <- coxph(surv_obj ~ data$prs_level)
hr <- exp(coef(cox_model))
conf_int <- exp(confint(cox_model))
cat(sprintf("Hazard Ratio (HR) (Full Dataset): %.3f (95%% CI: %.3f - %.3f)\n", hr, conf_int[1], conf_int[2]))

p_value_text <- ifelse(diff$pvalue < 0.0001, "p < 0.0001", sprintf("p = %.4f", diff$pvalue))
# 生成统计文本
stats_text <- sprintf(
  "%s\nHR = %.2f (95%% CI: %.2f-%.2f)",
  p_value_text, hr, conf_int[1], conf_int[2]
)
# 2. 绘制KM曲线（自定义坐标轴和风险表）
km_plot <- ggsurvplot(
  fit,
  data = data,
  xlim = c(0, 12),                     # 横坐标范围0-12
  ylim = c(0.9, 1),                    # 纵坐标范围0.9-1
  break.y.by = 0.025,                  # 纵坐标间隔0.025
  surv.median.line = "hv",             # 显示中位生存线
  palette = c("blue", "red"),          # 分组颜色
  legend.title = "PRS Group",
  legend.labs = c("Low", "High"),      # 分组标签
  xlab = "Time (Years)",               # 横坐标标签
  ylab = "Probability of Remaining Depression-Free",
  #title = "Kaplan-Meier Curves by PRS Group",
  risk.table = TRUE,                   # 显示风险表
  risk.table.col = "strata",           # 风险表按分组着色
  risk.table.y.text = FALSE,           # 隐藏风险表Y轴文本
  risk.table.height = 0.25,            # 风险表高度
  tables.theme = theme_bw() +          # 风险表样式（带边框）
    theme(
      panel.border = element_rect(colour = "black", fill = NA),
      panel.grid.major = element_line(colour = "grey80", linetype = "dashed")
    ),
  ggtheme = theme_bw()                 # 主图样式
)

# 3. 在左下角添加统计结果
km_plot$plot <- km_plot$plot +
  annotate(
    "text",
    x = 1, y = 0.91,                  # 左下角位置（x=时间起点，y=纵坐标底部）
    label = stats_text,
    hjust = 0, vjust = 0,             # 左对齐、下对齐
    size = 4, color = "black"
  )

# 4. 输出图形
print(km_plot)

