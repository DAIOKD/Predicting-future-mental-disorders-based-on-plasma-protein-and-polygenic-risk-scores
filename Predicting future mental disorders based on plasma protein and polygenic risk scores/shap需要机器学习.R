###########特征重要性
install.packages('fastshap')
library(fastshap)

#####################
cat("Computing SHAP values using fastshap (with original variable names)...\n")

# 定义 SHAP 计算函数（保持原始变量名）
compute_fastshap_original_names <- function(model, model_name, feature_names, data, output_dir, nsim = 100) {
  cat("  - Processing model:", model_name, "\n")
  
  # 提取需要的特征列（保持原始格式，不转换为 model.matrix）
  X <- data[, feature_names, drop = FALSE]
  
  # 自定义预测函数（手动处理分类变量）
  pred_fun <- function(object, newdata) {
    # 确保新数据与训练数据格式一致
    newdata <- as.data.frame(newdata)
    
    # 对分类变量进行手动编码（与训练时一致）
    # 例如：sex 是因子，需确保水平一致
    if ("sex" %in% names(newdata)) {
      newdata$sex <- factor(newdata$sex, levels = c("Female", "Male"))
    }
    if ("smoking" %in% names(newdata)) {
      newdata$smoking <- factor(newdata$smoking, levels = c("0", "1"))
    }
    
    # 构造模型矩阵（显式指定因子编码）
    X_new <- model.matrix(~ . - 1, data = newdata)  # -1 表示不生成截距
    
    # 预测
    as.numeric(predict(object, newx = X_new, s = object$lambda.min, type = "link"))
  }
  
  # 计算 SHAP 值
  shap_values <- fastshap::explain(
    object = model,
    X = X,  # 直接使用原始数据（不转换）
    pred_wrapper = pred_fun,
    nsim = nsim,
    adjust = TRUE
  )
  
  # 修复变量名（如果仍有虚拟变量名）
  colnames(shap_values) <- gsub("sexMale", "sex", colnames(shap_values))
  colnames(shap_values) <- gsub("smoking1", "smoking", colnames(shap_values))
  
  # 保存结果（变量名保持原始）
  shap_path <- file.path(output_dir, paste0(model_name, "_shap_values.csv"))
  write.csv(shap_values, shap_path, row.names = FALSE)
  
  # 计算并保存 SHAP 重要性（按原始变量名）
  mean_abs_shap <- sort(colMeans(abs(shap_values), na.rm = TRUE), decreasing = TRUE)
  shap_summary <- data.frame(
    Feature = names(mean_abs_shap),
    MeanAbsSHAP = mean_abs_shap
  )
  summary_path <- file.path(output_dir, paste0(model_name, "_shap_summary.csv"))
  write.csv(shap_summary, summary_path, row.names = FALSE)
}

# 每个模型的特征列表（假设已定义）
shap_models <- list(
  clin_model = clinical_vars,
  prot_model_5 = selected_features2,
  prot_model_20 = selected_features,
  clin_prot_model_5 = clin_prot_features_5,
  clin_prot_model_20 = clin_prot_features_20,
  clin_prs_model = clin_prs_features,
  clin_prs_prot_model_5 = clin_prs_prot_features_5,
  clin_prs_prot_model_20 = clin_prs_prot_features_20
)

# 应用 SHAP 分析（使用修改后的函数）
for (model_name in names(shap_models)) {
  model <- get(model_name)
  features <- shap_models[[model_name]]
  compute_fastshap_original_names(model, model_name, features, test_data, output_dir)
}

###################
#！！可视化
library(ggplot2)
library(reshape2)
library(dplyr)
library(RColorBrewer)

plot_fastshap_all_vars <- function(model_name, output_dir = "E:/结果/prs/字典/jie/Qde2/", test_data) {
  cat("绘制模型:", model_name, "\n")
  
  shap_file <- file.path(output_dir, paste0(model_name, "_shap_values.csv"))
  if (!file.exists(shap_file)) {
    warning("文件不存在：", shap_file)
    return(NULL)
  }
  
  # 读取 shap 值
  shap_df <- read.csv(shap_file, check.names = FALSE)
  shap_df <- as.data.frame(shap_df)
  
  # 自动获取模型包含的所有变量
  var_names <- colnames(shap_df)
  
  # 检查 test_data 是否包含这些变量
  if (!all(var_names %in% colnames(test_data))) {
    warning("test_data 中缺少以下变量：", paste(setdiff(var_names, colnames(test_data)), collapse = ", "))
    return(NULL)
  }
  
  # 转换为长格式
  shap_long <- reshape2::melt(shap_df)
  colnames(shap_long) <- c("Feature", "SHAP_value")
  
  value_long <- reshape2::melt(test_data[, var_names])
  colnames(value_long) <- c("Feature", "Feature_value")
  
  plot_df <- cbind(shap_long, Feature_value = value_long$Feature_value)
  
  # 归一化特征值
  plot_df <- plot_df %>%
    group_by(Feature) %>%
    mutate(Feature_value_scaled = (Feature_value - min(Feature_value, na.rm = TRUE)) /
             (max(Feature_value, na.rm = TRUE) - min(Feature_value, na.rm = TRUE))) %>%
    ungroup()
  
  # 绘图
  p <- ggplot(plot_df, aes(x = SHAP_value, y = reorder(Feature, abs(SHAP_value), FUN = median))) +
    geom_jitter(aes(color = Feature_value_scaled), alpha = 0.6, size = 1, width = 0.3) +
    scale_color_gradientn(colors = rev(brewer.pal(11, "RdBu")), name = "特征值（归一化）") +
    theme_minimal(base_size = 14) +
    labs(
      title = paste("SHAP Summary -", model_name),
      x = "SHAP值（对预测的贡献）",
      y = NULL
    )
  
  # 保存图
  pdf_file <- file.path(output_dir, paste0(model_name, "_shap_plot.pdf"))
  ggsave(pdf_file, plot = p, width = 9, height = max(6, 0.3 * length(var_names)))
  message("✅ 已保存图：", pdf_file)
}


model_list <- c(
  "clin_model",
  "prot_model_5",
  "prot_model_20",
  "clin_prot_model_5",
  "clin_prot_model_20",
  "clin_prs_model",
  "clin_prs_prot_model_5",
  "clin_prs_prot_model_20"
)

output_dir <- "E:/结果/prs/字典/jie/Qde2/"

for (model_name in model_list) {
  plot_fastshap_all_vars(model_name, output_dir = output_dir, test_data = test_data)
}


###机器学习模型使用SHAP
# 加载必要库
library(fastshap)
library(glmnet)
library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)
library(purrr)
library(viridis)  # 用于颜色渐变

# 修复分类变量名（可选，确保一致性）
fix_shap_names <- function(shap_df) {
  colnames(shap_df) <- colnames(shap_df) %>%
    gsub("^sexMale$", "sex", .) %>%
    gsub("^smoking1$", "smoking", .) %>%
    gsub("^ethnic1$", "ethnic", .)
  return(shap_df)
}

# SHAP计算函数（不使用并行）
compute_shap <- function(model, feature_names, data, nsim = 100) {
  X <- data %>%
    select(all_of(feature_names))
  
  # 包装预测函数
  pred_wrapper <- function(object, newdata) {
    newdata <- as.data.frame(newdata) %>%
      mutate(across(
        any_of(c("sex", "smoking", "ethnic")),
        ~ factor(., levels = levels(data[[cur_column()]]))
      ))
    
    formula <- as.formula(paste("~", paste(feature_names, collapse = " + ")))
    X_new <- model.matrix(formula, data = newdata)[, -1, drop = FALSE]
    predict(object, newx = X_new, s = "lambda.min", type = "link") %>% as.numeric()
  }
  
  shap_values <- fastshap::explain(
    object = model,
    X = X,
    pred_wrapper = pred_wrapper,
    nsim = nsim,
    adjust = TRUE
  ) %>% fix_shap_names()
  
  return(shap_values)
}

# 可视化函数（不限制top_n，仿照你提供的图）
plot_shap_summary <- function(shap_values, data) {
  features <- colnames(shap_values)
  
  # 组织长数据格式
  plot_data <- shap_values %>%
    as.data.frame() %>%
    pivot_longer(cols = everything(), names_to = "feature", values_to = "shap") %>%
    left_join(
      data %>% select(all_of(features)) %>%
        pivot_longer(cols = everything(), names_to = "feature", values_to = "value"),
      by = "feature"
    ) %>%
    mutate(
      feature = factor(feature, levels = rev(unique(feature))),
      value_num = ifelse(is.numeric(value), value, as.numeric(as.factor(value)))
    )
  
  # SHAP小提琴图 + jitter + 色阶（仿照示例图）
  p <- ggplot(plot_data, aes(x = shap, y = feature, fill = value_num)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
    geom_violin(scale = "width", draw_quantiles = 0.5, alpha = 0.7, color = NA) +
    geom_jitter(
      aes(color = value_num), 
      height = 0.15, size = 1.2, alpha = 0.6, show.legend = FALSE
    ) +
    scale_fill_gradientn(colors = c("#4575B4", "#F46D43"), name = "Predictor\nvalues") +
    scale_color_gradientn(colors = c("#4575B4", "#F46D43")) +
    labs(
      x = "SHAP values",
      y = "Selected predictors"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "right",
      panel.grid.major.y = element_blank(),
      panel.grid.minor.y = element_blank()
    )
  
  return(p)
}

# 模型定义部分略）
model_features <- list(
  clin_model = list(model = clin_model, features = clinical_vars),
  prot_model_5 = list(model = prot_model_5, features = selected_features2),
  prot_model_20 = list(model = prot_model_20, features = selected_features),
  clin_prot_model_5 = list(model = clin_prot_model_5, features = clin_prot_features_5),
  clin_prot_model_20 = list(model = clin_prot_model_20, features = clin_prot_features_20),
  clin_prs_model = list(model = clin_prs_model, features = clin_prs_features),
  clin_prs_prot_model_5 = list(model = clin_prs_prot_model_5, features = clin_prs_prot_features_5),
  clin_prs_prot_model_20 = list(model = clin_prs_prot_model_20, features = clin_prs_prot_features_20)
)
# 创建输出目录
output_dir <- "shap_results"
dir.create(output_dir, showWarnings = FALSE)

# 批量执行 SHAP 分析 + 可视化
shap_results <- map(names(model_features), ~ {
  model_name <- .x
  cat("\nProcessing model:", model_name, "\n")
  
  # 计算 SHAP
  shap_values <- compute_shap(
    model = model_features[[model_name]]$model,
    feature_names = model_features[[model_name]]$features,
    data = test_data,
    nsim = 100
  )
  
  # 保存 SHAP 值
  write.csv(
    shap_values,
    file.path(output_dir, paste0(model_name, "_shap_values.csv")),
    row.names = FALSE
  )
  
  # 绘图
  plot <- plot_shap_summary(shap_values, test_data)
  
  # 保存图像（防止裁剪）
  ggsave(
    file.path(output_dir, paste0(model_name, "_shap_plot.png")),
    plot = plot,
    width = 10,
    height = max(6, length(model_features[[model_name]]$features) * 0.4),
    dpi = 300
  )
  
  return(list(values = shap_values, plot = plot))
}) %>% set_names(names(model_features))

cat("\n✅ All SHAP analyses completed. Results saved to:", output_dir, "\n")
