library(tidyverse)
setwd("E:\\结果\\prs\\字典\\jie\\Qptsd3")
# 列出所有Bootstrap C-index文件
model_files <- c(
  "clin_model_boot_cindex.csv",
  "prot_model_5_boot_cindex.csv",
  "prot_model_12_boot_cindex.csv",
  "clin_prot_model_5_boot_cindex.csv",
  "clin_prot_model_12_boot_cindex.csv",
  "clin_prs_model_boot_cindex.csv",
  "clin_prs_prot_model_5_boot_cindex.csv",
  "clin_prs_prot_model_12_boot_cindex.csv"
)

# 读取所有数据并合并
boot_data <- map_dfr(model_files, ~ {
  read_csv(.x) %>% 
    mutate(Model = str_remove(.x, "_boot_cindex.csv"))
})
# 1. 固定模型顺序（按你的实际顺序定义）
model_order <- c(
  "clin_model", 
  "prot_model_5", 
  "prot_model_12", 
  "clin_prot_model_5", 
  "clin_prot_model_12", 
  "clin_prs_model", 
  "clin_prs_prot_model_5", 
  "clin_prs_prot_model_12"
)

# 2. 将Model列转换为因子并指定顺序
boot_data$Model <- factor(boot_data$Model, levels = model_order)


########可视化
p<-ggplot(boot_data, aes(x = Model, y = boot_cindex, fill = Model)) +
  geom_boxplot() +
  labs(title = "", 
       y = "C-index",
       x = NULL) +  # 完全移除x轴标签
  
  # 主题设置
  theme_minimal() +
  theme(
    # 边框设置
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
    
    # 字体设置
    text = element_text(family = "sans", size = 12),  # 全局字体
    title = element_text(size = 14, face = "bold"),   # 标题字体
    axis.title = element_text(size = 12),             # 坐标轴标题
    axis.text.y = element_text(size = 10),            # y轴文字
    axis.text.x = element_blank(),                    # 完全移除x轴文字
    axis.ticks.x = element_blank(),                   # 移除x轴刻度线
    
    # 图例设置
    legend.position = "right",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  ) +
  
  # 颜色设置（可选）
  scale_fill_brewer(palette = "Set3")  # 使用ColorBrewer配色

p
# 保存图表
ggsave("cindex_distribution.png", 
       plot = p,
       width = 8,        # 图片宽度(英寸)
       height = 6,       # 图片高度(英寸)
       dpi = 300,        # 分辨率
       bg = "white")     # 背景色# 生成所有模型对


##jiezhi











ggplot(boot_data, aes(x = Model, y = boot_cindex, fill = Model)) +
  geom_boxplot() +
  labs(title = "Bootstrap C-index Distribution by Model", y = "C-index") +
  scale_x_discrete(labels = NULL) +  # 隐藏横坐标标签
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
#检验
model_pairs <- combn(unique(boot_data$Model), 2, simplify = FALSE)

# 计算每对模型的差异及95% CI
diff_results <- map_dfr(model_pairs, ~ {
  model1 <- .x[1]
  model2 <- .x[2]
  
  cindex1 <- boot_data %>% filter(Model == model1) %>% pull(boot_cindex)
  cindex2 <- boot_data %>% filter(Model == model2) %>% pull(boot_cindex)
  
  diff <- cindex1 - cindex2
  ci <- quantile(diff, c(0.025, 0.975))
  
  tibble(
    Model1 = model1,
    Model2 = model2,
    Mean_Diff = mean(diff),
    CI_lower = ci[1],
    CI_upper = ci[2],
    P_value = mean(abs(diff) >= abs(mean(diff)))  # Bootstrap p值
  )
})

# 输出显著差异对（FDR校正后）
diff_results <- diff_results %>% 
  mutate(Adjusted_P = p.adjust(P_value, method = "BH"))

diff_results %>% filter(Adjusted_P < 0.05) %>% arrange(Adjusted_P)
