library(dplyr)
library(data.table)

setwd("E:\\结果\\prs\\字典")
data<-fread("E:/结果/prs/字典/proteins.csv")
#需要年龄性别
aa<-fread("E:/结果/prs/字典/Characteristics.csv")

bb<-aa%>% select(eid,p21022,p31)
#合并
cc<- merge(data, bb, by = "eid", all.x = TRUE)
###缺失值
# 计算每列缺失比例
missing_rate <- colMeans(is.na(cc))

# 找出缺失比例 > 40% 的列
over_40_cols <- names(cc)[missing_rate > 0.4]

# 提取对应列的缺失值个数
missing_counts <- colSums(is.na(cc))[over_40_cols]

# 生成结果数据框
result <- data.frame(
  Column = over_40_cols,
  Missing_Count = missing_counts,
  Missing_Rate = missing_rate[over_40_cols]
)

print(result)

##删除缺失
cc <- cc %>% select(-glipr1, -npm1, -pcolce)

##插补
# 蛋白质数据按Panel分组进行missRanger插补 - 内存优化
library(missRanger)
library(parallel)
library(doParallel)

# 增强的内存监控和垃圾回收函数
force_gc <- function(times = 3) {
  for(i in 1:times) {
    gc(full = TRUE, verbose = FALSE)
  }
}

get_memory_usage <- function() {
  force_gc()
  mem <- gc(reset = TRUE, full = TRUE, verbose = FALSE)
  used_mb <- sum(mem[,2]) * 0.01  # 转换为MB
  return(sprintf("当前内存使用: %.2f MB", used_mb))
}

# 显示初始内存使用情况
message("开始执行插补任务")
message(get_memory_usage())

# 设置并行计算 - 内存优化设置
n_cores <- 8  # 使用8个核心以减少内存压力
message(paste0("使用 ", n_cores, " 个CPU核心进行并行计算"))

# 读取蛋白质与Panel的对应关系
message("读取Panel信息...")
protein_panel <- fread("Protein_panel.csv")
protein_panel$Assay_Target <- tolower(protein_panel$Assay_Target)
message("Panel信息读取完成")
message(get_memory_usage())

# 确保cc是data.frame格式
if(is.data.table(cc)) {
  cc <- as.data.frame(cc)
}

# 提取编号、蛋白质数据和协变量
message("准备数据...")
ids <- cc[, 1]
protein_data <- as.data.frame(cc[, 2:2921])  # 转换为data.frame
covariates <- as.data.frame(cc[, 2922:2923])
colnames(covariates) <- c("ge_age", "ge_sex")

# 清理不需要的对象并强制垃圾回收
rm(cc)
force_gc(5)  # 多次强制垃圾回收
message("数据准备完成")
message(get_memory_usage())

# 获取所有唯一的Panel
panels <- unique(protein_panel$Protein_panel)
total_panels <- length(panels)
message(paste0("共发现 ", total_panels, " 个Panel需要处理"))

# 创建结果存储列表
imputed_results <- list()

# 按Panel进行插补
for (panel_idx in seq_along(panels)) {
  panel_in <- panels[panel_idx]
  message("\n========================================")
  message(sprintf("开始处理Panel %d/%d: %s", panel_idx, total_panels, panel_in))
  message(get_memory_usage())
  
  # 强制垃圾回收，确保有最大可用内存
  force_gc(5)
  
  # 获取当前Panel的蛋白质列表
  panel_proteins <- protein_panel[Protein_panel == panel_in, Assay_Target]
  message(sprintf("Panel %s 包含 %d 个蛋白质", panel_in, length(panel_proteins)))
  
  # 找出这些蛋白质在protein_data中的列索引
  panel_indices <- which(colnames(protein_data) %in% panel_proteins)
  
  if (length(panel_indices) == 0) {
    message(paste0("警告: Panel ", panel_in, " 中没有找到匹配的蛋白质，跳过"))
    next
  }
  
  # 提取当前Panel的蛋白质数据
  panel_data <- protein_data[, panel_indices, drop = FALSE]
  
  # 合并协变量和蛋白质数据
  imp.data <- cbind(covariates, panel_data)
  
  # 将性别转换为因子变量
  imp.data$ge_sex <- as.factor(imp.data$ge_sex)
  
  # 设置行名为样本ID
  row.names(imp.data) <- ids
  
  # 估计数据大小并显示
  data_size_mb <- object.size(imp.data) / (1024^2)
  message(sprintf("当前Panel数据大小: %.2f MB", data_size_mb))
  
  # 执行missRanger插补
  message(sprintf("\n开始对Panel %s 执行missRanger插补...", panel_in))
  message(sprintf("数据维度: %d 行 x %d 列", nrow(imp.data), ncol(imp.data)))
  start_time <- Sys.time()
  
  # 再次强制垃圾回收，确保最大可用内存
  force_gc(5)
  
  # 使用missRanger进行插补 - 内存优化参数
  tryCatch({
    imputed_data <- missRanger(
      imp.data,
      pmm.k = 0,                # 不使用预测均值匹配
      num.trees = 30,           # 减少树的数量以节省内存
      max.iter = 5,             # 减少迭代次数以节省内存
      num.threads = n_cores,    # 使用8个核心
      verbose = 2               # 显示详细进度
    )
    
    end_time <- Sys.time()
    time_taken <- difftime(end_time, start_time, units = "mins")
    message(sprintf("\nPanel %s 插补完成", panel_in))
    message(sprintf("耗时: %.2f 分钟", as.numeric(time_taken)))
    
    # 保存结果并立即写入文件
    m.forest <- list(
      ximp = imputed_data,
      OOBerror = NA,  # missRanger不提供OOB错误
      panel = panel_in,
      time_taken = time_taken,
      completion_time = end_time
    )
    
    # 保存到RData文件
    result_file <- paste0("Imputed_NPX_missRanger_", panel_in, ".RData")
    save(m.forest, file = result_file)
    message(sprintf("结果已保存到文件: %s", result_file))
    
    # 只保存最终的插补数据，不保存中间对象
    imputed_results[[panel_in]] <- imputed_data[, -(1:2), drop = FALSE]  # 排除协变量
    
  }, error = function(e) {
    message(sprintf("处理Panel %s 时发生错误: %s", panel_in, e$message))
    message("尝试进行内存清理并继续下一个Panel")
  })
  
  # 清理不需要的对象
  rm(panel_data, imp.data)
  if(exists("imputed_data")) rm(imputed_data)
  if(exists("m.forest")) rm(m.forest)
  
  # 强制多次垃圾回收
  force_gc(10)
  
  message(sprintf("Panel %s 处理完成", panel_in))
  message(get_memory_usage())
  message("========================================\n")
  
  # 每处理3个Panel后进行额外的内存清理
  if(panel_idx %% 3 == 0) {
    message("执行额外的内存清理...")
    force_gc(15)
    message(get_memory_usage())
  }
}

# 合并所有Panel的插补结果
message("\n开始合并所有Panel的结果...")
message(get_memory_usage())

# 创建最终数据框
final_data <- data.frame(ID = ids)
final_data <- cbind(final_data, covariates)

# 逐个Panel添加结果
for (panel_in in names(imputed_results)) {
  message(sprintf("合并Panel %s 的结果...", panel_in))
  final_data <- cbind(final_data, imputed_results[[panel_in]])
  
  # 清理已合并的Panel数据
  imputed_results[[panel_in]] <- NULL
  force_gc(3)
}

# 保存最终结果
message("\n保存最终结果...")
write.csv(final_data, "All_Panels_Imputed_Data_Ranger_Optimized.csv", row.names = FALSE)

# 清理所有中间结果
rm(imputed_results, protein_data, covariates, protein_panel)
force_gc(10)

message("\n插补任务完成!")
message("最终内存使用情况:")
message(get_memory_usage())
message("\n所有Panel的插补结果已保存到: All_Panels_Imputed_Data_Ranger_Optimized.csv")


dd<-fread("E:/结果/prs/字典/All_Panels_Imputed_Data_Ranger_Optimized.csv")
#去除重复
dd_unique <- dd %>% select(which(!duplicated(names(.))))

#查看列名重复情况
col_names <- colnames(dd)

# 查找重复列名
duplicated_cols <- col_names[duplicated(col_names)]

ee <- dd[, ..duplicated_cols, drop = FALSE]
# 如果有重复列名，输出它们
if (length(duplicated_cols) > 0) {
  cat("重复的列名如下：\n")
  print(unique(duplicated_cols))
} else {
  cat("没有重复的列名。\n")
}



# 获取两个数据框的列名
original_cols <- names(data)
unique_cols <- names(dd_unique)

# 找出在dd中但不在dd_unique中的列名(被移除的重复列)
removed_cols <- setdiff(original_cols, unique_cols)
removed_cols
# 找出在dd_unique中但不在dd中的列名(理论上应该没有)
added_cols <- setdiff(unique_cols, original_cols)
added_cols




gg<-data%>% select(eid,ervv_1,hla_a,hla_dra,hla_e)

jj<- merge(gg, bb, by = "eid", all.x = TRUE)

eid_column <- jj$eid

# 提取需要插补的列（排除eid）
data_to_impute <- jj %>% select(-eid)

# 使用missRanger进行缺失值插补
imputed_data <- missRanger(
  data_to_impute,
  formula = . ~ . - eid,  # 明确排除eid（虽然已经在上一步排除了）
  num.trees = 30,
  max.iter = 5,
  verbose = 2  # 显示插补过程信息
)

# 将eid列重新合并到插补后的数据中
final_data <- cbind(eid = eid_column, imputed_data)

dd_unique_updated <- dd_unique %>%
  left_join(
    final_data %>% 
      select(eid, ervv_1, hla_a, hla_dra, hla_e) %>%
      rename(ID = eid),  # 将final_data中的eid重命名为ID以匹配dd_unique
    by = "ID"
  )


write.csv(dd_unique_updated, "final_Imputed_Data.csv", row.names = FALSE)
