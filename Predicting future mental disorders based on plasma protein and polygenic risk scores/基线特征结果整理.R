#基线参与者特征
library(dplyr)
library(data.table)

setwd("E:\\结果\\prs\\字典")

aa<-fread("E:/结果/prs/字典/jie/outcome.csv")

Characteristics<-fread("E:/结果/prs/字典/jie/final_Characteristics.csv")

data<-fread("E:/结果/prs/字典/jie/newQde.csv")

exclude_eids <- unique(data$eid)

aa <- aa[aa$eid %in% exclude_eids, ]

bb<-aa%>% select(eid,p53_i0,Qde_pheno,Qde_time,Qscz_pheno,Qscz_time,Qbp_pheno,Qbp_time,ptsd_pheno,ptsd_time,ed_pheno,ed_time)

Characteristics <- Characteristics[Characteristics$eid %in% exclude_eids, ]

cc <- bb %>%left_join(Characteristics,by =  "eid")

write.csv(cc, "baseline.csv", row.names = FALSE)

count <- sum(cc$ed_pheno == 1, na.rm = TRUE)

# 中位数
median_age <- median(cc$alcohol_unit, na.rm = TRUE)
median_age
# 四分位间距（IQR）
iqr_age <- IQR(cc$age, na.rm = TRUE)

quartiles <- quantile(cc$triglyceride, probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE)
quartiles

filtered_data <- cc[cc$Qbp_pheno == 1, ]

# 计算 sex 为 0 的数量
count_sex_0 <- sum(cc$sex == "Female", na.rm = TRUE)
count_sex_0
# 计算 sex 为 0 的占比
percentage_sex_0 <- mean(cc$sex == "Female", na.rm = TRUE) * 100
percentage_sex_0

# 计算 ethnic 为 0 的数量
count_ethnic_0 <- sum(cc$ethnic == 1, na.rm = TRUE)
count_ethnic_0
# 计算 ethnic 为 0 的占比
percentage_ethnic_0 <- mean(cc$ethnic == 1, na.rm = TRUE) * 100
percentage_ethnic_0

# 计算 smoking 为 0 的数量
count_smoking_0 <- sum(cc$smoking == 1, na.rm = TRUE)
count_smoking_0
# 计算 smoking 为 0 的占比
percentage_smoking_0 <- mean(cc$smoking == 1, na.rm = TRUE) * 100
percentage_smoking_0


# 加载必要的包
library(tidyverse)
library(gtsummary)

# 首先确保分类变量是正确的因子类型
cc <- cc %>%
  mutate(
    sex = factor(sex, levels = c("Male", "Female")),
    smoking = factor(smoking, levels = c(0, 1)),
    ethnic = factor(ethnic, levels = c(0, 1)),
    ed_pheno = factor(ed_pheno, levels = c(0, 1))
  )

# 使用gtsummary包创建表格
table1 <- tbl_summary(
  data = cc,
  by = ed_pheno,  # 按患病状态分组
  include = c(age, alcohol_unit, triglyceride, creatinine, bmi, sex, smoking, ethnic),
  type = list(
    c(age, alcohol_unit, triglyceride, creatinine, bmi) ~ "continuous2",
    c(sex, smoking, ethnic) ~ "categorical"
  ),
  statistic = list(
    all_continuous() ~ "{median} ({p25}, {p75})",  # 中位数和四分位数
    all_categorical() ~ "{n} ({p}%)"               # 计数和百分比
  ),
  digits = list(
    all_continuous() ~ 2,
    all_categorical() ~ c(0, 2)
  )  # 此处闭合digits参数
) %>%  # 开始管道操作
  add_p(
    test = list(
      all_continuous() ~ "t.test",      # 连续变量用t检验
      all_categorical() ~ "chisq.test"  # 分类变量用卡方检验
    ),
    test.args = all_tests("t.test") ~ list(var.equal = TRUE) ,
    pvalue_fun = function(x) style_pvalue(x, digits = 3)  # p值保留3位有效数字
  ) %>%
  modify_header(label ~ "**Variable**") %>%
  modify_spanning_header(c("stat_1", "stat_2") ~ "**ed_pheno**") %>%
  bold_labels()
  
  # 打印表格
  print(table1)
  
  
  
#随访时间
  # 加载库
  library(survival)
  library(dplyr)
  
  
  # 1. 计算总随访时间
  end_date <- as.Date("2022-12-31")
  bb$baseline_date <- as.Date(bb$p53_i0)
  
  # 计算总随访时间（到研究结束）
  bb$total_followup <- as.numeric(difftime(end_date, bb$baseline_date, units = "days")) / 365.25
  
  # 标记是否患病（任一疾病）
  bb$any_disease <- pmax(bb$Qde_pheno, bb$Qscz_pheno, bb$Qbp_pheno, 
                         bb$ptsd_pheno, bb$ed_pheno, na.rm = TRUE)
  
  # 提取最早的发病时间（如果患病）
  bb$disease_time <- pmin(
    ifelse(bb$Qde_pheno == 1, bb$Qde_time, NA),
    ifelse(bb$Qscz_pheno == 1, bb$Qscz_time, NA),
    ifelse(bb$Qbp_pheno == 1, bb$Qbp_time, NA),
    ifelse(bb$ptsd_pheno == 1, bb$ptsd_time, NA),
    ifelse(bb$ed_pheno == 1, bb$ed_time, NA),
    na.rm = TRUE
  )
  
  # 最终随访时间：患病者用发病时间，未患病者用总随访时间
  bb$followup_years <- ifelse(bb$any_disease == 1, bb$disease_time, bb$total_followup)
  
  # 整体描述
  cat("--- 所有参与者的随访时间（考虑患病情况）---\n")
  cat("中位随访时间:", median(bb$followup_years), "年\n")
  cat("IQR:", quantile(bb$followup_years, probs = c(0.25, 0.75)), "年\n")
  cat("范围:", range(bb$followup_years), "年\n\n")
  
  
  # 计算所有人的随访时间（不考虑是否患病）
  end_date <- as.Date("2022-12-31")
  bb$followup <- as.numeric(difftime(end_date, as.Date(bb$p53_i0), units = "days"))/365.25
                            
  # 直接计算中位数和IQR
  median_fu <- median(bb$followup)
  iqr_fu <- quantile(bb$followup, c(0.25, 0.75))
  
  

################下面没用
  # 加载库
  library(survival)
  library(dplyr)

  
  # 1. 计算总随访时间
  end_date <- as.Date("2022-12-31")
  bb$baseline_date <- as.Date(bb$p53_i0)
  bb$total_followup <- as.numeric(difftime(end_date, bb$baseline_date, units = "days"))/365.25
  
  # 2. 确定是否发生任何疾病
  bb$any_disease <- pmax(bb$Qde_pheno, bb$Qscz_pheno, bb$Qbp_pheno, 
                         bb$ptsd_pheno, bb$ed_pheno, na.rm = TRUE)
  
  # 3. 计算中位随访时间
  # 方法A：简单中位数（忽略删失）
  #cat("简单中位数随访时间:", median(bb$total_followup), "年\n")
  #cat("随访时间IQR:", quantile(bb$total_followup, probs = c(0.25, 0.75)), "年\n\n")
  
  
  # 方法B：反向Kaplan-Meier（考虑删失）
  fit <- survfit(Surv(total_followup, any_disease) ~ 1, data = bb)
  summary(fit)  # 查看详细结果
  
  # 提取中位随访时间
  if(any(fit$surv <= 0.5)) {
    median_followup <- min(fit$time[fit$surv <= 0.5])
    cat("反向KM中位随访时间:", median_followup, "年\n")
  } else {
    cat("超过50%参与者在研究期间未患病，中位数未达到\n")
    cat("75%分位数随访时间:", quantile(fit, probs = 0.25)$quantile, "年\n")
  }
  
  # 可视化
  plot(fit, xlab = "随访时间(年)", ylab = "未患病比例", 
       main = "反向Kaplan-Meier曲线")
  abline(h = 0.5, col = "red", lty = 2)