library(dplyr)
library(data.table)

setwd("E:\\结果\\prs\\字典")

aa<-fread("E:/结果/prs/字典/Characteristics.csv")

bb<-fread("E:/结果/prs/字典/Characteristics22.csv")

cc<-aa%>% select(eid,p21022,p31,p21001_i0,p21000_i0)

#吸烟情况
bb$p93 <- ifelse(
  !is.na(bb$p4080_i0_a0) & !is.na(bb$p4080_i0_a1),
  (bb$p4080_i0_a0 + bb$p4080_i0_a1) / 2, 
  ifelse(
    !is.na(bb$p93_i0_a0) & !is.na(bb$p93_i0_a1),
    (bb$p93_i0_a0 + bb$p93_i0_a1) / 2,
    NA
  )
)

bb$smoking <- ifelse(
  (bb$p1239_i0 == "No" & bb$p20160_i0 == "No") | 
    (bb$p1239_i0 == "No" & bb$p2644_i0 == "No"), 
  0, 
  1
)
alcohol_variables <- c("p1568_i0", "p1578_i0", "p1588_i0", "p1598_i0", "p1608_i0", "p5364_i0")

bb[, p1568_i0 := ifelse(p1568_i0 == "" | p1568_i0 == "Do not know" | p1568_i0 == "Prefer not to answer", 0, p1568_i0)]
bb[, p1578_i0 := ifelse(p1578_i0 == "" | p1578_i0 == "Do not know" | p1578_i0 == "Prefer not to answer", 0, p1578_i0)]
bb[, p1588_i0 := ifelse(p1588_i0 == "" | p1588_i0 == "Do not know" | p1588_i0 == "Prefer not to answer", 0, p1588_i0)]
bb[, p1598_i0 := ifelse(p1598_i0 == "" | p1598_i0 == "Do not know" | p1598_i0 == "Prefer not to answer", 0, p1598_i0)]
bb[, p1608_i0 := ifelse(p1608_i0 == "" | p1608_i0 == "Do not know" | p1608_i0 == "Prefer not to answer", 0, p1608_i0)]
bb[, p5364_i0 := ifelse(p5364_i0 == "" | p5364_i0 == "Do not know" | p5364_i0 == "Prefer not to answer", 0, p5364_i0)]

bb[, (alcohol_variables) := lapply(.SD, as.numeric), .SDcols = alcohol_variables]

bb$alcohol_unit <- (bb$p1568_i0*2 + bb$p1578_i0*2 + bb$p1588_i0*2 + bb$p1598_i0*2 + bb$p1608_i0*2 + bb$p5364_i0*2) / 7


#甘油三脂、肌酐、、吸烟、饮酒
dd <- bb%>%select(eid, p30870_i0,p30700_i0,smoking,alcohol_unit)

ee <- dd %>%left_join(cc, by = "eid")

ee$p21000 <- ifelse(ee$p21000_i0 %in% c("British", "Irish", "Any other white background"), 1, 0)

ee<-ee%>% select(-p21000_i0)
#缺失值
missing_rate <- colMeans(is.na(ee))
missing_rate

#变量转换
ee$smoking <- as.factor(ee$smoking)
ee$p31 <- as.factor(ee$p31)
ee$p21000 <- as.factor(ee$p21000)

#缺失值插补
library(missRanger)
eid_column <- ee$eid

# 提取需要插补的列（排除eid）
data_to_impute <- ee %>% select(-eid)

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

colnames(final_data) <- c("eid", "triglyceride","creatinine","smoking","alcohol_unit","age","sex","bmi","ethnic")

data<-fread("E:/结果/prs/字典/proteins.csv")

exclude_eids <- unique(data$eid)

final_data1 <- final_data[final_data$eid %in% exclude_eids, ]

write.csv(final_data, "final_Characteristics.csv", row.names = FALSE)
