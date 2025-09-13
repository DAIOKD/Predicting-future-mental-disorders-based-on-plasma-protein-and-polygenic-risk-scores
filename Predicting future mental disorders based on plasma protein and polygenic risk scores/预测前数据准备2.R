library(dplyr)
library(data.table)

#######分析前数据预处理scz
setwd("E:\\结果\\prs\\字典")
data<-fread("E:/结果/prs/字典/jie/newQde.csv")

aa<-fread("E:/结果/prs/字典/jie/outcome.csv")

bb<-data%>% select(-Qde_pheno,-Qde_time,-PRS_standardized)

cc<-aa%>% select(eid,Qscz_pheno,Qscz_time)


bb <- bb %>%left_join(cc,by = "eid")

prs<-fread("E:/结果/prs/芬兰数据库/SCZ/finSCZ_sta.txt")

PRS_standardized <-prs%>% select(FID,PRS_standardized)

#协变量
Characteristics<-fread("E:/结果/prs/字典/jie/final_Characteristics.csv")
Characteristics <- Characteristics %>%
  mutate(
    # 将smoking转换为因子变量
    smoking = factor(smoking),
    # 将ethnic转换为因子变量
    ethnic = factor(ethnic),
    # 将sex转换为因子变量
    sex = factor(sex)
  )
Characteristics <- Characteristics %>%left_join(PRS_standardized,by = c("eid" = "FID"))

exclude_eids <- unique(bb$eid)

Characteristics <- Characteristics[Characteristics$eid %in% exclude_eids, ]

eid_column <- Characteristics$eid

library(missRanger)
# 提取需要插补的列（排除eid）
data_to_impute <- Characteristics%>% select(-eid)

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

prs1<-final_data %>% select(eid, PRS_standardized)

bb <- bb %>%left_join(prs1,by =  "eid")

write.csv(bb, "newQscz.csv", row.names = FALSE)


#######分析前数据预处理ptsd
setwd("E:\\结果\\prs\\字典")
data<-fread("E:/结果/prs/字典/jie/newQde.csv")

aa<-fread("E:/结果/prs/字典/jie/outcome.csv")

bb<-data%>% select(-Qde_pheno,-Qde_time,-PRS_standardized)

cc<-aa%>% select(eid,ptsd_pheno,ptsd_time)


bb <- bb %>%left_join(cc,by = "eid")

prs<-fread("E:/结果/prs/芬兰数据库/PTSD/finPTSD_sta.txt")

PRS_standardized <-prs%>% select(FID,PRS_standardized)

#协变量
Characteristics<-fread("E:/结果/prs/字典/jie/final_Characteristics.csv")
Characteristics <- Characteristics %>%
  mutate(
    # 将smoking转换为因子变量
    smoking = factor(smoking),
    # 将ethnic转换为因子变量
    ethnic = factor(ethnic),
    # 将sex转换为因子变量
    sex = factor(sex)
  )
Characteristics <- Characteristics %>%left_join(PRS_standardized,by = c("eid" = "FID"))

exclude_eids <- unique(bb$eid)

Characteristics <- Characteristics[Characteristics$eid %in% exclude_eids, ]

eid_column <- Characteristics$eid

library(missRanger)
# 提取需要插补的列（排除eid）
data_to_impute <- Characteristics%>% select(-eid)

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

prs1<-final_data %>% select(eid, PRS_standardized)

bb <- bb %>%left_join(prs1,by =  "eid")

write.csv(bb, "newptsd.csv", row.names = FALSE)

count <- sum(data$ptsd_pheno == 1, na.rm = TRUE)


#######分析前数据预处理bp
setwd("E:\\结果\\prs\\字典\\jie")
data<-fread("E:/结果/prs/字典/jie/newQde.csv")

aa<-fread("E:/结果/prs/字典/jie/outcome.csv")

bb<-data%>% select(-Qde_pheno,-Qde_time,-PRS_standardized)

cc<-aa%>% select(eid,Qbp_pheno,Qbp_time)


bb <- bb %>%left_join(cc,by = "eid")

prs<-fread("E:/结果/prs/BP/BP_sta.txt")

PRS_standardized <-prs%>% select(FID,PRS_standardized)

#协变量
Characteristics<-fread("E:/结果/prs/字典/jie/final_Characteristics.csv")
Characteristics <- Characteristics %>%
  mutate(
    # 将smoking转换为因子变量
    smoking = factor(smoking),
    # 将ethnic转换为因子变量
    ethnic = factor(ethnic),
    # 将sex转换为因子变量
    sex = factor(sex)
  )
Characteristics <- Characteristics %>%left_join(PRS_standardized,by = c("eid" = "FID"))

exclude_eids <- unique(bb$eid)

Characteristics <- Characteristics[Characteristics$eid %in% exclude_eids, ]

eid_column <- Characteristics$eid

library(missRanger)
# 提取需要插补的列（排除eid）
data_to_impute <- Characteristics%>% select(-eid)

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

prs1<-final_data %>% select(eid, PRS_standardized)

bb <- bb %>%left_join(prs1,by =  "eid")

write.csv(bb, "newQbp.csv", row.names = FALSE)

count <- sum(bb$Qbp_pheno == 1, na.rm = TRUE)
