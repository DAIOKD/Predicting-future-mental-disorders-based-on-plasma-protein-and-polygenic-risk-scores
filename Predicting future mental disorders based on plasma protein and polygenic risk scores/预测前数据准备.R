library(dplyr)
library(data.table)

setwd("E:\\结果\\prs\\字典\\jie")
#蛋白插补数据
aa<-fread("E:/结果/prs/字典/jie/final_Imputed_Data.csv")

#协变量
bb<-fread("E:/结果/prs/字典/jie/final_Characteristics.csv")
#疾病
cc<-fread("E:/结果/prs/字典/jie/outcome.csv")

bb <- bb %>%
  mutate(
    # 将smoking转换为因子变量
    smoking = factor(smoking),
    # 将ethnic转换为因子变量
    ethnic = factor(ethnic),
    # 将sex转换为因子变量
    sex = factor(sex)
  )
#选择抑郁
dd<-cc%>% select(eid,p53_i0,Qde_pheno,Qde_time)

data <- aa %>%
  inner_join(bb, by = "eid") %>%
  inner_join(dd, by = "eid")

write.csv(data, "Qde.csv", row.names = FALSE)


de<-fread("E:/结果/prs/字典/jie/Qde.csv")

baselineandfollow<-fread("E:/结果/prs/字典/baselineandfollow.csv")
#####随访丢失
eid_with_p190 <- baselineandfollow %>%
  filter(!is.na(p190) & p190 != "") %>%
  pull(eid)  # 只提取 eid 列


#在 bp_new2 中删除这些 eid
de_filtered <- de %>%filter(!eid %in% eid_with_p190)

de_prs<-fread("E:/结果/prs/MDD/res.best")

de_prs$PRS_standardized <- scale(de_prs$PRS)

prs<-de_prs %>% select(FID, PRS_standardized)

definal_merged1 <- de_filtered %>%left_join(prs,by = c("eid" = "FID"))
#需要填补
ndbb <- bb %>%left_join(prs,by = c("eid" = "FID"))

eid_column <- ndbb$eid

library(missRanger)
# 提取需要插补的列（排除eid）
data_to_impute <- ndbb%>% select(-eid)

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

definal_merged1 <- de_filtered %>%left_join(prs1,by =  "eid")

write.csv(definal_merged1, "newQde.csv", row.names = FALSE)
