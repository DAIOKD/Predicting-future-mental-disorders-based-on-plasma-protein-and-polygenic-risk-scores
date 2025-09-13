library(dplyr)
library(R.utils)
library(data.table)

setwd("E:\\结果\\prs\\字典")

data<-fread("E:/结果/prs/字典/proteins.csv")

aa<-fread("E:/结果/prs/字典/2627first.csv")

exclude_eids <- unique(data$eid)

aa <- aa[aa$eid %in% exclude_eids, ]
baselineandfollow<-fread("E:/结果/prs/字典/baselineandfollow.csv")
baselineandfollow <- baselineandfollow[baselineandfollow$eid %in% exclude_eids, ]

baseline<-baselineandfollow%>% select(eid,p53_i0)

aa <- aa %>%left_join(baseline, by = "eid")


# 定义疾病列名
disease_columns <- c("scz", "sd", "pdd", "atpd", "idd", "scd", "onpd", "unp", "me", "bp", "de", "rdd", "ptsd", "ed")

# 设置截止日期
cutoff_date <- as.Date("2022-12-31")

# 确保基线日期是 Date 类型
aa$p53_i0 <- as.Date(aa$p53_i0)

# 初始化 pheno 和 time 列
for(disease in disease_columns) {
  # 创建 pheno 列（默认 0）
  aa[[paste0(disease, "_pheno")]] <- 0
  
  # 计算默认 time（截止日期 - 基线日期，转换为年）
  aa[[paste0(disease, "_time")]] <- as.numeric(cutoff_date - aa$p53_i0) / 365.25
}

# 计算每个疾病的 pheno 和 time
for(disease in disease_columns) {
  date_col <- paste0("Date_", disease)
  
  if(date_col %in% colnames(aa)) {
    # 确保疾病日期是 Date 类型
    aa[[date_col]] <- as.Date(aa[[date_col]])
    
    # 计算 pheno
    aa[[paste0(disease, "_pheno")]] <- ifelse(
      is.na(aa[[date_col]]), 
      0,  # 无记录
      ifelse(
        aa[[date_col]] > aa$p53_i0, 
        1,  # 疾病发生在基线后
        -1  # 疾病发生在基线前
      )
    )
    
    # 计算 time（转换为年）
    aa[[paste0(disease, "_time")]] <- ifelse(
      is.na(aa[[date_col]]), 
      as.numeric(cutoff_date - aa$p53_i0) / 365.25,  # 无记录：用截止日期计算
      ifelse(
        aa[[date_col]] > aa$p53_i0, 
        as.numeric(aa[[date_col]] - aa$p53_i0) / 365.25,  # 疾病发生在基线后
        -1  # 疾病发生在基线前
      )
    )
  }
}

bb <- aa
for(disease in disease_columns) {
  pheno_col <- paste0(disease, "_pheno")
  if(pheno_col %in% colnames(bb)) {
    bb <- bb %>% filter(!(!!sym(pheno_col) == -1))  # 直接排除 -1
  }
}

# 计算每个疾病 pheno = -1 的计数
pheno_minus1_counts <- sapply(disease_columns, function(disease) {
  pheno_col <- paste0(disease, "_pheno")
  if(pheno_col %in% colnames(aa)) {
    sum(aa[[pheno_col]] == 1, na.rm = TRUE)  # 计算 -1 的数量（忽略 NA）
  } else {
    NA  # 如果该疾病列不存在，返回 NA
  }
})

pheno_minus1_counts
#合并
# 定义要合并的疾病
qscz_diseases <- c("scz", "sd", "pdd", "atpd", "idd", "scd", "onpd", "unp")

# 初始化新列
bb <- bb %>%
  mutate(
    Qscz_pheno = 0,  # 默认值
    Qscz_time = scz_time  # 默认使用 scz_time
  )

# 计算 Qscz_pheno
for (disease in qscz_diseases) {
  pheno_col <- paste0(disease, "_pheno")
  bb <- bb %>%
    mutate(Qscz_pheno = ifelse(
      !!sym(pheno_col) == 1, 1, Qscz_pheno  # 任一疾病为1则覆盖为1
    ))
}

# 计算 Qscz_time（仅当 Qscz_pheno=1 时）
for (disease in qscz_diseases) {
  pheno_col <- paste0(disease, "_pheno")
  time_col <- paste0(disease, "_time")
  bb <- bb %>%
    mutate(Qscz_time = ifelse(
      Qscz_pheno == 1 & !!sym(pheno_col) == 1, 
      !!sym(time_col),  # 使用对应疾病的time
      Qscz_time
    ))
}

# 定义要合并的疾病
qbp_diseases <- c("me", "bp")

# 初始化 Qbp_pheno 和 Qbp_time
bb <- bb %>%
  mutate(
    Qbp_pheno = 0,                  # 默认值
    Qbp_time = pmin(                # 默认取 me_time 和 bp_time 的最小值（可根据需求调整）
      ifelse("me_time" %in% colnames(bb), me_time, Inf),
      ifelse("bp_time" %in% colnames(bb), bp_time, Inf),
      na.rm = TRUE
    )
  )

# 计算 Qbp_pheno（任一疾病为1则Qbp_pheno=1）
for (disease in qbp_diseases) {
  pheno_col <- paste0(disease, "_pheno")
  if (pheno_col %in% colnames(bb)) {
    bb <- bb %>%
      mutate(Qbp_pheno = ifelse(
        !!sym(pheno_col) == 1, 1, Qbp_pheno
      ))
  }
}

# 计算 Qbp_time（如果 Qbp_pheno=1，取对应疾病的time）
for (disease in qbp_diseases) {
  pheno_col <- paste0(disease, "_pheno")
  time_col <- paste0(disease, "_time")
  if (all(c(pheno_col, time_col) %in% colnames(bb))) {
    bb <- bb %>%
      mutate(Qbp_time = ifelse(
        Qbp_pheno == 1 & !!sym(pheno_col) == 1,
        !!sym(time_col),
        Qbp_time
      ))
  }
}



# 定义要合并的疾病
qde_diseases <- c("de", "rdd")

# 初始化 Qde_pheno 和 Qde_time
bb <- bb %>%
  mutate(
    Qde_pheno = 0,                  # 默认值
    Qde_time = pmin(                # 默认取 de_time 和 rdd_time 的最小值
      ifelse("de_time" %in% colnames(bb), de_time, Inf),
      ifelse("rdd_time" %in% colnames(bb), rdd_time, Inf),
      na.rm = TRUE
    )
  )

# 计算 Qde_pheno
for (disease in qde_diseases) {
  pheno_col <- paste0(disease, "_pheno")
  if (pheno_col %in% colnames(bb)) {
    bb <- bb %>%
      mutate(Qde_pheno = ifelse(
        !!sym(pheno_col) == 1, 1, Qde_pheno
      ))
  }
}

# 计算 Qde_time
for (disease in qde_diseases) {
  pheno_col <- paste0(disease, "_pheno")
  time_col <- paste0(disease, "_time")
  if (all(c(pheno_col, time_col) %in% colnames(bb))) {
    bb <- bb %>%
      mutate(Qde_time = ifelse(
        Qde_pheno == 1 & !!sym(pheno_col) == 1,
        !!sym(time_col),
        Qde_time
      ))
  }
}


write.csv(bb, "outcome.csv", row.names = FALSE)
