
rm(list = ls())


## data cov
data_cov = read.csv("UKB_cov.csv")
data_cov$protein_batch_factor = as.factor(data_cov$protein_batch)

data_group = read.csv("UKB_group.csv")
colnames(data_group)[4] = "date_baseline"
data_group$group = NA
data_group$group[data_group$status == 0 & data_group$date_baseline >= 0] = 0
data_group$group[data_group$status == 1 & data_group$date_baseline < 0] = 1

data_group = data_group[!is.na(data_group$group), ]

data_cov = plyr::join(data_group, data_cov, by = "eid", type = "inner")


pr_all = read.csv("UKB_pro.csv") 

pr_all = plyr::join(data_cov, pr_all, type = "inner", by = "eid")


##
cov_str = "age_ins0 + sex + protein_batch_factor + PC1 + PC2"

lm_result = matrix(NA, nrow = ncol(pr_all)-ncol(data_cov), ncol = 4)

for (i in c( (ncol(data_cov)+1) : ncol(pr_all)) ) {
  

  data_temp = pr_all[, c(1:ncol(data_cov), i)]
  data_temp = data_temp[!is.na(data_temp[, ncol(data_temp)]), ]
  
  formula_temp = as.formula(paste0(colnames(pr_all)[i], " ~ group + ", cov_str))
  
  lm_fit = lm(formula_temp, data = data_temp)
  lm_fit = summary(lm_fit)
  lm_fit = lm_fit$coefficients
  

  if (sum(rownames(lm_fit) == "group") == 1) {
    lm_result[i-ncol(data_cov), ] = c(i, 
                                      lm_fit["group", "Estimate"], 
                                      lm_fit["group", "t value"], 
                                      lm_fit["group", "Pr(>|t|)"])
  }
  
}



lm_result = as.data.frame(lm_result)
colnames(lm_result) = c("col", "coef", "stat", "p")

