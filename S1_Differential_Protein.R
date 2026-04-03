

## data cov
data_cov = read.csv("SomalogicV1_cov.csv")


## data pro
pr_all = read.csv("SomalogicV1_qc.csv") 
pr_all = plyr::join(data_cov, pr_all_raw[, -1], type = "inner", by = "sample_id")


pr_all$contributor_code = as.factor(pr_all$contributor_code)

cov_str = " + age_at_visit + sex + contributor_code + PC1 + PC2"


lm_result = matrix(NA, nrow = ncol(pr_all)-ncol(data_cov), ncol = 4)

for (i in c((ncol(data_cov)+1) : ncol(pr_all))) {
  
  data_temp = pr_all[, c(1:ncol(data_cov), i)]
  data_temp = data_temp[!is.na(data_temp[, ncol(data_temp)]), ]
  
  formula_temp = as.formula(paste0(colnames(pr_all)[i], " ~ group", cov_str))
  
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

