library(survival)
library(survminer)

data_phen = read.csv("UKB_pro.csv")

data_cov = read.csv("UKB_cov.csv")
data_cov$protein_batch_factor = as.factor(data_cov$protein_batch)


data_survival = read.csv("UKB_group.csv")
colnames(data_survival)[4] = "time"
data_survival = na.omit(data_survival)
data_survival = data_survival[data_survival$time > 0, ]

data_full = plyr::join(data_cov, data_survival, by = "eid", type = "inner")
data_full = plyr::join(data_full, data_phen, by = "eid", type = "inner")


cov_str = "age_ins0 + sex + protein_batch_factor + PC1 + PC2"
baseline_mat = matrix(nrow = ncol(data_phen)-1, ncol = 5)

for (i in c( (ncol(data_cov)+ncol(data_survival)) : ncol(data_full) ) ) {
  
  data_temp = data_full[, c(1:(ncol(data_cov)+ncol(data_survival)-1), i)]
  data_temp = data_temp[!is.na(data_temp[, ncol(data_temp)]), ]

  ## fit model
  formula_temp = paste0("Surv(time, status)", " ~ ", colnames(data_full)[i], " + ", cov_str)
  formula_temp = as.formula(formula_temp)
  
  cox_fit = coxph(formula_temp, data = data_temp)
  cox_fit = summary(cox_fit)
  cox_fit = cox_fit$coefficients
  
  baseline_mat[i - (ncol(data_cov)+ncol(data_survival)) + 1, ] = c(i, 
                        cox_fit[colnames(data_full)[i], "coef"], 
                        cox_fit[colnames(data_full)[i], "exp(coef)"], 
                        cox_fit[colnames(data_full)[i], "z"], 
                        cox_fit[colnames(data_full)[i], "Pr(>|z|)"])

}


baseline_df = data.frame(baseline_mat)

colnames(baseline_df) = c("col", "coef", "HR", "z", "p")

baseline_df$column_name = colnames(data_phen)[-1]
