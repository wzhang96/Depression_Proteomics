
data_cov = read.csv("SomalogicV1_cov.csv")

pr_all = read.csv("SomalogicV1_qc_sig.csv") 
pr_all = plyr::join(data_cov, pr_all, type = "inner", by = "sample_id")
pr_all = pr_all[pr_all$group == 1, ]


pr_reg = pr_all
cov_str = "age_at_visit + sex + contributor_code + PC1 + PC2"

for (i in c((ncol(data_cov)+1):ncol(pr_all))) {
  formula_temp = as.formula(paste0(colnames(pr_all)[i], " ~ ", cov_str))
  lm_fit = lm(formula_temp, data = pr_all)
  pr_reg[, i] = lm_fit$coefficients["(Intercept)"] + lm_fit$residuals
}


pr_reg = pr_reg[, c(1, (ncol(data_cov)+1):ncol(pr_reg))]

nmf_data = pr_reg[, c(2:ncol(pr_reg))]

min_temp = min(nmf_data)
max_temp = max(nmf_data)
nmf_data = (nmf_data - min_temp) / (max_temp - min_temp)


set.seed(12345678)
nmf_result = NMF::nmf(t(nmf_data), c(2:10), nrun = 100, "nsNMF")


