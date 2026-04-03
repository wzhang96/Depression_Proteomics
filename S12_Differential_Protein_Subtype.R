
## data cov
data_cov = read.csv("SomalogicV1_cov.csv")
data_subtype = read.csv("NMF_subtype.csv")
data_cov = plyr::join(data_cov, data_subtype, by = "person_id", type = "inner")


## data pro
pr_all = read.csv("SomalogicV1_qc.csv") 
pr_all = plyr::join(data_cov, pr_all_raw[, -1], by = "sample_id", type = "inner")




col_sel = c((ncol(data_cov)+1) : ncol(pr_all))
cov_str = " + age_at_visit + sex + contributor_code + PC1 + PC2"


lm_result = matrix(NA, nrow = length(col_sel), ncol = 9)

for (i in c(1:length(col_sel))) {

  data_sub = pr_all[, c(1:ncol(data_cov), col_sel[i])]
  data_sub = data_sub[!is.na(data_sub[, ncol(data_sub)]), ]
  rownames(data_sub) = NULL
  
  for (j in c(1:3)) {
    
    data_temp = data_sub[data_sub$subtype %in% c(0, j), ]
    
    formula_temp = as.formula(paste0(colnames(pr_all)[col_sel[i]], " ~ subtypes", as.character(j), cov_str))
    
    lm_fit = lm(formula_temp, data = data_temp)
    lm_fit = summary(lm_fit)
    lm_fit = lm_fit$coefficients
    
    
    if (sum(rownames(lm_fit) == paste0("subtypes", as.character(j))) == 1) {
      lm_result[i, j] = lm_fit[paste0("subtypes", as.character(j)), "Estimate"]
      lm_result[i, j + parm$nsubtype] = lm_fit[paste0("subtypes", as.character(j)), "t value"]
      lm_result[i, j + parm$nsubtype*2] = lm_fit[paste0("subtypes", as.character(j)), "Pr(>|t|)"]
      
    }
 
  }
 
}



baseline_df = cbind(col = col_sel, 
                    column_name = colnames(pr_all)[col_sel], 
                    as.data.frame(lm_result))

colnames(baseline_df) = c("col", "column_name", 
                          paste0("coef_s", c(1:3)), 
                          paste0("t_s", c(1:3)), 
                          paste0("p_s", c(1:3)))








