
## data cov
data_cov = read.csv("SomalogicV1_cov.csv")

## data cog
data_cog = read.csv("cog.csv")

data_full = plyr::join(data_cov, data_cog, by = "person_id", type = "inner")


## data pro
pr_all = read.csv("SomalogicV1_qc_sig.csv") 

data_full = plyr::join(data_full, pr_all[, -1], type = "inner", by = "sample_id")


cog_col = c( (ncol(data_cov)+1) : (ncol(data_cov)+ncol(data_cog)-1))
cog_name = colnames(data_full)[cog_col]


cov_str = c("age_at_visit", "sex", "PC1", "PC2")

lm_result_list = list()


for (i in c(1:length(cog_col))) {

  data_sub = data_full[!is.na(data_full[, cog_col[i]]), ]

  if ( length(unique(data_sub$contributor_code)) > 1) {
    data_cov_temp = data_sub[, c("contributor_code", cov_str)]
    data_cov_temp$contributor_code = factor(data_cov_temp$contributor_code)
    data_cov_temp = cbind(data_cov_temp, model.matrix( ~ 0 + contributor_code, data = data_cov_temp))
    data_cov_temp = data_cov_temp[, -c(1, ncol(data_cov_temp))]
  }else{
    data_cov_temp = data_sub[, cov_str]
  }
  
  lm_result = matrix(NA, nrow = ncol(data_full)-ncol(data_cov)-ncol(data_cog)+1, ncol = 4)

  for (j in c( (ncol(data_cov)+ncol(data_cog)) : ncol(data_full) )) {
    
    data_temp = cbind(data_sub[, cog_col[i]], data_sub[, j], data_cov_temp)
    data_temp = na.omit(data_temp)
    rownames(data_temp) = NULL
    
    if (nrow(data_temp) > 20) {
      pcor_temp = ppcor::pcor.test(data_temp[, 1], data_temp[, 2], data_temp[, -c(1,2)])
      
      lm_result[j-ncol(data_cov)-ncol(data_cog)+1, ] = c(j, 
                                                         pcor_temp$estimate, 
                                                         pcor_temp$statistic,
                                                         pcor_temp$p.value)
    }
  }
  
  lm_result = as.data.frame(lm_result)
  colnames(lm_result) = c("col", "r", "stat", "p") 
  
  lm_result$column_name = colnames(data_full)[c( (ncol(data_cov)+ncol(data_cog)) : ncol(data_full) )]
  
  lm_result_list[[i]] = lm_result
}



