

## data cov
data_cov = read.csv("UKB_cov.csv")

data_group = read.csv("UKB_group.csv")
colnames(data_group)[4] = "date_baseline"
data_group$group = data_group$status
data_group = data_group[!is.na(data_group$group), ]

data_cov = plyr::join(data_group, data_cov, by = "eid", type = "inner")

data_cov = data_cov[data_cov$group==1, ]


data_phen = read.csv("UKB_GM_Vol.csv")
# data_phen = read.csv("UKB_WM_FA.csv")

data_full = plyr::join(data_cov, data_phen, by = "eid", type = "inner")


## data ProRS
pr_all = read.csv("UKB_ProRS.csv") 

data_full = plyr::join(data_full, pr_all, type = "inner", by = "eid")


pro_col = ncol(data_full) # one col for ProRS
cov_str = c("age_ins0", "sex", "PC1", "PC2", "site1", "site2", "site3", "eTIV", "timediff") 
lm_result_list = list()

for (i in c(1:length(pro_col))) {

  lm_result = matrix(NA, nrow = ncol(data_phen)-1, ncol = 4)
  
  for (j in c((ncol(data_cov)+1) : (ncol(data_cov)+ncol(data_phen)-1)) ) {
    
    data_sub = cbind(data_full[, c(cog_col[i], j)], data_full[, c("protein_batch", cov_str)])

    data_sub = na.omit(data_sub)
    
    if ( length(unique(data_sub$protein_batch)) > 1 ) {
      data_cov_temp = data_sub[, c("protein_batch", cov_str)]
      data_cov_temp$protein_batch = factor(data_cov_temp$protein_batch)
      data_cov_temp = cbind(data_cov_temp, model.matrix( ~ 0 + protein_batch, data = data_cov_temp))
      data_cov_temp = data_cov_temp[, -c(1, ncol(data_cov_temp))]
    }else{
      data_cov_temp = data_sub[, cov_str]
    }

    data_temp = cbind(data_sub[, c(1,2)], data_cov_temp)
    data_temp = na.omit(data_temp)
    rownames(data_temp) = NULL

    if (nrow(data_temp) > 20) {
      pcor_temp = ppcor::pcor.test(data_temp[, 1], data_temp[, 2], data_temp[, -c(1,2)])

      lm_result[j-ncol(data_cov), ] = c(j, 
                                        pcor_temp$estimate, 
                                        pcor_temp$statistic,
                                        pcor_temp$p.value)
    }
    

  }
  
  lm_result = as.data.frame(lm_result)
  colnames(lm_result) = c("col", "r", "stat", "p") 
  
  lm_result$column_name = colnames(data_full)[c((ncol(data_cov)+1) : (ncol(data_cov)+ncol(data_phen)-1))]


}





