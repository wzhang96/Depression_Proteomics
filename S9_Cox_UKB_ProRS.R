
library(survival)
library(survminer)

parm = list()
parm$nsubtype = 3
parm$npair = choose(parm$nsubtype, 2)

## ProRS
data_phen = read.csv("UKB_ProRS.csv")

data_phen$group = 1
data_phen$group[data_phen$score >= quantile(data_phen$score, 2/3)] = 3
data_phen$group[data_phen$score >= quantile(data_phen$score, 1/3) & 
                  data_phen$score < quantile(data_phen$score, 2/3)] = 2

data_phen = data_phen[, c(1,3)]

data_phen$group = factor(data_phen$group, 
                         levels = as.character(c(1 : parm$nsubtype)), 
                         labels = as.character(c(1 : parm$nsubtype)))
data_phen = cbind(data_phen, model.matrix( ~ 0 + group, data = data_phen))


## cov
data_cov = read.csv("UKB_cov.csv")
data_cov$protein_batch_factor = as.factor(data_cov$protein_batch)


data_survival = read.csv("UKB_group.csv")
colnames(data_survival)[4] = "time"
data_survival = na.omit(data_survival)
data_survival = data_survival[data_survival$time > 0, ]

data_full = plyr::join(data_cov, data_survival, by = "eid", type = "inner")
data_full = plyr::join(data_full, data_phen, by = "eid", type = "inner")



## cox
baseline_mat = matrix(nrow = parm$npair, ncol = 3)
compare_pair = t(combn(1:parm$nsubtype, 2))
compare_pair = cbind(compare_pair, 
                     c(1:parm$npair))

cov_str = "age_ins0 + sex + protein_batch_factor + PC1 + PC2"



for (i in c(1)) {
  
  data_temp = data_full

  ## compare pair
  count = 1
  for (j in c(1:(parm$nsubtype-1))) {
    
    subtype_compare = setdiff(c(1:parm$nsubtype), j)
    
    formula_temp = paste0("group", as.character(subtype_compare[1]))
    for (k in c(2:length(subtype_compare))) {
      formula_temp = paste0(formula_temp, " + group", as.character(subtype_compare[k]))
    }
    formula_temp = paste0("Surv(time, status)", " ~ ", formula_temp, " + ", cov_str)
    formula_temp = as.formula(formula_temp)
    
    cox_fit = coxph(formula_temp, data = data_temp)
    cox_fit = summary(cox_fit)
    cox_fit = cox_fit$coefficients
    
    compare_pair_temp = compare_pair[compare_pair[, 1] == j, , drop = FALSE]

    for (k in c(1:nrow(compare_pair_temp))) {
      rowname_temp = rownames(cox_fit)[grepl(paste0("group", as.character(compare_pair_temp[k, 2])), rownames(cox_fit))]
      baseline_mat[count, ] = cox_fit[rowname_temp, c("exp(coef)", "z", "Pr(>|z|)")]
      count = count + 1
    }
    
  }
  
}


baseline_df = data.frame(cbind(paste0("group", compare_pair[, 2], "_vs_", "group", compare_pair[, 1]), baseline_mat))

colnames(baseline_df) = c("Name", "HR", "z", "p")

