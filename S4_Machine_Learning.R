
## data cov
data_cov = read.csv("SomalogicV1_cov.csv")


## data pro
pr_all = read.csv("SomalogicV1_qc_AC_ML.csv") 

pr_all = plyr::join(data_cov[, c("person_id", "sample_id", "contributor_code", "group")], 
                    pr_all[, -1], type = "inner", by = "sample_id")

id_train = rep(FALSE, nrow(pr_all)) 

id_temp = interaction(pr_all$contributor_code, pr_all$group)
set.seed(1234567890)
id_temp = caret::createDataPartition(id_temp, p = 0.7, list = FALSE)
id_train[id_temp] = TRUE


data_train = pr_all[id_train, ]
data_test = pr_all[!id_train, ]


data_train_model = data_train_fill[, -c(1:3)]
data_train_model$group = as.factor(data_train_model$group)


## rfe
library(glmnet)
library(pROC)
library(caret)
ctrl = rfeControl(
  functions = rfFuncs,
  method = "cv",
  number = 10,
  saveDetails = TRUE,
  returnResamp = "final",
  verbose = FALSE
)

set.seed(1234567890)
rfe_results = rfe(
  x = data_train_model[, -1],
  y = data_train_model$group,
  sizes = seq(10, 50, 10),
  metric = "Accuracy",
  rfeControl = ctrl,
  trControl = trainControl(
    method = "cv",
    number = 10,
    classProbs = TRUE, 
    summaryFunction = twoClassSummary
  ),
  tuneLength = 10,
  method = "glmnet",
  family = "binomial"
)

## ------------------------------------------

top_num = 20

var_importances = varImp(rfe_results)
var_importances$column_name = rownames(var_importances)
var_importances$rank = c(1:nrow(var_importances))

selected_variables = c("group", var_importances$column_name[1:top_num])

auc_combine = matrix(nrow = 5, ncol = 6)

##------------------------------------------------------------------------------ model 3 


data_train_sel = data_train_model[, selected_variables]
data_test_sel = data_test[, colnames(data_train_sel)]


# weight 
weights = data.frame(table(data_train_sel$group), stringsAsFactors = F)
weights[, 1] = as.numeric(weights[, 1])
weights = max(weights[, 2])/weights[, 2]
weights = data.frame(group = c(0, 1), weights = weights)
weights = plyr::join(data.frame(group = as.numeric(data_train_sel$group)-1), 
                     weights, by = "group", type = "left")
weights$weights = round(weights$weights*10)
data_train_sel_wt = data_train_sel
data_train_sel_wt$weights = weights$weights

formula_temp = as.formula(paste0("group ~ ", paste0(setdiff(colnames(data_train_sel), "group"), collapse = "+")))


### 10 fold

set.seed(12345678)
shuffled_indices = sample(1:nrow(data_train_sel_wt))
n_folds = 10
folds = cut(1:length(shuffled_indices), breaks = n_folds, labels = FALSE)

data_list_pred = list()

for (i in c(1:n_folds)) {
  id_temp = rep(T, length(shuffled_indices))
  id_temp[shuffled_indices[folds==i]] = F
  data_train_temp = data_train_sel_wt[id_temp, ]
  data_vaild_temp = data_train_sel_wt[!id_temp, ]
  
  set.seed(12345678)
  temp_model = glm(formula_temp, data = data_train_temp,
                   family = binomial, weights = weights)
  
  data_list_pred[[i]] = data.frame(id = shuffled_indices[folds==i],
                                   group = data_vaild_temp$group,
                                   prob = predict(temp_model, data_vaild_temp[, -1], type = "response")) 
  
}

data_train_pred = dplyr::bind_rows(data_list_pred)
roc_result = roc(data_train_pred$group, data_train_pred$prob)

print(auc(roc_result))

rm(shuffled_indices, n_folds, folds, data_list_pred, i, id_temp, 
   data_train_temp, data_vaild_temp, temp_model, data_train_pred,
   roc_result)



set.seed(12345678)
final_model = glm(formula_temp, data = data_train_sel_wt,
                  family = binomial, weights = weights)

data_test_pred = data.frame(group = as.factor(data_test_sel$group),
                            prob = predict(final_model, data_test_sel[, -1, drop = F], type = "response")) 

roc_result = roc(data_test_pred$group, data_test_pred$prob)

print(auc(roc_result))



##------------------------------------------------------------------------------ model 1 

data_train_sel = plyr::join(data_train[, c("person_id", "group")], 
                            data_cov[, c("person_id", "age_at_visit", "sex")], 
                            by = "person_id", type = "inner")
data_train_sel$group = as.factor(data_train_sel$group)
data_train_sel = data_train_sel[, -1]


data_test_sel = plyr::join(data_test[, c("person_id", "group")], 
                           data_cov[, c("person_id", "age_at_visit", "sex")], 
                           by = "person_id", type = "inner")
data_test_sel = data_test_sel[, -1]


# weights
weights = data.frame(table(data_train_sel$group), stringsAsFactors = F)
weights[, 1] = as.numeric(weights[, 1])
weights = max(weights[, 2])/weights[, 2]
weights = data.frame(group = c(0, 1), weights = weights)
weights = plyr::join(data.frame(group = as.numeric(data_train_sel$group)-1), 
                     weights, by = "group", type = "left")
weights$weights = round(weights$weights*10)
data_train_sel_wt = data_train_sel
data_train_sel_wt$weights = weights$weights

formula_temp = as.formula(paste0("group ~ ", paste0(setdiff(colnames(data_train_sel), "group"), collapse = "+")))


### 10 fold
set.seed(12345678)
shuffled_indices = sample(1:nrow(data_train_sel_wt))
n_folds = 10
folds = cut(1:length(shuffled_indices), breaks = n_folds, labels = FALSE)

data_list_pred = list()

for (i in c(1:n_folds)) {
  id_temp = rep(T, length(shuffled_indices))
  id_temp[shuffled_indices[folds==i]] = F
  data_train_temp = data_train_sel_wt[id_temp, ]
  data_vaild_temp = data_train_sel_wt[!id_temp, ]
  
  set.seed(12345678)
  temp_model = glm(formula_temp, data = data_train_temp,
                   family = binomial, weights = weights)
  
  data_list_pred[[i]] = data.frame(id = shuffled_indices[folds==i],
                                   group = data_vaild_temp$group,
                                   prob = predict(temp_model, data_vaild_temp[, -1], type = "response"))  
  
}


data_train_pred = dplyr::bind_rows(data_list_pred)

roc_result = roc(data_train_pred$group, data_train_pred$prob)

print(auc(roc_result))



rm(shuffled_indices, n_folds, folds, data_list_pred, i, id_temp, 
   data_train_temp, data_vaild_temp, temp_model, data_train_pred,
   roc_result)




set.seed(12345678)
final_model = glm(formula_temp, data = data_train_sel_wt,
                  family = binomial, weights = weights)

data_test_pred = data.frame(group = as.factor(data_test_sel$group),
                            prob = predict(final_model, data_test_sel[, -1, drop = F], type = "response")) 

roc_result = roc(data_test_pred$group, data_test_pred$prob)
print(auc(roc_result))





##------------------------------------------------------------------------------ model 5 

data_train_sel = plyr::join(data_train[, c("person_id", selected_variables)], 
                            data_cov[, c("person_id", "age_at_visit", "sex")], 
                            by = "person_id", type = "inner")
data_train_sel$group = as.factor(data_train_sel$group)
data_train_sel = data_train_sel[, -1]


data_test_sel = plyr::join(data_test[, c("person_id", selected_variables)], 
                           data_cov[, c("person_id", "age_at_visit", "sex")], 
                           by = "person_id", type = "inner")
data_test_sel = data_test_sel[, -1]



# weights
weights = data.frame(table(data_train_sel$group), stringsAsFactors = F)
weights[, 1] = as.numeric(weights[, 1])
weights = max(weights[, 2])/weights[, 2]
weights = data.frame(group = c(0, 1), weights = weights)
weights = plyr::join(data.frame(group = as.numeric(data_train_sel$group)-1), 
                     weights, by = "group", type = "left")
weights$weights = round(weights$weights*10)
data_train_sel_wt = data_train_sel
data_train_sel_wt$weights = weights$weights

formula_temp = as.formula(paste0("group ~ ", paste0(setdiff(colnames(data_train_sel), "group"), collapse = "+")))


### 10 fold
set.seed(12345678)
shuffled_indices = sample(1:nrow(data_train_sel_wt))
n_folds = 10
folds = cut(1:length(shuffled_indices), breaks = n_folds, labels = FALSE)

data_list_pred = list()

for (i in c(1:n_folds)) {
  id_temp = rep(T, length(shuffled_indices))
  id_temp[shuffled_indices[folds==i]] = F
  data_train_temp = data_train_sel_wt[id_temp, ]
  data_vaild_temp = data_train_sel_wt[!id_temp, ]
  
  set.seed(12345678)
  temp_model = glm(formula_temp, data = data_train_temp,
                   family = binomial, weights = weights)
  
  data_list_pred[[i]] = data.frame(id = shuffled_indices[folds==i],
                                   group = data_vaild_temp$group,
                                   prob = predict(temp_model, data_vaild_temp[, -1], type = "response")) 
  
}


data_train_pred = dplyr::bind_rows(data_list_pred)

roc_result = roc(data_train_pred$group, data_train_pred$prob)

print(auc(roc_result))



rm(shuffled_indices, n_folds, folds, data_list_pred, i, id_temp, 
   data_train_temp, data_vaild_temp, temp_model, data_train_pred,
   roc_result)




set.seed(12345678)
final_model = glm(formula_temp, data = data_train_sel_wt,
                  family = binomial, weights = weights)

data_test_pred = data.frame(group = as.factor(data_test_sel$group),
                            prob = predict(final_model, data_test_sel[, -1, drop = F], type = "response")) 


roc_result = roc(data_test_pred$group, data_test_pred$prob)
print(auc(roc_result))




##------------------------------------------------------------------------------ model 2

data_train_sel = data_train_model[, c("group", "OMGP", "NPTXR")]
data_test_sel = data_test[, colnames(data_train_sel)]


# weight 
weights = data.frame(table(data_train_sel$group), stringsAsFactors = F)
weights[, 1] = as.numeric(weights[, 1])
weights = max(weights[, 2])/weights[, 2]
weights = data.frame(group = c(0, 1), weights = weights)
weights = plyr::join(data.frame(group = as.numeric(data_train_sel$group)-1), 
                     weights, by = "group", type = "left")
weights$weights = round(weights$weights*10)
data_train_sel_wt = data_train_sel
data_train_sel_wt$weights = weights$weights

formula_temp = as.formula(paste0("group ~ ", paste0(setdiff(colnames(data_train_sel), "group"), collapse = "+")))


### 10 fold

set.seed(12345678)
shuffled_indices = sample(1:nrow(data_train_sel_wt))
n_folds = 10
folds = cut(1:length(shuffled_indices), breaks = n_folds, labels = FALSE)

data_list_pred = list()

for (i in c(1:n_folds)) {
  id_temp = rep(T, length(shuffled_indices))
  id_temp[shuffled_indices[folds==i]] = F
  data_train_temp = data_train_sel_wt[id_temp, ]
  data_vaild_temp = data_train_sel_wt[!id_temp, ]
  
  set.seed(12345678)
  temp_model = glm(formula_temp, data = data_train_temp,
                   family = binomial, weights = weights)
  
  data_list_pred[[i]] = data.frame(id = shuffled_indices[folds==i],
                                   group = data_vaild_temp$group,
                                   prob = predict(temp_model, data_vaild_temp[, -1], type = "response"))
  
}


data_train_pred = dplyr::bind_rows(data_list_pred)

roc_result = roc(data_train_pred$group, data_train_pred$prob)

print(auc(roc_result))


rm(shuffled_indices, n_folds, folds, data_list_pred, i, id_temp, 
   data_train_temp, data_vaild_temp, temp_model, data_train_pred,
   roc_result)



set.seed(12345678)
final_model = glm(formula_temp, data = data_train_sel_wt,
                  family = binomial, weights = weights)


data_test_pred = data.frame(group = as.factor(data_test_sel$group),
                            prob = predict(final_model, data_test_sel[, -1, drop = F], type = "response"))  

roc_result = roc(data_test_pred$group, data_test_pred$prob)
print(auc(roc_result))


###



##------------------------------------------------------------------------------ model 4
data_train_sel = plyr::join(data_train[, c("person_id", "group", "OMGP", "NPTXR")], 
                            data_cov[, c("person_id", "age_at_visit", "sex")], 
                            by = "person_id", type = "inner")
data_train_sel$group = as.factor(data_train_sel$group)
data_train_sel = data_train_sel[, -1]

data_test_sel = plyr::join(data_test[, c("person_id", "group", "OMGP", "NPTXR")], 
                           data_cov[, c("person_id", "age_at_visit", "sex")], 
                           by = "person_id", type = "inner")
data_test_sel = data_test_sel[, -1]



# weights
weights = data.frame(table(data_train_sel$group), stringsAsFactors = F)
weights[, 1] = as.numeric(weights[, 1])
weights = max(weights[, 2])/weights[, 2]
weights = data.frame(group = c(0, 1), weights = weights)
weights = plyr::join(data.frame(group = as.numeric(data_train_sel$group)-1), 
                     weights, by = "group", type = "left")
weights$weights = round(weights$weights*10)
data_train_sel_wt = data_train_sel
data_train_sel_wt$weights = weights$weights

formula_temp = as.formula(paste0("group ~ ", paste0(setdiff(colnames(data_train_sel), "group"), collapse = "+")))


### 10 fold

set.seed(12345678)
shuffled_indices = sample(1:nrow(data_train_sel_wt))
n_folds = 10
folds = cut(1:length(shuffled_indices), breaks = n_folds, labels = FALSE)

data_list_pred = list()

for (i in c(1:n_folds)) {
  id_temp = rep(T, length(shuffled_indices))
  id_temp[shuffled_indices[folds==i]] = F
  data_train_temp = data_train_sel_wt[id_temp, ]
  data_vaild_temp = data_train_sel_wt[!id_temp, ]
  
  set.seed(12345678)
  temp_model = glm(formula_temp, data = data_train_temp,
                   family = binomial, weights = weights)
  
  data_list_pred[[i]] = data.frame(id = shuffled_indices[folds==i],
                                   group = data_vaild_temp$group,
                                   prob = predict(temp_model, data_vaild_temp[, -1], type = "response"))  
  
}


data_train_pred = dplyr::bind_rows(data_list_pred)

roc_result = roc(data_train_pred$group, data_train_pred$prob)

print(auc(roc_result))



rm(shuffled_indices, n_folds, folds, data_list_pred, i, id_temp, 
   data_train_temp, data_vaild_temp, temp_model, data_train_pred,
   roc_result)




set.seed(12345678)
final_model = glm(formula_temp, data = data_train_sel_wt,
                  family = binomial, weights = weights)

data_test_pred = data.frame(group = as.factor(data_test_sel$group),
                            prob = predict(final_model, data_test_sel[, -1, drop = F], type = "response")) 


roc_result = roc(data_test_pred$group, data_test_pred$prob)

print(auc(roc_result))

