# R code for Pro-GWDR
# Plasma proteomic atlas of incident glucose well-controlled diabetic retinopathy
# Selected R code. Replace the XXX file names with your own data.

#——————————————————————————————————————————————————————————————————————————————####
# 0. 广州数据整理 ----------------------------------------------------------------
library(haven)
library(readxl)
library(dplyr)
library(tidyr)
library(openxlsx)
library(survival)
library(progress)
library(ggplot2)

# 0.1 基线资料、随访资料及蛋白组数据 ####
# 基线资料已完成一般纳排。id 为研究编号，prev_dr 为基线 DR，split 为预先确定的分组。
# 随访长表中 year 为访视年份，fu_year 为距基线的实际年数，dr 为当次 DR 状态（0/1）。
data_base <- read_dta("XXX_GDES.dta")
data_visit <- read_dta("XXX_followup.dta")
data_pro <- read_dta("XXX_Olink.dta")
panel <- read_excel("XXX_panel.xlsx")

# 注释表中保留通过质控的蛋白
panel <- panel %>%
  mutate(pro = gsub("-", "_", tolower(pro))) %>%
  select(pro, uniprot, name, panel)

names(data_pro) <- gsub("-", "_", tolower(names(data_pro)))
proteins <- panel$pro
stopifnot(!anyNA(data_base$id), !anyNA(data_pro$id), !anyNA(data_visit$id),
          !anyDuplicated(panel$pro), all(proteins %in% names(data_pro)),
          !anyDuplicated(data_base$id), !anyDuplicated(data_pro$id),
          !anyDuplicated(data_visit[c("id", "year")]))

# 0.2 血糖控制良好人群及新发 DR ####
# 血糖控制根据五次随访判定，基线 HbA1c 作为协变量。
# hypo 为自报低血糖，glucose_min 为该次访视记录的最低血糖（mmol/L）。
data_fu <- data_visit %>%
  filter(year %in% c(1, 2, 3, 4, 6)) %>%
  arrange(id, year) %>%
  group_by(id) %>%
  filter(n() == 5, all(hba1c < 7 & hypo == 0 & glucose_min >= 3.9),
         all(dr %in% 0:1), all(is.finite(fu_year))) %>%
  ungroup()

data_outcome <- data_fu %>%
  group_by(id) %>%
  summarise(time = if (any(dr == 1)) min(fu_year[dr == 1]) else max(fu_year),
            dr = as.integer(any(dr == 1)), .groups = "drop")

data_GDES <- data_base %>%
  filter(prev_dr == 0) %>%
  inner_join(data_outcome, by = "id") %>%
  inner_join(select(data_pro, id, all_of(proteins)), by = "id") %>%
  mutate(sex = factor(sex), smoking = factor(smoking))

variables <- c("age", "sex", "smoking", "sbp", "hba1c", "dmdura_year")
stopifnot(!anyNA(data_GDES[c("id", "time", "dr", variables, proteins)]),
          all(data_GDES$time > 0), setequal(data_GDES$split, c("train", "test")))
with(data_GDES, table(split, dr))

# 0.3 基线特征及各次 HbA1c ####
baseline_result <- data.frame()
for (var in c("age", "sbp", "hba1c", "dmdura_year")) {
  x <- data_GDES[[var]][data_GDES$dr == 1]
  y <- data_GDES[[var]][data_GDES$dr == 0]
  baseline_result <- rbind(baseline_result, data.frame(
    variable = var, mean_GWDR = mean(x), sd_GWDR = sd(x),
    mean_GWNDR = mean(y), sd_GWNDR = sd(y), pvalue = t.test(x, y)$p.value
  ))
}
hba1c_result <- bind_rows(
  data_GDES %>% select(id, dr, hba1c) %>% mutate(year = 0),
  data_fu %>% select(id, year, hba1c) %>% inner_join(select(data_GDES, id, dr), by = "id")
) %>%
  group_by(year, dr) %>%
  summarise(N = n(), mean_HbA1c = mean(hba1c), sd_HbA1c = sd(hba1c), .groups = "drop")
write.xlsx(list(baseline = baseline_result, HbA1c = hba1c_result), "GDES_baseline.xlsx")

# 0.4 训练集和测试集 ####
# data_GDES 保留原始 log2 NPX，供后续计算 fold change。
data_train <- as.data.frame(filter(data_GDES, split == "train"))
data_test  <- as.data.frame(filter(data_GDES, split == "test"))

pro_mean <- colMeans(data_train[, proteins, drop = FALSE])
pro_sd <- sapply(data_train[, proteins, drop = FALSE], sd)
stopifnot(all(pro_sd > 0))
for (var_pro in proteins) {
  data_train[[var_pro]] <- (data_train[[var_pro]] - pro_mean[var_pro]) / pro_sd[var_pro]
  data_test[[var_pro]]  <- (data_test[[var_pro]] - pro_mean[var_pro]) / pro_sd[var_pro]
}

# 其余临床变量如有缺失，按训练集的中位数或众数填补
for (var in c("bmi", "egfr", "mau", "tc", "hdl", "ldl", "creatinine", "insulin")) {
  if (!var %in% names(data_train)) next
  value <- median(data_train[[var]], na.rm = TRUE)
  if (var == "insulin") value <- as.numeric(names(which.max(table(data_train[[var]]))))
  data_train[[var]][is.na(data_train[[var]])] <- value
  data_test[[var]][is.na(data_test[[var]])] <- value
}

#——————————————————————————————————————————————————————————————————————————————####
# 1. Cox回归（GW-DR — 蛋白质）-----------------------------------------------------
# 1.1 年龄、性别、吸烟、SBP、HbA1c、糖尿病病程 ####
data_list <- list(train = data_train, test = data_test)
cox_result_list <- list()
pb <- progress_bar$new(
  format = "  Progress [:bar] :percent Elapsed: :elapsed ETA: :eta",
  total = length(data_list) * length(proteins), clear = FALSE, width = 60
)

for (group in names(data_list)) {
  data_gwdr <- data_list[[group]]
  cox_result <- data.frame()

  # 循环拟合每个蛋白的 Cox 模型
  for (var_pro in proteins) {
    data_gwdr$protein_sd <- data_gwdr[[var_pro]]
    cox_model <- coxph(Surv(time, dr) ~ protein_sd + age + sex + smoking +
                         sbp + hba1c + dmdura_year, data = data_gwdr)
    result <- summary(cox_model)
    co <- result$coefficients["protein_sd", ]
    CI <- result$conf.int["protein_sd", ]

    # Schoenfeld 残差检验
    if (length(unique(data_gwdr$time[data_gwdr$dr == 1])) > 1) {
      ph <- cox.zph(cox_model)$table[, "p"]
    } else {
      ph <- c(protein_sd = NA_real_, GLOBAL = NA_real_)
    }
    cox_result <- rbind(cox_result, data.frame(
      pro = var_pro, coef = unname(co["coef"]), std = unname(co["se(coef)"]),
      HR = unname(CI["exp(coef)"]), HR_low = unname(CI["lower .95"]),
      HR_up = unname(CI["upper .95"]), pvalue = unname(co["Pr(>|z|)"]),
      PH_pro = unname(ph["protein_sd"]), PH_global = unname(ph["GLOBAL"])
    ))
    pb$tick()
  }

  # 蛋白注释及多重校正
  cox_result <- left_join(cox_result, panel, by = "pro") %>% arrange(pvalue)
  if (group == "train") {
    cox_result$BH <- p.adjust(cox_result$pvalue, "BH")
    cox_result$BH_sig <- ifelse(cox_result$BH < 0.05, "significant", "-")
  } else {
    cox_result$pvalue_sig <- ifelse(cox_result$pvalue < 0.05, "significant", "-")
  }
  cox_result_list[[group]] <- cox_result
}

# 1.2 根据训练集结果提取显著蛋白 ####
sigpro <- cox_result_list$train %>% filter(BH < 0.05)
siglist <- sigpro$pro
cox_result_list$train_select <- sigpro
cox_result_list$test_select <- cox_result_list$test %>% filter(pro %in% siglist)

# 写入到 Excel
wb <- createWorkbook()
for (var in names(cox_result_list)) {
  addWorksheet(wb, var)
  writeData(wb, var, cox_result_list[[var]])
}
saveWorkbook(wb, "GWDR_Cox.xlsx", overwrite = TRUE)
write.xlsx(sigpro, "GWDR_proteins.xlsx", overwrite = TRUE)

#——————————————————————————————————————————————————————————————————————————————####
# 2. GW-DR 与 GW-NDR 组间蛋白丰度比较 ---------------------------------------------
# 2.1 log2 fold change、Welch 置信区间及 Mann-Whitney U 检验 ####
fc_result <- data.frame()
for (var_pro in proteins) {
  x <- data_GDES[[var_pro]][data_GDES$dr == 1]
  y <- data_GDES[[var_pro]][data_GDES$dr == 0]
  CI <- t.test(x, y, var.equal = FALSE)$conf.int
  pvalue <- wilcox.test(x, y, alternative = "two.sided", exact = FALSE)$p.value
  fc_result <- rbind(fc_result, data.frame(
    pro = var_pro, GWDR = mean(x), GWNDR = mean(y), log2FC = mean(x) - mean(y),
    low_limit = CI[1], up_limit = CI[2], pvalue = pvalue
  ))
}
fc_result <- fc_result %>%
  mutate(BH = p.adjust(pvalue, "BH"), BH_sig = ifelse(BH < 0.05, "significant", "-")) %>%
  left_join(panel, by = "pro") %>%
  arrange(pvalue)

fc_select <- filter(fc_result, pro %in% siglist)
write.xlsx(list(all = fc_result, select = fc_select), "GWDR_fold_change.xlsx", overwrite = TRUE)

# 2.2 火山图 ####
p <- ggplot(fc_result, aes(x = log2FC, y = -log10(pvalue))) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_point(aes(color = BH_sig), size = 2) +
  scale_color_manual(values = c("-" = "#245A91", "significant" = "#C72539")) +
  labs(x = expression(log[2]~"fold change"), y = expression(-log[10]~italic(P))) +
  theme_classic() + theme(legend.position = "none")
ggsave("GWDR_fold_change.pdf", p, width = 5, height = 4)


#——————————————————————————————————————————————————————————————————————————————####
# 3. 敏感性分析 -------------------------------------------------------------------
# 3.1 时间更新的 HbA1c 均值和变异系数 ####
# 每个区间仅用截至区间起点的记录。仅有基线一次测量时，本例将变异系数置为 0。
data_interval <- data_fu %>%
  select(id, fu_year, visit_hba1c = hba1c) %>%
  inner_join(data_train, by = "id") %>%
  filter(fu_year <= time) %>%
  arrange(id, fu_year) %>%
  group_by(id) %>%
  mutate(tstart = lag(fu_year, default = 0), tstop = fu_year,
         event = as.integer(dr == 1 & tstop == time),
         last_hba1c = lag(visit_hba1c, default = first(hba1c)),
         n_visit = row_number(),
         mean_hba1c = cummean(last_hba1c),
         sum_sq = cumsum(last_hba1c^2) - n_visit * mean_hba1c^2,
         cv_hba1c = 100 * sqrt(pmax(sum_sq, 0) / pmax(n_visit - 1, 1)) / mean_hba1c) %>%
  ungroup()
stopifnot(all(data_interval$tstop > data_interval$tstart),
          sum(data_interval$event) == sum(data_train$dr))

# 3.2 逐项增加临床协变量及药物使用情况 ####
# 以 BMI、eGFR、尿微量白蛋白、胰岛素使用为例
covariate <- "age + sex + smoking + sbp + dmdura_year"
models <- list(
  mean_HbA1c = paste(covariate, "+ mean_hba1c"),
  CV_HbA1c = paste(covariate, "+ hba1c + cv_hba1c"),
  BMI = paste(covariate, "+ hba1c + bmi"),
  eGFR = paste(covariate, "+ hba1c + egfr"),
  MAU = paste(covariate, "+ hba1c + mau"),
  Insulin = paste(covariate, "+ hba1c + as.factor(insulin)")
)

sensitivity_list <- list()
for (model_name in names(models)) {
  if (model_name %in% c("mean_HbA1c", "CV_HbA1c")) {
    data_gwdr <- data_interval
    outcome <- "Surv(tstart, tstop, event)"
  } else {
    data_gwdr <- data_train
    outcome <- "Surv(time, dr)"
  }

  formula <- as.formula(paste(outcome, "~ protein_sd +", models[[model_name]]))
  cox_result <- data.frame()
  for (var_pro in proteins) {
    data_gwdr$protein_sd <- data_gwdr[[var_pro]]
    cox_model <- coxph(formula, data = data_gwdr, na.action = na.fail)
    result <- summary(cox_model)
    CI <- result$conf.int["protein_sd", ]
    cox_result <- rbind(cox_result, data.frame(
      pro = var_pro, HR = CI["exp(coef)"], HR_low = CI["lower .95"],
      HR_up = CI["upper .95"], pvalue = result$coefficients["protein_sd", "Pr(>|z|)"],
      row.names = NULL
    ))
  }
  cox_result$BH <- p.adjust(cox_result$pvalue, "BH")
  sensitivity_list[[model_name]] <- filter(cox_result, pro %in% siglist)
}
write.xlsx(sensitivity_list, "GWDR_sensitivity.xlsx", overwrite = TRUE)


#———————————————————————————————————————————————————————————————————————————————####
# 4. 预测分析 ---------------------------------------------------------------------

library(xgboost)
library(ranger)
library(caret)
library(pROC)
library(openxlsx)
library(ggplot2)

# 4.1 整理数据 ####
# proteins 为训练集筛选出的蛋白，两组均已按训练集的均值和标准差进行标准化
data_pro <- read.xlsx("GWDR_proteins.xlsx")
proteins <- data_pro$pro
outcome <- "dr"
stopifnot(length(proteins) > 0, !anyDuplicated(proteins),
          all(proteins %in% names(data_train)), all(proteins %in% names(data_test)),
          !anyDuplicated(c(data_train$id, data_test$id)))

train_x <- as.matrix(data_train[, proteins, drop = FALSE])
test_x  <- as.matrix(data_test[, proteins, drop = FALSE])
train_y <- data_train[[outcome]]
test_y  <- data_test[[outcome]]
stopifnot(all(is.finite(train_x)), all(is.finite(test_x)),
          setequal(train_y, 0:1), setequal(test_y, 0:1))

# 两种算法使用相同的分层十折，固定蛋白列表和模型参数
set.seed(2025)
K <- 10
train_y_fac <- factor(train_y, levels = c(0, 1))
stopifnot(min(table(train_y_fac)) >= K)
folds <- caret::createFolds(train_y_fac, k = K, list = TRUE, returnTrain = FALSE)
pred_train <- data.frame(XGBoost = rep(NA_real_, nrow(train_x)),
                         RF = rep(NA_real_, nrow(train_x)))

# 4.2 蛋白组模型（以 XGBoost 和随机森林为例）####
# 下列参数仅用于演示，实际分析时替换为训练集交叉验证确定的参数
params <- list(
  booster = "gbtree",
  objective = "binary:logistic",
  eval_metric = "auc",
  eta = 0.05,
  max_depth = 3,
  min_child_weight = 3,
  subsample = 0.8,
  colsample_bytree = 0.8,
  nthread = 1
)
best_ntree <- 100
num.trees <- 500
mtry <- max(1, floor(sqrt(ncol(train_x))))
min.node.size <- 5

for (k in seq_len(K)) {
  idx_te <- folds[[k]]
  idx_tr <- setdiff(seq_len(nrow(train_x)), idx_te)

  # XGBoost
  dtrain_k <- xgb.DMatrix(train_x[idx_tr, , drop = FALSE], label = train_y[idx_tr])
  dvalid_k <- xgb.DMatrix(train_x[idx_te, , drop = FALSE])
  xgb_k <- xgb.train(params = params, data = dtrain_k, nrounds = best_ntree, verbose = 0)
  pred_train$XGBoost[idx_te] <- predict(xgb_k, dvalid_k)

  # Random forest
  rf_k <- ranger(
    x = train_x[idx_tr, , drop = FALSE], y = train_y_fac[idx_tr],
    num.trees = num.trees, mtry = mtry, min.node.size = min.node.size,
    probability = TRUE, num.threads = 1, seed = 2025 + k
  )
  pred_train$RF[idx_te] <- predict(rf_k, data = train_x[idx_te, , drop = FALSE],
                                   num.threads = 1)$predictions[, "1"]
}
stopifnot(!anyNA(pred_train))

# 4.3 汇总训练集折外预测，计算 AUC 和 95% CI ####
# 合并每一折的验证结果后计算一次 AUC，以固定的蛋白列表和参数为条件
results_pro_all <- data.frame()
for (model_name in names(pred_train)) {
  roc_pro_all_train <- pROC::roc(train_y, pred_train[[model_name]],
                                 levels = c(0, 1), direction = "<", quiet = TRUE)
  CI <- pROC::ci.auc(roc_pro_all_train, method = "delong")
  results_pro_all <- rbind(results_pro_all, data.frame(
    model = model_name, dataset = "Training (OOF)",
    AUC = as.numeric(CI[2]), AUC_low = as.numeric(CI[1]), AUC_up = as.numeric(CI[3])
  ))
}
print(results_pro_all)

# 4.4 测试集预测 ####
# 以研究选定的 XGBoost 为例，在完整训练集上建模，固定模型后进行测试
dtrain <- xgb.DMatrix(data = train_x, label = train_y)
dtest  <- xgb.DMatrix(data = test_x)
xgb_model <- xgb.train(params = params, data = dtrain, nrounds = best_ntree, verbose = 0)

data_train$Pro_GWDR <- pred_train$XGBoost
data_test$Pro_GWDR  <- predict(xgb_model, dtest)

roc_pro_all <- pROC::roc(test_y, data_test$Pro_GWDR, levels = c(0, 1),
                         direction = "<", quiet = TRUE)
CI <- pROC::ci.auc(roc_pro_all, method = "delong")
test_results <- data.frame(
  model = "XGBoost", dataset = "Test",
  AUC = as.numeric(CI[2]), AUC_low = as.numeric(CI[1]), AUC_up = as.numeric(CI[3])
)
results_pro_all <- rbind(results_pro_all, test_results)

# 4.5 变量重要性 -----------------------------------------------------------------
# XGBoost 自带的变量重要性
importance <- xgb.importance(feature_names = I(colnames(train_x)), model = xgb_model)

# SHAP 分析，以测试集中各蛋白 SHAP 绝对值的均值进行排序
shap_data <- predict(xgb_model, dtest, predcontrib = TRUE)
shap_data <- shap_data[, proteins, drop = FALSE]  # 去掉最后一列基准值
shap_summary <- data.frame(
  pro = proteins, mean_abs_SHAP = colMeans(abs(shap_data)), row.names = NULL
)
shap_summary <- shap_summary[order(-shap_summary$mean_abs_SHAP), ]

# 输出结果
variable_importance <- createWorkbook()
addWorksheet(variable_importance, "AUC")
writeData(variable_importance, "AUC", results_pro_all)
addWorksheet(variable_importance, "importance")
writeData(variable_importance, "importance", as.data.frame(importance))
addWorksheet(variable_importance, "SHAP summary")
writeData(variable_importance, "SHAP summary", shap_summary)
saveWorkbook(variable_importance, "GWDR_proteomic_models.xlsx", overwrite = TRUE)

# 绘制排名前 20 的蛋白
shap_top20 <- head(shap_summary, 20)
p_shap <- ggplot(shap_top20, aes(x = mean_abs_SHAP, y = reorder(pro, mean_abs_SHAP))) +
  geom_col(width = 0.72, fill = "#1957A3") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Mean absolute SHAP value (log odds)", y = NULL) +
  theme_classic(base_size = 12) +
  theme(axis.text = element_text(colour = "black"))
ggsave("GWDR_SHAP.pdf", p_shap, width = 6, height = 7)


#——————————————————————————————————————————————————————————————————————————————####
# 5. 临床模型与 Pro-GWDR 的联合预测 -------------------------------------------------
library(pROC)
library(openxlsx)
library(ggplot2)
library(dplyr)
library(tidyr)
library(dcurves)

# 5.1 传统模型的预测变量（Table S25）####
# 训练集用折外预测值，测试集用固定模型的预测值。
outcome <- "dr"
score_var <- "Pro_GWDR"
stopifnot(all(data_train$hdl > 0), all(data_test$hdl > 0))
data_train$TC_divide_HDL <- data_train$tc / data_train$hdl
data_test$TC_divide_HDL <- data_test$tc / data_test$hdl

models <- list(
  "Aspelund_model" = "sex + sbp + dmdura_year + hba1c",
  "Hippisley_model" = "sex + bmi + sbp + TC_divide_HDL + hba1c",
  "ISDR_model" = "age + sex + sbp + hba1c + tc + dmdura_year",
  "JDC_model" = "age + sbp + hba1c + egfr + dmdura_year",
  "Tarasewicz_model" = "age + bmi + sbp + hba1c + ldl + creatinine + mau + as.factor(insulin)",
  "All_model" = paste("age + sex + sbp + dmdura_year + hba1c + bmi + TC_divide_HDL +",
                      "tc + egfr + as.factor(insulin) + ldl + creatinine + mau")
)

# 5.2 测试集 C-index、IDI 和 NRI（Tables 2、3 和 S17）####
y <- data_test[[outcome]]
case <- which(y == 1)
control <- which(y == 0)
n1 <- length(case)
n0 <- length(control)
stopifnot(n1 + n0 == length(y), n1 >= 2, n0 >= 2)

# 单独使用蛋白评分
prob3 <- data_test[[score_var]]
stopifnot(all(prob3 >= 0 & prob3 <= 1))
roc_result3 <- pROC::roc(y, prob3, levels = c(0, 1), direction = "<", quiet = TRUE)
ci3 <- as.numeric(ci.auc(roc_result3, method = "delong"))

# 所有模型共用同一组分层自助抽样序号
set.seed(2026)
B <- 2000
boot_index <- replicate(B, c(sample(case, n1, replace = TRUE), sample(control, n0, replace = TRUE)))
auc_results_list <- list()
idi_results_list <- list()
z_alpha <- qnorm(0.975)

for (model_name in names(models)) {
  covariate <- models[[model_name]]

  # 传统模型
  formula1 <- as.formula(paste(outcome, "~", covariate))
  model1 <- glm(formula1, data = data_train, family = binomial(), na.action = na.fail)
  prob1 <- predict(model1, newdata = data_test, type = "response")

  # 加入蛋白评分
  formula2 <- as.formula(paste(outcome, "~", covariate, "+", score_var))
  model2 <- glm(formula2, data = data_train, family = binomial(), na.action = na.fail)
  prob2 <- predict(model2, newdata = data_test, type = "response")
  stopifnot(model1$converged, model2$converged, !anyNA(prob1), !anyNA(prob2))

  # 配对 DeLong 检验
  roc_result1 <- pROC::roc(y, prob1, levels = c(0, 1), direction = "<", quiet = TRUE)
  roc_result2 <- pROC::roc(y, prob2, levels = c(0, 1), direction = "<", quiet = TRUE)
  ci1 <- as.numeric(ci.auc(roc_result1, method = "delong"))
  ci2 <- as.numeric(ci.auc(roc_result2, method = "delong"))
  test <- roc.test(roc_result1, roc_result2, paired = TRUE, method = "delong")
  test_pro <- roc.test(roc_result1, roc_result3, paired = TRUE, method = "delong")

  # 配对 bootstrap 计算 C-index 差值的 95% CI
  # 每次抽样前 n1 行为事件组，按两组预测值在事件组的秩和之差计算 AUC 差值。
  auc_diff <- ci2[2] - ci1[2]
  boot_diff <- numeric(B)
  for (b in seq_len(B)) {
    index <- boot_index[, b]
    rank1 <- rank(prob1[index], ties.method = "average")
    rank2 <- rank(prob2[index], ties.method = "average")
    boot_diff[b] <- sum((rank2 - rank1)[seq_len(n1)]) / (n1 * n0)
  }
  diff_ci <- quantile(boot_diff, c(0.025, 0.975), names = FALSE)
  auc_results_list[[model_name]] <- data.frame(
    model = model_name, score = score_var, outcome = outcome,
    CONV = ci1[2], conv_lower = ci1[1], conv_upper = ci1[3],
    PRO = ci3[2], pro_lower = ci3[1], pro_upper = ci3[3],
    COMBINED = ci2[2], combined_lower = ci2[1], combined_upper = ci2[3],
    Diff = auc_diff, Diff_lower = diff_ci[1], Diff_upper = diff_ci[2],
    Pvalue_COMBINED_vs_CONV = test$p.value, Pvalue_PRO_vs_CONV = test_pro$p.value
  )

  # IDI、连续型 NRI 及事件与非事件分量
  ip <- Hmisc::improveProb(prob1, prob2, y)
  estimate <- c(ip$idi, ip$nri, ip$nri.ev, ip$nri.ne)
  std <- c(ip$se.idi, ip$se.nri, ip$se.nri.ev, ip$se.nri.ne)
  idi_results_list[[model_name]] <- data.frame(
    model = model_name, index = c("IDI", "NRI", "NRI_event", "NRI_nonevent"),
    estimate = estimate, lower = estimate - z_alpha * std, upper = estimate + z_alpha * std,
    pvalue = ifelse(std > 0, 2 * pnorm(-abs(estimate / std)), NA_real_)
  )

  # 保留综合临床模型的预测结果用于作图
  if (model_name == "All_model") {
    roc_list <- list(Clinical = roc_result1, "Pro-GWDR" = roc_result3, Combined = roc_result2)
    plot_data <- data.frame(dr = y, Clinical = prob1, Protein = prob3, Combined = prob2)
  }
}

auc_results <- bind_rows(auc_results_list)
idi_results <- bind_rows(idi_results_list)
openxlsx::write.xlsx(list(C_index = auc_results, IDI_NRI = idi_results), "GWDR_clinical_models.xlsx")

# 5.3 ROC 曲线 ####
model_color <- c("Clinical" = "#154A89", "Pro-GWDR" = "#00957A", "Combined" = "#D7263D")
p_roc <- pROC::ggroc(roc_list, legacy.axes = TRUE, linewidth = 0.9) +
  geom_abline(intercept = 0, slope = 1, linetype = 2) +
  coord_fixed() +
  scale_colour_manual(values = model_color) +
  labs(x = "1 - Specificity", y = "Sensitivity", colour = NULL) +
  theme_classic() + theme(legend.position = "bottom")
ggsave("GWDR_ROC.pdf", p_roc, width = 5.5, height = 5)

# 5.4 校准曲线（按预测风险五分位分组）####
calibration_data <- plot_data %>%
  pivot_longer(cols = -dr, names_to = "model", values_to = "prob") %>%
  mutate(model = ifelse(model == "Protein", "Pro-GWDR", model)) %>%
  group_by(model) %>%
  mutate(group = ntile(prob, 5)) %>%
  group_by(model, group) %>%
  dplyr::summarise(predicted = mean(prob), observed = mean(dr), .groups = "drop")

axis_max <- max(calibration_data$predicted, calibration_data$observed)
p_calibration <- ggplot(calibration_data, aes(predicted, observed, colour = model)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  scale_colour_manual(values = model_color) +
  coord_fixed(xlim = c(0, axis_max), ylim = c(0, axis_max)) +
  labs(x = "Predicted risk", y = "Observed risk", colour = NULL) +
  theme_classic() + theme(legend.position = "bottom")
ggsave("GWDR_calibration.pdf", p_calibration, width = 5.5, height = 5)

# 5.5 决策曲线（DCA）####
dca_result <- dcurves::dca(dr ~ Clinical + Protein + Combined, data = plot_data,
                  thresholds = seq(0.01, 0.40, by = 0.01),
                  label = list(Clinical = "Clinical", Protein = "Pro-GWDR", Combined = "Combined"))
p_dca <- plot(dca_result) +
  scale_colour_manual(values = c(model_color, "Treat All" = "black", "Treat None" = "#9355A0")) +
  theme_classic() + theme(legend.position = "bottom")
ggsave("GWDR_DCA.pdf", p_dca, width = 7, height = 5)


#————————————————————————————————————————————————————————————————————————————####
# 6. GDES 线性混合效应模型（基线蛋白与OCTA、眼底照片血管参数的纵向变化）-------------

library(haven)
library(dplyr)
library(openxlsx)
library(lmerTest)
library(progress)

# 基线蛋白和协变量每人一行，影像长表每人每次访视一行，year为距基线的年数
# 接第 0 节的 data_GDES。单独运行时可读入已合并基线蛋白的分析数据。
# data_GDES <- read_dta("XXX_GDES_baseline.dta")
data_all <- read_dta("XXX_GDES_imaging.dta")
data_pro <- read.xlsx("GWDR_proteins.xlsx")
proteins <- data_pro$pro

# 存储要拟合的影像变量名
variables <- c("mscp_vd", "mdcp_vd", "mcc_vd", "dscp_vd", "ddcp_vd", "dcc_vd",
               "Vessel_density", "Artery_Vessel_density", "Vein_Vessel_density",
               "Fractal_dimension", "Artery_Fractal_dimension", "Vein_Fractal_dimension")
stopifnot(!anyDuplicated(data_GDES$id), !anyDuplicated(data_all[c("id", "year")]),
          !anyNA(data_GDES$id), !anyNA(data_all[c("id", "year")]))

# 先按受试者标准化基线蛋白，再合并各访视影像
data_GDES[proteins] <- scale(data_GDES[proteins]) |> as.data.frame()
data_gwdr <- data_all %>%
  dplyr::select(id, year, all_of(variables)) %>%
  inner_join(data_GDES, by = "id")

# 年龄、性别、糖尿病病程、HbA1c、SBP、吸烟  ####
lmm_results_list <- list()
pb <- progress_bar$new(
  format = "  Progress [:bar] :percent Elapsed: :elapsed ETA: :eta",
  total = length(variables) * length(proteins), clear = FALSE, width = 60
)

for (var in variables) {
  lmm_result <- data.frame()
  for (var_pro in proteins) {
    data_gwdr$protein <- data_gwdr[[var_pro]]
    formula <- as.formula(paste0(var, " ~ protein * year + age + as.factor(sex) + ",
                                 "dmdura_year + hba1c + sbp + as.factor(smoking) + (1 + year | id)"))
    # 额外校正的例子
    # formula <- update(formula, . ~ . + bmi + egfr + mau + as.factor(insulin) +
    #                     as.factor(oral_dm) + as.factor(statin) + as.factor(antihypertensive))
    lmm_model <- lmerTest::lmer(formula, data = data_gwdr, REML = TRUE, na.action = na.omit)

    # 交互项表示基线蛋白每升高1个标准差对应的影像参数年变化率之差
    result <- summary(lmm_model)$coefficients["protein:year", ]
    coef <- unname(result["Estimate"])
    std <- unname(result["Std. Error"])
    limit <- qt(0.975, result["df"]) * std
    lmm_result <- rbind(lmm_result, data.frame(
      pro = var_pro, n = length(ranef(lmm_model)$id[, 1]), visits = nobs(lmm_model),
      coef = coef, low_limit = coef - limit, up_limit = coef + limit,
      std = std, tvalue = result["t value"], pvalue = result["Pr(>|t|)"],
      singular = isSingular(lmm_model), row.names = NULL
    ))
    pb$tick()
  }

  # 每个影像参数分别进行BH校正
  lmm_result$BH <- p.adjust(lmm_result$pvalue, method = "BH")
  lmm_results_list[[var]] <- lmm_result[order(lmm_result$pvalue), ]
}

wb <- createWorkbook()
for (var in variables) {
  addWorksheet(wb, var)
  writeData(wb, var, lmm_results_list[[var]])
}
saveWorkbook(wb, "GDES_OCTA_CFP_longitudinal.xlsx", overwrite = TRUE)


#————————————————————————————————————————————————————————————————————————————####
# 7. HOPE 和 UKB 线性回归（基线蛋白与OCTA、眼底照片血管参数）-------------------------

library(haven)
library(dplyr)
library(openxlsx)

# 每个队列的蛋白注释表包含pro（该队列的蛋白变量名）、uniprot两列
data_pro <- read.xlsx("GWDR_proteins.xlsx")
proname <- data_pro %>%
  dplyr::select(pro, uniprot)
stopifnot(setequal(data_pro$pro, proname$pro), !anyNA(proname),
          !anyDuplicated(proname$pro), !anyDuplicated(proname$uniprot))

for (cohort in c("HOPE", "UKB")) {
  if (cohort == "HOPE") {
    data_all <- read_dta("XXX_HOPE_OCTA.dta")
    variables <- c("mscp_vd", "mdcp_vd", "mcc_vd", "dscp_vd", "ddcp_vd", "dcc_vd")
  } else {
    data_all <- read_dta("XXX_UKB_CFP.dta")
    variables <- c("Vessel_density", "Artery_Vessel_density", "Vein_Vessel_density",
                   "Fractal_dimension", "Artery_Fractal_dimension", "Vein_Fractal_dimension")
  }

  # 按UniProt编号匹配不同平台检测到的蛋白
  panel <- read.xlsx(paste0("XXX_", cohort, "_panel.xlsx")) %>%
    dplyr::select(var_pro = pro, uniprot) %>%
    inner_join(proname, by = "uniprot")
  proteins <- panel$var_pro
  stopifnot(length(proteins) > 0, !anyDuplicated(panel$uniprot), !anyDuplicated(proteins),
            !anyDuplicated(data_all$id), !anyNA(data_all$id))
  data_all[proteins] <- scale(data_all[proteins]) |> as.data.frame()

  lm_results_list <- list()
  for (var in variables) {
    lm_result <- data.frame()
    for (var_pro in proteins) {
      data_all$protein <- data_all[[var_pro]]
      formula <- as.formula(paste0(var, " ~ protein + age + as.factor(sex) + ",
                                   "dmdura_year + hba1c + sbp + as.factor(smoking)"))
      lm_model <- lm(formula, data = data_all, na.action = na.omit)
      result <- summary(lm_model)$coefficients["protein", ]
      CI <- confint(lm_model, "protein")
      lm_result <- rbind(lm_result, data.frame(
        var_pro = var_pro, n = nobs(lm_model), coef = result["Estimate"],
        low_limit = CI[1], up_limit = CI[2], std = result["Std. Error"],
        tvalue = result["t value"], pvalue = result["Pr(>|t|)"], row.names = NULL
      ))
    }

    lm_result$BH <- p.adjust(lm_result$pvalue, method = "BH")
    lm_results_list[[var]] <- lm_result %>%
      left_join(panel, by = "var_pro") %>%
      dplyr::select(pro, uniprot, everything()) %>%
      arrange(pvalue)
  }

  wb <- createWorkbook()
  for (var in variables) {
    addWorksheet(wb, var)
    writeData(wb, var, lm_results_list[[var]])
  }
  saveWorkbook(wb, paste0(cohort, "_protein_imaging.xlsx"), overwrite = TRUE)
}


#————————————————————————————————————————————————————————————————————————————####
# 8. LOVE 外部评价（固定模型）----------------------------------------------------

library(haven)
library(pROC)
library(openxlsx)

# 读入按GDES参考值标准化蛋白后，由锁定的临床、蛋白及联合模型生成的6年预测概率
# dr为LOVE的4年新发DR，仅评价区分度，不在LOVE重新拟合或估计4年绝对风险
data_LOVE <- read_dta("XXX_LOVE_prediction.dta")
variables <- c("p_clinical", "Pro_GWDR", "p_combined")
stopifnot(!anyNA(data_LOVE[c("id", "dr", variables)]), !anyDuplicated(data_LOVE$id),
          setequal(data_LOVE$dr, 0:1), all(table(data_LOVE$dr) >= 2),
          all(data_LOVE[variables] >= 0 & data_LOVE[variables] <= 1))

roc_list <- list()
auc_result <- data.frame()
for (var in variables) {
  roc_list[[var]] <- roc(data_LOVE$dr, data_LOVE[[var]], levels = c(0, 1),
                         direction = "<", quiet = TRUE)
  CI <- ci.auc(roc_list[[var]], method = "delong")
  auc_result <- rbind(auc_result, data.frame(
    model = var, C_index = CI[2], low_limit = CI[1], up_limit = CI[3]
  ))
}

# 同一受试者的临床模型与联合模型配对比较
delong <- roc.test(roc_list$p_combined, roc_list$p_clinical, paired = TRUE, method = "delong")
delta_result <- data.frame(
  delta_C = as.numeric(auc(roc_list$p_combined) - auc(roc_list$p_clinical)),
  pvalue = delong$p.value
)
write.xlsx(list(C_index = auc_result, DeLong = delta_result), "LOVE_AUC.xlsx", overwrite = TRUE)
