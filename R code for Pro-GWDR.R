# R code for Pro-GWDR
library(haven)
library(openxlsx)
library(survival)
library(pROC)
library(ggplot2)

# 1. Cox 回归（GW-DR 与血浆蛋白）------------------------------------------------
data_train <- read_dta("XXX_train.dta")
data_test  <- read_dta("XXX_test.dta")
panel <- read.xlsx("XXX_panel.xlsx")
proteins <- panel$pro

ids <- c(data_train$id, data_test$id)
stopifnot(length(proteins) > 0, !anyNA(proteins), !anyDuplicated(proteins),
          length(ids) == nrow(data_train) + nrow(data_test),
          !anyNA(ids), !anyDuplicated(ids),
          setequal(data_train$dr, 0:1), setequal(data_test$dr, 0:1))

mu <- colMeans(data_train[proteins])
sigma_pro <- sapply(data_train[proteins], sd)
stopifnot(all(is.finite(mu)), all(is.finite(sigma_pro)), all(sigma_pro > 0),
          all(is.finite(as.matrix(data_test[proteins]))))

covariates <- "age + factor(sex) + factor(smoking) + sbp + dmdura_year"
formula_cox <- as.formula(paste("Surv(time, dr) ~ z + hba1c +", covariates))
cox_result_list <- list()

for (group in c("train", "test")) {
  data_gwdr <- if (group == "train") data_train else data_test
  event_time <- data_gwdr$time[data_gwdr$dr == 1]
  cox_result <- data.frame()

  for (var_pro in proteins) {
    data_gwdr$z <- (data_gwdr[[var_pro]] - mu[var_pro]) / sigma_pro[var_pro]
    fit <- coxph(formula_cox, data = data_gwdr, na.action = na.fail)
    result <- summary(fit)
    co <- result$coefficients["z", ]
    CI <- result$conf.int["z", ]

    if (length(unique(event_time)) > 1) {
      ph <- cox.zph(fit)$table[, "p"]
    } else {
      ph <- c(z = NA_real_, GLOBAL = NA_real_)
    }

    cox_result <- rbind(cox_result, data.frame(
      pro = var_pro, coef = co["coef"], std = co["se(coef)"],
      HR = CI["exp(coef)"], HR_low = CI["lower .95"], HR_up = CI["upper .95"],
      pvalue = co["Pr(>|z|)"], PH_pro = ph["z"], PH_global = ph["GLOBAL"],
      row.names = NULL
    ))
  }

  if (group == "train") {
    cox_result$BH <- p.adjust(cox_result$pvalue, method = "BH")
  }
  cox_result_list[[group]] <- cox_result[order(cox_result$pvalue), ]
}

sigpro <- subset(cox_result_list$train, BH < 0.05)
siglist <- sigpro$pro
test_result <- cox_result_list$test
test_select <- test_result[match(siglist, test_result$pro), ]
test_select$same_direction <- sign(test_select$coef) == sign(sigpro$coef)

cox_result_list$train_select <- sigpro
cox_result_list$test_select <- test_select
write.xlsx(cox_result_list, "GWDR_Cox.xlsx")

# 2. GW-DR 与 GW-NDR 组间蛋白丰度比较 ------------------------------------------
data_GDES <- rbind(data_train[c("dr", proteins)], data_test[c("dr", proteins)])
fc_result <- data.frame()

for (var_pro in proteins) {
  x <- data_GDES[[var_pro]][data_GDES$dr == 1]
  y <- data_GDES[[var_pro]][data_GDES$dr == 0]
  CI <- t.test(x, y, var.equal = FALSE)$conf.int
  pvalue <- wilcox.test(x, y, exact = FALSE)$p.value

  fc_result <- rbind(fc_result, data.frame(
    pro = var_pro, GWDR = mean(x), GWNDR = mean(y),
    log2FC = mean(x) - mean(y), low = CI[1], up = CI[2], pvalue = pvalue
  ))
}

fc_result$BH <- p.adjust(fc_result$pvalue, method = "BH")
fc_result <- fc_result[order(fc_result$pvalue), ]
fc_select <- subset(fc_result, pro %in% siglist)
write.xlsx(list(all = fc_result, selected = fc_select), "GWDR_fold_change.xlsx")

p_fc <- ggplot(fc_result, aes(log2FC, -log10(pvalue))) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_point(aes(colour = BH < 0.05), size = 2) +
  scale_colour_manual(values = c("FALSE" = "#1957A3", "TRUE" = "#C72539")) +
  labs(x = expression(log[2]~"fold change"), y = expression(-log[10]~italic(P)),
       colour = "FDR < 0.05") +
  theme_classic()
ggsave("GWDR_fold_change.pdf", p_fc, width = 6, height = 4)

# 3. 敏感性分析 -----------------------------------------------------------------
# HbA1c 均值和变异系数仅使用区间起点已知的信息。
interval <- read_dta("XXX_train_intervals.dta")
stopifnot(setequal(interval$id, data_train$id),
          all(interval$tstop > interval$tstart), all(interval$event %in% 0:1),
          !anyDuplicated(interval$id[interval$event == 1]),
          setequal(interval$id[interval$event == 1], data_train$id[data_train$dr == 1]))

data_interval <- dplyr::left_join(interval, data_train, by = "id")
models_sens <- list(
  mean_HbA1c = "Surv(tstart, tstop, event) ~ z + mean_hba1c",
  CV_HbA1c = "Surv(tstart, tstop, event) ~ z + hba1c + cv_hba1c",
  BMI = "Surv(time, dr) ~ z + hba1c + bmi",
  eGFR = "Surv(time, dr) ~ z + hba1c + egfr",
  MAU = "Surv(time, dr) ~ z + hba1c + mau",
  Insulin = "Surv(time, dr) ~ z + hba1c + factor(insulin)"
)

sensitivity_list <- list()
for (model_name in names(models_sens)) {
  if (model_name %in% c("mean_HbA1c", "CV_HbA1c")) {
    d <- data_interval
  } else {
    d <- data_train
  }

  f <- as.formula(paste(models_sens[[model_name]], "+", covariates))
  res <- data.frame()
  for (var_pro in proteins) {
    d$z <- (d[[var_pro]] - mu[var_pro]) / sigma_pro[var_pro]
    fit <- coxph(f, data = d, na.action = na.fail)
    result <- summary(fit)
    CI <- result$conf.int["z", ]

    res <- rbind(res, data.frame(
      pro = var_pro, HR = CI["exp(coef)"], low = CI["lower .95"], up = CI["upper .95"],
      pvalue = result$coefficients["z", "Pr(>|z|)"], row.names = NULL
    ))
  }

  res$BH <- p.adjust(res$pvalue, method = "BH")
  sensitivity_list[[model_name]] <- res[match(siglist, res$pro), ]
}
write.xlsx(sensitivity_list, "GWDR_sensitivity.xlsx")

# 4. 蛋白组预测模型 -------------------------------------------------------------
library(xgboost)
library(ranger)

train_y <- data_train$dr
test_y <- data_test$dr
stopifnot(length(siglist) > 0, min(table(train_y)) >= 10)

train_x <- scale(as.matrix(data_train[siglist]),
                 center = mu[siglist], scale = sigma_pro[siglist])
test_x <- scale(as.matrix(data_test[siglist]),
                center = mu[siglist], scale = sigma_pro[siglist])

# 4.1 固定训练集筛选的蛋白和示例参数，进行分层十折交叉验证
set.seed(2025)
folds <- caret::createFolds(factor(train_y), k = 10)
params <- list(
  objective = "binary:logistic",
  eval_metric = "auc",
  eta = 0.05,
  max_depth = 3,
  subsample = 0.8,
  colsample_bytree = 0.8,
  nthread = 1
)
nrounds <- 100
num.trees <- 500
mtry <- max(1, floor(sqrt(ncol(train_x))))

oof <- matrix(NA_real_, nrow(train_x), 2, dimnames = list(NULL, c("XGBoost", "RF")))
for (k in seq_along(folds)) {
  valid <- folds[[k]]
  idx <- setdiff(seq_along(train_y), valid)
  x_train <- train_x[idx, , drop = FALSE]
  x_valid <- train_x[valid, , drop = FALSE]

  dtrain_k <- xgb.DMatrix(x_train, label = train_y[idx])
  dvalid_k <- xgb.DMatrix(x_valid)
  xgb_k <- xgb.train(params, dtrain_k, nrounds = nrounds, verbose = 0)
  oof[valid, "XGBoost"] <- predict(xgb_k, dvalid_k)

  rf_k <- ranger(
    x = x_train, y = factor(train_y[idx]), probability = TRUE,
    num.trees = num.trees, mtry = mtry, num.threads = 1, seed = 2025 + k
  )
  pred_rf <- predict(rf_k, data = x_valid, num.threads = 1)
  oof[valid, "RF"] <- pred_rf$predictions[, "1"]
}
stopifnot(!anyNA(oof))

# 4.2 完整训练集建模及测试集预测
dtrain <- xgb.DMatrix(train_x, label = train_y)
dtest <- xgb.DMatrix(test_x)
xgb_model <- xgb.train(params, dtrain, nrounds = nrounds, verbose = 0)
pred_xgb <- predict(xgb_model, dtest)

rf_model <- ranger(
  x = train_x, y = factor(train_y), probability = TRUE,
  num.trees = num.trees, mtry = mtry, num.threads = 1, seed = 2025
)
pred_rf <- predict(rf_model, data = test_x, num.threads = 1)
pred_test <- cbind(XGBoost = pred_xgb, RF = pred_rf$predictions[, "1"])
stopifnot(!anyNA(pred_test))

auc_pro <- data.frame()
for (group in c("OOF", "Test")) {
  y <- if (group == "OOF") train_y else test_y
  score <- if (group == "OOF") oof else pred_test

  for (model_name in colnames(score)) {
    r <- roc(y, score[, model_name], levels = 0:1, direction = "<", quiet = TRUE)
    ci <- as.numeric(ci.auc(r, method = "delong"))
    auc_pro <- rbind(auc_pro, data.frame(
      group = group, model = model_name, AUC = ci[2], low = ci[1], up = ci[3]
    ))
  }
}

# 4.3 变量重要性及 SHAP
gain <- xgb.importance(feature_names = I(colnames(train_x)), model = xgb_model)
shap <- predict(xgb_model, dtest, predcontrib = TRUE)
shap_pro <- shap[, siglist, drop = FALSE]
importance <- data.frame(pro = siglist, SHAP = colMeans(abs(shap_pro)))
importance <- importance[order(-importance$SHAP), ]

write.xlsx(list(AUC = auc_pro, Gain = as.data.frame(gain), SHAP = importance),
           "GWDR_prediction.xlsx")

p_shap <- ggplot(head(importance, 20), aes(SHAP, reorder(pro, SHAP))) +
  geom_col(width = 0.72, fill = "#1957A3") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Mean absolute SHAP value (log odds)", y = NULL) +
  theme_classic()
ggsave("GWDR_SHAP.pdf", p_shap, width = 6, height = 7)

# 5. 临床模型与 Pro-GWDR 联合预测 ------------------------------------------------
data_train$Pro_GWDR <- oof[, "XGBoost"]
data_test$Pro_GWDR <- pred_test[, "XGBoost"]
stopifnot(all(data_train$hdl > 0), all(data_test$hdl > 0))

models <- list(
  Aspelund = "factor(sex) + sbp + dmdura_year + hba1c",
  Hippisley = "factor(sex) + bmi + sbp + I(tc / hdl) + hba1c",
  ISDR = "age + factor(sex) + sbp + hba1c + tc + dmdura_year",
  JDC = "age + sbp + hba1c + egfr + dmdura_year",
  Tarasewicz = "age + bmi + sbp + hba1c + ldl + creatinine + mau + factor(insulin)",
  All = paste("age + factor(sex) + sbp + dmdura_year + hba1c + bmi + I(tc / hdl) +",
              "tc + egfr + factor(insulin) + ldl + creatinine + mau")
)

predictions <- list()
for (model_name in names(models)) {
  formula1 <- as.formula(paste("dr ~", models[[model_name]]))
  formula2 <- update(formula1, . ~ . + Pro_GWDR)

  model1 <- glm(formula1, data = data_train, family = binomial(), na.action = na.fail)
  model2 <- glm(formula2, data = data_train, family = binomial(), na.action = na.fail)
  stopifnot(model1$converged, model2$converged, !anyNA(coef(model1)), !anyNA(coef(model2)))

  prob1 <- predict(model1, newdata = data_test, type = "response")
  prob2 <- predict(model2, newdata = data_test, type = "response")
  predictions[[model_name]] <- data.frame(
    dr = test_y, Clinical = prob1, Protein = data_test$Pro_GWDR, Combined = prob2
  )
}

# 6. GDES 测试集及 LOVE 外部评价 ---------------------------------------------
# LOVE 用固定的六年预测值评价四年 DR 区分度。
love <- read_dta("XXX_LOVE_prediction.dta")
stopifnot(!anyNA(love$id), !anyDuplicated(love$id))
predictions$LOVE <- data.frame(dr = love$dr, Clinical = love$p_clinical,
                               Protein = love$Pro_GWDR, Combined = love$p_combined)

set.seed(2026)
auc_results <- data.frame()
idi_results <- data.frame()
reclassification <- list()

for (model_name in names(predictions)) {
  d <- predictions[[model_name]]
  y <- d$dr
  case <- which(y == 1)
  control <- which(y == 0)
  n1 <- length(case)
  n0 <- length(control)
  stopifnot(!anyNA(d), setequal(y, 0:1), min(n1, n0) >= 2,
            all(d[-1] >= 0 & d[-1] <= 1))

  roc_list <- list()
  for (var in c("Clinical", "Protein", "Combined")) {
    roc_list[[var]] <- roc(y, d[[var]], levels = 0:1, direction = "<", quiet = TRUE)
    ci <- as.numeric(ci.auc(roc_list[[var]], method = "delong"))
    auc_results <- rbind(auc_results, data.frame(
      model = model_name, predictor = var, AUC = ci[2], low = ci[1], up = ci[3]
    ))
  }
  if (model_name == "All") roc_all <- roc_list
  test <- roc.test(roc_list$Combined, roc_list$Clinical, paired = TRUE, method = "delong")
  test_pro <- roc.test(roc_list$Protein, roc_list$Clinical, paired = TRUE, method = "delong")
  delta <- as.numeric(auc(roc_list$Combined) - auc(roc_list$Clinical))

  # 分层配对 bootstrap，同一批受试者分别计算两组预测值的秩和。
  boot <- replicate(2000, {
    idx <- c(sample(case, n1, replace = TRUE), sample(control, n0, replace = TRUE))
    diff_rank <- rank(d$Combined[idx]) - rank(d$Clinical[idx])
    sum(diff_rank[seq_len(n1)]) / (n1 * n0)
  })
  limits <- quantile(boot, c(0.025, 0.975), names = FALSE)

  ip <- Hmisc::improveProb(d$Clinical, d$Combined, y)
  idi_results <- rbind(idi_results, data.frame(
    model = model_name, delta_C = delta, low = limits[1], up = limits[2],
    p_DeLong = test$p.value, p_protein_vs_clinical = test_pro$p.value,
    IDI = ip$idi, NRI = ip$nri, NRI_event = ip$nri.ev, NRI_nonevent = ip$nri.ne
  ))

  estimate <- c(ip$idi, ip$nri, ip$nri.ev, ip$nri.ne)
  std <- c(ip$se.idi, ip$se.nri, ip$se.nri.ev, ip$se.nri.ne)
  reclassification[[model_name]] <- data.frame(
    model = model_name, index = c("IDI", "NRI", "NRI_event", "NRI_nonevent"),
    estimate = estimate, low = estimate - qnorm(0.975) * std,
    up = estimate + qnorm(0.975) * std,
    pvalue = ifelse(std > 0, 2 * pnorm(-abs(estimate / std)), NA_real_)
  )
}

write.xlsx(list(AUC = auc_results, Increment = idi_results,
                IDI_NRI = dplyr::bind_rows(reclassification)), "GWDR_performance.xlsx")

# 6.1 GDES 测试集 ROC、校准及决策曲线
model_color <- c(Clinical = "#154A89", Protein = "#00957A", Combined = "#D7263D")
p_roc <- ggroc(roc_all, legacy.axes = TRUE, linewidth = 0.9) +
  geom_abline(intercept = 0, slope = 1, linetype = 2) +
  scale_colour_manual(values = model_color) +
  labs(x = "1 - Specificity", y = "Sensitivity", colour = NULL) +
  coord_fixed() +
  theme_classic() + theme(legend.position = "bottom")

cal <- tidyr::pivot_longer(predictions$All, -dr, names_to = "model", values_to = "prob") |>
  dplyr::group_by(model) |>
  dplyr::mutate(group = dplyr::ntile(prob, 5)) |>
  dplyr::group_by(model, group) |>
  dplyr::summarise(expected = mean(prob), observed = mean(dr), .groups = "drop")

axis_max <- max(cal$expected, cal$observed)
p_cal <- ggplot(cal, aes(expected, observed, colour = model)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  scale_colour_manual(values = model_color) +
  coord_fixed(xlim = c(0, axis_max), ylim = c(0, axis_max)) +
  labs(x = "Predicted risk", y = "Observed risk", colour = NULL) +
  theme_classic() + theme(legend.position = "bottom")

dca <- dcurves::dca(dr ~ Clinical + Protein + Combined, data = predictions$All,
                    thresholds = seq(0.01, 0.40, by = 0.01))
p_dca <- plot(dca) + theme_classic() + theme(legend.position = "bottom")

pdf("GDES_curves.pdf", width = 6, height = 5)
print(p_roc)
print(p_cal)
print(p_dca)
dev.off()

# 7. GDES 纵向影像分析 ----------------------------------------------------------
library(lmerTest)
data_img <- read_dta("XXX_GDES_imaging.dta")
stopifnot(all(siglist %in% names(data_img)), !anyDuplicated(data_img[c("id", "year")]))

octa <- c("mscp_vd", "mdcp_vd", "mcc_vd", "dscp_vd", "ddcp_vd", "dcc_vd")
cfp <- c("Vessel_density", "Artery_Vessel_density", "Vein_Vessel_density",
         "Fractal_dimension", "Artery_Fractal_dimension", "Vein_Fractal_dimension")

ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))
lmm_results <- list()

for (var in c(octa, cfp)) {
  f <- as.formula(paste(var, "~ z * year + (1 + year | id) + hba1c +", covariates))
  res <- data.frame()

  for (var_pro in siglist) {
    data_img$z <- data_img[[var_pro]]
    fit <- lmerTest::lmer(f, data = data_img, REML = TRUE, control = ctrl, na.action = na.omit)
    co <- summary(fit)$coefficients["z:year", ]
    beta <- co["Estimate"]
    limit <- qt(0.975, co["df"]) * co["Std. Error"]
    converged <- fit@optinfo$conv$opt == 0 && is.null(fit@optinfo$conv$lme4$code)

    res <- rbind(res, data.frame(
      pro = var_pro, participants = unname(ngrps(fit)["id"]), visits = nobs(fit),
      coef = beta, low = beta - limit, up = beta + limit, pvalue = co["Pr(>|t|)"],
      singular = isSingular(fit), converged = converged, row.names = NULL
    ))
  }

  res$BH <- p.adjust(res$pvalue, method = "BH")
  lmm_results[[var]] <- res[order(res$pvalue), ]
}
write.xlsx(lmm_results, "GDES_imaging.xlsx")

# 8. HOPE 和 UKB 横断面影像分析 -------------------------------------------------
phenotypes <- list(HOPE = octa, UKB = cfp)
for (cohort in names(phenotypes)) {
  data_ext <- read_dta(paste0("XXX_", cohort, "_imaging.dta"))
  pro_img <- intersect(siglist, names(data_ext))
  stopifnot(length(pro_img) > 0, !anyDuplicated(data_ext$id))

  lm_results <- list()
  for (var in phenotypes[[cohort]]) {
    f <- as.formula(paste(var, "~ z + hba1c +", covariates))
    res <- data.frame()

    for (var_pro in pro_img) {
      data_ext$z <- data_ext[[var_pro]]
      fit <- lm(f, data = data_ext, na.action = na.omit)
      co <- summary(fit)$coefficients["z", ]
      beta <- co["Estimate"]
      limit <- qt(0.975, df.residual(fit)) * co["Std. Error"]

      res <- rbind(res, data.frame(
        pro = var_pro, participants = nobs(fit), coef = beta,
        low = beta - limit, up = beta + limit, pvalue = co["Pr(>|t|)"],
        row.names = NULL
      ))
    }

    res$BH <- p.adjust(res$pvalue, method = "BH")
    lm_results[[var]] <- res[order(res$pvalue), ]
  }
  write.xlsx(lm_results, paste0(cohort, "_imaging.xlsx"))
}
