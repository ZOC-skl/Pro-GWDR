# Pro-GWDR
# Plasma proteomic atlas of incident glucose well-controlled diabetic retinopathy
# Selected R analyses adapted from the study methods. No participant data are included.
# Run with --demo for a simulated example or supply GDES_GWDR.dta in the working directory.

library(haven)
library(survival)
library(pROC)
library(writexl)

# 0. 数据整理 ------------------------------------------------------------------
# 每人一行，使用预先确定的训练集和测试集。dr 为 6 年内新发 GW-DR（0/1）。
# time 为首次出现 DR 或末次可判读眼底检查距基线的年数。
# npx_ 开头的变量为质控后、未经 Z 标准化的基线 log2 NPX。
# 三列预测概率为可选输入，仅在测试集中使用。

demo_mode <- "--demo" %in% commandArgs(trailingOnly = TRUE)
if (demo_mode) {
  # 仅用于演示代码运行，所有变量均为模拟值，与真实研究对象及模型无关。
  set.seed(2026)
  n <- 600
  data_GDES <- data.frame(
    id = seq_len(n), split = rep(c("train", "test"), c(450, 150)),
    age = rnorm(n, 60, 8), sex = rbinom(n, 1, 0.5), smoking = rbinom(n, 1, 0.25),
    sbp = rnorm(n, 130, 15), hba1c = rnorm(n, 6.5, 0.6),
    dmdura_year = runif(n, 0, 18)
  )
  for (i in 1:12) data_GDES[[paste0("npx_demo", i)]] <- rnorm(n)
  clinical <- with(data_GDES, 0.04 * (age - 60) + 0.02 * (sbp - 130))
  protein <- with(data_GDES, 0.7 * npx_demo1 - 0.5 * npx_demo2)
  event_time <- rexp(n, rate = 0.03 * exp(clinical + protein))
  data_GDES$time <- pmin(6, ceiling(event_time))
  data_GDES$dr <- as.integer(event_time <= 6)
  data_GDES$p_clinical <- plogis(-1.8 + clinical)
  data_GDES$p_pro_gwdr <- plogis(-1.8 + protein)
  data_GDES$p_combined <- plogis(-1.8 + clinical + protein)
  message("DEMO: simulated data and illustrative probabilities only.")
} else {
  if (!file.exists("GDES_GWDR.dta")) {
    stop("Provide GDES_GWDR.dta or run the script with --demo.")
  }
  data_GDES <- as.data.frame(read_dta("GDES_GWDR.dta", .name_repair = "check_unique"))
}

proteins <- grep("^npx_.+", names(data_GDES), value = TRUE)
covariates <- c("age", "sex", "smoking", "sbp", "hba1c", "dmdura_year")
required <- c("id", "split", "time", "dr", covariates, proteins)
missing_vars <- setdiff(required, names(data_GDES))
if (length(missing_vars)) stop("Missing columns: ", paste(missing_vars, collapse = ", "))
if (!length(proteins)) stop("No baseline npx_ columns found.")
if (anyNA(data_GDES[required]) || anyDuplicated(data_GDES$id)) {
  stop("Check missing values and duplicate participant IDs.")
}
numeric_vars <- c("time", "dr", "age", "sbp", "hba1c", "dmdura_year", proteins)
if (!all(vapply(data_GDES[numeric_vars], is.numeric, logical(1))) ||
    !all(is.finite(as.matrix(data_GDES[numeric_vars])))) {
  stop("Check the numeric fields for non-numeric or non-finite values.")
}
if (!setequal(data_GDES$split, c("train", "test")) ||
    !all(data_GDES$dr %in% 0:1) || any(data_GDES$time <= 0)) {
  stop("Check split (train/test), dr (0/1) and follow-up time (> 0).")
}

data_GDES$sex <- factor(data_GDES$sex)
data_GDES$smoking <- factor(data_GDES$smoking)
data_train <- subset(data_GDES, split == "train")
data_test <- subset(data_GDES, split == "test")
if (any(table(data_GDES$split, factor(data_GDES$dr, levels = 0:1)) < 2)) {
  stop("Each split requires at least two events and two non-events.")
}

# 1. 基线血浆蛋白与新发 GW-DR 的关联（Figure 2，Table S4）------------------------
# 用训练集的均值和标准差统一两组的效应单位。测试集不参与蛋白筛选。
pro_mean <- colMeans(data_train[proteins])
pro_sd <- vapply(data_train[proteins], sd, numeric(1))
if (any(pro_sd == 0)) stop("A protein has zero variance in the training set.")

cox_result_list <- list()
for (group in c("train", "test")) {
  data_gwdr <- if (group == "train") data_train else data_test
  check_ph <- length(unique(data_gwdr$time[data_gwdr$dr == 1])) > 1
  if (!check_ph) warning(group, ": a single event time precludes the Schoenfeld test.")
  cox_list <- vector("list", length(proteins))
  for (i in seq_along(proteins)) {
    var_pro <- proteins[i]
    data_gwdr$protein_sd <- (data_gwdr[[var_pro]] - pro_mean[i]) / pro_sd[i]

    cox_model <- coxph(
      Surv(time, dr) ~ age + sex + smoking + sbp + hba1c + dmdura_year + protein_sd,
      data = data_gwdr, ties = "efron", na.action = na.fail, singular.ok = FALSE
    )
    result <- summary(cox_model)
    if (check_ph) ph <- cox.zph(cox_model)$table
    cox_list[[i]] <- data.frame(
      pro = sub("^npx_", "", var_pro), N = cox_model$n, events = cox_model$nevent,
      HR = result$conf.int["protein_sd", "exp(coef)"],
      HR_low = result$conf.int["protein_sd", "lower .95"],
      HR_up = result$conf.int["protein_sd", "upper .95"],
      pvalue = result$coefficients["protein_sd", "Pr(>|z|)"],
      PH_protein = if (check_ph) ph["protein_sd", "p"] else NA_real_,
      PH_global = if (check_ph) ph["GLOBAL", "p"] else NA_real_
    )
  }
  cox_result <- do.call(rbind, cox_list)
  estimates <- c("HR", "HR_low", "HR_up", "pvalue")
  if (any(!is.finite(as.matrix(cox_result[estimates])))) stop("Check Cox model estimates.")
  if (group == "train") {
    cox_result$BH <- p.adjust(cox_result$pvalue, method = "BH")
    sig_pro <- cox_result$pro[cox_result$BH < 0.05]
  } else {
    cox_result$nominal <- cox_result$pvalue < 0.05
  }
  cox_result_list[[group]] <- cox_result[order(cox_result$pvalue), ]
}

# 2. 基线蛋白丰度差异（Figure S3，Table S27）-----------------------------------
# 使用全队列原始 log2 NPX。先对全部蛋白进行 BH 校正，再提取训练集发现的蛋白。
fc_list <- vector("list", length(proteins))
for (i in seq_along(proteins)) {
  var_pro <- proteins[i]
  GWDR <- data_GDES[[var_pro]][data_GDES$dr == 1]
  GWNDR <- data_GDES[[var_pro]][data_GDES$dr == 0]
  CI <- t.test(GWDR, GWNDR, var.equal = FALSE)$conf.int
  fc_list[[i]] <- data.frame(
    pro = sub("^npx_", "", var_pro), log2FC = mean(GWDR) - mean(GWNDR),
    CI_low = CI[1], CI_up = CI[2],
    pvalue = wilcox.test(GWDR, GWNDR, alternative = "two.sided", exact = FALSE)$p.value
  )
}
fc_result <- do.call(rbind, fc_list)
fc_result$BH <- p.adjust(fc_result$pvalue, method = "BH")
fc_result <- fc_result[order(fc_result$pvalue), ]
results <- list(
  Cox_train = cox_result_list$train, Cox_test = cox_result_list$test,
  S4_discovery = subset(cox_result_list$train, BH < 0.05),
  NPX_all = fc_result, S27_discovery = subset(fc_result, pro %in% sig_pro)
)

# 3. 测试集预测性能评价（Tables 2、3 和 S17）-----------------------------------
# 可选。每次比较同一临床模型加入 Pro-GWDR 前后的 6 年预测概率。
# 输入已锁定模型的预测概率，不在测试集上重新拟合或选择阈值。
prob_vars <- c("p_clinical", "p_pro_gwdr", "p_combined")
if (any(prob_vars %in% names(data_test))) {
  if (!all(prob_vars %in% names(data_test))) stop("Supply all three probability columns.")
  prob <- data_test[prob_vars]
  if (!all(vapply(prob, is.numeric, logical(1))) || anyNA(prob) ||
      any(as.matrix(prob) < 0 | as.matrix(prob) > 1)) {
    stop("Held-out probabilities must be complete and between 0 and 1.")
  }

  y <- data_test$dr
  roc_list <- list()
  auc_list <- list()
  for (var in prob_vars) {
    roc_list[[var]] <- roc(y, prob[[var]], levels = c(0, 1), direction = "<", quiet = TRUE)
    CI <- ci.auc(roc_list[[var]], method = "delong")
    auc_list[[var]] <- data.frame(
      model = var, C_index = as.numeric(CI[2]), CI_low = as.numeric(CI[1]),
      CI_up = as.numeric(CI[3])
    )
  }
  results$Discrimination <- do.call(rbind, auc_list)
  delong <- roc.test(roc_list$p_combined, roc_list$p_clinical,
                     paired = TRUE, method = "delong")
  delta_C <- as.numeric(auc(roc_list$p_combined) - auc(roc_list$p_clinical))

  # 按结局分层配对抽样，用秩和计算 AUC；相同预测值取平均秩。
  case <- which(y == 1)
  control <- which(y == 0)
  n1 <- length(case)
  n0 <- length(control)
  set.seed(2026)
  B <- 2000
  boot_delta <- numeric(B)
  for (b in seq_len(B)) {
    index <- c(sample(case, n1, replace = TRUE), sample(control, n0, replace = TRUE))
    rank1 <- rank(prob$p_clinical[index], ties.method = "average")
    rank2 <- rank(prob$p_combined[index], ties.method = "average")
    boot_delta[b] <- sum((rank2 - rank1)[seq_len(n1)]) / (n1 * n0)
  }
  delta_CI <- quantile(boot_delta, c(0.025, 0.975), names = FALSE)

  # IDI 和连续型 NRI。预测概率不变者对 NRI 的贡献为 0。
  change <- prob$p_combined - prob$p_clinical
  IDI <- mean(change[case]) - mean(change[control])
  NRI_event <- mean(sign(change[case]))
  NRI_nonevent <- -mean(sign(change[control]))
  results$Increment <- data.frame(
    delta_C = delta_C, CI_low = delta_CI[1], CI_up = delta_CI[2],
    p_DeLong = delong$p.value, IDI = IDI, NRI = NRI_event + NRI_nonevent,
    NRI_event = NRI_event, NRI_nonevent = NRI_nonevent
  )
}

# 4. 仅导出汇总结果 ------------------------------------------------------------
output <- if (demo_mode) "Pro-GWDR_demo.xlsx" else "Pro-GWDR_results.xlsx"
if (file.exists(output)) stop("Output already exists. Rename it before running again: ", output)
write_xlsx(results, path = output)
message("Saved ", output)
