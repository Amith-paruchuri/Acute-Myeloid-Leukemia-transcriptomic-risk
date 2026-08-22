# ============================================================
# 04_nested_cv.R
# Nested cross-validation for unbiased performance estimation.
# Outer loop: 5-fold CV for performance; inner loop: 10-fold for LASSO tuning.
# ============================================================

source("R/00_config.R")

library(data.table)
library(dplyr)
library(tibble)
library(survival)
library(glmnet)

dat   <- fread("results/analysis_clinical_with_risk.csv") |> as.data.frame()
expr  <- fread("data/expression.csv") |> as.data.frame() |>
  distinct(gene, .keep_all = TRUE) |>
  column_to_rownames("gene") |>
  as.matrix()
mode(expr) <- "numeric"

matched  <- intersect(colnames(expr), dat$patient_id)
dat      <- dat[match(matched, dat$patient_id), ]
X_full   <- t(expr[, matched, drop = FALSE])
X_full   <- X_full[, apply(X_full, 2, function(x) all(is.finite(x)) && sd(x) > 0)]

n        <- nrow(dat)
K_outer  <- 5
folds    <- sample(rep(1:K_outer, length.out = n))
c_index_outer <- numeric(K_outer)

for (k in seq_len(K_outer)) {
  train_idx <- which(folds != k)
  test_idx  <- which(folds == k)

  X_tr   <- scale(X_full[train_idx, ])
  X_te   <- scale(X_full[test_idx,  ],
                  center = attr(X_tr, "scaled:center"),
                  scale  = attr(X_tr, "scaled:scale"))

  surv_tr <- Surv(dat$os_time_days[train_idx], dat$os_event[train_idx])
  surv_te <- Surv(dat$os_time_days[test_idx],  dat$os_event[test_idx])

  cv_inner <- cv.glmnet(X_tr, surv_tr, family = "cox", alpha = 1,
                         nfolds = 10, standardize = FALSE)

  pred_te  <- as.numeric(predict(cv_inner, newx = X_te,
                                  s = "lambda.1se", type = "link"))

  c_index_outer[k] <- concordance(surv_te ~ pred_te)$concordance
  cat(sprintf("Fold %d C-index: %.3f\n", k, c_index_outer[k]))
}

nested_cv_result <- data.frame(
  fold    = seq_len(K_outer),
  c_index = c_index_outer
)
nested_cv_result$mean_c_index <- mean(c_index_outer)
nested_cv_result$sd_c_index   <- sd(c_index_outer)

fwrite(nested_cv_result, "results/nested_cv_performance.csv")
cat(sprintf("\nNested CV C-index: %.3f ± %.3f\n",
            mean(c_index_outer), sd(c_index_outer)))
