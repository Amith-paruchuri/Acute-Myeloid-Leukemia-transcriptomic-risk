source("R/00_config.R")

library(data.table)
library(dplyr)
library(tibble)
library(survival)
library(glmnet)

expr_raw <- fread("data/expression.csv") |> as.data.frame()

if (names(expr_raw)[1] != "gene") {
  stop("The first column of expression.csv must be named 'gene'.")
}

expr <- expr_raw |>
  distinct(gene, .keep_all = TRUE) |>
  column_to_rownames("gene") |>
  as.matrix()

mode(expr) <- "numeric"

clin <- fread("data/clinical.csv") |>
  as.data.frame() |>
  mutate(
    patient_id       = as.character(patient_id),
    os_time_days     = as.numeric(os_time_days),
    os_event         = as.integer(os_event),
    age              = as.numeric(age),
    gender           = factor(gender),
    cytogenetic_risk = factor(
      cytogenetic_risk,
      levels = c("Favorable", "Intermediate", "Poor")
    )
  ) |>
  filter(
    !is.na(os_time_days),
    !is.na(os_event),
    !is.na(age),
    !is.na(cytogenetic_risk)
  )

matched_ids <- intersect(colnames(expr), clin$patient_id)

if (length(matched_ids) < 30) {
  stop("Too few matched samples. Check identifiers.")
}

clin <- clin |>
  filter(patient_id %in% matched_ids) |>
  arrange(match(patient_id, matched_ids))

X <- t(expr[, clin$patient_id, drop = FALSE])
X <- X[, apply(X, 2, function(x) all(is.finite(x)) && sd(x) > 0), drop = FALSE]

clinical_formula <- "age + gender + cytogenetic_risk"

# ── Adjusted Cox screen ────────────────────────────────────────────────────────
gene_screen <- lapply(colnames(X), function(gene_name) {
  dat <- cbind(clin, expression = as.numeric(X[, gene_name]))
  fit <- try(
    coxph(
      as.formula(paste("Surv(os_time_days, os_event) ~ expression +", clinical_formula)),
      data = dat
    ),
    silent = TRUE
  )
  if (inherits(fit, "try-error")) return(c(gene = gene_name, beta = NA, p_value = NA))
  coefs <- summary(fit)$coefficients
  c(gene = gene_name,
    beta    = coefs["expression", "coef"],
    p_value = coefs["expression", "Pr(>|z|)"])
}) |>
  do.call(what = rbind) |>
  as.data.frame() |>
  mutate(
    beta    = as.numeric(beta),
    p_value = as.numeric(p_value),
    fdr     = p.adjust(p_value, method = "BH")
  ) |>
  arrange(p_value)

fwrite(gene_screen, "results/adjusted_cox_gene_screen.csv")

# ── LASSO survival model ───────────────────────────────────────────────────────
max_features      <- min(500, ncol(X))
selected_features <- gene_screen |>
  filter(is.finite(p_value)) |>
  slice_head(n = max_features) |>
  pull(gene)

X_lasso <- scale(X[, selected_features, drop = FALSE])
surv_y  <- Surv(clin$os_time_days, clin$os_event)

cv_lasso <- cv.glmnet(
  x          = X_lasso,
  y          = surv_y,
  family     = "cox",
  alpha      = 1,
  nfolds     = 10,
  standardize = FALSE
)

lasso_coef <- as.matrix(coef(cv_lasso, s = "lambda.1se"))

signature <- tibble(
  gene        = rownames(lasso_coef),
  coefficient = as.numeric(lasso_coef[, 1])
) |>
  filter(coefficient != 0)

if (nrow(signature) == 0) {
  stop("No genes selected at lambda.1se. Consider lambda.min.")
}

fwrite(signature, "results/lasso_signature.csv")

# ── Patient risk scores ────────────────────────────────────────────────────────
clin$transcriptomic_risk <- as.numeric(
  predict(cv_lasso, newx = X_lasso, s = "lambda.1se", type = "link")
)

clin$risk_group <- ifelse(
  clin$transcriptomic_risk >= median(clin$transcriptomic_risk),
  "High", "Low"
)

fwrite(clin, "results/analysis_clinical_with_risk.csv")

saveRDS(
  list(lasso_model = cv_lasso, selected_features = selected_features, signature = signature),
  "results/lasso_model.rds"
)

cat(sprintf(
  "Signature: %d genes | Patients: %d | High risk: %d | Low risk: %d\n",
  nrow(signature), nrow(clin),
  sum(clin$risk_group == "High"), sum(clin$risk_group == "Low")
))
