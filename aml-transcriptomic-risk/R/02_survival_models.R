source("R/00_config.R")

library(data.table)
library(dplyr)
library(survival)
library(survminer)
library(broom)
library(ggplot2)

dat <- fread("results/analysis_clinical_with_risk.csv") |>
  as.data.frame() |>
  mutate(
    gender           = factor(gender),
    cytogenetic_risk = factor(cytogenetic_risk, levels = c("Favorable", "Intermediate", "Poor")),
    risk_group       = factor(risk_group, levels = c("Low", "High"))
  )

# ── Model comparison ───────────────────────────────────────────────────────────
clinical_model <- coxph(
  Surv(os_time_days, os_event) ~ age + gender + cytogenetic_risk,
  data = dat, x = TRUE
)

combined_model <- coxph(
  Surv(os_time_days, os_event) ~ age + gender + cytogenetic_risk + transcriptomic_risk,
  data = dat, x = TRUE
)

lrt <- anova(clinical_model, combined_model, test = "LRT")

performance <- data.frame(
  model      = c("Clinical variables", "Clinical + transcriptomic score"),
  c_index    = c(summary(clinical_model)$concordance[1], summary(combined_model)$concordance[1]),
  lrt_chisq  = c(NA, lrt$Chisq[2]),
  lrt_p_value = c(NA, lrt$`Pr(>|Chi|)`[2])
)

fwrite(performance, "results/model_performance.csv")
fwrite(tidy(combined_model, exponentiate = TRUE, conf.int = TRUE), "results/combined_cox_model.csv")

cat("Model performance:\n"); print(performance)

# ── Overall KM plot ────────────────────────────────────────────────────────────
km_fit  <- survfit(Surv(os_time_days, os_event) ~ risk_group, data = dat)
km_plot <- ggsurvplot(
  km_fit, data = dat, pval = TRUE, risk.table = TRUE,
  xlab = "Days", ylab = "Overall survival probability",
  palette = c("#2C7FB8", "#D7301F"),
  title = "Gene Risk Score — Overall Cohort"
)

ggsave("results/km_overall_risk_groups.png", plot = km_plot$plot, width = 7, height = 5, dpi = 300)

# ── Cytogenetic subgroup KM plots ─────────────────────────────────────────────
subgroup_labels <- list(
  Favorable    = "Gene Risk Score within Favorable AML",
  Intermediate = "Gene Risk Score within Intermediate/Normal AML",
  Poor         = "Gene Risk Score within Poor AML"
)

for (group in names(subgroup_labels)) {
  sub <- dat |> filter(cytogenetic_risk == group)

  if (nrow(sub) > 5 && length(unique(sub$risk_group)) == 2) {
    km_sub  <- survfit(Surv(os_time_days, os_event) ~ risk_group, data = sub)
    km_plot_sub <- ggsurvplot(
      km_sub, data = sub, pval = TRUE, risk.table = TRUE,
      xlab = "Time (years)", ylab = "Overall Survival",
      palette = c("#2C7FB8", "#D7301F"),
      title   = subgroup_labels[[group]],
      xscale  = 365.25, break.time.by = 365.25
    )

    out_file <- paste0("results/km_", tolower(group), "_cytogenetic.png")
    ggsave(out_file, plot = km_plot_sub$plot, width = 7, height = 6, dpi = 300)
    cat("Saved:", out_file, "\n")

    # Cox model within subgroup
    subgroup_cox <- coxph(Surv(os_time_days, os_event) ~ transcriptomic_risk, data = sub)
    fwrite(
      tidy(subgroup_cox, exponentiate = TRUE, conf.int = TRUE),
      paste0("results/cox_", tolower(group), "_cytogenetic_subgroup.csv")
    )
  }
}
