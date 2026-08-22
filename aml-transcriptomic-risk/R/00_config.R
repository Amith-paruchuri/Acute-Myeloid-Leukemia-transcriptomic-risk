set.seed(26062026)
options(stringsAsFactors = FALSE)

required <- c(
  "data.table", "dplyr", "tibble", "survival",
  "glmnet", "survminer", "broom", "ggplot2"
)

missing <- required[
  !vapply(required, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing) > 0) {
  stop("Install missing packages: ", paste(missing, collapse = ", "))
}

dir.create("results", showWarnings = FALSE)
