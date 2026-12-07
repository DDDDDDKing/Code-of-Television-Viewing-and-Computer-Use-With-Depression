#!/usr/bin/env Rscript
source(file.path("00_analysis_setup.R"))

# All models use the same N=20,147 complete-case sensitivity sample supplied by the user.
models <- list(
  "Model 3" = character(),
  "Model 3 + sleep duration" = "sleep_duration_hours",
  "Model 3 + employment status" = "employment_status_code",
  "Model 3 + sleep + employment" = c("sleep_duration_hours", "employment_status_code")
)

out <- list()
for (exp_group in c("TV_group", "CP_group")) {
  exp_label <- ifelse(exp_group == "TV_group", "TV/video viewing", "Computer use")
  for (m in names(models)) {
    fit <- fit_category(sensitivity_data, exp_group, extra_covars = models[[m]])
    hi <- fit$table[fit$table$group == 4, ]
    out[[length(out) + 1]] <- data.frame(
      exposure = exp_label, model = m, contrast = ">=5 vs none/<1 h/day",
      OR = hi$OR, CI_low = hi$CI_low, CI_high = hi$CI_high,
      p_value = hi$p_value, n = nrow(fit$data), cases = sum(fit$data$depression == 1)
    )
  }
}
res <- do.call(rbind, out)
write_result(res, "sleep_employment_sensitivity.csv")
