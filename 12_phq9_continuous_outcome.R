#!/usr/bin/env Rscript
source(file.path("00_analysis_setup.R"))

fit_linear_category <- function(data, exposure_group, covars, model_label) {
  needed <- unique(c("PHQ9_score", exposure_group, covars,
                     "WTMEC2YR", "sdmvpsu", "sdmvstra", "Year"))
  dd <- prepare_data(data, needed)
  dd$exp_cat <- factor(dd[[exposure_group]], levels = 1:4)
  fit <- svyglm(as.formula(paste("PHQ9_score ~ exp_cat +", paste(covars, collapse = " + "))),
                make_design(dd), family = gaussian())
  rows <- lapply(1:4, function(g) {
    if (g == 1) return(data.frame(group = g, beta = 0, CI_low = 0, CI_high = 0, p_value = NA_real_))
    term <- paste0("exp_cat", g)
    b <- coef(fit)[term]
    se <- sqrt(vcov(fit)[term, term])
    data.frame(group = g, beta = b, CI_low = b - qnorm(.975) * se,
               CI_high = b + qnorm(.975) * se,
               p_value = 2 * pnorm(-abs(b / se)))
  })
  tab <- do.call(rbind, rows)
  tab$model <- model_label
  tab$n <- nrow(dd)
  tab
}

score_name <- if ("PHQ9_TOTAL" %in% names(main_data)) "PHQ9_TOTAL" else if ("PHQ9_score" %in% names(main_data)) "PHQ9_score" else if ("PHQ9" %in% names(main_data)) "PHQ9" else NA
if (is.na(score_name)) stop("PHQ-9 total score variable not found")
if (score_name != "PHQ9_score") main_data$PHQ9_score <- main_data[[score_name]]

out <- list()
models <- list("Model 1" = model1_covars, "Model 2" = model2_covars, "Model 3" = model3_covars)
for (exp_group in c("TV_group", "CP_group")) {
  exp_label <- ifelse(exp_group == "TV_group", "TV/video viewing", "Computer use")
  for (m in names(models)) {
    z <- fit_linear_category(main_data, exp_group, models[[m]], m)
    z$exposure <- exp_label
    out[[length(out) + 1]] <- z
  }
}
long <- do.call(rbind, out)
long$group_label <- group_labels[as.character(long$group)]
write_result(long, "phq9_continuous.csv")
