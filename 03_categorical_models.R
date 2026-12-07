#!/usr/bin/env Rscript

# Survey-weighted categorical exposure and trend models.

source(file.path("00_analysis_setup.R"))

model_sets <- list(
  "Model 1" = model1_covars,
  "Model 2" = model2_covars,
  "Model 3" = model3_covars
)

fit_main_table <- function(exposure_group, exposure_label) {
  out <- list()
  for (model_name in names(model_sets)) {
    covars <- model_sets[[model_name]]
    needed <- unique(c(
      "depression", exposure_group, covars,
      "WTMEC2YR", "sdmvpsu", "sdmvstra", "Year"
    ))
    dd <- prepare_data(main_data, needed)
    dd$exp_cat <- relevel(factor(dd[[exposure_group]], levels = 1:4), ref = "1")
    dd$exp_trend <- as.numeric(as.character(dd[[exposure_group]]))
    des <- make_design(dd)
    rhs <- paste(c("exp_cat", covars), collapse = " + ")
    rhs_trend <- paste(c("exp_trend", covars), collapse = " + ")
    fit <- svyglm(as.formula(paste("depression ~", rhs)),
                  des, family = quasibinomial())
    fit_trend <- svyglm(as.formula(paste("depression ~", rhs_trend)),
                        des, family = quasibinomial())

    vals <- vector("list", 4)
    vals[[1]] <- data.frame(group = 1L, OR = 1, CI_low = 1,
                            CI_high = 1, p_value = NA_real_)
    for (g in 2:4) {
      term <- paste0("exp_cat", g)
      vals[[g]] <- cbind(data.frame(group = g),
                         or_row(coef(fit)[term], sqrt(vcov(fit)[term, term])))
    }
    estimates <- do.call(rbind, vals)
    trend_beta <- coef(fit_trend)["exp_trend"]
    trend_se <- sqrt(vcov(fit_trend)["exp_trend", "exp_trend"])
    trend_p <- 2 * pnorm(-abs(trend_beta / trend_se))

    out[[model_name]] <- data.frame(
      exposure = exposure_label,
      model = model_name,
      n = nrow(dd),
      cases = sum(dd$depression == 1),
      estimates,
      p_trend = unname(trend_p),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, out)
}

results <- rbind(
  fit_main_table("TV_group", "TV/video viewing"),
  fit_main_table("CP_group", "Computer use")
)

exposure_vars <- c("TV/video viewing" = "TV_group", "Computer use" = "CP_group")
count_rows <- do.call(rbind, lapply(names(exposure_vars), function(label) {
    v <- exposure_vars[[label]]
    tab_n <- table(factor(main_data[[v]], levels = 1:4))
    tab_cases <- tapply(main_data$depression, factor(main_data[[v]], levels = 1:4), sum)
    data.frame(
      exposure = label,
      group = 1:4,
      n = as.integer(tab_n),
      cases = as.integer(tab_cases),
      stringsAsFactors = FALSE
    )
  }))

write_result(results, "categorical_models.csv")
write_result(count_rows, "categorical_case_counts.csv")
