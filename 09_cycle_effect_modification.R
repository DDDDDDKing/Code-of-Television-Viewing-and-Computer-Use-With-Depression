#!/usr/bin/env Rscript
source(file.path("00_analysis_setup.R"))

out <- list()
for (exp_group in c("TV_group", "CP_group")) {
  exp_label <- ifelse(exp_group == "TV_group", "TV/video viewing", "Computer use")
  hours_var <- ifelse(exp_group == "TV_group", "TV_hours", "CP_hours")
  needed <- unique(c("depression", exp_group, hours_var, model3_covars,
                     "WTMEC2YR", "sdmvpsu", "sdmvstra", "Year"))
  dd <- prepare_data(main_data, needed)
  dd$exp_cat <- factor(dd[[exp_group]], levels = 1:4)
  des <- make_design(dd)
  rhs <- paste(model3_covars, collapse = " + ")
  fit_cat_int <- svyglm(as.formula(paste("depression ~ exp_cat * Year +", rhs)),
                        des, family = quasibinomial())
  p_cat <- regTermTest(fit_cat_int, ~exp_cat:Year)$p
  fit_cont_int <- svyglm(as.formula(paste("depression ~", hours_var, "* Year +", rhs)),
                         des, family = quasibinomial())
  p_cont <- regTermTest(fit_cont_int,
                        as.formula(paste0("~", hours_var, ":Year")))$p

  for (yr in levels(dd$Year)) {
    one <- fit_category(main_data[main_data$Year == yr, ], exp_group)
    hi <- one$table[one$table$group == 4, ]
    out[[length(out) + 1]] <- data.frame(
      exposure = exp_label, cycle = yr, contrast = ">=5 vs none/<1 h/day",
      OR = hi$OR, CI_low = hi$CI_low, CI_high = hi$CI_high,
      p_value = hi$p_value, n = nrow(one$data), cases = sum(one$data$depression == 1),
      p_interaction_categorical = p_cat, p_interaction_continuous = p_cont
    )
  }
}
res <- do.call(rbind, out)
write_result(res, "cycle_effect_modification.csv")
