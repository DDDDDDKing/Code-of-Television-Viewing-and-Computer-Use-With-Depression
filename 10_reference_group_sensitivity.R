#!/usr/bin/env Rscript
source(file.path("00_analysis_setup.R"))

out <- list()
for (spec in list(c("TV_group", "TV", "TV/video viewing"),
                  c("CP_group", "CP", "Computer use"))) {
  exp_group <- spec[1]
  raw_var <- spec[2]
  exp_label <- spec[3]

  primary <- fit_category(main_data, exp_group, reference = 1)
  no_zero <- fit_category(main_data[main_data[[raw_var]] != 8, ], exp_group, reference = 1)
  alt <- fit_category(main_data, exp_group, reference = 2)
  fits <- list("Primary: none or <1 h/day" = primary,
               "Exclude zero-use: true <1 h/day" = no_zero,
               "Alternative reference: 1-2 h/day" = alt)
  for (nm in names(fits)) {
    z <- fits[[nm]]
    # Preserve the most policy-relevant high-exposure contrast.
    hi <- z$table[z$table$group == 4, ]
    out[[length(out) + 1]] <- data.frame(
      exposure = exp_label, reference_specification = nm,
      contrast = ">=5 h/day", OR = hi$OR, CI_low = hi$CI_low, CI_high = hi$CI_high,
      p_value = hi$p_value, n = nrow(z$data), cases = sum(z$data$depression == 1)
    )
  }
}
res <- do.call(rbind, out)
write_result(res, "reference_group_sensitivity.csv")
