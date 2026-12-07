#!/usr/bin/env Rscript
source(file.path("00_analysis_setup.R"))
suppressPackageStartupMessages(library(Hmisc))

needed <- unique(c("depression", "TV_hours", "CP_hours", model3_covars,
                   "WTMEC2YR", "sdmvpsu", "sdmvstra", "Year"))
dd0 <- prepare_data(main_data, needed)
base_des <- make_design(dd0)

make_rcs <- function(exposure, stem) {
  x <- dd0[[exposure]]
  q <- svyquantile(as.formula(paste0("~", exposure)), base_des,
                   quantiles = c(.05, .35, .65, .95), ci = FALSE)
  knots <- unique(as.numeric(q[[exposure]]))
  if (length(knots) < 4) {
    knots <- unique(as.numeric(quantile(x, c(.05, .35, .65, .95), na.rm = TRUE)))
  }
  stopifnot(length(knots) == 4)

  B <- rcspline.eval(x, knots = knots, inclx = TRUE)
  bn <- paste0(stem, "_rcs", seq_len(ncol(B)))
  dd <- dd0
  dd[bn] <- B
  des <- make_design(dd)
  fit <- svyglm(
    as.formula(paste("depression ~", paste(c(bn, model3_covars), collapse = " + "))),
    des, family = quasibinomial()
  )
  p_overall <- regTermTest(fit, as.formula(paste("~", paste(bn, collapse = " + "))))$p
  p_nonlinear <- regTermTest(fit, as.formula(paste("~", paste(bn[-1], collapse = " + "))))$p

  grid <- seq(0, 5, length.out = 201)
  Bg <- rcspline.eval(grid, knots = knots, inclx = TRUE)
  Bref <- rcspline.eval(0.5, knots = knots, inclx = TRUE)
  typical <- lapply(model3_covars, function(v) {
    if (is.factor(dd[[v]])) factor(names(sort(table(dd[[v]]), decreasing = TRUE))[1], levels = levels(dd[[v]]))
    else median(dd[[v]], na.rm = TRUE)
  })
  names(typical) <- model3_covars
  typical <- as.data.frame(typical)
  newdata <- typical[rep(1, length(grid)), , drop = FALSE]
  newdata[bn] <- Bg
  refdata <- typical
  refdata[bn] <- matrix(Bref, nrow = 1)

  mm <- model.matrix(delete.response(terms(fit)), newdata)
  mm_ref <- model.matrix(delete.response(terms(fit)), refdata)
  b <- coef(fit)
  keep <- !is.na(b)
  b <- b[keep]
  V <- vcov(fit)[keep, keep, drop = FALSE]
  contrast <- mm[, names(b), drop = FALSE] -
    matrix(mm_ref[, names(b)], nrow = nrow(mm), ncol = length(b), byrow = TRUE)
  eta <- as.vector(contrast %*% b)
  se <- sqrt(pmax(0, rowSums((contrast %*% V) * contrast)))
  curve <- data.frame(
    exposure = exposure, hours = grid, OR = exp(eta),
    CI_low = exp(eta - 1.96 * se), CI_high = exp(eta + 1.96 * se),
    reference_hours = 0.5
  )
  write_result(curve, paste0("dose_response_estimates_", stem, ".csv"))

  data.frame(exposure = exposure, n = nrow(dd),
             knots = paste(knots, collapse = ";"), reference_hours = 0.5,
             p_overall = p_overall, p_nonlinear = p_nonlinear)
}

results <- rbind(make_rcs("TV_hours", "TV"), make_rcs("CP_hours", "CP"))
write_result(results, "dose_response_tests.csv")
