## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## ----setup--------------------------------------------------------------------
library(rmedsem)

## -----------------------------------------------------------------------------
lm_mediation <- function(data, x, m, y) {
  structure(list(data = data[, c(x, m, y)],
                 formulas = list(reformulate(x, m), reformulate(c(x, m), y))),
            class = "lm_mediation")
}

fit <- lm_mediation(hsbdemo, x = "math", m = "read", y = "science")

## -----------------------------------------------------------------------------
med_structure.lm_mediation <- function(mod, ...) {
  paths <- do.call(rbind, lapply(mod$formulas, function(f)
    data.frame(lhs = all.vars(f)[1], rhs = all.vars(f)[-1])))
  list(package = "stats (lm)", vars = unique(c(paths$lhs, paths$rhs)),
       paths = paths)
}

## -----------------------------------------------------------------------------
med_estimates.lm_mediation <- function(mod, paths, standardized = TRUE, ...) {
  data <- if (standardized) as.data.frame(scale(mod$data)) else mod$data
  fits <- lapply(mod$formulas, lm, data = data)
  # the regression in which each path is estimated
  eq <- match(paths$lhs, vapply(mod$formulas, \(f) all.vars(f)[1], ""))
  coef <- do.call(rbind, lapply(seq_len(nrow(paths)), function(i) {
    tab <- summary(fits[[eq[i]]])$coefficients
    data.frame(lhs = paths$lhs[i], rhs = paths$rhs[i],
               est = tab[paths$rhs[i], "Estimate"],
               se = tab[paths$rhs[i], "Std. Error"],
               pvalue = tab[paths$rhs[i], "Pr(>|t|)"])
  }))
  V <- matrix(0, nrow(paths), nrow(paths))
  for (i in seq_len(nrow(paths)))
    for (j in seq_len(nrow(paths)))
      if (eq[i] == eq[j])
        V[i, j] <- vcov(fits[[eq[i]]])[paths$rhs[i], paths$rhs[j]]
  list(coef = coef, vcov = V, standardized = standardized)
}

## -----------------------------------------------------------------------------
.S3method("med_structure", "lm_mediation", med_structure.lm_mediation)
.S3method("med_estimates", "lm_mediation", med_estimates.lm_mediation)

## -----------------------------------------------------------------------------
set.seed(1)
out <- rmedsem(fit, indep = "math", med = "read", dep = "science")
out

## -----------------------------------------------------------------------------
summary(out)
confint(out)

## -----------------------------------------------------------------------------
mod <- lavaan::sem("read ~ math\nscience ~ read + math", data = hsbdemo)
set.seed(1)
out.lavaan <- rmedsem(mod, indep = "math", med = "read", dep = "science")
coef(out.lavaan)
coef(out)
c(lavaan = out.lavaan$delta[["se"]], lm = out$delta[["se"]])

## -----------------------------------------------------------------------------
med_nobs.lm_mediation <- function(mod) nrow(mod$data)
.S3method("med_nobs", "lm_mediation", med_nobs.lm_mediation)

## -----------------------------------------------------------------------------
med_draws.lm_mediation <- function(mod, paths, standardized = TRUE,
                                   nboot = 500, ...) {
  draws <- t(replicate(nboot, {
    boot <- mod
    boot$data <- mod$data[sample(nrow(mod$data), replace = TRUE), ]
    med_estimates(boot, paths, standardized)$coef$est
  }))
  attr(draws, "type") <- "bootstrap"
  draws
}
.S3method("med_draws", "lm_mediation", med_draws.lm_mediation)

## -----------------------------------------------------------------------------
set.seed(1)
rmedsem(fit, indep = "math", med = "read", dep = "science", nboot = 200,
        approach = "zlc", effect.size = NULL)

## -----------------------------------------------------------------------------
med_test_qb <- function(effect, est, draws, level, R = 5000, ...) {
  theta <- mvtnorm::rmvnorm(R, mean = est$coef, sigma = est$vcov)
  colnames(theta) <- names(est$coef)
  samples <- effect$fun(theta)
  ci <- quantile(samples, c((1 - level) / 2, 1 - (1 - level) / 2))
  c(coef = mean(samples), se = sd(samples),
    pval = min(1, 2 * min(mean(samples > 0), mean(samples < 0))),
    lower = ci[[1]], upper = ci[[2]])
}
attr(med_test_qb, "interval") <- "percentile"

## -----------------------------------------------------------------------------
set.seed(1)
out_qb <- rmedsem(mod, indep = "math", med = "read", dep = "science",
                  inference = list("sobel", "delta", qb = med_test_qb))
out_qb

## -----------------------------------------------------------------------------
set.seed(1)
as.data.frame(rmedsem(fit, indep = "math", med = "read", dep = "science",
                      inference = list("sobel", "delta", qb = med_test_qb)))

