## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## -----------------------------------------------------------------------------
library(rmedsem)

model <- "
  read ~ math
  science ~ read + math
"
fit <- lavaan::sem(model, data = hsbdemo)

## -----------------------------------------------------------------------------
out <- rmedsem(fit, indep = "math", med = "read", dep = "science", seed = 1)
summary(out)

## -----------------------------------------------------------------------------
out

## -----------------------------------------------------------------------------
coef(out)
confint(out)

## -----------------------------------------------------------------------------
out <- rmedsem(fit, indep = "math", med = "read", dep = "science",
               inference = c("sobel", "delta"), primary = "delta")
confint(out)

