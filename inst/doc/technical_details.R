## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## -----------------------------------------------------------------------------
library(rmedsem)

fit <- lavaan::sem("read ~ a * math
                    science ~ b * read + c * math
                    indirect := a * b
                    total := a * b + c", data = hsbdemo)
out <- rmedsem(fit, indep = "math", med = "read", dep = "science",
               inference = c("sobel", "delta"))
std <- lavaan::standardizedSolution(fit)
std[std$op == ":=", c("lhs", "est.std", "se", "ci.lower", "ci.upper")]
rbind(indirect = out$delta[c("coef", "se", "lower", "upper")],
      total = out$total.effect[c("coef", "se", "lower", "upper")])

