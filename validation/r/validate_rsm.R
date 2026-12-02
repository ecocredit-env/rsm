# Cross-check RSM Studio against the R package 'rsm' (Lenth).
#
# Run from the repository root:
#   install.packages(c("rsm", "jsonlite"))
#   source("validation/r/validate_rsm.R")
#
# The script compares rsm's second-order fits with the reference values in
# validation/reference/ (the same values the RSM Studio test suite checks),
# and prints PASS or FAIL for each quantity.

library(rsm)
library(jsonlite)

tol <- 1e-6
check <- function(label, r_value, ref_value) {
  ok <- abs(r_value - ref_value) <= tol * max(1, abs(ref_value))
  cat(sprintf("%-4s %-55s R: %-14.8g reference: %-14.8g\n", if (ok) "PASS" else "FAIL", label, r_value, ref_value))
  invisible(ok)
}

compare <- function(label, fit, ref) {
  s <- summary(fit)
  # rsm orders second-order coefficients as FO, TWI, PQ -- the same order RSM Studio uses
  b <- unname(coef(fit))
  for (j in seq_along(b)) check(sprintf("%s coefficient %s", label, ref$terms[j]), b[j], ref$coef[j])
  check(paste(label, "R-squared"), s$r.squared, ref$R2)
  check(paste(label, "adjusted R-squared"), s$adj.r.squared, ref$adjR2)
  check(paste(label, "model F-value"), unname(s$fstatistic[1]), ref$fM)
  lof <- s$lof
  rn <- rownames(lof)
  i_lof <- grep("Lack of fit", rn)
  i_pe <- grep("Pure error", rn)
  if (length(i_lof) == 1 && !is.null(ref$fLOF)) {
    check(paste(label, "lack-of-fit F-value"), lof[i_lof, "F value"], ref$fLOF)
    check(paste(label, "lack-of-fit p-value"), lof[i_lof, "Pr(>F)"], ref$pLOF)
    check(paste(label, "pure-error SS"), lof[i_pe, "Sum Sq"], ref$SSpe)
  }
}

cat("R version:", R.version.string, " rsm version:", as.character(packageVersion("rsm")), "\n\n")

# 1. Textbook two-factor CCD (coded units)
m <- read.csv("validation/datasets/montgomery_ccd.csv", check.names = FALSE)
d1 <- data.frame(x1 = m$x1, x2 = m$x2, y = m[["Yield (%)"]])
ref1 <- fromJSON("validation/reference/montgomery_ccd.json", simplifyVector = TRUE)
compare("Textbook CCD", rsm(y ~ SO(x1, x2), data = d1), ref1$quadratic)

# 2. Briquette Box-Behnken design, six responses (coded units)
b <- read.csv("validation/datasets/briquette_bbd.csv", check.names = FALSE, fileEncoding = "UTF-8-BOM")
d2 <- data.frame(x1 = (b[[4]] - 500) / 350, x2 = (b[[5]] - 15) / 5, x3 = (b[[6]] - 3) / 3)
ref2 <- fromJSON("validation/reference/briquette_bbd.json", simplifyVector = TRUE)
for (k in 7:ncol(b)) {
  name <- names(b)[k]
  d2$y <- b[[k]]
  compare(name, rsm(y ~ SO(x1, x2, x3), data = d2), ref2$responses[[name]]$quadratic)
}

# 3. Synthetic rotatable CCD (coded units)
s <- read.csv("validation/datasets/synthetic_ccd3.csv")
ref3 <- fromJSON("validation/reference/synthetic_ccd3.json", simplifyVector = TRUE)
compare("Synthetic CCD", rsm(y ~ SO(A, B, C), data = s), ref3$quadratic)
