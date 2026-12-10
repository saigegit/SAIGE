#!/usr/bin/env Rscript
# Independent check of the no-sparse-GRM score test against a dense calculation in R.
# For each variant: Tstat = g'(y-mu) adjusted for covariates (divided by tau1 for quantitative traits),
# var = g'Pg * tau1 * varianceRatio with P = W - WX(X'WX)^-1 X'W, W = mu(1-mu) (binary) or 1/tau1 (quantitative).
# Uses --is_noadjCov=FALSE (the full covariate-adjusted test) so the oracle is exact.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
for (tr in c("quantitative", "binary")) {
  cat(tr, "\n")
  p <- file.path(tmpdir, tr); step1(tr, p)
  r <- step2(p, paste0(p, ".txt"), "--is_noadjCov=FALSE")
  ref <- oracle_nosparse(p, r, tr)
  expect(paste(tr, "variance"), max_rel(r$var, ref[, "var"]) < 1e-4, sprintf("max rel diff %.2g, %d variants", max_rel(r$var, ref[, "var"]), nrow(r)))
  expect(paste(tr, "Tstat"), max_rel(r$Tstat, ref[, "Tstat"]) < 1e-4, sprintf("max rel diff %.2g", max_rel(r$Tstat, ref[, "Tstat"])))
  # p-value from the oracle score statistic (quantitative: no SPA, so the chi-square p must match)
  if (tr == "quantitative") {
    pref <- pchisq(ref[, "Tstat"]^2 / ref[, "var"], 1, lower.tail = FALSE)
    expect("quantitative p-value", max_dlogp(r$p.value, pref) < 1e-3, sprintf("max |d log10 p| %.2g", max_dlogp(r$p.value, pref)))
  }
}
finish()
