#!/usr/bin/env Rscript
# Numerical regression test: re-runs step 1 + step 2 on the bundled example data and compares with
# the stored results in tests/reference/ (single-variant tests with and without the sparse GRM,
# --is_fastTest, and a set-based test). Catches any unintended change in BETA, SE, Tstat, variance
# or p-values. After an INTENDED change, regenerate with tests/make_reference.R and explain in NEWS.md.
# Tolerance: relative 1e-4 on BETA/SE/Tstat/var, 1e-4 absolute on -log10 p (allows BLAS/platform noise).
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
source(file.path(repo, "tests", "reference_cases.R"))
res <- run_reference_cases()
pcols <- c("p.value", "Pvalue", "Pvalue_Burden", "Pvalue_SKAT", "Pvalue_cond", "Pvalue_Burden_cond", "Pvalue_SKAT_cond")
for (n in names(res)) {
  f <- file.path(repo, "tests", "reference", paste0(n, ".tsv"))
  if (!file.exists(f)) { expect(n, FALSE, "no reference file; run tests/make_reference.R"); next }
  ref <- read.table(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE); new <- res[[n]]
  same_shape <- identical(dim(ref), dim(new)) && identical(names(ref), names(new))
  if (!same_shape) { expect(n, FALSE, sprintf("shape %s vs reference %s", paste(dim(new), collapse = "x"), paste(dim(ref), collapse = "x"))); next }
  worst <- 0; worst_col <- ""
  for (cn in names(ref)) {
    if (!is.numeric(ref[[cn]])) { if (!identical(as.character(ref[[cn]]), as.character(new[[cn]]))) { worst <- Inf; worst_col <- cn }; next }
    d <- if (cn %in% pcols) { ok <- !is.na(ref[[cn]]) & !is.na(new[[cn]]); if (any(ok)) max(abs(log10(new[[cn]][ok]) - log10(ref[[cn]][ok])), 0) else 0 }
         else if (cn %in% c("POS", "AC_Allele2", "MAC")) max(abs(new[[cn]] - ref[[cn]]), na.rm = TRUE)
         else max_rel(new[[cn]], ref[[cn]])
    if (is.finite(d) && d > worst || !is.finite(d)) { worst <- d; worst_col <- cn }
  }
  expect(n, worst < 1e-4, sprintf("%d rows, worst diff %.2g in %s", nrow(ref), worst, worst_col))
}
finish()
