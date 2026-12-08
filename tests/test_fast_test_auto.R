#!/usr/bin/env Rscript
# Behaviour of --is_fastTest / --is_noadjCov when no sparse GRM is given (SAIGE 1.5.3).
#  * with --is_noadjCov=TRUE (command-line default) step 2 turns --is_fastTest on by itself and says so;
#  * the automatic run is identical to an explicit --is_fastTest=TRUE run;
#  * variants that pass the screen (p < 0.05) get exactly the full covariate-adjusted results;
#    for binary traits variants with MAC <= 4 (exact test) are excluded from this comparison;
#  * with --is_noadjCov=FALSE the fast test is not used and no message is printed.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
cols <- c("BETA", "SE", "Tstat", "var", "p.value")
for (tr in c("binary", "quantitative")) {
  cat(tr, "\n")
  p <- file.path(tmpdir, tr); step1(tr, p)
  d <- step2(p, paste0(p, ".def.txt"))
  e <- step2(p, paste0(p, ".exp.txt"), "--is_fastTest=TRUE")
  f <- step2(p, paste0(p, ".full.txt"), "--is_noadjCov=FALSE")
  logtxt <- function(o) paste(readLines(paste0(o, ".log")), collapse = "\n")
  expect("auto-enable message printed", grepl("is_fastTest is set to TRUE", logtxt(paste0(p, ".def.txt")), fixed = TRUE))
  expect("no message with --is_noadjCov=FALSE", !grepl("is_fastTest is set to TRUE", logtxt(paste0(p, ".full.txt")), fixed = TRUE))
  expect("automatic == explicit --is_fastTest=TRUE", identical(d[, cols], e[, cols]))
  scr <- f$p.value < 0.04 & (tr != "binary" | f$AC_Allele2 > 4 & f$AC_Allele2 < 2 * 1000 - 4)
  expect(sprintf("screened variants (%d) == full test", sum(scr)), sum(scr) >= 3 && all(sapply(cols, function(c) max_rel(d[[c]][scr], f[[c]][scr])) < 1e-6),
         sprintf("max rel diff %.2g", max(sapply(cols, function(c) max_rel(d[[c]][scr], f[[c]][scr])))))
  ns <- f$p.value > 0.2
  expect("non-screened variants keep the no-adjustment result (differs from full)", sum(ns) > 10 && max_rel(d$var[ns], f$var[ns]) > 1e-4)
  expect("no NA p-values", !anyNA(d$p.value))
}
finish()
