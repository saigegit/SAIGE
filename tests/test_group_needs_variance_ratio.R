#!/usr/bin/env Rscript
# Regression test: set-based tests with a sparse GRM need the variance ratio file from step 1.
#
# Without --varianceRatioFile the variance ratio without GRM was set to -1 and used for every marker or mask with
# MAC > 20.5. Step 2 finished with exit code 0, but the Burden p-value was 1 with the wrong effect sign
# (--r.corr=1) and the SKAT-O p-values were NA. Step 2 must now stop with an error and write no results.
# The step 1 options printed in that error must work: with them step 1 writes a ratio file that step 2 accepts.
#
# Usage (SAIGE must be installed):  Rscript tests/test_group_needs_variance_ratio.R [path/to/repo]
.f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(.f)), "helpers.R"))

sg <- sim_signal()
pre <- file.path(tmpdir, "step1")
step1("quantitative", pre, sparse = TRUE, pheno = sg$path)

# Runs step 2 with the sparse GRM; returns the exit code, the log and the output files written.
# ratio: FALSE (no ratio file), TRUE (the file from step1()) or the path of a ratio file.
run <- function(name, extra, ratio) {
  out <- file.path(tmpdir, name); log <- file.path(tmpdir, paste0("log_", name))
  rc <- system(sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT",
    "--chrom=1 --minMAF=0 --minMAC=0.5 --GMMATmodelFile='%s.rda' --sparseGRMFile='%s'",
    "--sparseGRMSampleIDFile='%s.sampleIDs.txt' --LOCO=FALSE --SAIGEOutputFile='%s' %s %s > '%s' 2>&1"),
    repo, vcf_file, vcf_file, pre, sparse_grm, sparse_grm, out, extra,
    if (isFALSE(ratio)) "" else sprintf("--varianceRatioFile='%s'", if (isTRUE(ratio)) paste0(pre, ".varianceRatio.txt") else ratio), log))
  list(rc = rc, log = paste(readLines(log, warn = FALSE), collapse = "\n"), out = out,
       files = list.files(tmpdir, pattern = paste0("^", name)))
}
group <- sprintf(paste("--groupFile='%s/group_new_chrposa1a2.txt' --annotation_in_groupTest='lof,missense;lof'",
                       "--maxMAF_in_groupTest=0.01"), inp)

v <- read_vcf_dosage(); i <- which(as.integer(v$POS) == sg$causal$POS[1])[1]
cond <- sprintf("--condition='%s:%s:%s:%s'", v[i, 1], v$POS[i], v$REF[i], v$ALT[i])

cases <- c(burden = "--r.corr=1", skato = "--r.corr=0", conditional = paste("--r.corr=0", cond))
for (n in names(cases)) {
  cat("set-based test:", n, "\n")
  a <- run(paste0(n, "_noratio"), paste(group, cases[[n]]), ratio = FALSE)
  expect("without the ratio file: exit code is not 0", a$rc != 0, paste("exit", a$rc))
  expect("without the ratio file: the error says the variance ratio file is required",
         grepl("require the variance ratio file from step 1.*--varianceRatioFile", a$log))
  expect("without the ratio file: no output file is written", length(a$files) == 0, paste(a$files, collapse = " "))
  b <- run(paste0(n, "_ratio"), paste(group, cases[[n]]), ratio = TRUE)
  expect("with the ratio file: exit code 0", b$rc == 0, paste("exit", b$rc))
  if (b$rc == 0) {
    d <- read.table(b$out, header = TRUE, sep = "\t")
    p <- d$Pvalue_Burden[d$Region == "GENE1" & d$Group == "missense;lof"]
    expect("with the ratio file: the simulated GENE1 burden signal is found", length(p) == 1 && isTRUE(p < 1e-6), paste("p =", paste(p, collapse = " ")))
  }
}

cat("set-based test: ratio file given but it does not exist\n")
m <- run("missing_file", paste(group, "--r.corr=1"), ratio = file.path(tmpdir, "no_such_file.txt"))
expect("exit code is not 0", m$rc != 0, paste("exit", m$rc))
expect("the error names the file", grepl("no_such_file.txt does not exist", m$log, fixed = TRUE))
expect("no output file is written", length(m$files) == 0, paste(m$files, collapse = " "))

# Step 1 options printed in an error message of step 2 (the --name=TRUE/FALSE options before "The null model is not").
advice <- function(log) {
  a <- regmatches(log, regexpr("these options: [^\n]*?The null model is not", log, perl = TRUE))
  paste(regmatches(a, gregexpr("--[A-Za-z]+=(TRUE|FALSE)", a))[[1]], collapse = " ")
}
# Re-runs step 1 on a copy of the null model with the options `opts` added; returns the exit code.
pre2 <- file.path(tmpdir, "again")
again <- function(opts) system(sprintf(paste("Rscript '%s/extdata/step1_fitNULLGLMM.R' --plinkFile='%s' --phenoFile='%s'",
  "--phenoCol=y_quantitative --covarColList=x1,x2 --qCovarColList=x2 --sampleIDColinphenoFile=IID --traitType=quantitative",
  "--outputPrefix='%s' --nThreads=1 --LOCO=FALSE --sparseGRMFile='%s' --sparseGRMSampleIDFile='%s.sampleIDs.txt'",
  "--useSparseGRMtoFitNULL=TRUE %s > '%s.log' 2>&1"), repo, plink_prefix, sg$path, pre2, sparse_grm, sparse_grm, opts, pre2))
burden_p <- function(b) { d <- read.table(b$out, header = TRUE, sep = "\t"); d$Pvalue_Burden }
ratio2 <- paste0(pre2, ".varianceRatio.txt")

# Two errors: no ratio file, and a ratio file without ratios for the sparse GRM (step 1 without --useSparseGRMforVarRatio=TRUE).
no_sparse <- file.path(tmpdir, "no_sparse_rows.txt")
writeLines(grep("sparse", readLines(paste0(pre, ".varianceRatio.txt")), value = TRUE, invert = TRUE), no_sparse)
errors <- c("no ratio file", "no ratio for the sparse GRM")
for (k in 1:2) {
  cat("following the advice in the error message:", errors[k], "\n")
  unlink(ratio2); file.copy(paste0(pre, ".rda"), paste0(pre2, ".rda"), overwrite = TRUE); md5 <- tools::md5sum(paste0(pre2, ".rda"))
  if (k == 2) file.copy(no_sparse, ratio2)
  e <- run(paste0("stop", k), paste(group, "--r.corr=1"), ratio = if (k == 1) FALSE else ratio2)
  opts <- advice(e$log)
  expect("step 2 stops and prints step 1 options", e$rc != 0 && grepl("--useSparseGRMforVarRatio=TRUE", opts), opts)
  rc <- again(if (k == 1) opts else paste("--isCateVarianceRatio=TRUE", opts))   # case 2: the first step 1 run used this option
  expect("step 1 with these options: exit code 0", rc == 0, paste("exit", rc))
  expect("the null model file is not changed", tools::md5sum(paste0(pre2, ".rda")) == md5)
  b <- run(paste0("after", k), paste(group, "--r.corr=1"), ratio = ratio2)
  expect("step 2 with the new ratio file: exit code 0", b$rc == 0, paste("exit", b$rc))
  if (b$rc == 0) {
    p <- burden_p(b); p0 <- burden_p(list(out = file.path(tmpdir, "burden_ratio")))
    # The ratios are estimated from random markers, so the p-values agree closely but not exactly.
    expect("p-values agree with the usual step 1 (-log10 p within 1%)",
           length(p) == length(p0) && !anyNA(p) && all(abs(log10(p) - log10(p0)) <= 0.01 * pmax(1, -log10(p0))),
           sprintf("max diff. -log10 p %.2g", max(abs(log10(p) - log10(p0)))))
  }
}

cat("single-variant test with a sparse GRM\n")
s0 <- run("single_noratio", "", ratio = FALSE); s1 <- run("single_ratio", "", ratio = TRUE)
expect("without the ratio file: exit code 0", s0$rc == 0, paste("exit", s0$rc))
expect("with the ratio file: exit code 0", s1$rc == 0, paste("exit", s1$rc))
if (s0$rc == 0 && s1$rc == 0) {
  d0 <- read.table(s0$out, header = TRUE, sep = "\t"); d1 <- read.table(s1$out, header = TRUE, sep = "\t")
  expect("same variants, valid p-values", identical(d0$POS, d1$POS) && !anyNA(d0$p.value) && all(d0$var > 0))
  # The ratio only scales the variance: with ratio 1 the score is unchanged and the effect keeps its sign.
  expect("same score statistics and effect signs as with the ratio file",
         max_rel(d0$Tstat, d1$Tstat) < 1e-4 && all(sign(d0$BETA) == sign(d1$BETA)), sprintf("max rel. diff. Tstat %.2g", max_rel(d0$Tstat, d1$Tstat)))
}
finish()
