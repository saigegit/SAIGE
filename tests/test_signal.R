#!/usr/bin/env Rscript
# Tests with real signal (all other tests use null data). Phenotypes are simulated from the bundled
# genotypes with known effects (see sim_signal() in helpers.R): four single causal variants of different
# allele counts, plus a rare-variant burden effect in GENE1. For a quantitative and a binary trait it checks:
#  * the causal variants are detected (p < 1e-3) by the default run, the full test and the sparse-GRM run;
#  * the effect estimates are within 3 SE of the simulated effects;
#  * p-values are on the same scale as an ordinary regression (lm / glm, same covariates) to within 2.5 in -log10 p
#    (not tighter: the ordinary regression ignores relatedness, which SAIGE models);
#  * the automatic fast test equals the full covariate-adjusted test at every screened variant (p < 0.04),
#    which now includes strongly associated variants, and the dense oracle still matches the variance and Tstat;
#  * results do not depend on which allele is ALT: the same analysis on the REF/ALT-swapped VCF (every causal variant
#    becomes ALT-major) gives identical |BETA|, SE, Tstat, variance and p-values (guards the --is_noadjCov bug);
#  * the set-based (burden/SKAT) test with the sparse GRM detects the rare-variant burden effect.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
sg <- sim_signal()
swp <- swap_vcf()
cat(sprintf("causal variants (POS/AC): %s; rare burden variants: %d, carriers: %d\n",
            paste(sprintf("%d/%d", sg$causal$POS, sg$causal$AC), collapse = ", "), length(sg$rare_pos), sg$rare_burden_carriers))
dat <- read.table(sg$path, header = TRUE, stringsAsFactors = FALSE); v <- read_vcf_dosage()
cols <- c("BETA", "SE", "Tstat", "var", "p.value")
for (tr in c("quantitative", "binary")) {
  cat(tr, "\n")
  p <- file.path(tmpdir, tr); step1(tr, p, pheno = sg$path)
  d <- step2(p, paste0(p, ".def.txt")); f <- step2(p, paste0(p, ".full.txt"), "--is_noadjCov=FALSE")
  ps <- file.path(tmpdir, paste0("sp_", tr)); step1(tr, ps, sparse = TRUE, pheno = sg$path)
  s <- step2(ps, paste0(ps, ".txt"), "", sparse = TRUE)
  k <- match(sg$causal$POS, d$POS); truth <- sg$causal[[paste0("beta_", tr)]]
  for (nm in c("d", "f", "s")) {
    r <- get(nm); lab <- c(d = "default", f = "full test", s = "sparse GRM")[[nm]]
    expect(sprintf("%s: causal variants detected (p < 1e-3)", lab), all(r$p.value[k] < 1e-3), sprintf("max p %.2g", max(r$p.value[k])))
    z <- (r$BETA[k] - truth) / r$SE[k]
    expect(sprintf("%s: BETA within 3 SE of the simulated effect", lab), all(abs(z) < 3), sprintf("max |z| %.2f", max(abs(z))))
  }
  reg <- sapply(sg$causal$POS, function(pos) {
    g <- as.numeric(dosage(unlist(v[as.integer(v$POS) == pos, ][1, as.character(dat$IID)]))); y <- dat[[paste0("y_", tr)]]
    dd <- cbind(dat, g = g)
    (if (tr == "binary") summary(glm(y ~ x1 + factor(x2) + g, data = dd, family = binomial))$coef["g", 4]
     else summary(lm(y ~ x1 + factor(x2) + g, data = dd))$coef["g", 4]) })
  for (nm in c("d", "s")) { r <- get(nm)
    expect(sprintf("%s p-values are on the scale of plain regression", c(d = "default", s = "sparse GRM")[[nm]]),
           max_dlogp(r$p.value[k], reg) < 2.5, sprintf("max |d log10 p| %.2f", max_dlogp(r$p.value[k], reg))) }
  scr <- f$p.value < 0.04 & (tr != "binary" | (f$AC_Allele2 > 4 & f$AC_Allele2 < 1996))
  dif <- max(sapply(cols, function(c) max_rel(d[[c]][scr], f[[c]][scr])))
  expect(sprintf("automatic fast test == full test at %d screened variants", sum(scr)), sum(scr) >= 8 && dif < 1e-6, sprintf("max rel diff %.2g", dif))
  ref <- oracle_nosparse(p, f, tr)
  expect("full test matches the dense oracle (variance, Tstat)", max(max_rel(f$var, ref[, "var"]), max_rel(f$Tstat, ref[, "Tstat"])) < 1e-4,
         sprintf("max rel diff %.2g", max(max_rel(f$var, ref[, "var"]), max_rel(f$Tstat, ref[, "Tstat"]))))
  dsw <- step2(p, paste0(p, ".swapped.txt"), vcf = swp)
  m <- match(d$POS, dsw$POS); dsw <- dsw[m, ]
  sw <- max(max_rel(abs(dsw$BETA), abs(d$BETA)), max_rel(dsw$SE, d$SE), max_rel(abs(dsw$Tstat), abs(d$Tstat)), max_rel(dsw$var, d$var))
  expect("results identical on the REF/ALT-swapped VCF (causal variants ALT-major)", !anyNA(m) && sw < 1e-6 && max_dlogp(dsw$p.value, d$p.value) < 1e-6,
         sprintf("max rel diff %.2g, max |d log10 p| %.2g", sw, max_dlogp(dsw$p.value, d$p.value)))
  if (tr == "binary") expect("SPA was used for the causal variants", all(d$Is.SPA[k] %in% c("true", TRUE)))
  # set-based test with the sparse GRM
  o <- file.path(tmpdir, paste0("region_", tr, ".txt"))
  sh(sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT",
    "--chrom=1 --minMAF=0 --minMAC=0.5 --GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt'",
    "--sparseGRMFile='%s' --sparseGRMSampleIDFile='%s.sampleIDs.txt' --groupFile='%s/group_new_chrposa1a2.txt'",
    "--annotation_in_groupTest='lof,missense;lof,missense;lof;synonymous' --maxMAF_in_groupTest=0.0001,0.001,0.01",
    "--LOCO=FALSE --SAIGEOutputFile='%s' > '%s.log' 2>&1"), repo, vcf_file, vcf_file, ps, ps, sparse_grm, sparse_grm, inp, o, o))
  rg <- read.table(o, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  cat("  region results (GENE1):\n"); print(rg[rg$Region == "GENE1", c("Group", "max_MAF", "Pvalue", "Pvalue_Burden", "Pvalue_SKAT", "BETA_Burden", "MAC")], digits = 3)
  best <- rg[rg$Region == "GENE1" & rg$Group == "missense;lof" & rg$max_MAF == 0.01, ]
  expect("burden effect detected in GENE1 (missense;lof, MAF < 0.01): Pvalue_Burden < 1e-3", nrow(best) == 1 && best$Pvalue_Burden < 1e-3,
         sprintf("p %.2g", best$Pvalue_Burden))
  expect("burden effect has the simulated (positive) sign", nrow(best) == 1 && best$BETA_Burden > 0)
  other <- rg[rg$Region != "GENE1", ]
  expect("no signal in other genes (p > 1e-3)", all(other$Pvalue_Burden > 1e-3, na.rm = TRUE) || nrow(other) == 0)
}
finish()
