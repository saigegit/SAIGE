#!/usr/bin/env Rscript
# Conditional SPA (--condition), binary and survival traits, simulated data (no real data).
# Covers variants whose |Z| crosses the SPA cutoff (2) only after conditioning, so that the conditional test runs SPA
# although the unconditional test did not:
#   (a) p.value_c of the target does not depend on which variants were tested before it in the same run
#       (SPA inputs m1, tol1, NAmu, NAsigma, gNA, gNB, muNA, muNB used to be left uninitialized in that case);
#   (b) p.value_c equals an independent R saddlepoint calculation of the two-sided p-value from Tstat_c and var_c
#       (it used to be printed halved), cross-checked against SPAtest for the binary trait;
#   (c) the same for a survival trait (the conditional SPA used an uninitialized qinv_c).
# Binary only, in addition:
#   (d) a rare variant (MAC 3) whose unconditional p-value uses the exact test (ER) and whose conditional p-value uses
#       SPA (the ER path did not set the SPA inputs either): (a), plus a rerun with --max_MAC_for_ER=0 to show that
#       the default run took the exact-test path (p.value changes) and that p.value_c does not (same SPA inputs),
#       and p.value_c against the R SPA_fast;
#   (e) a common variant (fewer than half of the samples are non-carriers), so that step 2 uses the full SPA() rather
#       than SPA_fast for the conditional test, against the exact R SPA;
#   (f) p.value_c below the double range (written on the log scale, "x.yE-nnn"), on a separate simulated data set of
#       3,000 samples (simulated PLINK file for step 1), against the R SPA on the log scale.
# Genotypes are simulated for the bundled sample IDs and written to small VCFs; step 1 uses the bundled PLINK file
# (except (f)). Survival step 1 is run with --eventTimeBinSize (without it, step 1 stops with "object 'minEventTime'
# not found"). The R saddlepoint oracles (spa_two_sided, spa_fast_two_sided, oracle_spa_c) are in helpers.R.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
for (tool in c("bgzip", "tabix")) if (Sys.which(tool) == "") stop("required tool not found on PATH: ", tool)

d <- read.table(pheno_file, header = TRUE, stringsAsFactors = FALSE)
ids <- as.character(d$IID); n <- length(ids)

# --- simulated genotypes and phenotypes -----------------------------------------------------------------------
set.seed(20261221)
hap <- function(p) matrix(rbinom(2 * n, 1, p), n, 2)
th <- hap(0.08); dh <- hap(0.08)
G_T <- rowSums(th)                       # target
G_C <- rowSums(pmax(th, dh))             # conditioning variant: carries every target allele plus others (strong LD)
lp <- 0.3 * d$x1 + 1.5 * G_T - 1.5 * G_C # effect of T is masked marginally, visible given C
a0 <- uniroot(function(a) mean(plogis(a + lp)) - 0.1, c(-15, 5))$root
y_binary <- rbinom(n, 1, plogis(a0 + lp))                       # about 10% cases
tm <- rexp(n, 0.02 * exp(lp)); y_survival <- as.integer(tm <= 10); time <- pmin(tm, 10)
pheno <- file.path(tmpdir, "pheno_condspa.txt")
write.table(data.frame(IID = d$IID, x1 = d$x1, x2 = d$x2, y_binary = y_binary, y_survival = y_survival, time = time),
            pheno, sep = "\t", quote = FALSE, row.names = FALSE)
# preceding variants with strong associations (they run SPA, with SPA inputs different from the target's)
prec <- function(y) sapply(c(0.15, 0.2, 0.25, 0.3, 0.35), function(p) rbinom(n, 2, ifelse(y == 1, p, 0.04)))
P_bin <- prec(y_binary); P_surv <- prec(y_survival)
G_R <- integer(n); G_R[sample(which(y_binary == 1), 3)] <- 1L    # MAC 3, all carriers cases: ER, then SPA given C
# (e) common target T2 and conditioning variant C2, simulated given y_binary (drawn after everything above, so the
# variants above do not change): C2 is protective, T2 is in LD with C2 and associated with y_binary among
# non-C2 haplotypes, so the two cancel marginally and T2 is associated given C2. About 28% of samples carry no T2 allele.
ch2 <- matrix(rbinom(2 * n, 1, ifelse(y_binary == 1, 0.25, 0.45)), n, 2)
th2 <- ifelse(ch2 == 1, rbinom(2 * n, 1, 0.8), rbinom(2 * n, 1, ifelse(y_binary == 1, 0.4, 0.2)))
G_T2 <- rowSums(th2); G_C2 <- rowSums(ch2)

pos_P <- c(10, 20, 30, 40, 50); pos_R <- 200; pos_T <- 300; pos_T2 <- 400; pos_C <- 900; pos_C2 <- 950
cond <- sprintf("--condition=1:%d:A:C", pos_C)
write_vcf <- function(name, G, pos, sample_ids = ids) {
  f <- file.path(tmpdir, name)
  gt <- c("0/0", "0/1", "1/1")
  body <- vapply(seq_along(pos), function(j) paste(c("1", pos[j], sprintf("1:%d:A:C", pos[j]), "A", "C", ".", "PASS", ".", "GT",
                                                     gt[G[, j] + 1]), collapse = "\t"), "")
  writeLines(c("##fileformat=VCFv4.2", "##contig=<ID=1>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
               paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", sample_ids), collapse = "\t"), body), f)
  sh(sprintf("bgzip -f '%s'", f)); sh(sprintf("tabix -f -C -p vcf '%s.gz'", f))
  paste0(f, ".gz")
}
# PLINK .bed/.bim/.fam (SNP-major; 00 = 0, 10 = 1, 11 = 2 copies of the second allele) for step 1 of (f).
write_plink <- function(prefix, G, sample_ids) {
  nb <- ceiling(nrow(G) / 4); code <- c(0L, 2L, 3L)
  con <- file(paste0(prefix, ".bed"), "wb")
  writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)
  for (j in seq_len(ncol(G))) writeBin(as.raw(colSums(matrix(c(code[G[, j] + 1], integer(4 * nb - nrow(G))), 4) * c(1L, 4L, 16L, 64L))), con)
  close(con)
  write.table(data.frame(sample_ids, sample_ids, 0, 0, 0, -9), paste0(prefix, ".fam"), quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.table(data.frame(1, sprintf("snp%d", seq_len(ncol(G))), 0, 1000 * seq_len(ncol(G)), "A", "C"), paste0(prefix, ".bim"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

step1_surv <- function(prefix) {
  sh(sprintf(paste("Rscript '%s/extdata/step1_fitNULLGLMM.R' --plinkFile='%s' --phenoFile='%s'",
    "--phenoCol=y_survival --eventTimeCol=time --eventTimeBinSize=0.5 --covarColList=x1,x2 --qCovarColList=x2 --sampleIDColinphenoFile=IID",
    "--traitType=survival --outputPrefix='%s' --nThreads=1 --LOCO=FALSE --isCateVarianceRatio=FALSE",
    "--IsOverwriteVarianceRatioFile=TRUE > '%s.log' 2>&1"), repo, plink_prefix, pheno, prefix, prefix))
}
zstat <- function(r) abs(r$Tstat) / sqrt(r$var)
zstat_c <- function(r) abs(r$Tstat_c) / sqrt(r$var_c)
fmt_o <- function(o) paste(names(o), signif(o, 5), sep = "=", collapse = ", ")

for (tr in c("binary", "survival")) {
  cat("\n==", tr, "==\n")
  p <- file.path(tmpdir, paste0("condspa_", tr))
  if (tr == "binary") step1("binary", p, pheno = pheno) else step1_surv(p)
  P <- if (tr == "binary") P_bin else P_surv
  # run A: target first (nothing tested before it); run B: five associated variants (and, binary, R) before it
  if (tr == "binary") {
    vA <- write_vcf("A_bin.vcf", cbind(G_T, G_C), c(pos_T, pos_C))
    vR <- write_vcf("R_bin.vcf", cbind(G_R, G_C), c(pos_R, pos_C))
    vB <- write_vcf("B_bin.vcf", cbind(P, G_R, G_T, G_C), c(pos_P, pos_R, pos_T, pos_C))
  } else {
    vA <- write_vcf("A_surv.vcf", cbind(G_T, G_C), c(pos_T, pos_C))
    vB <- write_vcf("B_surv.vcf", cbind(P, G_T, G_C), c(pos_P, pos_T, pos_C))
  }
  rA <- step2(p, file.path(tmpdir, paste0("A_", tr, ".txt")), cond, vcf = vA)
  rB <- step2(p, file.path(tmpdir, paste0("B_", tr, ".txt")), cond, vcf = vB)
  tA <- rA[rA$POS == pos_T, ]; tB <- rB[rB$POS == pos_T, ]
  cat(sprintf("target: |Z| %.3f, |Z_c| %.3f, p.value_c run A %s, run B %s\n", zstat(tA), zstat_c(tA),
              format(tA$p.value_c, digits = 7), format(tB$p.value_c, digits = 7)))
  # design checks: the target crosses the cutoff only after conditioning; the preceding variants run SPA
  expect(paste(tr, "design: target |Z| < 2 and conditional |Z_c| > 2"), nrow(tA) == 1 && zstat(tA) < 2 && zstat_c(tA) > 2)
  pB <- rB[rB$POS %in% pos_P, ]
  expect(paste(tr, "design: preceding variants have |Z| > 2"), nrow(pB) == 5 && all(zstat(pB) > 2))

  # (a) no dependence on the preceding variants
  expect(paste(tr, "(a) target p.value_c identical alone and after other variants"),
         nrow(tB) == 1 && identical(tA$p.value_c, tB$p.value_c) && identical(tA$Tstat_c, tB$Tstat_c),
         sprintf("%s vs %s", format(tA$p.value_c, digits = 7), format(tB$p.value_c, digits = 7)))

  # (b)/(c) agreement with an independent two-sided SPA p-value, and not half of it. Step 2 uses SPA_fast here (most
  # samples are non-carriers), so the tight check is against the R version of SPA_fast; the exact SPA (and SPAtest for the
  # binary trait) differ from it by the fast approximation and step 2's root tolerance (about 1-3% here).
  o <- oracle_spa_c(p, tA, G_T, tr, ids = ids)
  cat("target oracle:", fmt_o(o), "\n")
  dl <- log10(tA$p.value_c) - o[["log10p_R_fast"]]; dle <- log10(tA$p.value_c) - o[["log10p_R"]]
  expect(paste(tr, "design: step 2 uses SPA_fast for the target"), isTRUE(o[["fast"]] == 1))
  expect(paste(tr, "(b) target p.value_c equals independent two-sided SPA p-value (fast)"), is.finite(dl) && abs(dl) < 0.005,
         sprintf("SAIGE %.5g, R SPA_fast %.5g, log10 ratio %.2g, p.value.NA_c %.4g", tA$p.value_c, 10^o[["log10p_R_fast"]], dl, tA$p.value.NA_c))
  expect(paste(tr, "(b) target p.value_c close to the exact two-sided SPA p-value"), is.finite(dle) && abs(dle) < 0.03,
         sprintf("R exact SPA %.5g, log10 ratio %.2g", 10^o[["log10p_R"]], dle))
  expect(paste(tr, "(b) target p.value_c is not half the two-sided SPA p-value"), is.finite(dl) && abs(dl + log10(2)) > 0.2)
  if (tr == "binary" && !is.na(o[["log10p_SPAtest"]]))
    expect("binary (b) independent R SPA agrees with SPAtest", abs(o[["log10p_R"]] - o[["log10p_SPAtest"]]) < 0.001,
           sprintf("R %.5g, SPAtest %.5g", 10^o[["log10p_R"]], 10^o[["log10p_SPAtest"]]))

  if (tr == "binary") {
    # (d) ER path: MAC 3 variant, exact test unconditionally, SPA after conditioning
    rR <- step2(p, file.path(tmpdir, "R_bin.txt"), cond, vcf = vR)
    xA <- rR[rR$POS == pos_R, ]; xB <- rB[rB$POS == pos_R, ]
    cat(sprintf("ER variant: MAC %d, |Z| %.3f, |Z_c| %.3f, p.value %s, p.value_c alone %s, after %s\n", xA$AC_Allele2, zstat(xA), zstat_c(xA),
                format(xA$p.value, digits = 7), format(xA$p.value_c, digits = 7), format(xB$p.value_c, digits = 7)))
    expect("binary design: ER variant MAC <= 4 and |Z|, |Z_c| > 2", nrow(xA) == 1 && xA$AC_Allele2 <= 4 && zstat(xA) > 2 && zstat_c(xA) > 2)
    expect("binary (d) ER variant p.value_c identical alone and after other variants",
           nrow(xB) == 1 && identical(xA$p.value_c, xB$p.value_c),
           sprintf("%s vs %s", format(xA$p.value_c, digits = 7), format(xB$p.value_c, digits = 7)))
    # Same run without the exact test (--max_MAC_for_ER=0): the unconditional p.value must change (so the default run
    # used the exact test), and p.value_c must not (the conditional SPA then uses the SPA inputs that the unconditional
    # SPA set up; in the default run they are set up for the conditional SPA alone).
    rN <- step2(p, file.path(tmpdir, "R_bin_noER.txt"), paste(cond, "--max_MAC_for_ER=0"), vcf = vR)
    xN <- rN[rN$POS == pos_R, ]
    cat(sprintf("ER variant with --max_MAC_for_ER=0: p.value %s (exact test: %s), p.value_c %s\n",
                format(xN$p.value, digits = 7), format(xA$p.value, digits = 7), format(xN$p.value_c, digits = 7)))
    expect("binary (d) default run used the exact test: p.value changes with --max_MAC_for_ER=0",
           nrow(xN) == 1 && is.finite(xN$p.value) && abs(log10(xN$p.value / xA$p.value)) > 0.1,
           sprintf("%.6g (exact test) vs %.6g (SPA)", xA$p.value, xN$p.value))
    expect("binary (d) p.value_c identical with and without the exact test",
           nrow(xN) == 1 && identical(xA$p.value_c, xN$p.value_c) && identical(xA$Tstat_c, xN$Tstat_c),
           sprintf("%s vs %s", format(xA$p.value_c, digits = 7), format(xN$p.value_c, digits = 7)))
    # Oracle check against the R SPA_fast only. SPA_fast and an exact SPA legitimately differ here (step 2 gives
    # 1.2e-4, the exact SPA about 4.4e-5): with 3 carriers, q - NAmu (about 3.08) is larger than the most the carriers
    # can add to the score (sum_B g~ = 2.982), so the remainder must come from the Gaussian non-carrier term. Its
    # variance NAsigma = var* - sum_B mu(1-mu) g~^2 is positive but tiny (+0.0035 with the null_noXadj variance ratio
    # that step 2 uses here), which pushes the SPA_fast saddlepoint out to t of about 29, where the Gaussian
    # approximation of the non-carriers, not the carriers' exact CGF, decides the p-value. This is a property of
    # SPA_fast for very rare variants, unrelated to the conditional SPA set-up checked here.
    oR <- oracle_spa_c(p, xA, G_R, "binary", ids = ids)
    dlR <- log10(xA$p.value_c) - oR[["log10p_R_fast"]]
    expect("binary (d) ER variant p.value_c equals independent two-sided SPA p-value (fast)",
           isTRUE(oR[["fast"]] == 1) && is.finite(dlR) && abs(dlR) < 0.005,
           sprintf("SAIGE %.5g, R SPA_fast %.5g, log10 ratio %.2g; (information) R exact SPA %.5g", xA$p.value_c,
                   10^oR[["log10p_R_fast"]], dlR, 10^oR[["log10p_R"]]))

    # (e) full SPA() for the conditional test: common variant T2 (non-carriers < 50%), conditioned on C2
    vS <- write_vcf("S_bin.vcf", cbind(G_T2, G_C2), c(pos_T2, pos_C2))
    rS <- step2(p, file.path(tmpdir, "S_bin.txt"), sprintf("--condition=1:%d:A:C", pos_C2), vcf = vS)
    sA <- rS[rS$POS == pos_T2, ]
    o2 <- oracle_spa_c(p, sA, G_T2, "binary", ids = ids)
    cat(sprintf("common variant: AF %.3f, non-carriers %.3f, |Z| %.3f, |Z_c| %.3f, p.value_c %s, p.value.NA_c %s\n",
                sA$AF_Allele2, mean(G_T2 == 0), zstat(sA), zstat_c(sA), format(sA$p.value_c, digits = 7), format(sA$p.value.NA_c, digits = 7)))
    cat("common variant oracle:", fmt_o(o2), "\n")
    expect("binary design: common variant uses SPA() (non-carriers < 50%), |Z| < 2 and |Z_c| > 2",
           nrow(sA) == 1 && isTRUE(o2[["fast"]] == 0) && zstat(sA) < 2 && zstat_c(sA) > 2)
    dl2 <- log10(sA$p.value_c) - o2[["log10p_R"]]
    expect("binary (e) common variant p.value_c equals the exact two-sided SPA p-value", is.finite(dl2) && abs(dl2) < 0.005,
           sprintf("SAIGE %.5g, R exact SPA %.5g, log10 ratio %.2g", sA$p.value_c, 10^o2[["log10p_R"]], dl2))
    expect("binary (e) common variant p.value_c is not half the two-sided SPA p-value", is.finite(dl2) && abs(dl2 + log10(2)) > 0.2)
    if (!is.na(o2[["log10p_SPAtest"]]))
      expect("binary (e) independent R SPA agrees with SPAtest", abs(o2[["log10p_R"]] - o2[["log10p_SPAtest"]]) < 0.001,
             sprintf("R %.5g, SPAtest %.5g", 10^o2[["log10p_R"]], 10^o2[["log10p_SPAtest"]]))
  }
}

# --- (f) p.value_c below the double range (log-scale output) --------------------------------------------------
# |Z_c| must exceed about 38.6 for the chi-square p-value to underflow, and |Z|^2 is about n r^2 (r the correlation
# between genotype and phenotype), so this needs more samples than the bundled 1,000: 3,000 simulated samples, a
# simulated PLINK file (300 independent variants) for step 1, a target T3 with a near-deterministic effect (case
# probability 0.9 in carriers, 0.02 otherwise) and an unrelated conditioning variant C3. Step 2 uses SPA_fast here.
# Only the R SPA_fast is checked: this far in the tail SPA_fast and the exact SPA differ by many orders of magnitude
# (printed for information), a property of SPA_fast that is not about the conditional set-up checked here.
cat("\n== binary, log-scale p.value_c ==\n")
set.seed(20261222)
n3 <- 3000; ids3 <- sprintf("s%04d", seq_len(n3))
plink3 <- file.path(tmpdir, "sim3k")
write_plink(plink3, sapply(runif(300, 0.05, 0.5), function(af) rbinom(n3, 2, af)), ids3)
G_T3 <- rbinom(n3, 2, 0.08); G_C3 <- rbinom(n3, 2, 0.3)
pheno3 <- file.path(tmpdir, "pheno_sim3k.txt")
write.table(data.frame(IID = ids3, x1 = rnorm(n3), x2 = rbinom(n3, 1, 0.5), y_binary = rbinom(n3, 1, ifelse(G_T3 > 0, 0.9, 0.02))),
            pheno3, sep = "\t", quote = FALSE, row.names = FALSE)
p3 <- file.path(tmpdir, "condspa_log")
step1("binary", p3, pheno = pheno3, plink = plink3)
v3 <- write_vcf("L_bin.vcf", cbind(G_T3, G_C3), c(100, 500), sample_ids = ids3)
out3 <- file.path(tmpdir, "L_bin.txt")
r3 <- step2(p3, out3, "--condition=1:500:A:C", vcf = v3)
raw3 <- read.table(out3, header = TRUE, sep = "\t", colClasses = "character")   # keeps "x.yE-nnn" below the double range
lA <- r3[r3$POS == 100, ]; lraw <- raw3[as.integer(raw3$POS) == 100, ]
o3 <- oracle_spa_c(p3, lA, G_T3, "binary", ids = ids3)
cat(sprintf("target: MAC %d, |Z| %.2f, |Z_c| %.2f, p.value %s, p.value_c %s, p.value.NA_c %s\n", lA$AC_Allele2, zstat(lA), zstat_c(lA),
            lraw$p.value, lraw$p.value_c, lraw$p.value.NA_c))
cat("target oracle:", fmt_o(o3), "\n")
expect("binary design: p.value.NA_c below the double range (log-scale branch), step 2 uses SPA_fast",
       nrow(lA) == 1 && log10p_chr(lraw$p.value.NA_c) < -308 && isTRUE(o3[["fast"]] == 1))
dl3 <- log10p_chr(lraw$p.value_c) - o3[["log10p_R_fast"]]; dle3 <- log10p_chr(lraw$p.value_c) - o3[["log10p_R"]]
# The log-scale output has two significant digits ("x.yE-nnn"), up to 0.022 in log10 from rounding alone.
expect("binary (f) log-scale p.value_c equals the two-sided SPA p-value (fast)", is.finite(dl3) && abs(dl3) < 0.03,
       sprintf("SAIGE log10 p %.4f, R SPA_fast %.4f, difference %.2g", log10p_chr(lraw$p.value_c), o3[["log10p_R_fast"]], dl3))
cat(sprintf("  (information) R exact SPA log10 p %.4f, SAIGE minus exact %.3g\n", o3[["log10p_R"]], dle3))
expect("binary (f) log-scale p.value_c differs from the chi-square p-value (SPA was applied)",
       abs(log10p_chr(lraw$p.value_c) - log10p_chr(lraw$p.value.NA_c)) > 1)
finish()
