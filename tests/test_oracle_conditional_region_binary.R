#!/usr/bin/env Rscript
# Set-based CONDITIONAL test with the sparse GRM, BINARY trait (the case fixed in 1.5.4:
# Phi_cond = Phi - VarMatAdjCond must subtract the full matrix, not diag(VarMatAdjCond)).
# A balanced trait (prevalence 0.5) and common variants make the saddlepoint adjustment negligible, so a dense
# Gaussian calculation in R is a valid reference (it agrees with the unconditional SAIGE results to about 1-2%).
#   Phi_c = V11 - V12 V22^-1 V21 (full matrix); SE_Burden_cond (SAIGE definition |BETA/z|) = sqrt(sum Phi_c) / sum diag(Phi_c).
# 1. Region of ten common variants conditioned on two common variants: SE_Burden_cond within 1% of the dense value
#    (the old diag() formula underestimated it by 1.5-4%). Also checks the unconditional Burden/SKAT p-values (2%).
# 2. Region that CONTAINS its conditioning variants: the conditional p-values must be positive and finite and SE > 0
#    (the old formula returned Pvalue_Burden_cond = 0 and SE_Burden_cond = 0 here).
# BETA_Burden_cond and the conditional p-values differ from the dense value by a few percent from the score
# (not from Phi), so they are not compared tightly; the algebra itself is covered by test_conditional_phi.R.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
suppressMessages({library(Matrix); library(SKAT)})
sg <- sim_signal(prevalence = 0.5); p <- file.path(tmpdir, "b"); step1("binary", p, sparse = TRUE, pheno = sg$path)
region <- function(name, set_pos, cond_pos) {
  grp <- file.path(tmpdir, paste0(name, ".txt"))
  writeLines(c(paste("SETC var", paste0("1:", set_pos, ":A:C", collapse = " ")), paste("SETC anno", paste(rep("lof", length(set_pos)), collapse = " ")),
               paste("SETC weight", paste(rep(1, length(set_pos)), collapse = " "))), grp)
  o <- file.path(tmpdir, paste0(name, "_out.txt"))
  sh(sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT --chrom=1 --minMAF=0 --minMAC=0.5",
    "--GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt' --sparseGRMFile='%s' --sparseGRMSampleIDFile='%s.sampleIDs.txt' --groupFile='%s'",
    "--annotation_in_groupTest='lof' --maxMAF_in_groupTest=0.5 --condition=%s --weights_for_condition=%s --LOCO=FALSE --SAIGEOutputFile='%s' > '%s.log' 2>&1"),
    repo, vcf_file, vcf_file, p, p, sparse_grm, sparse_grm, grp, paste0("1:", cond_pos, ":A:C", collapse = ","), paste(rep(1, length(cond_pos)), collapse = ","), o, o))
  r <- read.table(o, header = TRUE, sep = "\t", stringsAsFactors = FALSE); r[r$Group != "Cauchy", ][1, ]
}
m <- load_null(p); ids <- m$sampleID; th <- m$theta; X <- m$X; n <- length(ids)
mu <- as.numeric(m$fitted.values); mu2 <- mu * (1 - mu)
gr <- readMM(sparse_grm); sid <- read.table(paste0(sparse_grm, ".sampleIDs.txt"), colClasses = "character")[, 1]
gen <- as(as(gr, "generalMatrix"), "CsparseMatrix")[match(ids, sid), match(ids, sid)]; gen@x[gen@x < 0.125] <- 0; gen <- drop0(gen)
Si <- solve(th[1] * Diagonal(x = 1 / mu2) + th[2] * gen); SiX <- Si %*% X; P <- Si - SiX %*% solve(crossprod(X, SiX), t(SiX))
vr <- read.table(paste0(p, ".varianceRatio.txt")); sp <- vr[vr[, 2] == "sparse", ]; ratio <- sp[nrow(sp), 1]
Y <- as.numeric(m$Y); v <- read_vcf_dosage()
geno <- function(pos) { g <- as.numeric(dosage(unlist(v[as.integer(v$POS) == pos, ][1, ids]))); g[is.na(g)] <- mean(g, na.rm = TRUE); g }

# 1. non-overlapping region
set_pos <- c(12, 14, 15, 20, 22, 23, 27, 29, 37, 38); cond_pos <- c(26, 64)
x <- region("sep", set_pos, cond_pos)
G1 <- sapply(set_pos, geno); G2 <- sapply(cond_pos, geno)
PG1 <- as.matrix(P %*% G1); PG2 <- as.matrix(P %*% G2)
T1 <- as.numeric(crossprod(PG1, Y)); T2 <- as.numeric(crossprod(PG2, Y))
V11 <- crossprod(G1, PG1) * ratio; V12 <- crossprod(G1, PG2) * ratio; V22 <- crossprod(G2, PG2) * ratio
Phi <- V11 - V12 %*% solve(V22, t(V12))
se <- sqrt(sum(Phi)) / sum(diag(Phi))
pb0 <- pchisq(sum(T1)^2 / sum(V11), 1, lower.tail = FALSE)
ps0 <- SKAT:::Get_PValue.Lambda(pmax(eigen(V11, symmetric = TRUE, only.values = TRUE)$values, 0), sum(T1^2))$p.value
cat("separate region (10 variants, conditioning on 2):\n")
expect("unconditional Burden p vs dense (reference is valid)", max_dlogp(x$Pvalue_Burden, pb0) < 0.03, sprintf("%.4g vs %.4g", x$Pvalue_Burden, pb0))
expect("unconditional SKAT p vs dense (reference is valid)", max_dlogp(x$Pvalue_SKAT, ps0) < 0.03, sprintf("%.4g vs %.4g", x$Pvalue_SKAT, ps0))
expect("SE_Burden_cond within 1% of the dense value (depends on the full Phi_cond)", max_rel(x$SE_Burden_cond, se) < 0.01, sprintf("%.5g vs %.5g, rel diff %.2g", x$SE_Burden_cond, se, max_rel(x$SE_Burden_cond, se)))
expect("conditional p-values are finite and in (0, 1]", all(is.finite(c(x$Pvalue_Burden_cond, x$Pvalue_SKAT_cond))) && all(c(x$Pvalue_Burden_cond, x$Pvalue_SKAT_cond) > 0 & c(x$Pvalue_Burden_cond, x$Pvalue_SKAT_cond) <= 1))

# 2. region that contains the conditioning variants
y <- region("overlap", c(12, 14, 15, 20, 22, 23, 30, 64), c(30, 64))
cat("region containing the conditioning variants:\n")
expect("Pvalue_Burden_cond is positive and finite (old formula: exactly 0)", is.finite(y$Pvalue_Burden_cond) && y$Pvalue_Burden_cond > 0, sprintf("%.4g", y$Pvalue_Burden_cond))
expect("SE_Burden_cond is positive and finite (old formula: exactly 0)", is.finite(y$SE_Burden_cond) && y$SE_Burden_cond > 0, sprintf("%.4g", y$SE_Burden_cond))
expect("Pvalue_SKAT_cond is finite and in the plausible range (old formula: 0.02, 40x too large)", is.finite(y$Pvalue_SKAT_cond) && y$Pvalue_SKAT_cond > 0 && y$Pvalue_SKAT_cond < 0.005, sprintf("%.4g", y$Pvalue_SKAT_cond))
finish()
