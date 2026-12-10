#!/usr/bin/env Rscript
# Single-variant conditional analysis WITH the sparse GRM, against an independent dense calculation in R:
#   P = Sigma^-1 - Sigma^-1 X (X' Sigma^-1 X)^-1 X' Sigma^-1,  Sigma = tau1 W^-1 (binary) or tau1 I (quantitative) + tau2 GRM
#   T = g'P Y (Y = working response),  V = g'P g' * variance ratio,
#   Tstat_c = T1 - V12 V22^-1 T2,  var_c = V11 - V12 V22^-1 V21.
# Step 2 solves with an iterative solver, so the agreement is to about 1% (as in test_sparse_grm_symmetric.R).
# Covers common variants and, for the binary trait, rare variants (MAC 2-19, the exact-test path).
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
suppressMessages(library(Matrix))
cond_pos <- c(30, 79)
sg <- sim_signal()
for (tr in c("quantitative", "binary")) {
  cat("\n==", tr, "==\n")
  p <- file.path(tmpdir, tr); step1(tr, p, sparse = TRUE, pheno = sg$path)
  r <- step2(p, file.path(tmpdir, paste0(tr, ".txt")), "--condition=1:30:A:C,1:79:A:C --is_output_moreDetails=TRUE --minMAC=2", sparse = TRUE)
  r <- r[!(r$POS %in% cond_pos) & is.finite(r$var_c) & r$var_c > 0, ]
  m <- load_null(p); ids <- m$sampleID; th <- m$theta; X <- m$X; n <- length(ids)
  gr <- readMM(sparse_grm); sid <- read.table(paste0(sparse_grm, ".sampleIDs.txt"), colClasses = "character")[, 1]
  gen <- as(as(gr, "generalMatrix"), "CsparseMatrix")[match(ids, sid), match(ids, sid)]; gen@x[gen@x < 0.125] <- 0; gen <- drop0(gen)
  mu <- as.numeric(m$fitted.values)
  Sigma <- if (tr == "binary") th[1] * Diagonal(x = 1 / (mu * (1 - mu))) + th[2] * gen else th[1] * Diagonal(n) + th[2] * gen
  Si <- solve(Sigma); SiX <- Si %*% X; P <- Si - SiX %*% solve(crossprod(X, SiX), t(SiX))
  ratio <- as.numeric(read.table(paste0(p, ".varianceRatio.txt"))[1, 1]); Y <- as.numeric(m$Y)
  v <- read_vcf_dosage()
  geno <- function(pos) { g <- as.numeric(dosage(unlist(v[as.integer(v$POS) == pos, ][1, ids]))); g[is.na(g)] <- mean(g, na.rm = TRUE); g }
  G2 <- sapply(cond_pos, geno); PG2 <- as.matrix(P %*% G2); T2 <- as.numeric(crossprod(PG2, Y))
  V22 <- crossprod(G2, PG2) * ratio; V22i <- solve(V22)
  o <- t(sapply(r$POS, function(pos) {
    g <- geno(pos); Pg <- as.numeric(P %*% g); T1 <- sum(Pg * Y)
    V11 <- sum(g * Pg) * ratio; V12 <- as.numeric(crossprod(g, PG2)) * ratio
    c(T = T1, V = V11, Tc = T1 - sum(V12 * (V22i %*% T2)), Vc = V11 - as.numeric(V12 %*% V22i %*% V12)) }))
  mac <- pmin(r$AC_Allele2, 2 * n - r$AC_Allele2)
  for (cls in c("common", if (tr == "binary") "rare")) {
    k <- if (cls == "common") mac >= 20 else mac < 20
    if (!any(k)) next
    dT <- max(abs(r$Tstat[k] - o[k, "T"])); dTc <- max(abs(r$Tstat_c[k] - o[k, "Tc"]))
    scale <- max(abs(o[k, "T"])); dV <- max_rel(r$var[k], o[k, "V"]); dVc <- max_rel(r$var_c[k], o[k, "Vc"])
    cat(sprintf("[%s] %d variants; unconditional: max|dT|=%.3g (max|T|=%.3g), var rel %.2g\n", cls, sum(k), dT, scale, dV))
    expect(paste(tr, cls, "var_c vs dense oracle"), dVc < 0.01, sprintf("max rel diff %.2g (unconditional var: %.2g)", dVc, dV))
    expect(paste(tr, cls, "Tstat_c vs dense oracle"), dTc < 0.02 * scale + 2 * dT, sprintf("max abs diff %.3g (unconditional %.3g, max|T| %.3g)", dTc, dT, scale))
    # the shift caused by conditioning; the conditioning variants' scores carry the same solver error as the unconditional ones
    shift <- (r$Tstat[k] - r$Tstat_c[k]) - (o[k, "T"] - o[k, "Tc"])
    expect(paste(tr, cls, "score shift from conditioning vs oracle"), max(abs(shift)) < 0.02 * max(abs(o[k, "T"] - o[k, "Tc"])) + 2 * dT + 0.05,
           sprintf("max abs diff %.3g, max shift %.3g", max(abs(shift)), max(abs(o[k, "T"] - o[k, "Tc"]))))
    expect(paste(tr, cls, "p.value_c finite and in (0,1]"), all(is.finite(r$p.value_c[k]) & r$p.value_c[k] > 0 & r$p.value_c[k] <= 1))
  }
}
finish()
