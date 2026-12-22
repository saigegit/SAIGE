#!/usr/bin/env Rscript
# Single-variant conditional analysis (--condition), no sparse GRM, against an independent dense calculation in R.
#   Tstat_cond = T1 - V12 V22^-1 T2          varT_cond = V11 - V12 V22^-1 V21
# T = adjusted score statistic, V = covariance of the score statistics (g'Pg * tau-scale * variance ratio),
# for the target variant (1) and the conditioning variants (2). Binary and quantitative traits, simulated signal data.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))

cond_pos <- c(30, 79)                                   # conditioning variants (1:POS:A:C)
oracle_conditional <- function(prefix, r, trait, cond_pos) {
  v <- read_vcf_dosage(); m <- load_null(prefix); ids <- m$sampleID; X <- m$X; tau <- m$theta
  mu <- as.numeric(m$fitted.values); res <- as.numeric(m$y) - mu
  w <- if (trait == "binary") mu * (1 - mu) else rep(1 / tau[1], length(mu))
  XWXi <- solve(crossprod(X, X * w))
  ratio <- as.numeric(read.table(paste0(prefix, ".varianceRatio.txt"))[1, 1])
  geno <- function(pos) { g <- as.numeric(dosage(unlist(v[as.integer(v$POS) == pos, ][1, ids]))); g[is.na(g)] <- mean(g, na.rm = TRUE); g }
  Pg <- function(g) { wg <- w * g; wg - as.numeric((w * X) %*% (XWXi %*% crossprod(X, wg))) }       # P g
  sc <- if (trait == "binary") 1 else tau[1]                                                         # score and variance scale
  Tst <- function(g) (sum(g * res) - as.numeric(crossprod(g * w, X) %*% (XWXi %*% crossprod(X, res)))) / sc
  G2 <- sapply(cond_pos, geno); PG2 <- apply(G2, 2, Pg); T2 <- apply(G2, 2, Tst)
  V22 <- crossprod(G2, PG2) * sc * ratio; V22i <- solve(V22)
  t(sapply(r$POS, function(pos) {
    g <- geno(pos); Pg1 <- Pg(g); T1 <- Tst(g)
    V11 <- sum(g * Pg1) * sc * ratio; V12 <- as.numeric(crossprod(g, PG2)) * sc * ratio
    c(Tstat_cond = T1 - sum(V12 * (V22i %*% T2)), varT_cond = V11 - as.numeric(V12 %*% V22i %*% V12)) }))
}

sg <- sim_signal()
for (tr in c("quantitative", "binary")) {
  cat("\n==", tr, "==\n")
  p <- file.path(tmpdir, paste0("cond_", tr)); step1(tr, p, pheno = sg$path)
  for (mode in c("noadjCovFALSE", "default")) {
    extra <- paste("--condition=1:30:A:C,1:79:A:C --is_output_moreDetails=TRUE --minMAC=20", if (mode == "noadjCovFALSE") "--is_noadjCov=FALSE" else "")
    r <- step2(p, file.path(tmpdir, paste0("c_", tr, "_", mode, ".txt")), extra)
    r <- r[!(r$POS %in% cond_pos) & r$AC_Allele2 >= 20 & r$AC_Allele2 <= 2000 - 20 & is.finite(r$var_c) & r$var_c > 0, ]
    o <- oracle_conditional(p, r, tr, cond_pos)
    cat(sprintf("[%s] %d variants\n", mode, nrow(r)))
    if (mode == "noadjCovFALSE") {                      # full covariate-adjusted test: exact agreement
      expect(paste(tr, mode, "Tstat_cond vs dense oracle"), max_rel(r$Tstat_c, o[, "Tstat_cond"]) < 1e-4,
             sprintf("max rel diff %.2g", max_rel(r$Tstat_c, o[, "Tstat_cond"])))
      expect(paste(tr, mode, "varT_cond vs dense oracle"), max_rel(r$var_c, o[, "varT_cond"]) < 1e-4,
             sprintf("max rel diff %.2g", max_rel(r$var_c, o[, "varT_cond"])))
      pn <- pchisq(o[, "Tstat_cond"]^2 / o[, "varT_cond"], 1, lower.tail = FALSE)
      if (tr == "quantitative") expect(paste(tr, mode, "p.value_cond vs oracle"), max_dlogp(r$p.value_c, pn) < 1e-3,
                                       sprintf("max |dlog10p| %.2g", max_dlogp(r$p.value_c, pn)))
    } else {
      # Default (--is_noadjCov=TRUE): the score test is the no-adjustment approximation, so Tstat and var themselves
      # differ slightly from the full test (also without --condition). What conditioning removes must still agree:
      # the shifts Tstat - Tstat_c and var - var_c match the dense oracle.
      o0 <- oracle_nosparse(p, r, tr)
      sh_T <- r$Tstat - r$Tstat_c;  sh_T0 <- o0[, "Tstat"] - o[, "Tstat_cond"]
      sh_V <- r$var - r$var_c;      sh_V0 <- o0[, "var"] - o[, "varT_cond"]
      dT <- max(abs(sh_T - sh_T0)) / max(abs(sh_T0)); dV <- max(abs(sh_V - sh_V0)) / max(abs(sh_V0))
      expect(paste(tr, mode, "score shift from conditioning vs oracle"), dT < 0.01, sprintf("max diff / max shift %.2g", dT))
      expect(paste(tr, mode, "variance shift from conditioning vs oracle"), dV < 0.01, sprintf("max diff / max shift %.2g", dV))
      # conditioning must not add error beyond the unconditional approximation. Binary: compare the p-values without SPA
      # (p.value.NA_c, p.value.NA); SPA moves p-values away from the chi-square p-value by design, more so when |Z_c| > |Z|.
      pc <- if (tr == "binary") r$p.value.NA_c else r$p.value_c; pu <- if (tr == "binary") r$p.value.NA else r$p.value
      ec <- max_dlogp(pc, pchisq(o[, "Tstat_cond"]^2 / o[, "varT_cond"], 1, lower.tail = FALSE))
      eu <- max_dlogp(pu, pchisq(o0[, "Tstat"]^2 / o0[, "var"], 1, lower.tail = FALSE))
      expect(paste(tr, mode, "p.value_c (no SPA) within the unconditional approximation error"), ec < eu + 0.01,
             sprintf("max |dlog10p| conditional %.3g, unconditional %.3g", ec, eu))
    }
    if (tr == "binary") {
      # Binary p.value_c of the variants whose conditional test used SPA (|Z_c| > 2) against the independent R two-sided
      # SPA (helpers.R): SPA_fast or the exact SPA, as step 2 chooses (SPA_fast when at least half of the samples are
      # non-carriers). Same tolerances as test_conditional_spa.R. Variants with missing genotypes are skipped (step 2
      # imputes them by best guess; the oracle would have to do the same).
      s <- r[abs(r$Tstat_c) / sqrt(r$var_c) > 2 & r$MissingRate == 0, ]
      expect(paste(tr, mode, "design: some variants use the conditional SPA"), nrow(s) >= 1, sprintf("%d variants", nrow(s)))
      if (nrow(s) >= 1) {
        v <- read_vcf_dosage(); sid <- load_null(p)$sampleID
        os <- t(sapply(seq_len(nrow(s)), function(i)
          oracle_spa_c(p, s[i, ], as.numeric(dosage(unlist(v[as.integer(v$POS) == s$POS[i], ][1, sid]))), "binary",
                       noadjCov = mode == "default")))
        fast <- os[, "fast"] == 1
        dl <- log10(s$p.value_c) - ifelse(fast, os[, "log10p_R_fast"], os[, "log10p_R"]); dle <- log10(s$p.value_c) - os[, "log10p_R"]
        cat(sprintf("[%s] conditional SPA: %d variants (%d SPA_fast, %d SPA), |Z_c| %.2f-%.2f\n", mode, nrow(s), sum(fast), sum(!fast),
                    min(abs(s$Tstat_c) / sqrt(s$var_c)), max(abs(s$Tstat_c) / sqrt(s$var_c))))
        expect(paste(tr, mode, "p.value_c (SPA) equals independent two-sided SPA p-value (as step 2 chooses)"),
               all(is.finite(dl)) && max(abs(dl)) < 0.005, sprintf("max |dlog10p| %.2g", max(abs(dl))))
        # Printed per variant; asserted below only as a loose bound (< 0.2 log10): distance to the exact SPA. For the
        # SPA_fast variants it includes the SPA_fast approximation error, which grows for rarer variants (a known property of SPA_fast, not of the conditional set-up).
        cat(sprintf("  (information) POS %d MAC %d %s: |Z_c| %.2f, log10 p.value_c %.4f, minus chosen R SPA %.2g, minus exact R SPA %.2g\n",
                    s$POS, s$AC_Allele2, ifelse(fast, "SPA_fast", "SPA"), abs(s$Tstat_c) / sqrt(s$var_c), log10(s$p.value_c), dl, dle), sep = "")
        # Loose bound against the exact SPA, independent of the SPA_fast oracle: a halved p-value (log10(2) = 0.30) fails it.
        expect(paste(tr, mode, "p.value_c (SPA) within 0.2 of the exact two-sided SPA on the log10 scale"),
               all(is.finite(dle)) && max(abs(dle)) < 0.2, sprintf("max |dlog10p| %.2g", max(abs(dle))))
        expect(paste(tr, mode, "p.value_c (SPA) is not half the two-sided SPA p-value"), all(is.finite(dl)) && all(abs(dl + log10(2)) > 0.2))
      }
    }
  }
}
finish()
