#!/usr/bin/env Rscript
# Conditional set-based test of masks with ultra-rare variants and group-file weights (#225), binary and quantitative.
# Ultra-rare variants (MAC <= 10) are collapsed into one pseudo-marker, max(weight x genotype), after which its weight is 1.
# That weight was not set for the conditional test, so the pseudo-marker was not (or wrongly) adjusted for the conditioning variant.
# Reference: dense calculation in R, no sparse GRM (P = W - WX (X'WX)^-1 X'W), with the collapsed marker as one column of G:
#   Score_c = T1 - V12 V22^-1 T2, Phi_c = V11 - V12 V22^-1 V21; Burden, SKAT and SKAT-O p-values from these.
# UR:  a mask of ultra-rare variants only, all weights 1, conditioning on one of them; also without a weight line and with
#      --is_no_weight_in_groupTest=TRUE.   MIX: the same variants (weight 2) and three more frequent ones (weight 0.5).
# Binary trait: the results of UR and MIX must not depend on the weight of the conditioning variant either (default, 5), because
# conditional results with group-file weights need this correction and that of test_conditional_weights_binary.R together.
# The variance ratio is set to 1 and, for the binary trait, all |Z| < 2, so that the saddlepoint adjustment of Phi does nothing
# and the dense calculation is exact, except for the Burden test: SKAT computes it with rho = 0.999 instead of 1 (0.1% here;
# tolerance 0.5%).
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
suppressMessages(library(SKAT))
ur <- c(8, 16, 34, 46, 49, 58, 65, 74, 98); common <- c(12, 38, 75); cond <- 46
d <- read.table(pheno_file, header = TRUE, stringsAsFactors = FALSE); v <- read_vcf_dosage()
geno <- function(pos, ids) as.numeric(dosage(unlist(v[as.integer(v$POS) == pos, ][1, as.character(ids)])))
gc <- geno(cond, d$IID); stopifnot(sum(gc) == 8, all(gc < 2))
set.seed(225); yb <- rbinom(nrow(d), 1, 0.5); yb[gc == 1] <- c(1, 1, 1, 0, 1, 1, 0, 1)                    # 6 of 8 carriers are cases
yq <- d$y_quantitative + 0.6 * sd(d$y_quantitative) * gc
pheno <- file.path(tmpdir, "pheno.txt")
write.table(data.frame(IID = d$IID, x1 = d$x1, x2 = d$x2, y_binary = yb, y_quantitative = yq), pheno, sep = "\t", quote = FALSE, row.names = FALSE)
grp <- function(name, pos, w = NULL) { f <- file.path(tmpdir, name)
  writeLines(c(paste("SET var", paste0("1:", pos, ":A:C", collapse = " ")), paste("SET anno", paste(rep("lof", length(pos)), collapse = " ")),
               if (!is.null(w)) paste("SET weight", paste(w, collapse = " "))), f); f }
for (tr in c("quantitative", "binary")) {
  cat("\n==", tr, "==\n")
  p <- file.path(tmpdir, tr); step1(tr, p, pheno = pheno)
  vr <- read.table(paste0(p, ".varianceRatio.txt")); vr[, 1] <- 1; write.table(vr, paste0(p, ".varianceRatio.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE)
  m <- load_null(p); ids <- m$sampleID; X <- m$X; mu <- as.numeric(m$fitted.values); tau <- m$theta[1]; w <- if (tr == "binary") mu * (1 - mu) else rep(1, length(mu))
  adj <- function(G) G - X %*% solve(crossprod(X, X * w), crossprod(X, w * G)); res <- as.numeric(m$y) - mu
  dense <- function(G1, wt) {                                    # G1: tested columns, wt: their weights; conditioning on `cond`
    A1 <- adj(G1); A2 <- adj(cbind(geno(cond, ids))); s <- if (tr == "binary") 1 else tau
    T1 <- wt * as.numeric(crossprod(A1, res)) / s; T2 <- sum(A2 * res) / s
    V11 <- crossprod(A1, A1 * w) * tcrossprod(wt); V12 <- wt * crossprod(A1, A2 * w); V22 <- sum(A2^2 * w)
    if (tr == "binary") stopifnot(all(abs(T1) / sqrt(diag(V11)) < 2), abs(sum(T1)) / sqrt(sum(V11)) < 2, abs(T2) / sqrt(V22) < 2)       # design: no saddlepoint adjustment
    Sc <- T1 - as.numeric(V12) * T2 / V22; Phi <- V11 - tcrossprod(V12) / V22
    skat <- function(S, V) { k <- SKAT:::Met_SKAT_Get_Pvalue(Score = S, Phi = V, r.corr = c(0, 0.1^2, 0.2^2, 0.3^2, 0.5^2, 0.5, 1), method = "optimal.adj", Score.Resampling = NULL)$p.value; k }
    one <- length(Sc) == 1; pb <- function(S, V) pchisq(sum(S)^2 / sum(V), 1, lower.tail = FALSE)
    ps <- function(S, V) if (one) pb(S, V) else SKAT:::Get_PValue.Lambda(pmax(eigen(V, symmetric = TRUE, only.values = TRUE)$values, 0), sum(S^2))$p.value
    c(Pvalue = if (one) pb(T1, V11) else skat(T1, V11), Pvalue_Burden = pb(T1, V11), Pvalue_SKAT = ps(T1, V11),
      Pvalue_cond = if (one) pb(Sc, Phi) else skat(Sc, Phi), Pvalue_Burden_cond = pb(Sc, Phi), Pvalue_SKAT_cond = ps(Sc, Phi),
      BETA_Burden_cond = sum(Sc) / sum(diag(Phi)), SE_Burden_cond = sqrt(sum(Phi)) / sum(diag(Phi)))
  }
  U <- do.call(pmax, lapply(ur, geno, ids = ids)); stopifnot(all(sapply(ur, function(q) sum(geno(q, ids))) <= 10))
  run <- function(name, grp_file, extra = "", w_cond = "--weights_for_condition=1") step2_args(p, file.path(tmpdir, paste0(tr, name, ".txt")),
    sprintf(paste("--vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT --chrom=1 --minMAF=0 --minMAC=0.5 --groupFile='%s' --annotation_in_groupTest=lof",
                  "--maxMAF_in_groupTest=0.5 --condition=1:%d:A:C %s %s"), vcf_file, vcf_file, grp_file, cond, w_cond, extra))[1, ]
  cmp <- function(name, x, o, cols) {
    print(rbind(SAIGE = unlist(x[cols]), dense = o[cols]), digits = 5)
    for (k in cols) expect(sprintf("%s %s: %s vs dense", tr, name, k), isTRUE(abs(x[[k]] / o[[k]] - 1) < 5e-3), sprintf("%.5g vs %.5g", x[[k]], o[[k]]))
  }
  pv <- c("Pvalue", "Pvalue_Burden", "Pvalue_SKAT", "Pvalue_cond", "Pvalue_Burden_cond", "Pvalue_SKAT_cond")
  # BETA_Burden_cond is not compared for the one-marker mask: for a quantitative trait it has a separate rounding error (#226)
  oU <- dense(cbind(U), 1)
  cmp("UR", r_ur <- run("ur", g_ur <- grp("ur.grp", ur, rep(1, length(ur)))), oU, pv)
  cmp("UR, --is_no_weight_in_groupTest", run("urnw", grp("urnw.grp", ur), "--is_no_weight_in_groupTest=TRUE"), oU, pv)
  cmp("MIX", r_mix <- run("mix", g_mix <- grp("mix.grp", c(ur, common), rep(c(2, 0.5), c(length(ur), length(common))))),
      dense(cbind(sapply(common, geno, ids = ids), 2 * U), c(rep(0.5, length(common)), 1)), c(pv, "BETA_Burden_cond", "SE_Burden_cond"))
  if (tr == "binary") for (w in c("", "--weights_for_condition=5")) for (s in c("UR", "MIX")) {
    x <- run("w", if (s == "UR") g_ur else g_mix, w_cond = w); r1 <- if (s == "UR") r_ur else r_mix
    a <- max_dlogp(unlist(x[pv]), unlist(r1[pv]))
    expect(sprintf("binary %s: %s = weight 1", s, if (w == "") "default conditioning weight" else w), isTRUE(a < 1e-4), sprintf("max diff -log10 p %.2g", a))
  }
}
finish()
