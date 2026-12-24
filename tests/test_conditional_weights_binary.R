#!/usr/bin/env Rscript
# Conditional SKAT-O (--condition with --groupFile, --r.corr=0): the weight given to a conditioning variant must cancel.
# For binary traits it did not up to 1.5.5: the scale factors of the conditioning variants were calculated from the
# unweighted score and the weighted variance, so they contained 1/weight.
# Simulated genotypes and phenotypes for the bundled samples, fixed seed. C1 (MAF 0.3) and C2 (MAF 0.05) are causal; the sets
# lie on the haplotypes of C1 (SETA) or C2 (SETB) and have no effect of their own.
# 1. Conditional results do not depend on the conditioning weights (default, 1, 5, 0.2; two variants with different weights),
#    binary balanced and unbalanced, and quantitative. One exception, with a wider tolerance: two variants and an unbalanced
#    trait. The burden-level saddlepoint factor of the conditioning variants (r in SPA_ER_kernel_related_Phiadj_fast_new)
#    is that of their weighted sum, so a small dependence on their relative weights remains.
# 2. Balanced trait: the sets are associated before and not significant after conditioning, and agree with two references
#    that do not use SAIGE's set-based code: a dense calculation from the null model, and the score test of a logistic
#    regression with the conditioning variants as covariates (Burden). Unbalanced trait: printed only, because the
#    saddlepoint adjustment makes these Gaussian references inexact there.
# 3. Unconditional columns equal the run without --condition.
# 4. Quantitative trait: conditional results agree with the dense calculation (weights cancelled before, too).
# Every set contains three ultra-rare variants (MAC 1, 2, 4, collapsed by step 2), as real masks usually do, and the group
# file has no weights (default beta(1,25)). No sparse GRM, so that the dense calculation is simple.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
suppressMessages(library(SKAT))
for (tool in c("bgzip", "tabix")) if (Sys.which(tool) == "") stop("required tool not found on PATH: ", tool)
W_TOL <- 1e-4     # between conditioning weights: -log10 p, and relative difference of BETA and SE
W_TOL_R <- 0.1    # the same for two conditioning variants and an unbalanced trait
REF_TOL <- 0.05   # balanced trait against the dense reference: -log10 p
GLM_TOL <- 0.15   # against the logistic regression, which re-estimates the null model given the conditioning variants

# --- simulated data ---
d <- read.table(pheno_file, header = TRUE, stringsAsFactors = FALSE); ids <- as.character(d$IID); n <- length(ids)
set.seed(20261222)
hap <- function(maf) matrix(rbinom(2 * n, 1, maf), n, 2)
on_hap <- function(H, share) sapply(share, function(p) rowSums(H * matrix(rbinom(2 * n, 1, p), n, 2)))
ultra_rare <- function(H) sapply(c(1, 2, 4), function(mac) { g <- numeric(n); g[sample(which(rowSums(H) > 0), mac)] <- 1; g })
H1 <- hap(0.3); H2 <- hap(0.05)
G <- cbind(rowSums(H1), rowSums(H2), on_hap(H1, c(.12, .15, .18, .2, .25, .3)), ultra_rare(H1), on_hap(H2, c(.5, .6, .6, .7)), ultra_rare(H2))
pos <- c(100, 200, 1001:1009, 2001:2007); colnames(G) <- pos
sets <- list(SETA = 1001:1009, SETB = 2001:2007)
is_ur <- colSums(G) <= 10; stopifnot(sapply(sets, function(s) sum(is_ur[as.character(s)])) == 3, colSums(G) < n)
eta <- 0.3 * d$x1 + 0.8 * G[, 1] + 0.8 * G[, 2]
sim_y <- function(prev) { a <- uniroot(function(a) mean(plogis(a + eta)) - prev, c(-20, 10))$root; rbinom(n, 1, plogis(a + eta)) }
y_bal <- sim_y(0.5); y_unb <- sim_y(0.1); y_q <- as.numeric(eta + rnorm(n))
vcf <- file.path(tmpdir, "g.vcf")
writeLines(c("##fileformat=VCFv4.2", "##contig=<ID=1>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", ids), collapse = "\t"),
             sapply(seq_along(pos), function(j) paste(c("1", pos[j], sprintf("1:%d:A:C", pos[j]), "A", "C", ".", "PASS", ".", "GT",
                                                        c("0/0", "0/1", "1/1")[G[, j] + 1]), collapse = "\t"))), vcf)
sh(sprintf("bgzip -f '%s' && tabix -f --csi -p vcf '%s.gz'", vcf, vcf)); vcf <- paste0(vcf, ".gz")
grp <- file.path(tmpdir, "group.txt")
writeLines(unlist(lapply(names(sets), function(s) c(paste(s, "var", paste0("1:", sets[[s]], ":A:C", collapse = " ")),
                                                    paste(s, "anno", paste(rep("lof", length(sets[[s]])), collapse = " "))))), grp)
# the tested markers of a set as step 2 uses them: ultra-rare variants collapsed to their maximum, times beta(1,25) weights
weighted_set <- function(s) { s <- as.character(s); g <- cbind(G[, s[!is_ur[s]]], do.call(pmax, as.data.frame(G[, s[is_ur[s]]]))); t(t(g) * dbeta(colMeans(g) / 2, 1, 25)) }
WG <- lapply(sets, weighted_set)

# --- running SAIGE ---
fit <- function(name, trait, y) {
  ph <- file.path(tmpdir, paste0(name, ".pheno")); dd <- data.frame(IID = ids, x1 = d$x1, x2 = d$x2, y = y); names(dd)[4] <- paste0("y_", trait)
  write.table(dd, ph, sep = "\t", quote = FALSE, row.names = FALSE)
  p <- file.path(tmpdir, name); step1(trait, p, pheno = ph); p
}
region <- function(p, cond = NULL, w = NULL) {
  o <- tempfile("out", tmpdir)
  sh(sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT --chrom=1 --minMAF=0 --minMAC=0.5",
    "--GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt' --groupFile='%s' --annotation_in_groupTest=lof --maxMAF_in_groupTest=0.5",
    "--r.corr=0 %s %s --LOCO=FALSE --SAIGEOutputFile='%s' > '%s.log' 2>&1"), repo, vcf, vcf, p, p, grp,
    if (is.null(cond)) "" else paste0("--condition=", paste0("1:", cond, ":A:C", collapse = ",")),
    if (is.null(w)) "" else paste0("--weights_for_condition=", w), o, o))
  r <- read.table(o, header = TRUE, sep = "\t", stringsAsFactors = FALSE); r <- r[match(names(sets), r$Region), ]
  stopifnot(!anyNA(r$Region), r$Number_ultra_rare == 3); r
}

# --- comparisons ---
P0 <- c("Pvalue", "Pvalue_Burden", "Pvalue_SKAT"); PC <- paste0(P0, "_cond"); EC <- c("BETA_Burden_cond", "SE_Burden_cond")
# largest difference: -log10 p, or relative; Inf when a value is missing
dp <- function(a, b) { a <- unlist(a); b <- unlist(b); if (!length(a) || anyNA(a) || anyNA(b)) Inf else max(abs(log10(a) - log10(b))) }
de <- function(a, b) { a <- unlist(a); b <- unlist(b); if (!length(a) || anyNA(a) || anyNA(b)) Inf else max(abs(a - b) / abs(b)) }
check_weights <- function(label, p, cond, weights, tol = W_TOL) {
  res <- lapply(weights, function(w) region(p, cond, w))
  for (i in seq_along(weights)[-1]) { a <- dp(res[[i]][PC], res[[1]][PC]); b <- de(res[[i]][EC], res[[1]][EC])
    expect(sprintf("%s: weights %s = default", label, weights[[i]]), a < tol && b < tol, sprintf("max diff -log10 p %.2g, BETA/SE %.2g", a, b)) }
  res[[1]]
}
one <- list(NULL, "1", "5", "0.2"); two <- list(NULL, "1,1", "5,0.2", "0.2,5")    # NULL: default beta(1,25) weights
few <- function(w) w[c(1, 3, if (length(w[[2]]) && grepl(",", w[[2]])) 4)]        # fewer runs for the unbalanced and quantitative traits

# --- references: T_c = T1 - V12 V22^-1 T2, Phi_c = V11 - V12 V22^-1 V21 (cond = NULL: unconditional) ---
# V is the variance of the covariate-adjusted genotypes times the variance ratio, as in step 2 without a sparse GRM
dense <- function(p, trait, cond = NULL) {
  m <- load_null(p); i <- match(as.character(m$sampleID), ids); X <- m$X; mu <- as.numeric(m$fitted.values); tau <- m$theta[1]
  w <- if (trait == "binary") mu * (1 - mu) else rep(1, n); res <- (as.numeric(m$y) - mu) / (if (trait == "binary") 1 else tau)
  ratio <- read.table(paste0(p, ".varianceRatio.txt"))[1, 1]      # for a quantitative trait it includes 1 / tau
  adj <- function(g) g - X %*% solve(crossprod(X, X * w), crossprod(X, w * g))
  as.data.frame(t(sapply(WG, function(g) { A1 <- adj(g[i, ]); S <- as.numeric(crossprod(A1, res)); V <- crossprod(A1, A1 * w)
    if (!is.null(cond)) { A2 <- adj(G[i, as.character(cond), drop = FALSE]); B <- crossprod(A1, A2 * w) %*% solve(crossprod(A2, A2 * w))
      S <- S - as.numeric(B %*% crossprod(A2, res)); V <- V - B %*% crossprod(A2, A1 * w) }
    V <- V * ratio
    c(burden = pchisq(sum(S)^2 / sum(V), 1, lower.tail = FALSE),
      skat = SKAT:::Get_PValue.Lambda(pmax(eigen(V, symmetric = TRUE, only.values = TRUE)$values, 0), sum(S^2))$p.value) })))
}
logistic <- function(y, cond = NULL) sapply(WG, function(g) {
  X <- cbind(d$x1, d$x2, if (!is.null(cond)) G[, as.character(cond)]); f <- glm(y ~ X, family = binomial)
  anova(f, update(f, . ~ . + rowSums(g)), test = "Rao")[2, "Pr(>Chi)"] })
against_references <- function(label, r, p, y, cond, own, check) {
  D <- dense(p, "binary", cond); D0 <- dense(p, "binary"); L <- logistic(y, cond); L0 <- logistic(y)
  for (s in own) { i <- match(s, names(sets)); x <- r[i, ]
    cat(sprintf("  %s, %s: unconditional Burden %.3g (dense %.3g, logistic %.3g), SKAT %.3g (dense %.3g); conditional Burden %.4g (dense %.4g, logistic %.4g), SKAT %.4g (dense %.4g), SKAT-O %.4g\n",
                s, label, x$Pvalue_Burden, D0$burden[i], L0[i], x$Pvalue_SKAT, D0$skat[i], x$Pvalue_Burden_cond, D$burden[i], L[i], x$Pvalue_SKAT_cond, D$skat[i], x$Pvalue_cond))
    if (!check) next
    expect(paste0(s, ", ", label, ": associated before conditioning"), x$Pvalue < 0.01)
    expect(paste0(s, ", ", label, ": not significant after conditioning"), all(x[PC] > 0.05))
    a <- dp(x[c("Pvalue_Burden_cond", "Pvalue_SKAT_cond")], D[i, ]); b <- dp(x$Pvalue_Burden_cond, L[i])
    expect(sprintf("%s, %s: conditional Burden and SKAT p agree with the dense reference", s, label), a < REF_TOL, sprintf("max diff -log10 p %.2g", a))
    expect(sprintf("%s, %s: conditional Burden p agrees with logistic regression", s, label), b < GLM_TOL, sprintf("diff -log10 p %.2g", b)) }
}

for (b in list(list("balanced", y_bal, TRUE, identity), list("unbalanced", y_unb, FALSE, few))) {
  cat(sprintf("binary trait, %s (%d cases, %d controls):\n", b[[1]], sum(b[[2]]), sum(1 - b[[2]])))
  p <- fit(b[[1]], "binary", b[[2]]); r0 <- region(p)
  rc <- check_weights(paste0(b[[1]], ", given C1 (common)"), p, 100, b[[4]](one))
  rr <- check_weights(paste0(b[[1]], ", given C2 (rare)"), p, 200, b[[4]](one))
  r2 <- check_weights(paste0(b[[1]], ", given C1 and C2"), p, c(100, 200), b[[4]](two), if (b[[3]]) W_TOL else W_TOL_R)
  against_references("given C1", rc, p, b[[2]], 100, "SETA", b[[3]])
  against_references("given C2", rr, p, b[[2]], 200, "SETB", b[[3]])
  against_references("given C1 and C2", r2, p, b[[2]], c(100, 200), names(sets), b[[3]])
  expect(paste0(b[[1]], ": unconditional columns equal the run without --condition"), max(dp(rc[P0], r0[P0]), dp(rr[P0], r0[P0]), dp(r2[P0], r0[P0])) < 1e-10)
}
# SETB given C1 only is still very significant (p < 1e-7), where the numerical p-values of SKAT are less exact: not compared.
cat("quantitative trait:\n")
p <- fit("quant", "quantitative", y_q)
for (k in list(list("given C1", 100, few(one), 1), list("given C1 and C2", c(100, 200), few(two), 1:2))) {
  r <- check_weights(paste0("quantitative, ", k[[1]]), p, k[[2]], k[[3]]); D <- dense(p, "quantitative", k[[2]]); print(cbind(r[c("Pvalue_Burden_cond", "Pvalue_SKAT_cond")], D), digits = 4)
  a <- dp(r[k[[4]], c("Pvalue_Burden_cond", "Pvalue_SKAT_cond")], D[k[[4]], ])
  expect(paste0("quantitative, ", k[[1]], ": conditional Burden and SKAT p agree with the dense calculation"), a < 5e-3, sprintf("max diff -log10 p %.2g", a))
}
finish()
