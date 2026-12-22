#!/usr/bin/env Rscript
# Conditional SPA (--condition), binary and survival traits, simulated data (no real data).
# Covers variants whose |Z| crosses the SPA cutoff (2) only after conditioning, so that the conditional test runs SPA
# although the unconditional test did not:
#   (a) p.value_c of the target does not depend on which variants were tested before it in the same run
#       (SPA inputs m1, tol1, NAmu, NAsigma, gNA, gNB, muNA, muNB used to be left uninitialized in that case);
#   (b) p.value_c equals an independent R saddlepoint calculation of the two-sided p-value from Tstat_c and var_c
#       (it used to be printed halved), cross-checked against SPAtest for the binary trait;
#   (c) the same for a survival trait (the conditional SPA used an uninitialized qinv_c).
# Binary: also a rare variant (MAC 3) whose unconditional p-value uses the exact test (ER) and whose conditional
# p-value uses SPA (the ER path did not set the SPA inputs either); checked with (a).
# Genotypes are simulated for the bundled sample IDs and written to small VCFs; step 1 uses the bundled PLINK file.
# Survival step 1 is run with --eventTimeBinSize (without it, step 1 stops with "object 'minEventTime' not found").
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

pos_P <- c(10, 20, 30, 40, 50); pos_R <- 200; pos_T <- 300; pos_C <- 900
cond <- sprintf("--condition=1:%d:A:C", pos_C)
write_vcf <- function(name, G, pos) {
  f <- file.path(tmpdir, name)
  gt <- c("0/0", "0/1", "1/1")
  body <- vapply(seq_along(pos), function(j) paste(c("1", pos[j], sprintf("1:%d:A:C", pos[j]), "A", "C", ".", "PASS", ".", "GT",
                                                     gt[G[, j] + 1]), collapse = "\t"), "")
  writeLines(c("##fileformat=VCFv4.2", "##contig=<ID=1>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
               paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", ids), collapse = "\t"), body), f)
  sh(sprintf("bgzip -f '%s'", f)); sh(sprintf("tabix -f -C -p vcf '%s.gz'", f))
  paste0(f, ".gz")
}

# --- independent saddlepoint p-value (two-sided, as SPA()/SPA_fast() in SAIGE) --------------------------------
# binary: CGF of sum g*y with y ~ Bernoulli(mu); survival: centred Poisson CGF, as in SAIGE's SPA_survival.
spa_two_sided <- function(q, qinv, mu, g, trait) {
  if (trait == "binary") {
    K  <- function(t) sum(log(1 - mu + mu * exp(g * t)))
    K1 <- function(t) sum(mu * g / ((1 - mu) * exp(-g * t) + mu))
    K2 <- function(t) { e <- exp(-g * t); sum((1 - mu) * mu * g^2 * e / ((1 - mu) * e + mu)^2) }
  } else {
    K  <- function(t) sum(mu * (exp(g * t) - 1 - g * t))
    K1 <- function(t) sum(mu * g * (exp(g * t) - 1))
    K2 <- function(t) sum(mu * g^2 * exp(g * t))
  }
  tailp <- function(x) {
    f <- function(t) K1(t) - x; lo <- -1; hi <- 1
    while (f(lo) > 0) lo <- 2 * lo
    while (f(hi) < 0) hi <- 2 * hi
    z <- uniroot(f, c(lo, hi), tol = 1e-12)$root
    w <- sign(z) * sqrt(2 * (z * x - K(z))); v <- z * sqrt(K2(z))
    pnorm(w + log(v / w) / w, lower.tail = z < 0)
  }
  tailp(q) + tailp(qinv)
}
# The same p-value with the SPA_fast approximation that step 2 uses when at least half of the samples are non-carriers
# (no sparse GRM): exact CGF for the carriers, normal for the non-carriers with mean NAmu = m1 - sum_B(mu g) and
# variance NAsigma = var* - sum_B(mu(1-mu) g^2) (binary) or var* - sum_B(mu g^2) (survival).
spa_fast_two_sided <- function(q, qinv, mu, g, trait, var2, B) {
  muB <- mu[B]; gB <- g[B]
  if (trait == "binary") {
    NAmu <- sum(mu * g) - sum(muB * gB); NAs <- var2 - sum(muB * (1 - muB) * gB^2)
    K  <- function(t) sum(log(1 - muB + muB * exp(gB * t))) + NAmu * t + 0.5 * NAs * t^2
    K1 <- function(t) sum(muB * gB / ((1 - muB) * exp(-gB * t) + muB)) + NAmu + NAs * t
    K2 <- function(t) { e <- exp(-gB * t); sum((1 - muB) * muB * gB^2 * e / ((1 - muB) * e + muB)^2) + NAs }
  } else {
    NAs <- var2 - sum(muB * gB^2)
    K  <- function(t) sum(muB * (exp(gB * t) - 1 - gB * t)) + 0.5 * NAs * t^2
    K1 <- function(t) sum(muB * gB * (exp(gB * t) - 1)) + NAs * t
    K2 <- function(t) sum(muB * gB^2 * exp(gB * t)) + NAs
  }
  tailp <- function(x) {
    f <- function(t) K1(t) - x; lo <- -1; hi <- 1
    while (f(lo) > 0) lo <- 2 * lo
    while (f(hi) < 0) hi <- 2 * hi
    z <- uniroot(f, c(lo, hi), tol = 1e-12)$root
    w <- sign(z) * sqrt(2 * (z * x - K(z))); v <- z * sqrt(K2(z))
    pnorm(w + log(v / w) / w, lower.tail = z < 0)
  }
  tailp(q) + tailp(qinv)
}
# Covariate-adjusted genotype g~ = g - X (X'WX)^-1 X'W g (W = mu(1-mu) binary, mu survival; survival X has the extra
# intercept column X1_fg used by step 2), q_c = Tstat_c / sqrt(var_c / var*) (+ m1 = sum(mu g~) for binary), with
# var* = var / variance ratio the variance before the ratio. Returns the R p-value and, binary only, SPAtest's.
oracle_spa_c <- function(prefix, row, g, trait) {
  m <- load_null(prefix); mu <- as.numeric(m$fitted.values)
  X <- if (trait == "survival") m$obj.noK$X1_fg else m$X
  w <- if (trait == "binary") mu * (1 - mu) else mu
  gt <- g - as.numeric(X %*% solve(crossprod(X, X * w), crossprod(X, w * g)))
  ratio <- as.numeric(read.table(paste0(prefix, ".varianceRatio.txt"))[1, 1])
  var2 <- row$var / ratio
  s <- row$Tstat_c / sqrt(row$var_c / var2)
  if (trait == "binary") {
    m1 <- sum(mu * gt); q <- s + m1; qinv <- m1 - s
    p_sat <- if (requireNamespace("SPAtest", quietly = TRUE)) SPAtest:::Saddle_Prob(q, mu, gt, Cutoff = 0, alpha = 5e-8)$p.value else NA
  } else { q <- s; qinv <- -s; p_sat <- NA }
  vg <- if (trait == "binary") sum(mu * (1 - mu) * gt^2) else sum(mu * gt^2)
  c(p_R = spa_two_sided(q, qinv, mu, gt, trait), p_SPAtest = p_sat,
    p_R_fast = spa_fast_two_sided(q, qinv, mu, gt, trait, var2, which(g != 0)), var2 = var2, var_gtilde = vg)
}

step1_surv <- function(prefix) {
  sh(sprintf(paste("Rscript '%s/extdata/step1_fitNULLGLMM.R' --plinkFile='%s' --phenoFile='%s'",
    "--phenoCol=y_survival --eventTimeCol=time --eventTimeBinSize=0.5 --covarColList=x1,x2 --qCovarColList=x2 --sampleIDColinphenoFile=IID",
    "--traitType=survival --outputPrefix='%s' --nThreads=1 --LOCO=FALSE --isCateVarianceRatio=FALSE",
    "--IsOverwriteVarianceRatioFile=TRUE > '%s.log' 2>&1"), repo, plink_prefix, pheno, prefix, prefix))
}
zstat <- function(r) abs(r$Tstat) / sqrt(r$var)
zstat_c <- function(r) abs(r$Tstat_c) / sqrt(r$var_c)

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
  o <- oracle_spa_c(p, tA, G_T, tr)
  cat("target oracle:", paste(names(o), signif(o, 5), sep = "=", collapse = ", "), "\n")
  dl <- log10(tA$p.value_c) - log10(o["p_R_fast"]); dle <- log10(tA$p.value_c) - log10(o["p_R"])
  expect(paste(tr, "(b) target p.value_c equals independent two-sided SPA p-value (fast)"), is.finite(dl) && abs(dl) < 0.005,
         sprintf("SAIGE %.5g, R SPA_fast %.5g, log10 ratio %.2g, p.value.NA_c %.4g", tA$p.value_c, o["p_R_fast"], dl, tA$p.value.NA_c))
  expect(paste(tr, "(b) target p.value_c close to the exact two-sided SPA p-value"), is.finite(dle) && abs(dle) < 0.03,
         sprintf("R exact SPA %.5g, log10 ratio %.2g", o["p_R"], dle))
  expect(paste(tr, "(b) target p.value_c is not half the two-sided SPA p-value"), is.finite(dl) && abs(dl + log10(2)) > 0.2)
  if (tr == "binary" && !is.na(o["p_SPAtest"]))
    expect("binary (b) independent R SPA agrees with SPAtest", abs(log10(o["p_R"] / o["p_SPAtest"])) < 0.001,
           sprintf("R %.5g, SPAtest %.5g", o["p_R"], o["p_SPAtest"]))

  if (tr == "binary") {
    # ER path: MAC 3 variant, exact test unconditionally, SPA after conditioning
    rR <- step2(p, file.path(tmpdir, "R_bin.txt"), cond, vcf = vR)
    xA <- rR[rR$POS == pos_R, ]; xB <- rB[rB$POS == pos_R, ]
    cat(sprintf("ER variant: MAC %d, |Z| %.3f, |Z_c| %.3f, p.value_c alone %s, after %s\n", xA$AC_Allele2, zstat(xA), zstat_c(xA),
                format(xA$p.value_c, digits = 7), format(xB$p.value_c, digits = 7)))
    expect("binary design: ER variant MAC <= 4 and |Z|, |Z_c| > 2", nrow(xA) == 1 && xA$AC_Allele2 <= 4 && zstat(xA) > 2 && zstat_c(xA) > 2)
    expect("binary (a) ER variant p.value_c identical alone and after other variants",
           nrow(xB) == 1 && identical(xA$p.value_c, xB$p.value_c),
           sprintf("%s vs %s", format(xA$p.value_c, digits = 7), format(xB$p.value_c, digits = 7)))
    # No oracle check for this variant: with 3 carriers q is near the edge of the lattice support, and SPA_fast's
    # non-carrier variance NAsigma = var* - sum_B mu(1-mu) g~^2 is slightly negative (var* from the default no-adjustment
    # score test), so step 2's SPA_fast and an exact SPA legitimately differ. That is unrelated to the conditional
    # SPA set-up checked here; (a) is the check for the exact-test path.
  }
}
finish()
