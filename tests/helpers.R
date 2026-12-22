# Shared helpers for the SAIGE numerical tests. Source with: source(file.path(dirname(...), "helpers.R"))
# Environment: SAIGE must be installed (library(SAIGE) must load in the Rscript used here);
# bgzip and tabix on PATH only for tests that need them. Repo root: first command-line argument,
# else $SAIGE_REPO, else the current directory.
.args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(.args) >= 1) .args[1] else Sys.getenv("SAIGE_REPO", "."))
inp  <- file.path(repo, "extdata", "input")
out_ex <- file.path(repo, "extdata", "output")      # bundled example outputs (sparse GRM)
sparse_grm <- file.path(out_ex, "sparseGRM_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx")
plink_prefix <- file.path(inp, "nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr_random1000")
pheno_file <- file.path(inp, "pheno_1000samples.txt_withdosages_withBothTraitTypes.txt")
vcf_file <- file.path(inp, "genotype_100markers.vcf.gz")
tmpdir <- tempfile("saige_test_"); dir.create(tmpdir)

sh <- function(cmd) { rc <- system(cmd); if (rc != 0) stop("command failed: ", cmd, call. = FALSE) }

# Step 1 on the bundled example data (or another PLINK file, `plink`). trait: "binary" or "quantitative".
step1 <- function(trait, prefix, sparse = FALSE, pheno = pheno_file, plink = plink_prefix) {
  sparse_args <- if (sparse) sprintf(paste("--sparseGRMFile='%s' --sparseGRMSampleIDFile='%s.sampleIDs.txt'",
                                           "--useSparseGRMtoFitNULL=TRUE --useSparseGRMforVarRatio=TRUE"),
                                     sparse_grm, sparse_grm) else ""
  sh(sprintf(paste("Rscript '%s/extdata/step1_fitNULLGLMM.R' --plinkFile='%s' --phenoFile='%s'",
    "--phenoCol=y_%s --covarColList=x1,x2 --qCovarColList=x2 --sampleIDColinphenoFile=IID",
    "--traitType=%s --outputPrefix='%s' --nThreads=1 --LOCO=FALSE --isCateVarianceRatio=%s",
    "--IsOverwriteVarianceRatioFile=TRUE %s > '%s.log' 2>&1"),
    repo, plink, pheno, trait, trait, prefix, if (sparse) "TRUE" else "FALSE", sparse_args, prefix))
}

# Step 2 single-variant test on the bundled VCF. `extra` is appended to the command line.
step2 <- function(prefix, out, extra = "", sparse = FALSE, vcf = vcf_file) {
  sparse_args <- if (sparse) sprintf("--sparseGRMFile='%s' --sparseGRMSampleIDFile='%s.sampleIDs.txt'",
                                     sparse_grm, sparse_grm) else ""
  sh(sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --vcfFile='%s' --vcfFileIndex='%s.csi'",
    "--vcfField=GT --chrom=1 --minMAF=0 --minMAC=2 --GMMATmodelFile='%s.rda'",
    "--varianceRatioFile='%s.varianceRatio.txt' --SAIGEOutputFile='%s' --LOCO=FALSE %s %s > '%s.log' 2>&1"),
    repo, vcf, vcf, prefix, prefix, out, sparse_args, extra, out))
  read.table(out, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
}

# Step 2 with any genotype input or a group file: everything except model, variance ratio and output is given in `args`.
step2_args <- function(prefix, out, args, LOCO = FALSE) {
  sh(sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt'",
    "--SAIGEOutputFile='%s' --LOCO=%s %s > '%s.log' 2>&1"), repo, prefix, prefix, out, if (LOCO) "TRUE" else "FALSE", args, out))
  read.table(out, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
}

# Reading and bookkeeping.
.fails <- character(0)
expect <- function(name, ok, detail = "") {
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", name, if (nzchar(detail)) paste0("  (", detail, ")") else ""))
  if (!isTRUE(ok)) .fails <<- c(.fails, name)
}
max_rel <- function(a, b) { ok <- !is.na(a) & !is.na(b); if (!any(ok)) return(0); max(abs(a[ok] - b[ok]) / pmax(abs(b[ok]), 1e-300)) }
max_dlogp <- function(a, b) max(abs(-log10(a) + log10(b)))
finish <- function() {
  unlink(tmpdir, recursive = TRUE)
  if (length(.fails)) { cat("FAIL:", paste(.fails, collapse = "; "), "\n"); quit(status = 1) }
  cat("PASS\n")
}

# Dense null-model quantities for the no-GRM score test (the independent oracle).
load_null <- function(prefix) { e <- new.env(); load(paste0(prefix, ".rda"), envir = e); e$modglmm }
read_vcf_dosage <- function(vcf = vcf_file) {
  hdr <- strsplit(grep("^#CHROM", readLines(gzfile(vcf), 200), value = TRUE)[1], "\t")[[1]]
  v <- read.table(gzfile(vcf), comment.char = "#", sep = "\t", stringsAsFactors = FALSE, colClasses = "character")
  colnames(v) <- hdr
  v
}
dosage <- function(x) c("0/0" = 0, "0/1" = 1, "1/0" = 1, "1/1" = 2)[x]

# Dense oracle for the no-sparse-GRM full score test (use with --is_noadjCov=FALSE). Returns var and Tstat for
# the variants in `r` (a step 2 result table): var = g'Pg * tau1 * varianceRatio (binary: tau1 term is 1),
# P = W - WX(X'WX)^-1 X'W, W = mu(1-mu) (binary) or 1/tau1 (quantitative); Tstat = adjusted g'(y-mu) (/tau1).
oracle_nosparse <- function(prefix, r, trait, vcf = vcf_file) {
  v <- read_vcf_dosage(vcf)
  m <- load_null(prefix); ids <- m$sampleID; X <- m$X; tau <- m$theta
  mu <- as.numeric(m$fitted.values); res <- as.numeric(m$y) - mu
  mu2 <- if (trait == "binary") mu * (1 - mu) else rep(1 / tau[1], length(mu))
  XWX <- crossprod(X, X * mu2)
  ratio <- as.numeric(read.table(paste0(prefix, ".varianceRatio.txt"))[1, 1])
  t(sapply(r$POS, function(pos) {
    g <- as.numeric(dosage(unlist(v[as.integer(v$POS) == pos, ][1, ids]))); g[is.na(g)] <- mean(g, na.rm = TRUE)
    gWX <- crossprod(g * mu2, X)
    var0 <- sum(g^2 * mu2) - as.numeric(gWX %*% solve(XWX, t(gWX)))
    S <- (sum(g * res) - as.numeric(gWX %*% solve(XWX, crossprod(X, res)))) / (if (trait == "binary") 1 else tau[1])
    c(var = var0 * (if (trait == "binary") 1 else tau[1]) * ratio, Tstat = S) }))
}

# Simulated phenotypes WITH signal, built from the bundled genotypes/covariates (no real data).
# Quantitative: bundled y_quantitative + effects; binary: Bernoulli(logistic(a0 + 0.3 x1 + effects)), a0 set for the requested prevalence (default 10%).
# Effects: four single causal variants (allele counts nearest 900, 250, 100, 25; effect = target z * approximate SE)
# and a rare-variant burden effect on the missense/lof variants of GENE1 with 1 <= AC <= 20.
# Returns the pheno file path plus the truth (single causal POS/effects and the rare-burden variants).
sim_signal <- function(path = file.path(tmpdir, "pheno_signal.txt"), seed = 20261123, prevalence = 0.1) {
  d <- read.table(pheno_file, header = TRUE, stringsAsFactors = FALSE)
  v <- read_vcf_dosage(); ids <- as.character(d$IID)
  G <- sapply(v$POS, function(p) as.numeric(dosage(unlist(v[as.integer(v$POS) == p, ][1, ids])))); colnames(G) <- v$POS
  ac <- colSums(G)
  pick <- sapply(c(900, 250, 100, 25), function(t) names(which.min(abs(ac - t))))
  pick <- unique(pick)
  ss <- sapply(pick, function(p) sum((G[, p] - mean(G[, p]))^2))
  z <- c(7, 5, 4.5, 3.5)[seq_along(pick)]
  b_q <- z * sd(d$y_quantitative) / sqrt(ss)          # per-allele effect, quantitative trait
  b_b <- z / sqrt(ss * 0.09)                          # per-allele log odds ratio, binary trait (prevalence ~ 0.1)
  grp <- strsplit(readLines(file.path(inp, "group_new_chrposa1a2.txt"))[1:2], " ")
  gv <- grp[[1]][-(1:2)]; ga <- grp[[2]][-(1:2)]
  gpos <- as.integer(sub("^1:([0-9]+):.*", "\\1", gv))
  rare <- gpos[ga %in% c("lof", "missense") & as.character(gpos) %in% colnames(G) & ac[as.character(gpos)] >= 1 & ac[as.character(gpos)] <= 20]
  burden <- as.numeric(rowSums(G[, as.character(rare), drop = FALSE]))
  set.seed(seed)
  yq <- d$y_quantitative + as.numeric(G[, pick] %*% b_q) + 1.2 * burden
  rest <- 0.3 * d$x1 + as.numeric(G[, pick] %*% b_b) + 1.5 * burden
  a0 <- uniroot(function(a) mean(plogis(a + rest)) - prevalence, c(-15, 5))$root   # default prevalence 10%
  lp <- a0 + rest
  yb <- rbinom(length(lp), 1, plogis(lp))
  write.table(data.frame(IID = d$IID, x1 = d$x1, x2 = d$x2, y_binary = yb, y_quantitative = yq),
              path, sep = "\t", quote = FALSE, row.names = FALSE)
  list(path = path, causal = data.frame(POS = as.integer(pick), AC = ac[pick], beta_quantitative = b_q, beta_binary = b_b),
       rare_pos = rare, rare_burden_carriers = sum(burden > 0), beta_rare_quantitative = 1.2, beta_rare_binary = 1.5)
}

# Copy of the bundled VCF with REF/ALT swapped and genotypes recoded, indexed (needs bgzip and tabix).
# Every variant with ALT frequency < 0.5 becomes an ALT-major variant; results must not depend on the coding.
swap_vcf <- function(out = file.path(tmpdir, "swapped.vcf.gz")) {
  for (tool in c("bgzip", "tabix")) if (Sys.which(tool) == "") stop("required tool not found on PATH: ", tool)
  awk <- paste0("awk 'BEGIN{FS=OFS=\"\\t\"} /^#/{print;next} {t=$4;$4=$5;$5=t; ",
                "for(i=10;i<=NF;i++){g=$i; if(g==\"0/0\")$i=\"1/1\"; else if(g==\"1/1\")$i=\"0/0\"; ",
                "else if(g==\"0|0\")$i=\"1|1\"; else if(g==\"1|1\")$i=\"0|0\"} print}'")
  sh(sprintf("gzip -dc '%s' | %s | bgzip -c > '%s'", vcf_file, awk, out))
  sh(sprintf("tabix -f -C -p vcf '%s'", out))
  out
}

# --- Saddlepoint approximation (SPA) oracles, independent of SAIGE's C++ code ---------------------------------
# Two-sided SPA p-value as returned by SAIGE's SPA() / SPA_fast() (src/SPA.cpp): P(S >= q) + P(S <= qinv) with the
# Lugannani-Rice / Barndorff-Nielsen tail formula at the saddlepoint of each tail. Computed on the natural-log scale
# (log.p = TRUE returns log p, for p-values below the double range).
# binary: CGF of sum g*y with y ~ Bernoulli(mu); survival: centred Poisson CGF, as in SAIGE's SPA_survival.
.spa_cgf <- function(mu, g, trait) {
  if (trait == "binary") {
    list(K  = function(t) { gt <- g * t; sum(ifelse(gt > 0, gt + log(mu + (1 - mu) * exp(-gt)), log(1 - mu + mu * exp(gt)))) },
         K1 = function(t) sum(mu * g / ((1 - mu) * exp(-g * t) + mu)),
         K2 = function(t) { e <- exp(-g * t); sum((1 - mu) * mu * g^2 * e / ((1 - mu) * e + mu)^2) })
  } else {
    list(K  = function(t) sum(mu * (exp(g * t) - 1 - g * t)),
         K1 = function(t) sum(mu * g * (exp(g * t) - 1)),
         K2 = function(t) sum(mu * g^2 * exp(g * t)))
  }
}
# Bracket for the saddlepoint equation K'(t) = x by doubling from +-1; at most 50 doublings (|t| up to 2^50),
# then stop: x is outside (or numerically at the edge of) the support of the score.
.spa_bracket <- function(f, dir) {
  b <- dir
  for (i in 1:50) {
    v <- f(b)
    if (!is.finite(v)) stop(sprintf("SPA oracle: K'(t) - x is not finite at t = %g while bracketing the saddlepoint", b), call. = FALSE)
    if (dir * v >= 0) return(b)
    b <- 2 * b
  }
  stop(sprintf("SPA oracle: no saddlepoint bracket with |t| <= %g (x outside the support of the score?)", abs(b) / 2), call. = FALSE)
}
.spa_tail_logp <- function(cgf, x) {
  f <- function(t) cgf$K1(t) - x
  z <- uniroot(f, c(.spa_bracket(f, -1), .spa_bracket(f, 1)), tol = 1e-12)$root
  w <- sign(z) * sqrt(2 * (z * x - cgf$K(z))); v <- z * sqrt(cgf$K2(z))
  pnorm(w + log(v / w) / w, lower.tail = z < 0, log.p = TRUE)
}
# .log_add(-Inf, -Inf) and the tail formula at z ~ 0 (w, v -> 0) give NaN; neither occurs at |Z| above the SPA cutoff.
.log_add <- function(a, b) { m <- max(a, b); m + log1p(exp(min(a, b) - m)) }
spa_two_sided <- function(q, qinv, mu, g, trait, log.p = FALSE) {
  cgf <- .spa_cgf(mu, g, trait)
  lp <- .log_add(.spa_tail_logp(cgf, q), .spa_tail_logp(cgf, qinv))
  if (log.p) lp else exp(lp)
}
# The same p-value with the SPA_fast approximation that step 2 uses when at least half of the samples are non-carriers
# (and no sparse GRM): exact CGF for the carriers B, normal for the non-carriers with mean NAmu = m1 - sum_B(mu g) and
# variance NAsigma = var* - sum_B(mu(1-mu) g^2) (binary) or var* - sum_B(mu g^2) (survival).
spa_fast_two_sided <- function(q, qinv, mu, g, trait, var2, B, log.p = FALSE) {
  muB <- mu[B]; gB <- g[B]; cB <- .spa_cgf(muB, gB, trait)
  if (trait == "binary") {
    NAmu <- sum(mu * g) - sum(muB * gB); NAs <- var2 - sum(muB * (1 - muB) * gB^2)
  } else {
    NAmu <- 0; NAs <- var2 - sum(muB * gB^2)
  }
  cgf <- list(K  = function(t) cB$K(t) + NAmu * t + 0.5 * NAs * t^2,
              K1 = function(t) cB$K1(t) + NAmu + NAs * t,
              K2 = function(t) cB$K2(t) + NAs)
  lp <- .log_add(.spa_tail_logp(cgf, q), .spa_tail_logp(cgf, qinv))
  if (log.p) lp else exp(lp)
}
# Independent conditional SPA p-value for one step 2 result row (single-variant test, no sparse GRM, --condition).
# g: genotype (dosage) vector of the variant; ids: sample IDs of g (reordered to the null model's samples), default the
# model order. Covariate-adjusted genotype g~ = g - X (X'WX)^-1 X'W g (W = mu(1-mu) binary, mu survival; survival X has
# the extra intercept column X1_fg used by step 2), q_c = Tstat_c / sqrt(var_c / var*) (+ m1 = sum(mu g~) for binary),
# with var* = var / variance ratio the variance before the ratio. The ratio is the one step 2 applies: the
# "null_noXadj" row of the variance ratio file with --is_noadjCov=TRUE (the command-line default; --condition switches
# is_fastTest off, so the whole run uses it), else the "null" row (noadjCov = FALSE for --is_noadjCov=FALSE).
# Returns log10 p-values of the exact SPA (log10p_R), the SPA_fast approximation (log10p_R_fast) and, binary only,
# SPAtest (log10p_SPAtest; NA if SPAtest is not installed), plus `fast` (TRUE when step 2 uses SPA_fast: at least half
# of the samples are non-carriers), the ratio used, var2 and var_gtilde (the variance of g~ under the null model).
oracle_spa_c <- function(prefix, row, g, trait, ids = NULL, noadjCov = TRUE) {
  m <- load_null(prefix); mu <- as.numeric(m$fitted.values)
  if (!is.null(ids)) { i <- match(as.character(m$sampleID), as.character(ids)); stopifnot(!anyNA(i)); g <- g[i] }
  X <- if (trait == "survival") m$obj.noK$X1_fg else m$X
  w <- if (trait == "binary") mu * (1 - mu) else mu
  gt <- g - as.numeric(X %*% solve(crossprod(X, X * w), crossprod(X, w * g)))
  vr <- read.table(paste0(prefix, ".varianceRatio.txt"), stringsAsFactors = FALSE)
  vr_type <- if (noadjCov && any(vr[, 2] == "null_noXadj")) "null_noXadj" else "null"
  ratio <- as.numeric(vr[vr[, 2] == vr_type, 1][1])
  var2 <- row$var / ratio
  s <- row$Tstat_c / sqrt(row$var_c / var2)
  if (trait == "binary") {
    m1 <- sum(mu * gt); q <- s + m1; qinv <- m1 - s
    lp_sat <- if (requireNamespace("SPAtest", quietly = TRUE))
      log10(SPAtest:::Saddle_Prob(q, mu, gt, Cutoff = 0, alpha = 5e-8)$p.value) else NA
  } else { q <- s; qinv <- -s; lp_sat <- NA }
  vg <- if (trait == "binary") sum(mu * (1 - mu) * gt^2) else sum(mu * gt^2)
  c(log10p_R = spa_two_sided(q, qinv, mu, gt, trait, log.p = TRUE) / log(10), log10p_SPAtest = lp_sat,
    log10p_R_fast = spa_fast_two_sided(q, qinv, mu, gt, trait, var2, which(g != 0), log.p = TRUE) / log(10),
    fast = mean(g == 0) >= 0.5, ratio = ratio, var2 = var2, var_gtilde = vg)
}
# log10 of a p-value as written by step 2 ("1.234560E-05", or "3.2E-520" on the log scale below the double range).
log10p_chr <- function(s) {
  s <- trimws(as.character(s)); e <- grepl("[eE]", s)
  ifelse(e, log10(as.numeric(sub("[eE].*$", "", s))) + as.numeric(ifelse(e, sub("^.*[eE]", "", s), "0")), log10(as.numeric(s)))
}
