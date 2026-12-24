#!/usr/bin/env Rscript
# Weights in the group file: multiplying all weights by a constant must not change the p-values, and must divide BETA_Burden by
# the constant. Up to 1.5.5 this failed for masks with ultra-rare variants (MAC <= 10), which are collapsed into one marker,
# max(weight x genotype). This marker was then treated as a dosage: values <= --dosage_zerod_cutoff were set to 0 (small weights:
# carriers lost, step 2 could stop), and with a mean above 1 it was replaced by 2 - weight x genotype (large weights).
# With a sparse GRM, small weights also gave a variance of 0, because the solver stops at an absolute residual.
# Simulated hard calls and phenotypes for the bundled samples, fixed seed; every weight scheme is its own set.
# UR: 6 ultra-rare variants.  MIX: the same and 3 variants with MAC 15, 25 and 40.
# 1. Weights 0.1, 10 and 100 against 1, and mixed weights against the same weights x 10 and x 300 (weighted MAC above the number of
#    samples). Binary and quantitative, --r.corr=0 and 1, set-based output and the row of the collapsed marker in
#    .singleAssoc.txt; binary also with --condition.
# 2. Quantitative, mixed weights: Burden and SKAT p-values and BETA against a dense calculation in R.
# 3. Sparse GRM, quantitative, weights 0.01 to 100, also sets with 1 and 2 carriers: against weight 1 and a dense calculation. The
#    MAC limits are set so that the sparse GRM and the same variance ratio are used for all weights.
# 4. Weights of 0: masks and sets in which all tested variants have weight 0 have no rows, also no Cauchy row; the other masks and
#    sets are tested, also if such a set is the last one of a chunk or of the file. With --condition, and with PLINK input.
# Uses up to 4 cores (MC_CORES).
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
suppressMessages({ library(SKAT); library(Matrix); library(parallel) })
for (tool in c("bgzip", "tabix")) if (Sys.which(tool) == "") stop("required tool not found on PATH: ", tool)
cores <- getOption("mc.cores", min(4L, max(1L, detectCores(), na.rm = TRUE)))
P_TOL <- 1e-2   # -log10 p between weight schemes; the saddlepoint root and the SKAT-O integral are numerical and depend slightly on the scale
B_TOL <- 2e-3   # relative, BETA x weight between weight schemes, and dense calculation (SKAT uses rho = 0.999 for the Burden test)
SP_TOL <- 0.05  # relative, sparse GRM: the solver of step 2 stops early (squared residual 0.02), the dense calculation is exact

# --- simulated data ---
d <- read.table(pheno_file, header = TRUE, stringsAsFactors = FALSE); ids <- as.character(d$IID); n <- nrow(d); set.seed(156)
carriers <- function(k) { g <- numeric(n); g[sample(n, k)] <- 1; g }
mac <- c(3, 4, 6, 7, 8, 5, 15, 25, 40, 300); G <- sapply(mac, carriers)
b <- as.numeric(rowSums(G[, 1:9]) > 0)                                                        # variant 10 is only used for --condition
yb <- rbinom(n, 1, plogis(-1.2 + 0.3 * d$x1 + 0.75 * b + 0.3 * G[, 10])); yq <- d$y_quantitative + sd(d$y_quantitative) * (0.3 * b + 0.2 * G[, 10])
mac <- c(mac, 1, 1); G <- cbind(G, carriers(1), carriers(1)); pos <- 10 * seq_along(mac)       # variants 11 and 12: singletons
ph <- file.path(tmpdir, "ph.txt")
write.table(data.frame(IID = d$IID, x1 = d$x1, x2 = d$x2, y_binary = yb, y_quantitative = yq), ph, sep = "\t", quote = FALSE, row.names = FALSE)
f <- file.path(tmpdir, "g.vcf")
writeLines(c("##fileformat=VCFv4.2", "##contig=<ID=1>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", ids), collapse = "\t"),
             sapply(seq_along(pos), function(j) paste(c("1", pos[j], sprintf("1:%d:A:C", pos[j]), "A", "C", ".", "PASS", ".", "GT",
                                                        c("0/0", "0/1")[G[, j] + 1]), collapse = "\t"))), f)
sh(sprintf("bgzip -f '%s' && tabix -f -C -p vcf '%s.gz'", f, f)); vcf <- paste0(f, ".gz")
vcf_args <- sprintf("--vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT --chrom=1", vcf, vcf)
# the same genotypes in PLINK format (allele 1 = ALT; two bits per sample: 3 = no ALT allele, 2 = one)
bed <- file.path(tmpdir, "g"); code <- rbind(3 - G, matrix(0, -n %% 4, ncol(G)))
writeBin(as.raw(c(0x6c, 0x1b, 0x01, colSums(matrix(code, 4) * 4^(0:3)))), paste0(bed, ".bed"))
writeLines(sprintf("1 1:%d:A:C 0 %d C A", pos, pos), paste0(bed, ".bim")); writeLines(paste(ids, ids, 0, 0, 0, -9), paste0(bed, ".fam"))
plink_args <- sprintf("--bedFile='%s.bed' --bimFile='%s.bim' --famFile='%s.fam' --AlleleOrder=alt-first", bed, bed, bed)

# --- group files ---
lines <- function(name, j, w, anno = rep("lof", length(j)))
  c(paste(name, "var", paste0("1:", pos[j], ":A:C", collapse = " ")), paste(name, "anno", paste(anno, collapse = " ")), paste(name, "weight", paste(w, collapse = " ")))
write_sets <- function(file, S, W) { f <- file.path(tmpdir, file)
  writeLines(unlist(lapply(names(W), function(k) lapply(names(S), function(s) lines(paste0(s, "_", k), S[[s]], W[[k]][S[[s]]])))), f); f }
mixw <- c(0.5, 0.9, 0.1, 0.15, 0.1, 0.15, 0.5, 0.9, 0.1, 1, 0.5, 0.9); const <- function(w) rep(w, length(mac))
S <- list(UR = 1:6, MIX = 1:9)                                                                # the smallest weights first, so that there are sets after them
W <- list(w0.1 = const(0.1), w1 = const(1), w10 = const(10), w100 = const(100), mixed = mixw, mixed_x10 = 10 * mixw, mixed_x300 = 300 * mixw)
P <- list(c("w0.1", "w1", 0.1), c("w10", "w1", 10), c("w100", "w1", 100), c("mixed", "mixed_x10", 0.1), c("mixed_x300", "mixed_x10", 30))
g_scale <- write_sets("scale.grp", S, W)
S_sp <- list(ONE = 11, TWO = 11:12, UR = 1:6, MIX = 1:9, ONEMIX = c(7, 11))
W_sp <- list(w0.01 = const(0.01), w0.1 = const(0.1), w1 = const(1), w100 = const(100), mixed_x0.01 = 0.01 * mixw, mixed = mixw)
P_sp <- list(c("w0.01", "w1", 0.01), c("w0.1", "w1", 0.1), c("w100", "w1", 100), c("mixed_x0.01", "mixed", 0.01))
g_sparse <- write_sets("sparse.grp", S_sp, W_sp)
# weights of 0, read in chunks of two sets
la <- c("lof", "missense"); g_zero <- file.path(tmpdir, "zero.grp"); l2 <- rep(la, c(6, 3))
writeLines(c(lines("ALL0_FIRST", 1:9, rep(0, 9), l2),                                          # all weights of the set 0
             lines("NONE", c(1:6, 10), c(rep(0, 6), 1)),                                       # the only variant with a weight is above the maximum MAF
             lines("UR0", 1:9, rep(0:1, c(6, 3))),                                             # all ultra-rare variants 0, others 1
             lines("RARE", 7:9, c(1, 1, 1)),                                                   # must equal UR0
             lines("LOF0_RARE", 1:9, rep(1:0, c(6, 3)), rev(rep(la, c(3, 6)))),                # lof mask (not ultra-rare): all weights 0
             lines("LOF0_UR", 1:9, rep(0:1, c(6, 3)), l2),                                     # lof mask (ultra-rare): all weights 0
             lines("NORMAL", 1:9, rep(1, 9)),
             lines("BOTH0", 1:10, rep(0:1, c(9, 1)), c(l2, "lof")),                            # both masks; variant 10 is above the maximum MAF
             lines("LAST_TESTED", 1:9, rep(1, 9)),
             lines("ALL0_LAST", 7, 0)), g_zero)
zero_tested <- c("UR0", "RARE", "LOF0_RARE", "LOF0_UR", "NORMAL", "LAST_TESTED"); zero_skipped <- c("ALL0_FIRST", "NONE", "BOTH0", "ALL0_LAST")

# --- running SAIGE: NULL if step 2 stops ---
run <- function(p, rc, grp, anno = "lof", extra = "", geno = vcf_args) { o <- tempfile("out", tmpdir)
  x <- tryCatch(step2_args(p, o, sprintf(paste("%s --minMAF=0 --minMAC=0.5 --groupFile='%s' --annotation_in_groupTest=%s --maxMAF_in_groupTest=0.1",
    "--is_single_in_groupTest=TRUE --minGroupMAC_in_BurdenTest=0.5 --r.corr=%d %s"), geno, grp, anno, rc, extra)), error = function(e) NULL)
  log <- readLines(paste0(o, ".log"))
  if (is.null(x)) { cat(paste0("  step 2 stopped; end of the log:\n", paste0("    ", tail(log, 4), "\n", collapse = ""))); return(NULL) }
  s <- read.table(paste0(o, ".singleAssoc.txt"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  if (grp != g_zero) { x$UR_marker_p <- s$p.value[match(paste0(x$Region, ":lof:0.1"), s$MarkerID)]; return(x[x$Group != "Cauchy", ]) }
  list(x = x, single = s, log = log, index = readLines(paste0(o, ".index")))
}
# largest difference; Inf if a value is missing
dp <- function(a, b) { a <- as.numeric(unlist(a)); b <- as.numeric(unlist(b)); if (!length(a) || length(a) != length(b) || anyNA(a) || anyNA(b)) Inf else max(abs(log10(a) - log10(b))) }
de <- function(a, b) { a <- as.numeric(unlist(a)); b <- as.numeric(unlist(b)); if (!length(a) || length(a) != length(b) || anyNA(a) || anyNA(b)) Inf else max(abs(a / b - 1)) }

compare_scales <- function(label, x, S, W, P) {
  expect(paste0(label, ": step 2 completes and every set is in the output"), !is.null(x) && all(c(outer(names(S), names(W), paste, sep = "_")) %in% x$Region))
  if (is.null(x)) return(invisible())
  pc <- grep("^Pvalue|^UR_marker_p", names(x), value = TRUE); bc <- grep("^BETA", names(x), value = TRUE)
  row <- function(s, k) x[match(paste0(s, "_", k), x$Region), ]
  expect(paste0(label, ": MAC is not negative"), all(x$MAC > 0))
  for (s in names(S)) for (k in P) {
    a <- row(s, k[1]); r <- row(s, k[2]); u <- dp(a[pc], r[pc]); v <- de(a[bc] * as.numeric(k[3]), r[bc])
    expect(sprintf("%s, %s: %s = %s", label, s, k[1], k[2]), u < P_TOL && v < B_TOL, sprintf("max diff -log10 p %.2g, BETA x weight %.2g", u, v)) }
}

# --- dense calculation, quantitative trait: collapsed marker max(weight x genotype), other variants weight x genotype ---
dense <- function(p, j, w, sparse = FALSE) {
  m <- load_null(p); i <- match(as.character(m$sampleID), ids); X <- m$X; g <- sweep(G[i, j, drop = FALSE], 2, w[j], "*"); u <- mac[j] <= 10
  g <- cbind(g[, !u, drop = FALSE], apply(g[, u, drop = FALSE], 1, max)); A <- g - X %*% solve(crossprod(X), crossprod(X, g))
  Sc <- as.numeric(crossprod(A, as.numeric(m$y) - as.numeric(m$fitted.values))) / m$theta[1]
  vr <- read.table(paste0(p, ".varianceRatio.txt"))
  V <- if (!sparse) crossprod(A) * vr[1, 1] else {                                              # the ratio includes 1 / tau
    k <- match(as.character(m$sampleID), as.character(read.table(paste0(sparse_grm, ".sampleIDs.txt"))[, 1]))
    K <- as.matrix(readMM(sparse_grm))[k, k]; K <- pmax(K, t(K))
    crossprod(A, solve(diag(m$theta[1], length(i)) + m$theta[2] * K, A)) * vr[vr[, 2] == "sparse" & vr[, 3] == 1, 1] }
  list(burden = pchisq(sum(Sc)^2 / sum(V), 1, lower.tail = FALSE), beta0 = sum(Sc) / sum(diag(V)), beta1 = sum(Sc) / sum(V),
       marker = pchisq(Sc[ncol(g)]^2 / V[ncol(g), ncol(g)], 1, lower.tail = FALSE),
       skat = if (ncol(g) == 1) pchisq(Sc^2 / V[1, 1], 1, lower.tail = FALSE) else
         SKAT:::Get_PValue.Lambda(eigen(V, symmetric = TRUE, only.values = TRUE)$values, sum(Sc^2))$p.value)
}
compare_dense <- function(label, p, rc, x, S, W, k, tol, ...) for (s in names(S)) {
  D <- dense(p, S[[s]], W[[k]], ...); y <- x[match(paste0(s, "_", k), x$Region), ]
  r <- c(Burden = y$Pvalue_Burden / D$burden, collapsed_marker = y$UR_marker_p / D$marker, BETA = y$BETA_Burden / if (rc == 0) D$beta0 else D$beta1,
         if (rc == 0) c(SKAT = y$Pvalue_SKAT / D$skat))
  expect(sprintf("%s, %s %s: equal to the dense calculation", label, s, k), !anyNA(r) && all(abs(r - 1) < tol), paste(names(r), sprintf("%.5f", r), collapse = ", "))
}

# --- all runs ---
model <- function(m) file.path(tmpdir, m)
r <- mclapply(c("binary", "quantitative", "sparse"), function(m) step1(if (m == "sparse") "quantitative" else m, model(m), sparse = m == "sparse", pheno = ph), mc.cores = cores, mc.preschedule = FALSE)
if (any(sapply(r, inherits, "try-error"))) stop("step 1 failed")
cond <- "--condition=1:100:A:C"
sp_opt <- sprintf("--sparseGRMFile='%s' --sparseGRMSampleIDFile='%s.sampleIDs.txt' --cateVarRatioMinMACVecExclude=1000000,2000000 --cateVarRatioMaxMACVecInclude=2000000", sparse_grm, sparse_grm)
jobs <- list()
for (tr in c("binary", "quantitative")) for (rc in 0:1) { l <- sprintf("%s, --r.corr=%d", tr, rc)
  jobs[[l]] <- list(model(tr), rc, g_scale)
  for (cc in c("", cond)) jobs[[paste0(l, if (cc != "") " --condition", ", weights of 0")]] <- list(model(tr), rc, g_zero, "lof,missense", paste("--groups_per_chunk=2", cc))
  if (tr == "quantitative") jobs[[paste0(l, ", weights of 0, PLINK")]] <- list(model(tr), rc, g_zero, "lof,missense", "--groups_per_chunk=2", plink_args) }
# Not for the quantitative trait: conditional results of a mask with one tested marker (UR) depend on the scale there (#226)
jobs[["binary, --r.corr=0 --condition"]] <- list(model("binary"), 0, g_scale, "lof", cond)
for (rc in 0:1) jobs[[sprintf("sparse GRM, quantitative, --r.corr=%d", rc)]] <- list(model("sparse"), rc, g_sparse, "lof", sp_opt)
res <- mclapply(jobs, function(j) do.call(run, j), mc.cores = cores, mc.preschedule = FALSE)

# --- checks ---
for (l in names(jobs)) { cat("\n==", l, "==\n"); j <- jobs[[l]]; x <- res[[l]]; rc <- j[[2]]
  if (inherits(x, "try-error")) stop(x)
  if (j[[3]] == g_scale) {
    compare_scales(l, x, S, W, P); if (is.null(x)) next
    if (grepl("^binary", l) && !grepl("condition", l)) expect(paste0(l, ": the saddlepoint approximation is used (design)"), any(x$UR_marker_p[x$Region == "UR_w1"] < 2 * pnorm(-2)))
    if (grepl("^quant", l)) for (k in c("mixed", "mixed_x300")) compare_dense(l, j[[1]], rc, x, S, W, k, 5e-3)
  } else if (j[[3]] == g_sparse) {
    compare_scales(l, x, S_sp, W_sp, P_sp); if (is.null(x)) next
    for (k in c("w0.01", "mixed_x0.01")) compare_dense(l, j[[1]], rc, x, S_sp, W_sp, k, SP_TOL, sparse = TRUE)
  } else {
    expect(paste0(l, ": step 2 completes"), !is.null(x)); if (is.null(x)) next
    z <- x$x; pc <- grep("^Pvalue", names(z), value = TRUE); q <- function(r, g = "lof") z[z$Region == r & z$Group == g, ]
    expect(paste0(l, ": sets without a tested mask have no rows, the others have, in the order of the group file"), identical(unique(z$Region), zero_tested), paste(unique(z$Region), collapse = " "))
    # SKAT-O writes a Cauchy row only for sets with several masks
    expect(paste0(l, ": Cauchy rows only for the other sets"), identical(z$Region[z$Group == "Cauchy"], if (rc == 0) c("LOF0_RARE", "LOF0_UR") else zero_tested))
    expect(paste0(l, ": p-values are given"), !anyNA(z[if (rc == 0) pc else grep("Burden", pc, value = TRUE)]))
    u <- dp(q("UR0")[pc], q("RARE")[pc]); expect(paste0(l, ": ultra-rare variants with weight 0 = set without them"), u < P_TOL, sprintf("max diff -log10 p %.2g", u))
    expect(paste0(l, ": a mask with only weights of 0 has no row, the other mask has"), nrow(q("LOF0_RARE")) == 0 && nrow(q("LOF0_UR")) == 0 &&
             nrow(q("LOF0_RARE", "missense")) == 1 && nrow(q("LOF0_UR", "missense")) == 1)
    expect(paste0(l, ": the log names the sets with skipped masks"), identical(sub("^Set ([^:]*): .*", "\\1", grep("masks are skipped", x$log, value = TRUE)),
             c("ALL0_FIRST", "NONE", "LOF0_RARE", "LOF0_UR", "BOTH0", "ALL0_LAST")))
    expect(paste0(l, ": no R warning about resultDF"), !any(grepl("resultDF", x$log)))
    expect(paste0(l, ": every chunk is in the index file"), sum(grepl("^Have completed the analysis of chunk", x$index)) == 5)
    if (grepl("PLINK", l)) { v <- res[[sub(", PLINK", "", l)]]; expect(paste0(l, ": equal to VCF input"), isTRUE(all.equal(z, v$x)) && isTRUE(all.equal(x$single$p.value, v$single$p.value))) }
  }
}
finish()
