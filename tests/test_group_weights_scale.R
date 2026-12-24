#!/usr/bin/env Rscript
# Weights in the group file: multiplying all weights by a constant must not change the p-values, and must divide BETA_Burden by
# the constant. Up to 1.5.5 this failed for masks with ultra-rare variants (MAC <= 10), which are collapsed into one marker,
# max(weight x genotype). This marker was then treated as a dosage: values <= --dosage_zerod_cutoff were set to 0 (small weights:
# carriers lost, step 2 could stop), and with a mean above 1 it was replaced by 2 - weight x genotype (large weights).
# Simulated hard calls and phenotypes for the bundled samples, fixed seed, no sparse GRM; every weight scheme is its own set.
# UR: 6 ultra-rare variants.  MIX: the same and 3 variants with MAC 15, 25 and 40.
# 1. Weights 0.1, 10 and 100 against 1, and mixed weights against the same weights x 10 and x 100. Binary and quantitative,
#    --r.corr=0 and 1, set-based output and the row of the collapsed marker in .singleAssoc.txt; binary also with --condition.
# 2. Quantitative, mixed weights: Burden and SKAT p-values and BETA against a dense calculation in R.
# 3. Weights of 0: a mask without any carrier left is not in the output, and the other masks and later sets are tested.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
suppressMessages(library(SKAT))
for (tool in c("bgzip", "tabix")) if (Sys.which(tool) == "") stop("required tool not found on PATH: ", tool)
P_TOL <- 1e-2   # -log10 p between weight schemes; the saddlepoint root and the SKAT-O integral are numerical and depend slightly on the scale
B_TOL <- 2e-3   # relative, BETA x weight between weight schemes, and dense calculation (SKAT uses rho = 0.999 for the Burden test)

# --- simulated data ---
d <- read.table(pheno_file, header = TRUE, stringsAsFactors = FALSE); ids <- as.character(d$IID); n <- nrow(d); set.seed(156)
mac <- c(3, 4, 6, 7, 8, 5, 15, 25, 40, 300); G <- sapply(mac, function(k) { g <- numeric(n); g[sample(n, k)] <- 1; g })
pos <- 10 * seq_along(mac); b <- as.numeric(rowSums(G[, 1:9]) > 0)                            # the last variant is only used for --condition
yb <- rbinom(n, 1, plogis(-1.2 + 0.3 * d$x1 + 0.75 * b + 0.3 * G[, 10])); yq <- d$y_quantitative + sd(d$y_quantitative) * (0.3 * b + 0.2 * G[, 10])
ph <- file.path(tmpdir, "ph.txt")
write.table(data.frame(IID = d$IID, x1 = d$x1, x2 = d$x2, y_binary = yb, y_quantitative = yq), ph, sep = "\t", quote = FALSE, row.names = FALSE)
f <- file.path(tmpdir, "g.vcf")
writeLines(c("##fileformat=VCFv4.2", "##contig=<ID=1>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", ids), collapse = "\t"),
             sapply(seq_along(pos), function(j) paste(c("1", pos[j], sprintf("1:%d:A:C", pos[j]), "A", "C", ".", "PASS", ".", "GT",
                                                        c("0/0", "0/1")[G[, j] + 1]), collapse = "\t"))), f)
sh(sprintf("bgzip -f '%s' && tabix -f -C -p vcf '%s.gz'", f, f)); vcf <- paste0(f, ".gz")

# --- group file: sets with the smallest weights first, so that there are sets after them ---
S <- list(UR = 1:6, MIX = 1:9); mixw <- c(0.5, 0.9, 0.1, 0.15, 0.1, 0.15, 0.5, 0.9, 0.1)
W <- list(w0.1 = rep(0.1, 9), w1 = rep(1, 9), w10 = rep(10, 9), w100 = rep(100, 9), mixed = mixw, mixed_x10 = 10 * mixw, mixed_x100 = 100 * mixw)
lines <- function(name, j, w, anno = rep("lof", length(j)))
  c(paste(name, "var", paste0("1:", pos[j], ":A:C", collapse = " ")), paste(name, "anno", paste(anno, collapse = " ")), paste(name, "weight", paste(w, collapse = " ")))
g_scale <- file.path(tmpdir, "scale.grp")
writeLines(unlist(lapply(names(W), function(k) lapply(names(S), function(s) lines(paste0(s, "_", k), S[[s]], W[[k]][S[[s]]])))), g_scale)
# weights of 0 (the last set is a normal one)
la <- c("lof", "missense"); g_zero <- file.path(tmpdir, "zero.grp")
writeLines(c(lines("UR0", 1:9, rep(0:1, c(6, 3))),                                              # all ultra-rare variants 0, others 1
             lines("RARE", 7:9, c(1, 1, 1)),                                                    # must equal UR0
             lines("LOF0_RARE", 1:9, rep(1:0, c(6, 3)), rep(la[2:1], c(6, 3))),                 # lof mask (not ultra-rare): all weights 0
             lines("LOF0_UR", 1:9, rep(0:1, c(6, 3)), rep(la, c(6, 3))),                        # lof mask (ultra-rare): all weights 0
             lines("BOTH0", 1:10, rep(0:1, c(9, 1)), rep(la[c(1, 2, 1)], c(6, 3, 1))),          # both masks; the last variant is above the maximum MAF
             lines("LAST", 1:9, rep(1, 9))), g_zero)

# --- running SAIGE: NULL if step 2 stops ---
run <- function(p, rc, grp, anno = "lof", extra = "") { o <- tempfile("out", tmpdir)
  x <- tryCatch(step2_args(p, o, sprintf(paste("--vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT --chrom=1 --minMAF=0 --minMAC=0.5 --groupFile='%s'",
    "--annotation_in_groupTest=%s --maxMAF_in_groupTest=0.1 --is_single_in_groupTest=TRUE --minGroupMAC_in_BurdenTest=1 --r.corr=%d %s"),
    vcf, vcf, grp, anno, rc, extra)), error = function(e) NULL)
  if (is.null(x)) { cat("  step 2 stopped; end of the log:\n"); cat(paste0("    ", tail(readLines(paste0(o, ".log")), 4)), sep = "\n"); return(NULL) }
  s <- read.table(paste0(o, ".singleAssoc.txt"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  if (grp == g_scale) x$UR_marker_p <- s$p.value[match(paste0(x$Region, ":lof:0.1"), s$MarkerID)]
  x[is.na(x$Group) | x$Group != "Cauchy", ]
}
# largest difference; Inf if a value is missing
dp <- function(a, b) { a <- as.numeric(unlist(a)); b <- as.numeric(unlist(b)); if (!length(a) || length(a) != length(b) || anyNA(a) || anyNA(b)) Inf else max(abs(log10(a) - log10(b))) }
de <- function(a, b) { a <- as.numeric(unlist(a)); b <- as.numeric(unlist(b)); if (!length(a) || length(a) != length(b) || anyNA(a) || anyNA(b)) Inf else max(abs(a / b - 1)) }

compare_scales <- function(label, x) {
  expect(paste0(label, ": step 2 completes and every set is in the output"), !is.null(x) && all(c(outer(names(S), names(W), paste, sep = "_")) %in% x$Region))
  if (is.null(x)) return(invisible())
  pc <- grep("^Pvalue|^UR_marker_p", names(x), value = TRUE); bc <- grep("^BETA", names(x), value = TRUE)
  row <- function(s, k) x[match(paste0(s, "_", k), x$Region), ]
  expect(paste0(label, ": MAC is not negative"), all(x$MAC > 0))
  for (s in names(S)) for (k in list(c("w0.1", "w1", 0.1), c("w10", "w1", 10), c("w100", "w1", 100), c("mixed", "mixed_x10", 0.1), c("mixed_x100", "mixed_x10", 10))) {
    a <- row(s, k[1]); r <- row(s, k[2]); u <- dp(a[pc], r[pc]); v <- de(a[bc] * as.numeric(k[3]), r[bc])
    expect(sprintf("%s, %s: %s = %s", label, s, k[1], k[2]), u < P_TOL && v < B_TOL, sprintf("max diff -log10 p %.2g, BETA x weight %.2g", u, v)) }
}

# --- dense calculation, quantitative trait: collapsed marker max(weight x genotype), other variants weight x genotype ---
dense <- function(p, s, w) {
  m <- load_null(p); i <- match(as.character(m$sampleID), ids); X <- m$X; j <- S[[s]]; g <- sweep(G[i, j], 2, w[j], "*"); u <- mac[j] <= 10
  g <- cbind(g[, !u, drop = FALSE], apply(g[, u], 1, max)); A <- g - X %*% solve(crossprod(X), crossprod(X, g))
  Sc <- as.numeric(crossprod(A, as.numeric(m$y) - as.numeric(m$fitted.values))) / m$theta[1]
  V <- crossprod(A) * read.table(paste0(p, ".varianceRatio.txt"))[1, 1]                         # the ratio includes 1 / tau
  list(burden = pchisq(sum(Sc)^2 / sum(V), 1, lower.tail = FALSE), beta0 = sum(Sc) / sum(diag(V)), beta1 = sum(Sc) / sum(V),
       marker = pchisq(Sc[ncol(g)]^2 / V[ncol(g), ncol(g)], 1, lower.tail = FALSE),
       skat = if (ncol(g) == 1) pchisq(Sc^2 / V[1, 1], 1, lower.tail = FALSE) else
         SKAT:::Get_PValue.Lambda(eigen(V, symmetric = TRUE, only.values = TRUE)$values, sum(Sc^2))$p.value)
}

for (tr in c("binary", "quantitative")) {
  cat("\n==", tr, "==\n"); p <- file.path(tmpdir, tr); step1(tr, p, pheno = ph)
  for (rc in 0:1) {
    label <- sprintf("%s, --r.corr=%d", tr, rc); x <- run(p, rc, g_scale); compare_scales(label, x)
    if (tr == "binary" && !is.null(x)) expect(paste0(label, ": the saddlepoint approximation is used (design)"), any(x$UR_marker_p[x$Region == "UR_w1"] < 2 * pnorm(-2)))
    if (tr == "quantitative" && !is.null(x)) for (s in names(S)) for (k in c("mixed", "mixed_x100")) {
      D <- dense(p, s, W[[k]]); y <- x[match(paste0(s, "_", k), x$Region), ]
      r <- c(Burden = y$Pvalue_Burden / D$burden, collapsed_marker = y$UR_marker_p / D$marker, BETA = y$BETA_Burden / if (rc == 0) D$beta0 else D$beta1,
             if (rc == 0) c(SKAT = y$Pvalue_SKAT / D$skat))
      expect(sprintf("%s, %s %s: equal to the dense calculation", label, s, k), !anyNA(r) && all(abs(r - 1) < 5e-3),
             paste(names(r), sprintf("%.5f", r), collapse = ", ")) }
    z <- run(p, rc, g_zero, "lof,missense"); expect(paste0(label, ", weights of 0: step 2 completes and the last set is tested"), !is.null(z) && isTRUE(z$Pvalue_Burden[z$Region == "LAST"] > 0))
    if (is.null(z)) next
    q <- function(r, g = "lof") z[z$Region == r & z$Group == g, ]; pc <- grep("^Pvalue", names(z), value = TRUE)
    u <- dp(q("UR0")[pc], q("RARE")[pc]); expect(paste0(label, ": ultra-rare variants with weight 0 = set without them"), u < P_TOL, sprintf("max diff -log10 p %.2g", u))
    expect(paste0(label, ": mask with only weights of 0 is not in the output, the other mask is"),
           nrow(q("LOF0_RARE")) == 0 && !"BOTH0" %in% z$Region && nrow(q("LOF0_UR")) == 0 && nrow(q("LOF0_RARE", "missense")) == 1 && nrow(q("LOF0_UR", "missense")) == 1 &&
             !anyNA(z[z$Region %in% c("LOF0_RARE", "LOF0_UR"), pc]))
  }
  # Not for the quantitative trait: conditional results of a mask with one tested marker (UR) depend on the scale there (#226)
  if (tr == "binary") compare_scales(paste0(tr, ", --r.corr=0 --condition"), run(p, 0, g_scale, extra = "--condition=1:100:A:C"))
}
finish()
