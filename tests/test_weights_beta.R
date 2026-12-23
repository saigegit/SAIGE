#!/usr/bin/env Rscript
# --weights.beta in the set-based tests (SKAT-O, Burden and SKAT p-values; #227). The option reached only the C++ part of
# the test; the R part always used beta(1,25).
#   (a) --weights.beta=1,1 gives the same results as weights of 1 in the group file, binary and quantitative, with and
#       without --condition (weights 1 for every variant, so both runs describe the same test);
#   (b) quantitative trait, --weights.beta=1,10 and the default against a dense calculation in R (no sparse GRM), with
#       ultra-rare variants collapsed into one pseudo-marker whose weight comes from its own frequency
#       (tolerance 0.005 on log10 p: SKAT computes the Burden test with rho = 0.999 instead of 1);
#   (c) the default is still 1,25.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
suppressMessages(library(SKAT))
sg <- sim_signal(); v <- read_vcf_dosage()
g_file <- file.path(inp, "group_new_chrposa1a2.txt")
g1 <- file.path(tmpdir, "weights1.grp"); x <- strsplit(readLines(g_file), " ")
writeLines(unlist(lapply(seq(1, length(x), 2), function(i) c(paste(x[[i]], collapse = " "), paste(x[[i + 1]], collapse = " "),
                                                             paste(c(x[[i]][1], "weight", rep(1, length(x[[i]]) - 2)), collapse = " ")))), g1)
run <- function(p, name, grp, extra = "") step2_args(p, paste0(p, "_", name, ".txt"),
  sprintf(paste("--vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT --chrom=1 --minMAF=0 --minMAC=0.5 --groupFile='%s'",
                "--annotation_in_groupTest='lof,missense;lof' --maxMAF_in_groupTest=0.01,0.5 %s"), vcf_file, vcf_file, grp, extra))
num <- function(r) as.matrix(r[, sapply(r, is.numeric) & !names(r) %in% "max_MAF"])
for (tr in c("quantitative", "binary")) {
  cat("\n==", tr, "==\n"); p <- file.path(tmpdir, tr); step1(tr, p, pheno = sg$path)
  for (cnd in c("", "--condition=1:30:A:C")) {
    a <- run(p, "beta11", g_file, paste("--weights.beta=1,1", cnd)); b <- run(p, "file1", g1, paste(cnd, if (nzchar(cnd)) "--weights_for_condition=1" else ""))
    k <- grep("^Pvalue", names(a), value = TRUE)
    expect(sprintf("%s (a) --weights.beta=1,1 equals group-file weights of 1%s", tr, if (nzchar(cnd)) ", --condition" else ""),
           nrow(a) > 3 && identical(a[, 1:3], b[, 1:3]) && identical(is.na(num(a)), is.na(num(b))) && max_rel(num(a), num(b)) < 1e-6,
           sprintf("%d rows; largest |log10 p difference| %.2g", nrow(a), max(abs(log10(as.matrix(a[k])) - log10(as.matrix(b[k]))), na.rm = TRUE)))
  }
}

# (b) dense calculation for GENE1, all annotations, MAF <= 0.5
p <- file.path(tmpdir, "quantitative"); m <- load_null(p); ids <- m$sampleID; X <- m$X; tau <- m$theta[1]; res <- as.numeric(m$y) - as.numeric(m$fitted.values)
ratio <- as.numeric(read.table(paste0(p, ".varianceRatio.txt"))[1, 1])
pos <- as.integer(sub("^1:([0-9]+):.*", "\\1", x[[1]][-(1:2)]))
G <- sapply(pos, function(q) as.numeric(dosage(unlist(v[as.integer(v$POS) == q, ][1, ids]))))
ac <- colSums(G); stopifnot(!anyNA(G)); G <- G[, ac >= 0.5]; ac <- ac[ac >= 0.5]; G1 <- cbind(G[, ac > 10], do.call(pmax, as.data.frame(G[, ac <= 10])))
maf <- colMeans(G1) / 2; stopifnot(all(maf <= 0.5)); A <- G1 - X %*% solve(crossprod(X), crossprod(X, G1))
dense <- function(b1, b2) {
  w <- dbeta(maf, b1, b2); S <- w * as.numeric(crossprod(A, res)) / tau; Phi <- crossprod(A) * ratio * tcrossprod(w)
  c(Pvalue = SKAT:::Met_SKAT_Get_Pvalue(Score = S, Phi = Phi, r.corr = c(0, 0.1^2, 0.2^2, 0.3^2, 0.5^2, 0.5, 1), method = "optimal.adj", Score.Resampling = NULL)$p.value,
    Pvalue_Burden = pchisq(sum(S)^2 / sum(Phi), 1, lower.tail = FALSE),
    Pvalue_SKAT = SKAT:::Get_PValue.Lambda(pmax(eigen(Phi, symmetric = TRUE, only.values = TRUE)$values, 0), sum(S^2))$p.value,
    BETA_Burden = sum(S) / sum(diag(Phi)), SE_Burden = sqrt(sum(Phi)) / sum(diag(Phi)))
}
cat("\n== dense ==\n")
pick <- function(r) r[r$Region == "GENE1" & grepl("missense", r$Group) & r$max_MAF %in% 0.5, ]
r_def <- run(p, "default", g_file)
for (b in list(c(1, 10), c(1, 25))) {
  o <- dense(b[1], b[2]); y <- pick(if (b[2] == 25) r_def else run(p, "beta1_10", g_file, "--weights.beta=1,10")); stopifnot(nrow(y) == 1)
  for (k in names(o)) expect(sprintf("(b) beta(%g,%g) %s vs dense", b[1], b[2], k), (if (grepl("^P", k)) max_dlogp(y[[k]], o[[k]]) else abs(y[[k]] / o[[k]] - 1)) < 5e-3, sprintf("%.5g vs %.5g", y[[k]], o[[k]]))
}
expect("(c) default output equals --weights.beta=1,25", identical(r_def, run(p, "beta1_25", g_file, "--weights.beta=1,25")))
finish()
