#!/usr/bin/env Rscript
# Exact test for very rare variants (ER, binary traits, MAC <= --max_MAC_for_ER) with many carriers.
# With imputed dosages a variant with MAC <= 4 can have 13 or more carriers (samples with non-zero dosage). The number of
# case/control configurations was computed with int factorials, which overflow from 13! on: step 2 stopped with
# "vector::_M_range_check" for 13-33 carriers and with an integer division by zero from 34 carriers on.
# Dosages are simulated for the bundled samples.
#  * 12, 13, 16 and 20 carriers: p-values equal an independent enumeration in R of all 2^k configurations; those for 12
#    carriers also equal those of 1.5.5.
#  * 21 and 40 carriers: too many configurations to enumerate. Step 2 stops with a message that names the variant (or
#    set), if ER would be used for it, and completes with --max_MAC_for_ER=0. Single-variant and set-based tests.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
for (tool in c("bgzip", "tabix")) if (Sys.which(tool) == "") stop("required tool not found on PATH: ", tool)

# Mid p-value P(S^2 > Q) + P(S^2 = Q) / 2 of S = sum over carriers of g (Y - mu), given the total number of cases.
# As in the ER method, the number of cases among the carriers has the distribution obtained when mu is replaced by its
# mean within bins of width 0.1 (carriers) and by its mean (non-carriers); given that number, a configuration has
# probability proportional to the product of the odds of its cases.
subsets <- function(g, w) {              # score, weight and number of cases of every configuration
  S <- 0; W <- 1; N <- 0L
  for (i in seq_along(g)) { S <- c(S, S + g[i]); W <- c(W, W * w[i]); N <- c(N, N + 1L) }
  list(S = S, W = W, N = N)
}
esp <- function(o) { e <- 1; for (x in o) e <- c(e, 0) + c(0, e * x); e }   # elementary symmetric polynomials
er_exact <- function(g, mu, y, eps = 1e-6) {
  C <- which(g > 0); k <- length(C); p <- mu[C]; w <- p / (1 - p); gC <- g[C]
  pb <- ave(p, pmin(floor(p * 10), 9))
  pk <- esp(pb / (1 - pb)) * dbinom(sum(y) - 0:k, length(g) - k, mean(mu[-C]))
  cc <- pk / sum(pk) / esp(w)            # probability of a configuration = its weight * cc[number of cases + 1]
  centre <- sum(gC * p); Q <- sum(gC * (y[C] - p))^2
  u <- subsets(gC, w); pr <- u$W * cc[u$N + 1]; d <- (u$S - centre)^2 - Q
  sum(pr[d > eps]) + sum(pr[abs(d) <= eps]) / 2
}

d <- read.table(pheno_file, header = TRUE, stringsAsFactors = FALSE)
ids <- as.character(d$IID)
set.seed(20261223)
# k carriers, `cases` of them cases; dosages drawn between lo and 1, scaled to add up to 3.9 and rounded to 3 decimals
sim_dosage <- function(k, cases, lo) {
  i <- c(sample(which(d$y_binary == 1), cases), sample(which(d$y_binary == 0), k - cases))
  x <- runif(k, lo, 1); g <- numeric(nrow(d)); g[i] <- round(3.9 * x / sum(x), 3); g
}
write_ds <- function(name, G) {
  f <- file.path(tmpdir, name); pos <- 10 * seq_len(ncol(G))
  body <- vapply(seq_along(pos), function(j) paste(c("1", pos[j], sprintf("1:%d:A:C", pos[j]), "A", "C", ".", "PASS", ".", "DS",
                                                     sprintf("%.3f", G[, j])), collapse = "\t"), "")
  writeLines(c("##fileformat=VCFv4.2", "##contig=<ID=1>", '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">',
               paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", ids), collapse = "\t"), body), f)
  sh(sprintf("bgzip -f '%s'", f)); sh(sprintf("tabix -f -C -p vcf '%s.gz'", f)); paste0(f, ".gz")
}

p <- file.path(tmpdir, "er"); step1("binary", p)
m <- load_null(p); o <- match(as.character(m$sampleID), ids); mu <- as.numeric(m$fitted.values); y <- as.numeric(m$y)
run <- function(name, k, cases, lo, extra = "") {
  G <- mapply(sim_dosage, k, cases, lo)
  r <- tryCatch(step2(p, file.path(tmpdir, paste0(name, ".txt")), paste("--vcfField=DS", extra), vcf = write_ds(paste0(name, ".vcf"), G)),
                error = function(e) { cat(tail(readLines(file.path(tmpdir, paste0(name, ".txt.log"))), 3), sep = "\n"); NULL })
  expect(sprintf("%s: step 2 completes with one row per variant", name), !is.null(r) && nrow(r) == length(k))
  if (is.null(r) || nrow(r) != length(k)) return(NULL)
  r$k <- k; r$oracle <- apply(G[o, , drop = FALSE], 2, er_exact, mu = mu, y = y)
  r$n_carriers <- colSums(G > 0); r$dlog <- log10(r$p.value) - log10(r$oracle)
  cat(sprintf("  k = %d: |Z| %.2f, SAIGE %.6E, independent %.6E, log10 ratio %.2g\n", r$k, abs(r$Tstat) / sqrt(r$var), r$p.value, r$oracle, r$dlog), sep = "")
  # design: ER is used only for MAC <= 4 and |Z| above the SPA cutoff (2)
  expect(sprintf("%s design: MAC <= 4, |Z| > 2 and the intended number of carriers", name),
         all(r$AC_Allele2 <= 4 & abs(r$Tstat) / sqrt(r$var) > 2 & r$n_carriers == k))
  r
}

r12 <- run("k12", c(12, 12), c(5, 6), 0.8)
if (!is.null(r12)) {
  expect("12 carriers: p-values equal full enumeration", all(abs(r12$dlog) < 1e-5))
  p155 <- c(1.198233E-02, 8.601837E-04)
  expect("12 carriers: p-values equal those of 1.5.5", max_dlogp(r12$p.value, p155) < 1e-4)
}
# default options: every dosage is above --dosage_zerod_cutoff (0.2)
rd <- run("k13_16", c(13, 13, 16), c(4, 6, 6), c(0.8, 0.8, 0.95))
if (!is.null(rd)) expect("13 and 16 carriers: p-values equal full enumeration", all(abs(rd$dlog) < 1e-5))
rz <- run("k20", c(20, 20), c(6, 8), 0.3, "--dosage_zerod_cutoff=0")
if (!is.null(rz)) expect("20 carriers: p-values equal full enumeration", all(abs(rz$dlog) < 1e-5))

# more than 20 carriers
stops <- function(name, vcf, what, k, extra) {
  out <- file.path(tmpdir, name)
  rc <- system(sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=DS --chrom=1 --minMAF=0",
    "--minMAC=0.5 --GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt' --SAIGEOutputFile='%s' --LOCO=FALSE",
    "--dosage_zerod_cutoff=0 %s > '%s.log' 2>&1"), repo, vcf, vcf, p, p, out, extra, out))
  log <- gsub("[[:space:]]+", " ", paste(readLines(paste0(out, ".log"), warn = FALSE), collapse = " "))
  msg <- sprintf("The exact test (ER) cannot be used for %s: %d samples with non-zero dosage (maximum 20).", what, k)
  expect(paste0(name, ": step 2 stops with the message"), rc != 0 && grepl(msg, log, fixed = TRUE), sprintf("exit code %d", rc))
}
for (k in c(21, 40)) assign(paste0("v", k), write_ds(paste0("v", k, ".vcf"), cbind(sim_dosage(k, 9, 0.3))))
stops("k21", v21, "variant 1:10:A:C", 21, ""); stops("k40", v40, "variant 1:10:A:C", 40, "")
grp <- file.path(tmpdir, "g.txt"); writeLines(c("GENE1 var 1:10:A:C", "GENE1 anno lof"), grp)
set_args <- sprintf("--groupFile='%s' --annotation_in_groupTest=lof --maxMAF_in_groupTest=0.1", grp)
stops("k21_skato", v21, "the combined ultra-rare variants of set GENE1", 21, set_args)
stops("k21_burden", v21, "the Burden test of set GENE1", 21, paste(set_args, "--r.corr=1 --minGroupMAC_in_BurdenTest=1"))
r <- step2(p, file.path(tmpdir, "k21_noER"), "--vcfField=DS --dosage_zerod_cutoff=0 --max_MAC_for_ER=0", vcf = v21)
expect("k21: step 2 completes with --max_MAC_for_ER=0", nrow(r) == 1 && is.finite(r$p.value))
finish()
