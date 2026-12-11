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

# Step 1 on the bundled example data. trait: "binary" or "quantitative".
step1 <- function(trait, prefix, sparse = FALSE, pheno = pheno_file) {
  sparse_args <- if (sparse) sprintf(paste("--sparseGRMFile='%s' --sparseGRMSampleIDFile='%s.sampleIDs.txt'",
                                           "--useSparseGRMtoFitNULL=TRUE --useSparseGRMforVarRatio=TRUE"),
                                     sparse_grm, sparse_grm) else ""
  sh(sprintf(paste("Rscript '%s/extdata/step1_fitNULLGLMM.R' --plinkFile='%s' --phenoFile='%s'",
    "--phenoCol=y_%s --covarColList=x1,x2 --qCovarColList=x2 --sampleIDColinphenoFile=IID",
    "--traitType=%s --outputPrefix='%s' --nThreads=1 --LOCO=FALSE --isCateVarianceRatio=%s",
    "--IsOverwriteVarianceRatioFile=TRUE %s > '%s.log' 2>&1"),
    repo, plink_prefix, pheno, trait, trait, prefix, if (sparse) "TRUE" else "FALSE", sparse_args, prefix))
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
