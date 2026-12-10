#!/usr/bin/env Rscript
# Set-based CONDITIONAL test with the sparse GRM (quantitative trait), against a dense calculation in R.
# One set of ten common variants, equal weights, conditioning on two variants (weights 1):
#   Score_c = T1 - V12 V22^-1 T2,   Phi_c = V11 - V12 V22^-1 V21   (full m x m matrix)
#   Burden:  p = P(chisq_1 > (sum Score_c)^2 / (1' Phi_c 1)),  BETA = sum Score_c / sum diag(Phi_c),  SE = 1/sqrt(sum diag Phi_c)
#   SKAT:    Q = sum Score_c^2, p from the mixture of chi-squares with the eigenvalues of Phi_c (SKAT's exact mixture p-value).
# Step 2 solves with an iterative solver, so the agreement is to about 1-2% (as in test_oracle_conditional_sparse.R).
# (Binary traits add a saddlepoint adjustment of Phi; their algebra is covered by test_conditional_phi.R.)
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
suppressMessages({library(Matrix); library(SKAT)})
set_pos <- c(12, 14, 15, 20, 22, 23, 27, 29, 37, 38); cond_pos <- c(30, 79)
grp <- file.path(tmpdir, "group.txt")
writeLines(c(paste("SETC var", paste0("1:", set_pos, ":A:C", collapse = " ")),
             paste("SETC anno", paste(rep("lof", length(set_pos)), collapse = " ")),
             paste("SETC weight", paste(rep(1, length(set_pos)), collapse = " "))), grp)
sg <- sim_signal(); p <- file.path(tmpdir, "q"); step1("quantitative", p, sparse = TRUE, pheno = sg$path)
o <- file.path(tmpdir, "region.txt")
sh(sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT",
  "--chrom=1 --minMAF=0 --minMAC=0.5 --GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt'",
  "--sparseGRMFile='%s' --sparseGRMSampleIDFile='%s.sampleIDs.txt' --groupFile='%s'",
  "--annotation_in_groupTest='lof' --maxMAF_in_groupTest=0.5 --condition=1:30:A:C,1:79:A:C --weights_for_condition=1,1",
  "--LOCO=FALSE --SAIGEOutputFile='%s' > '%s.log' 2>&1"), repo, vcf_file, vcf_file, p, p, sparse_grm, sparse_grm, grp, o, o))
r <- read.table(o, header = TRUE, sep = "\t", stringsAsFactors = FALSE); r <- r[r$Group != "Cauchy", ]
print(r[, intersect(names(r), c("Region", "Group", "max_MAF", "Pvalue_cond", "Pvalue_Burden_cond", "Pvalue_SKAT_cond", "BETA_Burden_cond", "SE_Burden_cond"))], digits = 4)

m <- load_null(p); ids <- m$sampleID; th <- m$theta; X <- m$X; n <- length(ids)
gr <- readMM(sparse_grm); sid <- read.table(paste0(sparse_grm, ".sampleIDs.txt"), colClasses = "character")[, 1]
gen <- as(as(gr, "generalMatrix"), "CsparseMatrix")[match(ids, sid), match(ids, sid)]; gen@x[gen@x < 0.125] <- 0; gen <- drop0(gen)
Si <- solve(th[1] * Diagonal(n) + th[2] * gen); SiX <- Si %*% X; P <- Si - SiX %*% solve(crossprod(X, SiX), t(SiX))
vr <- read.table(paste0(p, ".varianceRatio.txt")); ratio <- vr[vr[, 2] == "sparse", 1][nrow(vr[vr[, 2] == "sparse", ])]   # MAC > 20.5 category
Y <- as.numeric(m$Y); v <- read_vcf_dosage()
geno <- function(pos) { g <- as.numeric(dosage(unlist(v[as.integer(v$POS) == pos, ][1, ids]))); g[is.na(g)] <- mean(g, na.rm = TRUE); g }
G1 <- sapply(set_pos, geno); G2 <- sapply(cond_pos, geno)
stopifnot(all(colSums(G1) >= 21 & colSums(G1) <= n), all(colSums(G2) >= 21))
PG1 <- as.matrix(P %*% G1); PG2 <- as.matrix(P %*% G2)
T1 <- as.numeric(crossprod(PG1, Y)); T2 <- as.numeric(crossprod(PG2, Y))
V11 <- crossprod(G1, PG1) * ratio; V12 <- crossprod(G1, PG2) * ratio; V22 <- crossprod(G2, PG2) * ratio
Sc <- T1 - as.numeric(V12 %*% solve(V22, T2)); Phi <- V11 - V12 %*% solve(V22, t(V12))
pb <- pchisq(sum(Sc)^2 / sum(Phi), 1, lower.tail = FALSE)
ps <- SKAT:::Get_PValue.Lambda(pmax(eigen(Phi, symmetric = TRUE, only.values = TRUE)$values, 0), sum(Sc^2))$p.value
b <- sum(Sc) / sum(diag(Phi)); se <- 1 / sqrt(sum(diag(Phi)))
cat(sprintf("oracle: Burden p=%.4g  SKAT p=%.4g  BETA=%.4g  SE=%.4g\n", pb, ps, b, se))
x <- r[1, ]
expect("Pvalue_Burden_cond vs dense oracle", max_dlogp(x$Pvalue_Burden_cond, pb) < 0.02, sprintf("%.4g vs %.4g", x$Pvalue_Burden_cond, pb))
expect("Pvalue_SKAT_cond vs dense oracle",   max_dlogp(x$Pvalue_SKAT_cond, ps) < 0.02,   sprintf("%.4g vs %.4g", x$Pvalue_SKAT_cond, ps))
expect("BETA_Burden_cond vs dense oracle",   max_rel(x$BETA_Burden_cond, b) < 0.02,       sprintf("%.4g vs %.4g", x$BETA_Burden_cond, b))
expect("SE_Burden_cond vs dense oracle",     max_rel(x$SE_Burden_cond, se) < 0.01,        sprintf("%.4g vs %.4g", x$SE_Burden_cond, se))
finish()
