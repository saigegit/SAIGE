#!/usr/bin/env Rscript
# The first variant of a PLINK .bed file must get its own genotype when other variants were read before it (#210).
# The reader did not go back to the start of the file for that variant, so it got the genotype of whatever came next.
#   (a) single-variant test, --condition: allele counts equal those read from the .bed in R, and every row equals the run
#       without --condition (including the first variant);
#   (b) no --condition, first two variants at the same position with IDs in reverse order (the second is tested first);
#   (c) two gene sets that both contain the first variant: the second set equals the same set tested alone.
# Bundled PLINK file (common variants, the samples of the bundled phenotypes), quantitative trait, no sparse GRM,
# --is_noadjCov=FALSE so that all runs use the same (covariate-adjusted) test.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
p <- file.path(tmpdir, "q"); step1("quantitative", p)
bim <- read.table(paste0(plink_prefix, ".bim"), stringsAsFactors = FALSE)
n_all <- nrow(read.table(paste0(plink_prefix, ".fam")))
bed_args <- function(bim_file = paste0(plink_prefix, ".bim"))
  sprintf("--bedFile='%s.bed' --bimFile='%s' --famFile='%s.fam' --AlleleOrder=alt-first --chrom=1 --minMAF=0 --minMAC=1 --is_noadjCov=FALSE",
          plink_prefix, bim_file, plink_prefix)
chr1 <- which(bim$V1 == 1); stopifnot(length(chr1) > 12, chr1[1] == 1)

# allele counts of the first .bed variants, read independently (00 = 2 copies of A1, 10 = 1, 11 = 0, 01 = missing)
raw <- readBin(paste0(plink_prefix, ".bed"), "raw", 3 + ceiling(n_all / 4) * max(chr1))
fam <- as.character(read.table(paste0(plink_prefix, ".fam"), stringsAsFactors = FALSE)[, 2]); in_model <- fam %in% as.character(load_null(p)$sampleID)
ac <- sapply(chr1, function(j) {
  b <- as.integer(raw[3 + (j - 1) * ceiling(n_all / 4) + seq_len(ceiling(n_all / 4))])
  code <- as.vector(rbind(b %% 4, (b %/% 4) %% 4, (b %/% 16) %% 4, b %/% 64))[seq_len(n_all)]
  sum(c(2, NA, 1, 0)[code + 1][in_model], na.rm = TRUE) }); names(ac) <- bim$V2[chr1]

# (a) with and without --condition; two conditioning variants in the middle of the chromosome
cond <- bim$V2[chr1[c(4, 8)]]
r0 <- step2_args(p, file.path(tmpdir, "marginal.txt"), bed_args())
rc <- step2_args(p, file.path(tmpdir, "cond.txt"), paste0(bed_args(), " --condition=", paste(cond, collapse = ",")))
first <- bim$V2[1]; x0 <- r0[r0$MarkerID == first, ]; xc <- rc[rc$MarkerID == first, ]
cat(sprintf("first variant %s: AC in the .bed %g, without --condition %g, with --condition %g (variant after the last conditioning variant: %g)\n",
            first, ac[first], x0$AC_Allele2, xc$AC_Allele2, ac[chr1[9]]))
cols <- c("MarkerID", "POS", "AC_Allele2", "AF_Allele2", "MissingRate", "BETA", "SE", "Tstat", "var", "p.value")
expect("(a) same variants with and without --condition", identical(r0$MarkerID, rc$MarkerID) && nrow(r0) > 10)
expect("(a) allele counts without --condition equal the .bed", max(abs(r0$AC_Allele2 - ac[r0$MarkerID])) < 1e-6)
expect("(a) allele counts with --condition equal the .bed", max(abs(rc$AC_Allele2 - ac[rc$MarkerID])) < 1e-6,
       sprintf("%d of %d rows differ", sum(abs(rc$AC_Allele2 - ac[rc$MarkerID]) > 1e-6), nrow(rc)))
same <- sapply(seq_len(nrow(r0)), function(i) identical(unlist(r0[i, cols]), unlist(rc[i, cols])))
expect("(a) every row (AC, AF, BETA, SE, Tstat, var, p.value) is the same with and without --condition", all(same),
       paste("different:", paste(r0$MarkerID[!same], collapse = " ")))

# (b) the first variant of the file is not the first one tested
b2 <- bim; b2$V4[2] <- b2$V4[1]; b2$V2[1:2] <- c("b_first", "a_second"); bim2 <- file.path(tmpdir, "ties.bim")
write.table(b2, bim2, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
rt <- step2_args(p, file.path(tmpdir, "ties.txt"), bed_args(bim2))
expect("(b) design: the second variant of the file is tested first", identical(rt$MarkerID[1:2], c("a_second", "b_first")))
expect("(b) allele count of the first variant of the file when tested second", isTRUE(abs(rt$AC_Allele2[rt$MarkerID == "b_first"] - ac[1]) < 1e-6),
       sprintf("%g, expected %g", rt$AC_Allele2[rt$MarkerID == "b_first"], ac[1]))

# (c) gene sets
grp <- function(name, sets) { f <- file.path(tmpdir, name)
  writeLines(unlist(lapply(names(sets), function(s) c(paste(s, "var", paste(bim$V2[sets[[s]]], collapse = " ")), paste(s, "anno", paste(rep("lof", length(sets[[s]])), collapse = " "))))), f); f }
A <- chr1[1:4]; B <- chr1[c(1, 6, 9)]
set_args <- function(f) sprintf("%s --groupFile='%s' --annotation_in_groupTest=lof --maxMAF_in_groupTest=0.5", bed_args(), f)
r2 <- step2_args(p, file.path(tmpdir, "two.txt"), set_args(grp("two.grp", list(SETA = A, SETB = B))))
r1 <- step2_args(p, file.path(tmpdir, "one.txt"), set_args(grp("one.grp", list(SETB = B))))
b_two <- r2[r2$Region == "SETB", ]; b_one <- r1[r1$Region == "SETB", ]
expect("(c) set tested second equals the same set tested alone", nrow(b_one) == 1 && identical(unname(unlist(b_two)), unname(unlist(b_one))),
       sprintf("Pvalue %.5g vs %.5g, MAC %g vs %g", b_two$Pvalue, b_one$Pvalue, b_two$MAC, b_one$MAC))
s2 <- read.table(file.path(tmpdir, "two.txt.singleAssoc.txt"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
f2 <- s2[s2$MarkerID == first, ]
expect("(c) first variant has the right allele count in both sets", nrow(f2) == 2 && all(abs(f2$AC_Allele2 - ac[1]) < 1e-6), paste(f2$AC_Allele2, collapse = " and "))
finish()
