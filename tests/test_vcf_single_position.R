#!/usr/bin/env Rscript
# VCF input: variants that are the only position of their chromosome in an ID list, or of their set in a group file, are tested.
# Up to 1.5.5 they were lost: with an error if nothing else was found, else without any message.
# Simulated genotypes (no real data), quantitative trait. The results must be identical to those from the same genotypes in PLINK format.
#   ID lists: one variant; two variants on one chromosome and one on another; one on each; two alleles at one position; a variant on the
#   last base of a .csi index bin (16384); a variant at position 1. The file also has a variant one base before a listed one, which must
#   not appear in the output. Sets: position 1; one variant; two alleles at one position; one variant and two that are not in the file.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
library(parallel)
sample_ids <- as.character(read.table(pheno_file, header = TRUE)$IID); n <- length(sample_ids)

set.seed(20261223)
# Variants 2 (position 100) and 3 (199, one base before the listed variant 4) are not used in any list.
m <- data.frame(chr = c(1, 1, 1, 1, 1, 1, 1, 1, 2, 2), pos = c(1, 100, 199, 200, 300, 300, 400, 16384, 200, 300),
                alt = c("C", "C", "C", "C", "C", "G", "C", "C", "C", "C"))
m$id <- sprintf("%d:%d:A:%s", m$chr, m$pos, m$alt)
G <- sapply(c(.1, .2, .25, .1, .15, .05, .03, .2, .1, .3), function(f) rbinom(n, 2, f))
f <- file.path(tmpdir, "g"); vcf <- paste0(f, ".vcf.gz")
gt <- matrix(c("0/0", "0/1", "1/1")[G + 1], n)
writeLines(c("##fileformat=VCFv4.2", "##contig=<ID=1>", "##contig=<ID=2>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", sample_ids), collapse = "\t"),
             sapply(seq_len(nrow(m)), function(j) paste(c(m$chr[j], m$pos[j], m$id[j], "A", m$alt[j], ".", "PASS", ".", "GT", gt[, j]), collapse = "\t"))), paste0(f, ".vcf"))
sh(sprintf("bgzip -f '%s.vcf' && tabix -f -C -p vcf '%s'", f, vcf))
con <- file(paste0(f, ".bed"), "wb"); writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)   # ALT is the first allele
for (j in seq_len(ncol(G))) writeBin(as.raw(colSums(matrix(c(c(3, 2, 0)[G[, j] + 1], integer(-n %% 4)), 4) * c(1, 4, 16, 64))), con)
close(con)
tab <- function(d, ext) write.table(d, paste0(f, ext), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
tab(data.frame(m$chr, m$id, 0, m$pos, m$alt, "A"), ".bim"); tab(data.frame(sample_ids, sample_ids, 0, 0, 0, -9), ".fam")

step1("quantitative", p <- file.path(tmpdir, "q"))
input <- c(vcf = sprintf("--vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT", vcf, vcf), plink = sprintf("--bedFile='%s.bed' --bimFile='%s.bim' --famFile='%s.fam'", f, f, f))
rd <- function(f) if (file.exists(f) && file.size(f) > 0) read.table(f, header = TRUE, sep = "\t", colClasses = "character") else NULL
run <- function(out, args) {
  rc <- system(sprintf("Rscript '%s/extdata/step2_SPAtests.R' --GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt' --LOCO=FALSE --minMAF=0 --minMAC=1 --SAIGEOutputFile='%s' %s > '%s.log' 2>&1", repo, p, p, out, args, out))
  list(rc = rc, main = rd(out), single = rd(paste0(out, ".singleAssoc.txt")))
}
lists <- list("one variant" = 4, "2 variants on chromosome 1 and 1 on chromosome 2" = c(4, 7, 9), "1 variant on each chromosome" = c(4, 9),
              "two alleles at one position" = 5:6, "one variant at position 16384" = 8, "one variant at position 1" = 1)
sets <- list(FIRST = m$id[1], ONE = m$id[4], ALLELES = m$id[5:6], ABSENT = c(m$id[7], "1:450:A:C", "1:500:A:C"), TWO = m$id[c(4, 7)])
grp <- file.path(tmpdir, "sets.txt")
writeLines(unlist(lapply(names(sets), function(s) c(paste(c(s, "var", sets[[s]]), collapse = " "), paste(c(s, "anno", rep("lof", length(sets[[s]]))), collapse = " ")))), grp)
set_args <- sprintf("--chrom=1 --groupFile='%s' --annotation_in_groupTest=lof --maxMAF_in_groupTest=0.5 --is_single_in_groupTest=TRUE", grp)
jobs <- c(lapply(seq_along(lists), function(i) { x <- file.path(tmpdir, paste0("ids", i)); writeLines(m$id[lists[[i]]], x); sprintf("%s --idstoIncludeFile='%s'", input["vcf"], x) }),
          input["plink"], paste(input, set_args))
res <- mclapply(seq_along(jobs), function(k) run(file.path(tmpdir, paste0("out", k)), jobs[[k]]), mc.cores = min(4L, max(1L, detectCores(), na.rm = TRUE)), mc.preschedule = FALSE)

k <- length(lists); plink <- res[[k + 1]]; stopifnot(plink$rc == 0, identical(plink$main$MarkerID, m$id))
rows <- function(d) { rownames(d) <- NULL; d }
for (i in seq_len(k)) expect(paste("ID list:", names(lists)[i]), res[[i]]$rc == 0 && identical(res[[i]]$main, rows(plink$main[lists[[i]], ])),
  sprintf("exit code %d; expected %s, found %s", res[[i]]$rc, paste(m$id[lists[[i]]], collapse = " "), paste(res[[i]]$main$MarkerID, collapse = " ")))
v <- res[[k + 2]]; pl <- res[[k + 3]]; stopifnot(pl$rc == 0, identical(unique(pl$main$Region), names(sets)))
for (s in names(sets)) expect(paste("set", s), !is.null(v$main) && identical(rows(v$main[v$main$Region == s, ]), rows(pl$main[pl$main$Region == s, ])))
expect("sets: .singleAssoc.txt", identical(v$single, pl$single), sprintf("exit code %d; %d rows, expected %d", v$rc, NROW(v$single), NROW(pl$single)))
finish()
