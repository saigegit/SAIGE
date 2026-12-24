#!/usr/bin/env Rscript
# VCF input, set-based tests: variants of a set that are not in the VCF do not change the results of the set.
# Up to 1.5.5 every variant after an absent one got the annotation and weight of an earlier variant of the set, with exit code 0. The
# same happened with several alleles at one position, listed in another order than in the VCF, and with a variant that is twice in the VCF.
# Simulated genotypes (no real data). A group file with absent variants must give the same files as one without them: main output,
# .singleAssoc.txt and marker list; with and without weights, --r.corr 0 and 1, --condition, several chunks of variants within a set and
# several chunks of sets. The same is checked for PLINK input, and VCF and PLINK results are compared. Needs bgzip and tabix.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
library(parallel)
pheno <- read.table(pheno_file, header = TRUE); ids <- as.character(pheno$IID); n <- length(ids); set.seed(20261224)

# Genotypes: 16 variants with 3 to 180 carriers. 300:A:C and 300:A:G are two lines. 700:A:C is twice in the VCF; only the first line counts.
m <- data.frame(pos = c(100, 200, 300, 300, 400, 500, 600, 700, 800, 900, 1000, 1100, 1200, 1300, 1400, 1500), alt = "C",
                mac = c(20, 5, 30, 60, 8, 90, 3, 40, 25, 7, 120, 35, 4, 50, 15, 180))
m$alt[4] <- "G"; m$id <- sprintf("1:%d:A:%s", m$pos, m$alt)
G <- sapply(m$mac, function(k) { g <- integer(n); g[sample(n, k)] <- 1L; g })
G[, 7] <- 0L; G[c(which(pheno$y_binary == 1)[1:2], which(pheno$y_binary == 0)[1]), 7] <- 1L   # 2 cases, 1 control: exact test and SPA differ
f <- file.path(tmpdir, "g"); vcf <- paste0(f, ".vcf.gz")
line <- function(j, g) paste(c("1", m$pos[j], m$id[j], "A", m$alt[j], ".", "PASS", ".", "GT", c("0/0", "0/1")[g + 1]), collapse = "\t")
lines <- sapply(seq_len(nrow(m)), function(j) line(j, G[, j]))
writeLines(c("##fileformat=VCFv4.2", "##contig=<ID=1>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", ids), collapse = "\t"),
             append(lines, line(8, sample(G[, 8])), after = 8)), paste0(f, ".vcf"))
sh(sprintf("bgzip -f '%s.vcf' && tabix -f -C -p vcf '%s'", f, vcf))
con <- file(paste0(f, ".bed"), "wb"); writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)   # ALT is the first allele
for (j in seq_len(ncol(G))) writeBin(as.raw(colSums(matrix(c(c(3, 2, 0)[G[, j] + 1], integer(-n %% 4)), 4) * c(1, 4, 16, 64))), con)
close(con)
tab <- function(d, ext) write.table(d, paste0(f, ext), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
tab(data.frame(1, m$id, 0, m$pos, m$alt, "A"), ".bim"); tab(data.frame(ids, ids, 0, 0, 0, -9), ".fam")

# Sets: variants of the file by number, or IDs that are not in the file. Annotations and weights belong to the variant.
# WEIGHT1 and EXACT: weight 1 for the variants in the file, 20 for the absent one. EXACT has 3 carriers: for binary traits the exact test
# is used if all weights are 1, and the weight of an absent variant must not count for this. With --r.corr=1 its MAC is too low for a mask;
# then only the Cauchy row is compared.
sets <- list(START = c("1:50:A:C", "1:60:A:C", 1:6), MIDDLE = c(1:2, "1:210:A:C", "1:220:A:C", "1:230:A:C", 5:9), END = c(5:10, "1:950:A:C"),
             ALLELES = c(1, "1:200:A:G", "1:200:C:A", 2, 5:8), ORDER = c(1:2, 4, 3, 5:7), TWICE = c(7:12), ONE = c("1:50:A:C", 6, "1:510:A:C", "1:520:A:C"),
             ANNO = c("1:50:A:C", 2, "1:210:A:C", 5, 8, 11), WEIGHT1 = c(2, "1:210:A:C", 7), EXACT = c("1:210:A:C", 7),
             MANY = c("1:50:A:C", 1:5, "1:450:A:C", 6:12, "1:1250:A:C", 13:16),
             LAST = c(9, "1:910:A:C", 10:16))
anno <- rep(c("lof", "missense", "missense", "lof"), length.out = nrow(m)); weight <- rep(c(1, 5, 2, 8, 3), length.out = nrow(m))
group_file <- function(absent, weights) {
  g <- file.path(tmpdir, paste0("sets", absent, weights))
  writeLines(unlist(lapply(names(sets), function(s) {
    x <- sets[[s]]; j <- suppressWarnings(as.integer(x)); if (!absent) { j <- sort(j[!is.na(j)]); x <- as.character(j) }
    a <- ifelse(is.na(j), "lof", anno[j]); if (s == "ANNO") a <- ifelse(is.na(j), "lof", "missense")   # no lof variant is in the file
    w <- ifelse(is.na(j), 20, weight[j]); if (s %in% c("WEIGHT1", "EXACT")) { a[] <- "lof"; w <- ifelse(is.na(j), 20, 1) }
    c(paste(c(s, "var", ifelse(is.na(j), x, m$id[j])), collapse = " "), paste(c(s, "anno", a), collapse = " "), if (weights) paste(c(s, "weight", w), collapse = " "))
  })), g)
  g
}
invisible(mclapply(c("quantitative", "binary"), function(t) step1(t, file.path(tmpdir, t)), mc.cores = 2))
input <- c(vcf = sprintf("--vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT", vcf, vcf), plink = sprintf("--bedFile='%s.bed' --bimFile='%s.bim' --famFile='%s.fam'", f, f, f))
jobs <- rbind(expand.grid(trait = "quantitative", weights = c(FALSE, TRUE), r = 0:1, cond = FALSE, input = "vcf", stringsAsFactors = FALSE),
              expand.grid(trait = "binary", weights = TRUE, r = 0:1, cond = c(FALSE, TRUE), input = "vcf", stringsAsFactors = FALSE),
              data.frame(trait = c("quantitative", "binary"), weights = TRUE, r = 0:1, cond = FALSE, input = "plink"))
jobs <- merge(data.frame(absent = c(TRUE, FALSE)), jobs)
for (absent in c(TRUE, FALSE)) for (w in c(TRUE, FALSE)) group_file(absent, w)
run <- function(j) {
  p <- file.path(tmpdir, j$trait); o <- file.path(tmpdir, paste(unlist(j), collapse = "_"))
  rc <- system(sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt' --LOCO=FALSE %s --chrom=1",
    "--minMAF=0 --minMAC=0.5 --groupFile='%s' --annotation_in_groupTest='lof,missense,missense;lof' --maxMAF_in_groupTest=0.5 --r.corr=%d --is_single_in_groupTest=TRUE",
    "--is_output_markerList_in_groupTest=TRUE --markers_per_chunk_in_groupTest=4 --groups_per_chunk=3 %s --SAIGEOutputFile='%s' > '%s.log' 2>&1"),
    repo, p, p, input[[j$input]], file.path(tmpdir, paste0("sets", j$absent, j$weights)), j$r, if (j$cond) paste0("--condition=", m$id[14]) else "", o, o))
  list(rc = rc, log = readLines(paste0(o, ".log")), out = lapply(c(main = "", single = ".singleAssoc.txt", markers = ".markerList.txt"),
                                                               function(e) if (file.exists(paste0(o, e))) readLines(paste0(o, e)) else character(0)))
}
res <- mclapply(seq_len(nrow(jobs)), function(k) run(jobs[k, ]), mc.cores = min(4L, max(1L, detectCores(), na.rm = TRUE)), mc.preschedule = FALSE)
find <- function(...) which(Reduce(`&`, Map(function(a, b) jobs[[a]] == b, names(list(...)), list(...))))
for (k in which(jobs$absent)) {
  j <- jobs[k, ]; ref <- res[[find(absent = FALSE, trait = j$trait, weights = j$weights, r = j$r, cond = j$cond, input = j$input)]]; x <- res[[k]]
  name <- sprintf("%s, %s, %s weights, --r.corr=%d%s", j$input, j$trait, if (j$weights) "with" else "without", j$r, if (j$cond) ", --condition" else "")
  stopifnot(ref$rc == 0, lengths(ref$out) > 1, unique(sub("\t.*", "", ref$out$main[-1])) == names(sets))
  if (j$input == "plink") { ref$out$single <- sort(ref$out$single); x$out$single <- sort(x$out$single) }
  bad <- names(sets)[sapply(names(sets), function(s) { l <- paste0("^", s, "\t"); !identical(grep(l, x$out$main, value = TRUE), grep(l, ref$out$main, value = TRUE)) })]
  expect(paste0(name, ": main output"), x$rc == 0 && identical(x$out$main, ref$out$main), sprintf("exit code %d; sets that differ: %s", x$rc, if (length(bad)) paste(bad, collapse = " ") else "none"))
  expect(paste0(name, ": .singleAssoc.txt"), identical(x$out$single, ref$out$single))
  expect(paste0(name, ": marker list"), identical(x$out$markers, ref$out$markers))
  if (j$input == "vcf") {
    want <- sapply(names(sets), function(s) { k <- sum(grepl(":", sets[[s]])); if (k) sprintf("Set %s: %d of %d listed variants are not in the genotype file.", s, k, length(sets[[s]])) else NA })
    expect(paste0(name, ": one log line per set with absent variants, no ERROR line"), identical(grep("^Set .* listed variants", x$log, value = TRUE), unname(want[!is.na(want)])) && !any(grepl("ERROR", x$log)))
  }
}
rd <- function(x) read.table(text = x, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
for (k in which(jobs$input == "plink" & jobs$absent)) {
  j <- jobs[k, ]; v <- res[[find(absent = TRUE, trait = j$trait, weights = j$weights, r = j$r, cond = j$cond, input = "vcf")]]
  expect(sprintf("VCF equals PLINK, %s, --r.corr=%d", j$trait, j$r), isTRUE(all.equal(rd(v$out$main), rd(res[[k]]$out$main), tolerance = 1e-6)))
}
finish()
