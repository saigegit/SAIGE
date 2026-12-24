#!/usr/bin/env Rscript
# VCF input, set-based tests: sets of the group file without any variant in the VCF do not change the results of the other sets.
# Up to 1.5.5 such a set as the last one of the group file lost all results that were not yet written (up to the last
# --groups_per_chunk sets): SKAT-O results and the marker list, with exit code 0.
# Bundled example genotypes, quantitative trait. Every output file must be identical to that of a run without the absent sets.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
library(parallel)
sets <- list(A = 1:30, B = 31:60, C = 61:90, X1 = 5001:5002, X2 = 5003:5004, X3 = 5005:5006, X4 = 5007:5008)   # positions; X1-X4 are not in the VCF
group_file <- function(s) {
  f <- file.path(tmpdir, paste0(paste(s, collapse = "_"), ".grp"))
  writeLines(unlist(lapply(s, function(x) c(paste(c(x, "var", sprintf("1:%d:A:C", sets[[x]])), collapse = " "),
                                            paste(c(x, "anno", rep(c("lof", "missense"), length.out = length(sets[[x]]))), collapse = " ")))), f)
  f
}
step1("quantitative", p <- file.path(tmpdir, "q"))
run <- function(sets_in_file, groups_per_chunk, r.corr) {
  out <- file.path(tmpdir, paste0(paste(sets_in_file, collapse = "_"), ".", r.corr))
  rc <- system(sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT --chrom=1 --minMAF=0 --minMAC=1",
    "--GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt' --LOCO=FALSE --SAIGEOutputFile='%s' --groupFile='%s'",
    "--annotation_in_groupTest='lof,missense;lof' --maxMAF_in_groupTest=0.01,0.5 --is_single_in_groupTest=TRUE",
    "--is_output_markerList_in_groupTest=TRUE --groups_per_chunk=%d --r.corr=%d > '%s.log' 2>&1"),
    repo, vcf_file, vcf_file, p, p, out, group_file(sets_in_file), groups_per_chunk, r.corr, out))
  list(rc = rc, out = lapply(c(main = "", single = ".singleAssoc.txt", markers = ".markerList.txt"),
                             function(e) if (file.exists(paste0(out, e))) readLines(paste0(out, e)) else character(0)))
}
cases <- list("no absent set" = list(c("A", "B", "C"), 100), "last set absent" = list(c("A", "B", "C", "X1"), 100),
              "middle set absent" = list(c("A", "X1", "B", "C"), 100),
              "chunks of 2: first chunk absent, second ends with an absent set, last set absent" = list(c("X1", "X2", "A", "X3", "B", "C", "X4"), 2))
jobs <- expand.grid(case = seq_along(cases), r.corr = 0:1)
res <- mclapply(seq_len(nrow(jobs)), function(j) { x <- cases[[jobs$case[j]]]; run(x[[1]], x[[2]], jobs$r.corr[j]) },
                mc.cores = min(4L, max(1L, detectCores(), na.rm = TRUE)), mc.preschedule = FALSE)
for (r in 0:1) {
  ref <- res[[which(jobs$case == 1 & jobs$r.corr == r)]]
  stopifnot(ref$rc == 0, lengths(ref$out) > 1, unique(sub("\t.*", "", ref$out$main[-1])) == c("A", "B", "C"))
  for (i in 2:4) {
    x <- res[[which(jobs$case == i & jobs$r.corr == r)]]
    for (f in names(ref$out)) expect(sprintf("--r.corr=%d, %s: %s output", r, names(cases)[i], f), x$rc == 0 && identical(x$out[[f]], ref$out[[f]]),
                                     sprintf("exit code %d; %d lines, expected %d", x$rc, length(x$out[[f]]), length(ref$out[[f]])))
  }
}
finish()
