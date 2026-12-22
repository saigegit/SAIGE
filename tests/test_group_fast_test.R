#!/usr/bin/env Rscript
# Set-based tests must not depend on --is_fastTest (issues #213 and #214). In SAIGE 1.4.9 - 1.5.5 the fast test could
# leave significant regions out of the output of the Burden-only test (--r.corr=1), and rows out of .singleAssoc.txt
# (or write them twice). In 1.5.4 and 1.5.5 this happened with the default options when no sparse GRM was given.
# Simulated signal (sim_signal(): rare-variant burden effect in GENE1), quantitative and binary traits, SKAT-O and
# Burden-only, with and without the sparse GRM. The default run and the --is_fastTest=TRUE run are compared with
# --is_noadjCov=FALSE --is_fastTest=FALSE:
#  * same regions and rows in the same order, no duplicates, identical values, in the set-based output;
#  * the same for .singleAssoc.txt;
#  * GENE1 has a Cauchy p-value < 0.05, so the comparison covers a region that the fast test would test twice;
#  * step 2 says that is_fastTest is not used, when it was requested or switched on automatically.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))

run_region <- function(prefix, out, sparse, extra) {
  sparse_args <- if (sparse) sprintf("--sparseGRMFile='%s' --sparseGRMSampleIDFile='%s.sampleIDs.txt'", sparse_grm, sparse_grm) else ""
  sh(sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT --chrom=1",
    "--minMAF=0 --minMAC=0.5 --GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt' %s",
    "--groupFile='%s/group_new_chrposa1a2.txt' --annotation_in_groupTest='lof,missense;lof,missense;lof;synonymous'",
    "--maxMAF_in_groupTest=0.0001,0.001,0.01 --is_single_in_groupTest=TRUE --LOCO=FALSE --SAIGEOutputFile='%s' %s > '%s.log' 2>&1"),
    repo, vcf_file, vcf_file, prefix, prefix, sparse_args, inp, out, extra, out))
  # read as text, so that the comparison is exact
  rd <- function(f) read.table(f, header = TRUE, sep = "\t", colClasses = "character", check.names = FALSE)
  list(set = rd(out), single = rd(paste0(out, ".singleAssoc.txt")),
       said_off = any(grepl("is_fastTest is set to FALSE for set-based tests", readLines(paste0(out, ".log")), fixed = TRUE)))
}
# Text describing the difference between two tables of rows identified by `key`.
describe <- function(x, ref, key) {
  id <- function(d) do.call(paste, c(d[key], sep = "/"))
  sprintf("%d rows, expected %d; missing %d, duplicated %d", nrow(x), nrow(ref), length(setdiff(id(ref), id(x))), sum(duplicated(id(x))))
}
set_key <- c("Region", "Group", "max_MAF"); single_key <- c("CHR", "POS", "MarkerID")

sg <- sim_signal()
for (tr in c("quantitative", "binary")) {
  for (sparse in c(FALSE, TRUE)) {
    p <- file.path(tmpdir, paste0(tr, if (sparse) "_sparse" else "_nosparse")); step1(tr, p, sparse = sparse, pheno = sg$path)
    for (r in 0:1) {
      cat(sprintf("%s, r.corr=%d, %s sparse GRM\n", tr, r, if (sparse) "with" else "no"))
      go <- function(tag, extra) run_region(p, sprintf("%s.r%d.%s.txt", p, r, tag), sparse, sprintf("--r.corr=%d %s", r, extra))
      ref <- go("ref", "--is_noadjCov=FALSE --is_fastTest=FALSE")
      cauchy <- as.numeric(ref$set[ref$set$Group == "Cauchy" & ref$set$Region == "GENE1", if (r == 1) "Pvalue_Burden" else "Pvalue"])
      expect("reference: GENE1 and GENE2 present, no duplicated rows",
             setequal(ref$set$Region, c("GENE1", "GENE2")) && !anyDuplicated(ref$set[set_key]) && !anyDuplicated(ref$single[single_key]))
      expect("reference: GENE1 Cauchy p < 0.05", length(cauchy) == 1 && cauchy < 0.05, sprintf("p = %.3g", cauchy))
      expect("reference: is_fastTest message not printed", !ref$said_off)
      for (mode in c("default", "is_fastTest=TRUE")) {
        x <- go(if (mode == "default") "def" else "fast", if (mode == "default") "" else "--is_fastTest=TRUE")
        expect(paste0(mode, ": same regions"), identical(unique(x$set$Region), unique(ref$set$Region)), paste(unique(x$set$Region), collapse = ", "))
        expect(paste0(mode, ": identical set-based output"), identical(x$set, ref$set), describe(x$set, ref$set, set_key))
        expect(paste0(mode, ": identical .singleAssoc.txt"), identical(x$single, ref$single), describe(x$single, ref$single, single_key))
        expect(paste0(mode, ": is_fastTest message"), x$said_off == (mode != "default" || !sparse))
      }
    }
  }
}
finish()
