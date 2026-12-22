#!/usr/bin/env Rscript
# Set-based tests must not depend on --is_fastTest (issues #213 and #214). In SAIGE 1.4.9 - 1.5.5 the fast test could
# leave significant regions out of the output of the Burden-only test (--r.corr=1), and rows out of .singleAssoc.txt
# (or write them twice). In 1.5.4 and 1.5.5 this happened with the default options when no sparse GRM was given.
# Simulated signal (sim_signal(): rare-variant burden effect in GENE1), quantitative and binary traits, SKAT-O and
# Burden-only, with and without the sparse GRM. The default run (without a sparse GRM) and the --is_fastTest=TRUE run are
# compared with --is_noadjCov=FALSE --is_fastTest=FALSE:
#  * same regions and rows in the same order, no duplicates, identical values, in the set-based output;
#  * the same for .singleAssoc.txt;
#  * GENE1 has a Cauchy p-value < 0.05, so the comparison covers a region that the fast test would test twice;
#  * step 2 says that is_fastTest is not used if --is_fastTest=TRUE was given, and never says that it is switched on.
# With the sparse GRM the reference uses the default --is_noadjCov=TRUE (which has no effect there), so it is the default run.
# One more case (quantitative, sparse GRM, SKAT-O) has regions with only variants of allele count 11-20. These are tested
# with the sparse GRM, and with --is_fastTest=TRUE SAIGE 1.5.5 wrote the .singleAssoc.txt rows of a significant region twice.
# Runs are done in parallel when there are several cores (set MC_CORES to change the number).
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))

example_groups <- list(file = file.path(inp, "group_new_chrposa1a2.txt"), anno = "lof,missense;lof,missense;lof;synonymous", maf = "0.0001,0.001,0.01")
run_region <- function(prefix, out, sparse, extra, groups = example_groups) {
  sparse_args <- if (sparse) sprintf("--sparseGRMFile='%s' --sparseGRMSampleIDFile='%s.sampleIDs.txt'", sparse_grm, sparse_grm) else ""
  sh(sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT --chrom=1",
    "--minMAF=0 --minMAC=0.5 --GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt' %s",
    "--groupFile='%s' --annotation_in_groupTest='%s' --maxMAF_in_groupTest=%s",
    "--is_single_in_groupTest=TRUE --LOCO=FALSE --SAIGEOutputFile='%s' %s > '%s.log' 2>&1"),
    repo, vcf_file, vcf_file, prefix, prefix, sparse_args, groups$file, groups$anno, groups$maf, out, extra, out))
  # read as text, so that the comparison is exact
  rd <- function(f) read.table(f, header = TRUE, sep = "\t", colClasses = "character", check.names = FALSE)
  log <- readLines(paste0(out, ".log")); has <- function(s) any(grepl(s, log, fixed = TRUE))
  list(set = rd(out), single = rd(paste0(out, ".singleAssoc.txt")),
       said_off = has("is_fastTest is set to FALSE for set-based tests"), said_on = has("is_fastTest is set to TRUE"))
}
# lapply() over several cores; stops if any run failed.
library(parallel)   # sets option mc.cores from MC_CORES
cores <- getOption("mc.cores", min(4L, max(1L, detectCores(), na.rm = TRUE)))
par_lapply <- function(x, f) {
  r <- mclapply(x, f, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(r, function(e) is.null(e) || inherits(e, "try-error"), NA)
  if (any(bad)) stop("run failed: ", paste(vapply(r[bad], function(e) paste(as.character(e), collapse = " "), ""), collapse = "; "), call. = FALSE)
  r
}
# Text describing the difference between two tables of rows identified by `key`.
describe <- function(x, ref, key) {
  id <- function(d) do.call(paste, c(d[key], sep = "/"))
  sprintf("%d rows, expected %d; missing %d, duplicated %d", nrow(x), nrow(ref), length(setdiff(id(ref), id(x))), sum(duplicated(id(x))))
}
set_key <- c("Region", "Group", "max_MAF"); single_key <- c("CHR", "POS", "MarkerID")

compare <- function(mode, x, ref) {
  expect(paste0(mode, ": same regions"), identical(unique(x$set$Region), unique(ref$set$Region)), paste(unique(x$set$Region), collapse = ", "))
  expect(paste0(mode, ": identical set-based output"), identical(x$set, ref$set), describe(x$set, ref$set, set_key))
  expect(paste0(mode, ": identical .singleAssoc.txt"), identical(x$single, ref$single), describe(x$single, ref$single, single_key))
  expect(paste0(mode, ": is_fastTest messages"), x$said_off == (mode != "default") && !x$said_on)
}
check_reference <- function(ref, regions, signal, column) {
  cauchy <- as.numeric(ref$set[ref$set$Group == "Cauchy" & ref$set$Region == signal, column])
  expect(sprintf("reference: %s present, no duplicated rows", paste(regions, collapse = " and ")),
         setequal(ref$set$Region, regions) && !anyDuplicated(ref$set[set_key]) && !anyDuplicated(ref$single[single_key]))
  expect(sprintf("reference: %s Cauchy p < 0.05", signal), length(cauchy) == 1 && cauchy < 0.05, sprintf("p = %.3g", cauchy))
  expect("reference: no is_fastTest message", !ref$said_off && !ref$said_on)
}

sg <- sim_signal()

# Regions with only variants of allele count 11-20: HIT (variants with an effect) and NUL (without).
v <- read_vcf_dosage(); ids <- as.character(read.table(sg$path, header = TRUE)$IID)
ac <- sapply(v$POS, function(p) sum(as.numeric(dosage(unlist(v[v$POS == p, ][1, ids])))))
mid <- as.integer(v$POS)[ac > 10 & ac <= 20]
region_lines <- function(name, pos) c(paste(c(name, "var", sprintf("1:%d:A:C", sort(pos))), collapse = " "),
                                      paste(c(name, "anno", rep(c("lof", "missense"), length.out = length(pos))), collapse = " "))
mid_groups <- list(file = file.path(tmpdir, "group_ac11_20.txt"), anno = "lof,lof;missense", maf = "0.01,0.02")
writeLines(c(region_lines("HIT", intersect(mid, sg$rare_pos)), region_lines("NUL", setdiff(mid, sg$rare_pos))), mid_groups$file)

# All runs: null models first, then step 2.
model <- function(trait, sparse) file.path(tmpdir, paste0(trait, if (sparse) "_sparse" else "_nosparse"))
models <- expand.grid(sparse = c(FALSE, TRUE), trait = c("quantitative", "binary"), stringsAsFactors = FALSE)
invisible(par_lapply(seq_len(nrow(models)), function(i) {
  step1(models$trait[i], model(models$trait[i], models$sparse[i]), sparse = models$sparse[i], pheno = sg$path); TRUE }))
options_for <- function(sparse) c(list(ref = if (sparse) "--is_fastTest=FALSE" else "--is_noadjCov=FALSE --is_fastTest=FALSE"),
                                  if (!sparse) list(default = ""), list("is_fastTest=TRUE" = "--is_fastTest=TRUE"))
jobs <- list()
for (i in seq_len(nrow(models))) for (r in 0:1) { o <- options_for(models$sparse[i]); for (mode in names(o))
  jobs[[length(jobs) + 1]] <- list(trait = models$trait[i], sparse = models$sparse[i], r = r, mode = mode, extra = o[[mode]], groups = example_groups, set = "example") }
o <- options_for(TRUE); for (mode in names(o))
  jobs[[length(jobs) + 1]] <- list(trait = "quantitative", sparse = TRUE, r = 0, mode = mode, extra = o[[mode]], groups = mid_groups, set = "ac11_20")
case <- vapply(jobs, function(j) sprintf("%s, r.corr=%d, %s sparse GRM%s", j$trait, j$r, if (j$sparse) "with" else "no",
                                         if (j$set == "example") "" else ", regions with allele counts 11-20 only"), "")
res <- par_lapply(seq_along(jobs), function(k) { j <- jobs[[k]]
  run_region(model(j$trait, j$sparse), file.path(tmpdir, sprintf("job%d.txt", k)), j$sparse, sprintf("--r.corr=%d %s", j$r, j$extra), j$groups) })

for (cs in unique(case)) {
  cat(cs, "\n", sep = "")
  k <- which(case == cs); mode <- vapply(jobs[k], function(j) j$mode, ""); ref <- res[[k[mode == "ref"]]]; j <- jobs[[k[1]]]
  example <- j$set == "example"
  check_reference(ref, if (example) c("GENE1", "GENE2") else c("HIT", "NUL"), if (example) "GENE1" else "HIT", if (j$r == 1) "Pvalue_Burden" else "Pvalue")
  for (m in setdiff(mode, "ref")) compare(m, res[[k[mode == m]]], ref)
}
finish()
