# The cases whose results are stored in tests/reference/*.tsv. Used by make_reference.R (writes them)
# and test_reference_values.R (compares). Runs step 1 + step 2 on the bundled example data only.
single_cols <- c("POS", "Allele2", "AC_Allele2", "BETA", "SE", "Tstat", "var", "p.value")
cond_cols <- c("Region", "Group", "max_MAF", "Pvalue_cond", "Pvalue_Burden_cond", "Pvalue_SKAT_cond", "BETA_Burden_cond", "SE_Burden_cond")
region_cols <- c("Region", "Group", "max_MAF", "Pvalue", "Pvalue_Burden", "Pvalue_SKAT", "BETA_Burden", "SE_Burden", "MAC")

run_reference_cases <- function() {
  res <- list()
  # no sparse GRM, defaults (is_noadjCov=TRUE -> screened by the fast test)
  for (tr in c("binary", "quantitative")) {
    p <- file.path(tmpdir, paste0("nogrm_", tr)); step1(tr, p)
    res[[paste0(tr, "_nosparse_default")]] <- step2(p, paste0(p, ".default.txt"))[, single_cols]
    res[[paste0(tr, "_nosparse_noadjCovFALSE")]] <- step2(p, paste0(p, ".full.txt"), "--is_noadjCov=FALSE")[, single_cols]
  }
  # with the sparse GRM, single-variant tests
  for (tr in c("binary", "quantitative")) {
    p <- file.path(tmpdir, paste0("sp_", tr)); step1(tr, p, sparse = TRUE)
    res[[paste0(tr, "_sparse")]] <- step2(p, paste0(p, ".txt"), "", sparse = TRUE)[, single_cols]
    res[[paste0(tr, "_sparse_fastTest")]] <- step2(p, paste0(p, ".fast.txt"), "--is_fastTest=TRUE", sparse = TRUE)[, single_cols]
  }
  # set-based tests with the sparse GRM (binary trait)
  p <- file.path(tmpdir, "sp_binary"); o <- file.path(tmpdir, "region.txt")
  sh(sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT",
    "--chrom=1 --minMAF=0 --minMAC=0.5 --GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt'",
    "--sparseGRMFile='%s' --sparseGRMSampleIDFile='%s.sampleIDs.txt' --groupFile='%s/group_new_chrposa1a2.txt'",
    "--annotation_in_groupTest='lof,missense;lof,missense;lof;synonymous' --maxMAF_in_groupTest=0.0001,0.001,0.01",
    "--LOCO=FALSE --SAIGEOutputFile='%s' > '%s.log' 2>&1"),
    repo, vcf_file, vcf_file, p, p, sparse_grm, sparse_grm, inp, o, o))
  res[["binary_region_sparse"]] <- read.table(o, header = TRUE, sep = "\t", stringsAsFactors = FALSE)[, region_cols]
  # simulated signal (see sim_signal() in helpers.R): single-variant with/without the sparse GRM, and a set-based test
  sg <- sim_signal()
  region_args <- function(p, o, extra = "") sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT",
    "--chrom=1 --minMAF=0 --minMAC=0.5 --GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt'",
    "--sparseGRMFile='%s' --sparseGRMSampleIDFile='%s.sampleIDs.txt' --groupFile='%s/group_new_chrposa1a2.txt'",
    "--annotation_in_groupTest='lof,missense;lof,missense;lof;synonymous' --maxMAF_in_groupTest=0.0001,0.001,0.01",
    "--LOCO=FALSE %s --SAIGEOutputFile='%s' > '%s.log' 2>&1"), repo, vcf_file, vcf_file, p, p, sparse_grm, sparse_grm, inp, extra, o, o)
  for (tr in c("binary", "quantitative")) {
    p <- file.path(tmpdir, paste0("sig_", tr)); step1(tr, p, pheno = sg$path)
    res[[paste0("signal_", tr, "_nosparse_default")]] <- step2(p, paste0(p, ".default.txt"))[, single_cols]
    ps <- file.path(tmpdir, paste0("sigsp_", tr)); step1(tr, ps, sparse = TRUE, pheno = sg$path)
    res[[paste0("signal_", tr, "_sparse")]] <- step2(ps, paste0(ps, ".txt"), "", sparse = TRUE)[, single_cols]
    o <- file.path(tmpdir, paste0("sigregion_", tr, ".txt")); sh(region_args(ps, o))
    res[[paste0("signal_", tr, "_region_sparse")]] <- read.table(o, header = TRUE, sep = "\t", stringsAsFactors = FALSE)[, region_cols]
    # conditional set-based test (binary/survival use Phi_cond = Phi - VarMatAdjCond; see test_conditional_phi.R)
    oc <- file.path(tmpdir, paste0("sigregion_cond_", tr, ".txt")); sh(region_args(ps, oc, "--condition=1:30:A:C,1:79:A:C"))
    res[[paste0("signal_", tr, "_region_sparse_cond")]] <- read.table(oc, header = TRUE, sep = "\t", stringsAsFactors = FALSE)[, cond_cols]
  }
  res
}
