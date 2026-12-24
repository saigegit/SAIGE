#!/usr/bin/env Rscript
# Run every numerical test and print a summary. Exits non-zero if any test fails.
# Prerequisites: SAIGE installed (the Rscript on PATH must be able to library(SAIGE)), bgzip and tabix on PATH.
# Usage (from the repo root):  Rscript tests/run_all.R [--quick]
# --quick skips the slowest tests (reference values and the allele-swap VCF test).
a <- commandArgs(trailingOnly = TRUE); quick <- "--quick" %in% a
repo <- normalizePath(".")
tests <- c("test_oracle_nosparse.R", "test_fast_test_auto.R", "test_group_fast_test.R", "test_sparse_grm_symmetric.R", "test_conditional_phi.R", "test_oracle_conditional.R", "test_oracle_conditional_sparse.R", "test_oracle_conditional_region.R", "test_oracle_conditional_region_binary.R", "test_conditional_spa.R", "test_signal.R", "test_plink_first_variant.R", "test_bgen_id_include.R", "test_conditional_ultrarare.R", "test_weights_beta.R", "test_conditional_weights_binary.R", "test_group_weights_scale.R", "test_group_needs_variance_ratio.R", "test_nthreads_output.R", "test_vcf_single_position.R", "test_survival_set_stop.R", "test_er_many_carriers.R", "test_vcf_absent_sets.R", "test_vcf_partly_absent.R",
           if (!quick) c("test_allele_swap.R", "test_reference_values.R"))
status <- sapply(tests, function(t) {
  cat("\n=== ", t, " ===\n", sep = ""); t0 <- Sys.time()
  rc <- system2("Rscript", c(shQuote(file.path(repo, "tests", t)), shQuote(repo)))
  cat(sprintf("--- %s (%.0f s)\n", if (rc == 0) "PASS" else "FAIL", as.numeric(difftime(Sys.time(), t0, units = "secs")))); rc })
cat("\nSummary\n"); for (i in seq_along(tests)) cat(sprintf("  %-32s %s\n", tests[i], if (status[i] == 0) "PASS" else "FAIL"))
quit(status = as.integer(any(status != 0)))
