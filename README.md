SAIGE 1.5.6 corrects several errors, mostly in set-based tests (`--groupFile`) and conditional tests (`--condition`). Some of them gave wrong or missing results without a message: see [NEWS.md](NEWS.md) for the list of results that should be run again. SAIGE 1.5.5 corrected conditional p-values for binary and survival traits.

> **Important (2026-11-17): SAIGE 1.5.3 fixes three bugs** (details in [NEWS.md](NEWS.md)): (1) deflated step 2 p-values at ALT-major variants with `--is_noadjCov=TRUE` in 1.4.5-1.5.2 when no sparse GRM is used or with `--is_fastTest=TRUE` (#197, #206; workaround for older versions: `--is_noadjCov=FALSE`); (2) step 2 with `--sparseGRMFile` used only half of the sparse GRM; (3) an uninitialised variable in the step 1 PLINK genotype packing (#208). Please update and re-run step 2 (and step 1 for PLINK input if variance ratios matter).

HERE we are maintaining an newly improved stable version of SAIGE and SAIGE-GENE+. 
Please find the https://saigegit.github.io/SAIGE-doc/ for documentation.


## Step 2: choosing `--sparseGRMFile`, `--is_fastTest` and `--is_noadjCov`

What step 2 does for single-variant tests, by option combination:

| `--sparseGRMFile` | `--is_fastTest` | `--is_noadjCov` | What is run |
|---|---|---|---|
| not given | any (set to `TRUE` automatically) | `TRUE` (default) | Fast score test without covariate adjustment for every variant, then variants with p < 0.05 (`pval_cutoff_for_fastTest`) are re-tested with the full covariate-adjusted test. For binary traits, variants with MAC <= `--max_MAC_for_ER` use the exact test and are not re-tested. |
| not given | ignored (a message is printed) | `FALSE` | Full covariate-adjusted test for every variant. |
| given | `FALSE` (default) | any | Test with the sparse GRM for every variant (relatedness is modelled). `--is_noadjCov` has no effect. |
| given | `TRUE` | `TRUE` or `FALSE` | First pass without the GRM (no-adjustment score test if `--is_noadjCov=TRUE`, otherwise the covariate-adjusted test); variants with p < `--pval_cutoff_for_fastTest` are re-tested: with the sparse GRM if MAC is at most the largest `--cateVarRatioMinMACVecExclude` value (20.5 by default), otherwise with the covariate-adjusted test without the GRM and the variance ratio from step 1 (so common variants are not tested with the GRM). Needs the variance ratios without GRM from step 1 (re-run step 1 with `--skipModelFitting=TRUE` if they are missing). |

Suggested use:

- **Related samples:** give `--sparseGRMFile` (and its sample ID file) so that relatedness is modelled in the tests.
  For single-variant tests on large data sets add `--is_fastTest=TRUE`; it skips the sparse-GRM test for variants that are clearly not significant, and tests common variants without the GRM (see the table).
- **Unrelated samples, or no sparse GRM available:** the defaults (`--is_noadjCov=TRUE`, no `--is_fastTest`) are fine.
- Use `--is_noadjCov=FALSE` only when you want the full covariate-adjusted test for every variant
  and are not using `--is_fastTest`.
- `--is_fastTest` is for single-variant tests only. It is not used for set-based tests (`--groupFile`); if you give
  `--is_fastTest=TRUE`, it is switched off and a message is printed. For set-based tests run with SAIGE 1.4.8 (source builds from June 22, 2025 on) - 1.5.5,
  see [NEWS.md](NEWS.md) (#213) to check whether your options are affected.
- `--is_fastTest` is also switched off for conditional analysis, when no variance ratio file is found, and when
  `--pval_cutoff_for_fastTest=0`.

Set-based (region) tests with `--sparseGRMFile` need the variance ratio file from step 1 (`--varianceRatioFile`); step 2
stops with an error without it. They use the sparse GRM only for minor allele counts (MAC) up to the largest
`--cateVarRatioMinMACVecExclude` value (20.5 by default). Above that they use the covariate-adjusted test without the GRM,
with the variance ratio from step 1. In SKAT-O tests this is decided for each variant (and for the collapsed ultra-rare
variants); in Burden-only tests (`--r.corr=1`), by the MAC of each mask.

SAIGE is an R package developed with Rcpp for genome-wide association tests in large-scale data sets and biobanks. The method

- accounts for sample relatedness based on the generalized mixed models
- allows for model fitting with either full or sparse genetic relationship matrix (GRM)
- works for quantitative and binary traits
- handles case-control imbalance of binary traits
- computationally efficient for large data sets
- performs single-variant association tests
- provides effect size estimation through Firth's Bias-Reduced Logistic Regression
- performs conditional association analysis

SAIGE-GENE (now known as SAIGE-GENE+) are new method extension in the R package for testing rare variant in set-based tests.
- performs BURDEN, SKAT, and SKAT-O tests
- allows for tests on multiple minor allele frequencies cutoffs and functional annotations
- allows for specifying weights for markers in the set-based tests
- performs conditional analysis to identify associations independent from nearly GWAS signals


The package takes genotype file input in the following formats
- PLINK (bed, bim, fam), PGEN, BGEN, VCF, BCF, SAV


