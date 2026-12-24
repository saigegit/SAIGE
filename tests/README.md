# SAIGE numerical tests

Run after every change to the code, before a release or a pull request:

```
R CMD INSTALL .                      # the tests use the *installed* package
Rscript tests/run_all.R              # all 25 tests: about 80 minutes under linux/amd64 emulation on an Apple computer, faster on a native amd64 machine (not timed there yet); --quick skips the two slowest
```

Needs `bgzip` and `tabix` on PATH. Only the bundled example data in `extdata/` is used (the signal tests simulate phenotypes from its genotypes with a fixed seed; `test_conditional_weights_binary.R` and `test_group_weights_scale.R` simulate genotypes for the bundled samples; `test_conditional_spa.R` also simulates a few genotypes for the bundled samples, and a separate data set of 3,000 simulated samples with a simulated PLINK file for one log-scale case).
CI (`.github/workflows/tests.yml`) runs the same command on every push and pull request.

| Test | What it checks |
|---|---|
| `test_oracle_nosparse.R` | Step 2 variance, score statistic and p-value (no sparse GRM, `--is_noadjCov=FALSE`) against an independent dense calculation in R, binary and quantitative. |
| `test_fast_test_auto.R` | `--is_fastTest` is turned on automatically without a sparse GRM, equals the explicit run, and screened variants equal the full covariate-adjusted test. |
| `test_group_fast_test.R` | Set-based tests with **signal** do not depend on `--is_fastTest` (#213): the default and `--is_fastTest=TRUE` runs give the same regions, rows and values, without duplicates, as a run without the fast test, in the set-based output and in `.singleAssoc.txt`. Quantitative and binary, `--r.corr` 0 and 1, with and without the sparse GRM, and one case with only variants of allele count 11-20 (rows were written twice). Uses up to 4 cores. |
| `test_sparse_grm_symmetric.R` | Step 2 with `--sparseGRMFile` uses the full symmetric GRM (variance vs exact dense reference). |
| `test_oracle_conditional.R` | Single-variant conditional analysis (`--condition`, no sparse GRM), binary and quantitative, against a dense calculation of the conditional score and variance (`T1 - V12 V22^-1 T2`, `V11 - V12 V22^-1 V21`). Exact agreement with `--is_noadjCov=FALSE`; with the default no-adjustment test the shifts caused by conditioning agree. Binary: `p.value_c` of the variants whose conditional test uses SPA (\|Z_c\| > 2) against an independent R two-sided SPA (SPA_fast or the full SPA, as step 2 chooses). |
| `test_oracle_conditional_sparse.R` | The same conditional check with the sparse GRM (dense `P` from the sparse `Sigma`), binary and quantitative, including rare variants (MAC 2-19, exact-test path) for the binary trait. Agreement to the solver tolerance (about 1%). |
| `test_oracle_conditional_region.R` | Set-based conditional test with the sparse GRM (quantitative): conditional Burden p-value, BETA, SE and SKAT p-value against a dense calculation of `Score_c` and the full `Phi_c`. |
| `test_oracle_conditional_region_binary.R` | Set-based conditional test with the sparse GRM (binary, balanced trait): `SE_Burden_cond` within 1% of a dense calculation (the old `diag()` formula was 1.5-4% off), and, for a region that contains its conditioning variants, conditional p-values and SE positive and finite (the old formula returned exactly 0). |
| `test_conditional_phi.R` | Conditional set-based tests, binary/survival: `Phi_cond = Phi - VarMatAdjCond` is the full symmetric, PSD Schur complement (checked against an independent dense calculation; the old `diag()` formula fails it). The conditional set-based cases in `test_reference_values.R` cover the whole path. |
| `test_conditional_spa.R` | Single-variant conditional SPA (`--condition`), binary and survival traits, simulated genotypes and phenotypes: for a variant whose \|Z\| crosses the SPA cutoff only after conditioning, `p.value_c` does not depend on the variants tested before it (also for a MAC 3 variant on the exact-test path), equals an independent R saddlepoint calculation of the two-sided p-value (SPA_fast and exact; SPAtest for the binary trait) and is not half of it; also a common binary variant that goes through the full `SPA()` rather than SPA_fast, and a `p.value_c` below the double range written on the log scale. |
| `test_conditional_weights_binary.R` | Set-based conditional tests (`--condition`, `--r.corr=0`): the weights of the conditioning variants (default, 1, 5, 0.2; one or two variants, common and rare) do not change the conditional results, binary (balanced and unbalanced) and quantitative. Simulated sets with ultra-rare variants, in LD with a causal conditioning variant and without an effect of their own: not significant after conditioning, and equal to a dense calculation and to the score test of a logistic regression given the conditioning variants (balanced trait, 0.05 in -log10 p). Quantitative trait: equal to the dense calculation. |
| `test_group_weights_scale.R` | Set-based tests with weights in the group file: multiplying all weights by a constant (0.1, 10, 100; also mixed weights x 10 and x 100) does not change the p-values and divides `BETA_Burden` by the constant, for masks with collapsed ultra-rare variants. Binary and quantitative, `--r.corr` 0 and 1, binary also with `--condition`; the quantitative results are compared with a dense calculation. Masks in which all weights are 0 are left out, and the sets after them are tested. Simulated genotypes; needs `bgzip` and `tabix`. |
| `test_survival_set_stop.R` | Survival traits, simulated phenotype: step 2 with `--groupFile` stops with a clear message (`--r.corr=0` and `1`) and leaves existing output files untouched; the single-variant test runs. |
| `test_er_many_carriers.R` | Exact test for very rare variants (ER, binary trait, MAC <= 4), simulated dosages. 12, 13, 16 and 20 carriers: p-values equal an independent enumeration of all case/control configurations. 21 and 40 carriers: step 2 stops with a message that names the variant or set (single-variant, SKAT-O and Burden tests), and completes with `--max_MAC_for_ER=0`. |
| `test_vcf_absent_sets.R` | Set-based tests with VCF input: sets of the group file without any variant in the VCF (last set, middle set, end of a chunk, whole chunk) do not change the results of the other sets. SKAT-O and Burden test, all output files identical to a run without these sets. |
| `test_allele_swap.R` | Results do not change when REF and ALT are swapped (the `--is_noadjCov` bug). |
| `test_signal.R` | Tests with **signal**: phenotypes simulated from the bundled genotypes with known effects (four causal variants of different allele counts, plus a rare-variant burden effect in GENE1). Checks detection, effect estimates (within 3 SE of the truth), agreement with an ordinary regression, the fast test at significant variants, the dense oracle, and the set-based test. |
| `test_plink_first_variant.R` | Single-variant and set-based tests on PLINK .bed input: the first variant of the file keeps its own genotype when others were read before it (`--condition`, tied positions, two gene sets sharing it). Allele counts are compared with the .bed read in R (#210). |
| `test_bgen_id_include.R` | BGEN input with `--idstoIncludeFile` and `--chrom` (bundled two-chromosome file and a simulated file of 2,600 variants): each listed variant is tested once when the list spans several chunks, rsIDs do not bypass the chromosome filter, a restarted run loses no variant, and the SQL query on a small table (#216). |
| `test_conditional_ultrarare.R` | Conditional set-based tests of masks with collapsed ultra-rare variants and group-file weights (or `--is_no_weight_in_groupTest=TRUE`), binary and quantitative, no sparse GRM, against a dense calculation (#225). Binary: the weight of the conditioning variant (default, 1, 5) makes no difference. |
| `test_weights_beta.R` | `--weights.beta` in set-based tests: `1,1` equals group-file weights of 1 (both traits, with and without `--condition`), `1,10` and the default `1,25` against a dense calculation (#227). |
| `test_group_needs_variance_ratio.R` | Set-based tests with a sparse GRM and no `--varianceRatioFile` stop with an error that names the option and write no results (Burden, SKAT-O and `--condition`); the same commands with the file run, and a single-variant test with a sparse GRM and no ratio file still runs. A ratio file that does not exist, or has no ratio for the sparse GRM, also gives a clear error. The step 1 options printed in the errors are followed (null model not fitted again) and step 2 then gives the usual results. |
| `test_nthreads_output.R` | Step 2 with `--nThreads` > 1 and `--idstoIncludeFile` writes the same file as one thread (PLINK, BGEN and VCF, quantitative and binary trait, short lists, more threads than IDs, old files in the folder, a range file as well, a variant listed in two ID forms, a VCF part with one ID); a failing or killed worker gives an error and no output; one thread is used, with a note, without an ID list, for set-based tests and with `--condition`; a restart keeps only parts made with the same IDs and options and never changes a complete output; `--nThreads` below 1 stops; a second `SPAGMMATtest()` call in one R session and a killed and restarted run give complete output. |
| `test_vcf_single_position.R` | VCF input: variants that are the only position of their chromosome in an ID list, or of their set in a group file (one variant, or several alleles at one position), are tested and give the same results as PLINK input. Quantitative trait, simulated genotypes; needs `bgzip` and `tabix`. |
| `test_reference_values.R` | Seventeen cases (single-variant with/without sparse GRM, `--is_fastTest`, set-based and conditional set-based tests; null and simulated-signal data) against stored results in `tests/reference/`. |

## When a test fails

The failing line says which quantity moved and by how much. If the change was **intended** to alter
results, regenerate the stored results with `Rscript tests/make_reference.R`, review the diff of
`tests/reference/*.tsv`, and describe the change in `NEWS.md`. Otherwise the change has a bug.

Tolerances: relative 1e-4 on BETA, SE, Tstat and variance, 1e-4 on -log10 p, to allow for BLAS and
platform differences. The dense-oracle and symmetric-GRM tests have their own, tighter, tolerances.

## Adding a test

Source `tests/helpers.R` (shared paths, `step1()`, `step2()`, `expect()`, `finish()`), add the file to
`tests/run_all.R`, and list it in the table above. Use only the bundled example data. Never commit
results from real or patient-level data: the tests and the stored reference values must come from the bundled example data and simulated phenotypes only.
