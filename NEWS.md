# SAIGE (development version)

## Bug fix: regions missing from some set-based test output (#213, #214)

**Many analyses are not affected.** Nothing changes for:
- single-variant tests (no `--groupFile`);
- set-based tests with `--sparseGRMFile` and the default `--is_fastTest=FALSE`;
- set-based tests with `--condition`, or without a variance ratio file;
- the main output of the default set-based test (SKAT-O, `--r.corr=0`), which is complete. Only its
  `.singleAssoc.txt` file can be affected.

The values that were written are correct with respect to this bug: the problem is missing (or repeated) rows, not wrong
statistics.

**Please check your results if you ran Burden-only tests (`--r.corr=1`), or use `.singleAssoc.txt` from set-based tests,**
without `--condition` and with a variance ratio file, in one of these configurations:

| Version | Affected when |
|---|---|
| 1.5.4, 1.5.5 | no `--sparseGRMFile`, **with the default options** (also with `--is_fastTest=FALSE`, because step 2 switches it on) |
| 1.5.4, 1.5.5 | `--sparseGRMFile` with `--is_fastTest=TRUE` |
| 1.4.9 - 1.5.3, and source builds of 1.4.8 from 2025-06-22 or later | only with `--is_fastTest=TRUE` |

**What can be missing.** There was no error or warning, and for Burden-only tests the missing regions are the most
significant ones:

| Test | Regions affected | Effect |
|---|---|---|
| Burden only (`--r.corr=1`) | Cauchy p-value < 0.1. Without a sparse GRM, all of them; with one, those whose last tested mask has MAC above the largest `--cateVarRatioMinMACVecExclude` value (20.5 by default) | The region is missing from the main output, and from `.singleAssoc.txt` if that was requested |
| SKAT-O (`--r.corr=0`, default) with more than one mask | Cauchy p-value < 0.05 | The main output is complete. The rows of the region can be missing from `.singleAssoc.txt` |
| SKAT-O with `--sparseGRMFile` and `--is_fastTest=TRUE` | Depends on the allele count of the last variant tested in the region | Rows can also appear more than once in `.singleAssoc.txt` |

**How to check a finished run of an affected version** (see the table; the check is not meant for later versions): it used
the fast test if you gave `--is_fastTest=TRUE` or the step 2 log says `is_fastTest is set to TRUE`, unless the log also says
`is_fastTest is not working`. For Burden-only tests, compare the regions in the group file with those in the output. A
region without any tested variant can also be absent, which is not an error.

**What to do:** re-run step 2 for the affected analyses, with a new output file or with `--is_overwrite_output=TRUE` (the
default). Do not continue an old run with `--is_overwrite_output=FALSE`, because the missing regions would not be added.
Step 1 does not need to be repeated.

**Workaround for affected versions:** without a sparse GRM use `--is_noadjCov=FALSE` (`--is_fastTest=FALSE` does not help in
1.5.4 and 1.5.5). With a sparse GRM do not use `--is_fastTest=TRUE`. The set-based statistics are the same.

**Cause and fix:** with `is_fastTest` on, step 2 tests a significant region a second time and writes the second result. The
flag that marked the second pass was changed while the variants were tested, so the second result could be discarded.
`is_fastTest` is no longer switched on automatically for set-based tests, and `--is_fastTest=TRUE` is switched off for them
with a message. It gave no speed-up there, because both passes did the same calculation (#214). As a safeguard, the C++
code now also decides what to write from the value of the flag at the start of each pass.

# SAIGE 1.5.5 (2026-12-22)

**Most analyses are not affected by this release's fixes.** If you did not use `--condition` in step 2, or your trait is
quantitative, your results do not change. This release corrects conditional p-values (`p.value_c`, and `Pvalue_Burden_c`
with `--r.corr=1`) for binary and survival traits. If you used those, please re-run only the conditional step 2
analysis; step 1 does not need to be repeated for these fixes. The release also corrects the documentation of `tauInit`.
See "Who should re-run" below.

| # | Change | Where | Affected versions |
|---|--------|-------|-------------------|
| 1 | Uninitialized SPA inputs, conditional p-values undefined and possibly far too small | step 2 `--condition`, binary and survival traits | 1.0.0 - 1.5.4 (survival traits: 1.4.0 - 1.5.4) |
| 2 | Conditional SPA p-value `p.value_c` half the correct value | step 2 `--condition`, binary and survival traits | 1.1.5 - 1.5.4 (survival traits: 1.4.0 - 1.5.4) |
| 3 | Conditional SPA used an uninitialized value for survival traits | step 2 `--condition`, survival traits | 1.4.0 - 1.5.4 |
| 4 | Help text for the default `tauInit` of binary traits corrected, two log messages respelled (#229) | help text and log messages | documentation only, results unchanged |

## Bug fixes: conditional SPA p-values (`--condition`, binary and survival traits)

Three bugs in the saddlepoint approximation (SPA) of the conditional test in step 2. They affect binary and
survival traits with `--condition` when the conditional statistic is above the SPA cutoff (`--SPAcutoff`, default 2).
Quantitative traits, unconditional results and `p.value.NA_c` are unchanged.

**Affected versions** (numbered as in the list below; from source inspection, and confirmed by test on 1.5.4):
- Bug 1 (uninitialized SPA inputs): 1.0.0 through 1.5.4; the exact-test case from 1.1.3 on (the exact test was added
  in July 2022). In 1.0.0 - 1.1.4, `p.value_c` could also be undefined whenever the conditional SPA did not converge.
- Bug 2 (halved `p.value_c`): 1.1.5 (August 2022) through 1.5.4.
- Bug 3 (survival traits): 1.4.0 through 1.5.4. The faulty line is in the source since v1.0.0, but survival traits can
  be analysed in SAIGE only since 1.4.0 (December 2024). For the same reason, bugs 1 and 2 affect survival traits only
  from 1.4.0 on.

Versions before 1.0.0 were not checked.

**What this can look like:** a variant may have a conditional p-value (`p.value_c`) far more significant than its
unconditional p-value (`p.value`). This can also be a real secondary signal that was masked before conditioning, so
re-run the conditional analysis with 1.5.5 to check. Not seeing this pattern does not rule the bugs out, because some
affected p-values are only half the correct value.

Comparing `p.value_c` with `p.value.NA_c` (the conditional p-value without SPA, not affected by these bugs) can also
help. A `p.value_c` many orders of magnitude smaller than `p.value.NA_c` is suspicious (bug 1). For survival traits, a
`p.value_c` equal to `p.value.NA_c` when the conditional |Z| is above `--SPAcutoff` (default 2) suggests that SPA failed
(bug 3).

**Who should re-run:** anyone who ran step 2 with `--condition` for binary or survival traits with an affected version
and uses `p.value_c` or `SE_c`, or `Pvalue_Burden_c` or `seBeta_Burden_c` from Burden-only set-based tests
(`--r.corr=1`, including their `Cauchy` row). Re-run step 2 only; step 1 does not need to be re-run for these bugs.
Quantitative traits and unconditional results are not affected by these bugs. For binary variants tested with the exact
test, see also the caveat at the end of this section. If your results are from a version before 1.5.4, also read the
1.5.4 and 1.5.3 sections of `NEWS.md`: they describe separate bugs in conditional set-based tests (before 1.5.4), and in
step 2 and in step 1 with PLINK input (before 1.5.3).

Reported by a user.

**Impact and what to re-check.** Before this fix `p.value_c` could be grossly anti-conservative, not only off by a
factor of 2. In the regression test (simulated data), 1.5.4 reported `p.value_c` = 2.95e-62 for a variant whose
correct conditional SPA p-value is about 2.6e-4, which is enough to create a false genome-wide significant hit. Re-check
`p.value_c` (and `SE_c`), and `Pvalue_Burden_c` of Burden-only set-based tests (`--r.corr=1`), from conditional analyses
(`--condition`) of
- binary and survival traits, for variants whose unconditional |Z| is at or below `--SPAcutoff` (default 2) and whose
  conditional |Z| is above it (bug 1; for survival traits also bug 3);
- binary traits, for variants with MAC <= `--max_MAC_for_ER` (default 4), whose unconditional p-value comes from the
  exact test (bug 1);
- binary and survival traits, any variant whose conditional |Z| is above `--SPAcutoff` (bug 2: `p.value_c` half the
  correct value; bug 3: survival traits).

1. **Order-dependent, wrong conditional SPA p-values when a variant crosses the SPA cutoff only after
   conditioning.** The conditional SPA reused SPA inputs that the unconditional test sets up only when it applies
   SPA itself. They were left uninitialized when the unconditional |Z| was at or below the cutoff, or when the
   unconditional p-value came from the exact test (binary, MAC <= `--max_MAC_for_ER`). `p.value_c` and `SE_c` of
   these variants were then undefined: they could depend on the variants tested before them and differ between runs.
   The SPA inputs are now always set up before the conditional SPA.
2. **Conditional `p.value_c` was half the SPA p-value.** On the ordinary (non-log) scale, the conditional SPA
   p-value was written divided by 2, so `p.value_c` was too small by a factor of 2 whenever the conditional SPA
   was applied and converged. `SE_c` was not affected. Very small p-values written on the log scale were not halved.
3. **Survival traits: the conditional SPA used an uninitialized value.** The lower-tail point of the two-sided
   conditional SPA (`qinv_c`) was never set for survival traits. Whenever the conditional SPA was applied, it usually
   failed and `p.value_c` and `SE_c` silently fell back to the non-SPA values (`p.value_c` equal to `p.value.NA_c`),
   or were wrong. The fallback was strongly anti-conservative: on the bundled example data, `p.value_c` of rs79 was
   3.8e-24 against a conditional SPA p-value of 2.4e-12, and of rs38 4.6e-20 against 2.2e-15.

Affected outputs (binary and survival traits, `--condition`): `p.value_c` and `SE_c` in the single-variant output
and in the `.singleAssoc.txt` file of set-based tests, and, for Burden-only set-based tests (`--r.corr=1`), `Pvalue_Burden_c`
and `seBeta_Burden_c` in the set-based output. With `--r.corr=1`, `Pvalue_Burden_c` was half the correct value when
the conditional |Z| was above the SPA cutoff (bug 2), and could also be affected by bugs 1 and 3; the `Cauchy` row
changes too, because it combines the per-mask p-values. On the bundled example data, `Pvalue_Burden_c` of GENE1, mask
lof, MAF 0.01 was 4.86e-4 before the fix and 9.72e-4 after it, and the `Cauchy` row of GENE2 changed from 0.0482 to
0.0800. The SKAT, Burden and SKAT-O conditional p-values of the set-based test (default SKAT-O output:
`Pvalue_cond`, `Pvalue_Burden_cond`, `Pvalue_SKAT_cond`) are computed from the conditional score and
`Phi_cond` without these code paths and are not affected.

Caveat (pre-existing, not changed here; to be followed up separately): binary variants with MAC <= `--max_MAC_for_ER`
(and unconditional |Z| above `--SPAcutoff`) get their unconditional `p.value` from the exact test. Their `p.value_c`
never comes from an exact test: it uses the normal approximation when the conditional |Z| is at or below
`--SPAcutoff`, and SPA otherwise. This has been so since the exact test was added. `p.value_c` of these variants can
therefore be strongly anti-conservative compared with the exact test. In the regression test, a variant with 3 copies
of the minor allele had an exact `p.value` of 1.17e-3, but `p.value_c` (SPA) 1.22e-4 and `p.value.NA_c` 7.6e-6, at
almost the same |Z| (4.45 unconditional, 4.48 conditional). Interpret `p.value_c` of these variants with caution. An
exact conditional test may be added in a later release.

## Documentation: default `tauInit` for binary traits (#229)

The help for `fitNULLGLMM()` said that the default `tauInit=0,0` starts binary traits at tau = `1,0.5`.
The code starts at `1,0`, as for quantitative traits, and this has not changed. The `fitNULLGLMM()` help
and the `--tauInit` help in `step1_fitNULLGLMM.R` now say so. The `fitNULLGLMM()` help and the `--tol`
help also explain that a `tau[2]` estimate below `tol` is set to 0, which ends the iterations.
Two log messages are now spelled correctly: the step 1 line `inital tau is` (binary and survival traits)
is now `initial tau is`, and the `getNeff()`/`extractNglmm.R` message `sparse sigma will be used to
estimate the inital tau` (printed with `--useSparseSigmaforInitTau=TRUE`) now says `initial tau`.
Update any scripts that search for the old text. Results are unchanged.

# SAIGE 1.5.4 (2026-12-10)

Two changes to step 2 and one bug fix. Release 1.5.3 (below) is unchanged.

| # | Change | Where | Affected versions |
|---|--------|-------|-------------------|
| 1 | `--is_noadjCov` is `TRUE` again on the command line, and `is_fastTest` is switched on automatically without a sparse GRM | step 2, single-variant tests without `--sparseGRMFile` | behaviour change relative to 1.5.3 |
| 2 | Wrong conditional covariance matrix, conditional p-values too small | step 2 `--condition` with `--groupFile`, binary and survival traits | present since v1.0.0 (source inspection; verified on the current code); reported by a user |

## Changed default and behaviour: `--is_noadjCov=TRUE` again, and `is_fastTest` is switched on automatically without a sparse GRM

In 1.5.3 the command-line default became `--is_noadjCov=FALSE` and `--is_fastTest=TRUE` without a sparse GRM needed
`--is_noadjCov=TRUE`. This release sets the command-line default back to `--is_noadjCov=TRUE` (the R function
`SPAGMMATtest()` still defaults to `FALSE`).

With no `--sparseGRMFile` and `--is_noadjCov=TRUE`, step 2 now sets `is_fastTest=TRUE` (when a variance ratio file is
given and `pval_cutoff_for_fastTest` > 0). The no-adjustment score test is used as a screen, and variants with
p < `pval_cutoff_for_fastTest` (0.05) are re-tested with the full covariate-adjusted test, so significant results no
longer come from the no-adjustment shortcut. For binary traits, variants with MAC <= `--max_MAC_for_ER` keep their
exact-test p-values. Step 2 prints a message when this happens. Runs with `--sparseGRMFile` or with `--is_noadjCov=FALSE`
are not changed by this. See the README for how `--sparseGRMFile`, `--is_fastTest` and `--is_noadjCov` combine.

> **Correction (2026-12-22):** this section first said that set-based tests are not changed. Their statistics are not, but
> without `--sparseGRMFile` some rows can be missing from the output of 1.5.4 and 1.5.5. See #213 at the top of this file.

In simulated data (1,000 and 20,000 samples) the new default agrees with the full covariate-adjusted test to within 0.0005
(20,000 samples) or 0.02 (1,000 samples) in -log10 p, with no change in calls at p < 0.05 or p < 5e-8 apart from one variant per trait at the 0.05
boundary at 1,000 samples, and it was not measurably slower than the no-adjustment test alone.

## Bug fix: wrong conditional covariance matrix in conditional set-based tests (binary and survival traits)

**Affected:** step 2 set-based (region/gene) tests run with `--condition`, for **binary and survival
traits**. Quantitative traits, unconditional tests and single-variant conditional tests use a different
code path and are not affected. The code has been there since v1.0.0 (source inspection); we verified the
effect on the current code.

For binary and survival traits the conditional covariance matrix of the region score statistics was
computed as `Phi_cond = Phi - diag(VarMatAdjCond)`. `Phi` is an m x m matrix and `diag()` returns a vector
of length m, which R recycles down the columns, so the diagonal entry of row i was subtracted from the whole
of row i. The result is not symmetric and is not the conditional covariance. The diagonal is correct, so
`BETA_Burden_cond` is unaffected, but the off-diagonal entries are wrong, and so are `Pvalue_cond`,
`Pvalue_Burden_cond` and `Pvalue_SKAT_cond`. `SE_Burden_cond` is computed from `BETA_Burden_cond` and the Burden
p-value (`|BETA / qnorm(p / 2)|`), so it is wrong whenever that p-value is. In some regions the matrix is bad enough
that the SKAT code returns `NaN`; in others the p-values are only wrong. For the Burden test the error is in one
direction: the conditional variance is underestimated, so conditional p-values were too small, `SE_Burden_cond` was too
small, and a signal could wrongly look independent of the conditioning variants. In our simulated example (binary
trait, 14 sets) the conditional Burden p-value changed by up to 15% (relative) after the fix. In a region that contains
its own conditioning variants the old matrix gave `Pvalue_Burden_cond` and `SE_Burden_cond` of exactly 0.

Fix: `Phi_cond = Phi - VarMatAdjCond` (the full matrix), now in one helper, `get_Phi_cond()`. This matches
the quantitative-trait code path, which already subtracted the full matrix.

**Who should re-run:** conditional set-based tests for binary and survival traits from earlier versions.
Unconditional results (`Pvalue`, `Pvalue_Burden`, `Pvalue_SKAT`) are unchanged.

Reported by a user whose conditional group tests returned `NaN` p-values.

# SAIGE 1.5.3 (2026-11-17)

This release fixes three bugs that can give wrong step 1 / step 2 results. Please read the
"who is affected" notes below.

| # | Bug | Where | Affected versions | Reported |
|---|-----|-------|-------------------|----------|
| 1 | Too-large p-values and shrunken BETA/SE at variants where ALT is the major allele | step 2, `--is_noadjCov=TRUE` (no sparse GRM, or `--is_fastTest=TRUE`) | 1.4.5 - 1.5.2 | #197, #206 |
| 2 | Only half of the sparse GRM used | step 2 with `--sparseGRMFile` (single-variant and set-based tests) | verified on 1.5.2; the same code is in v1.3.3 and the loader in v1.0.0, so earlier versions are very likely affected (not tested) | this release |
| 3 | Uninitialised variable in the step 1 PLINK genotype packing | step 1 (full GRM and variance ratio markers), PLINK input | present since v1.0.0 (source inspection) | #208 |

## Changed default: `--is_noadjCov` is now `FALSE` on the command line

`extdata/step2_SPAtests.R` now defaults to `--is_noadjCov=FALSE`, matching the R function
`SPAGMMATtest()` (which already defaulted to `FALSE`). With `FALSE`, covariates are regressed out of
each genotype (slower, no shortcut). `--is_noadjCov=TRUE` is the faster path and is correct again in
this release (see below). Consequence: `--is_fastTest=TRUE` without `--sparseGRMFile` now also needs
`--is_noadjCov=TRUE`; otherwise step 2 prints a message and turns `is_fastTest` off (the message is now only printed when
`--is_fastTest=TRUE` was requested). Results can
differ slightly from `--is_noadjCov=TRUE` (up to ~0.02 in -log10 p in our tests).

## Bug fix 1: wrong p-values, BETA and SE with `--is_noadjCov=TRUE` when ALT is the major allele

**Affected versions:** 1.4.5 through 1.5.2, step 2, with `--is_noadjCov=TRUE` (the command-line default in these versions)
**when the single-variant test does not use a sparse GRM** (no `--sparseGRMFile` given in step 2)
**or when `--is_fastTest=TRUE`**. Step 2 runs that supply `--sparseGRMFile` with
`--is_fastTest=FALSE` (the default) do not use *this* code path (but see bug 2 below). The bug is independent of
the genotype format (VCF/BCF, BGEN, PLINK, PGEN all share the code).
SAIGE <= 1.3.x is not affected (checked v1.3.3: the code path does not exist).

`imputeGenoAndFlip()` flips genotypes to minor-allele coding but returns the ALT allele
frequency. `scoreTestFast_noadjCov()` centred the flipped genotypes on that frequency, so the
variance of the score statistic was overestimated at every variant where ALT is the major
allele, by a factor of about 1 + (2 - 4p)^2 / (2p(1 - p)) for minor allele frequency p (about 1.1 at
MAF 0.45, 2.5 at 0.3, 15 at 0.1 and 195 at 0.01). P-values at those variants are too large, and BETA
and SE are too small (BETA by the same factor); Tstat is essentially unaffected. The effect is strongest at
lower-frequency ALT-major variants. Genome-wide lambda can therefore look normal or only mildly low
(for example when most variants are rare, or the trait is polygenic and lambda is truly above 1), so a
lambda close to 1 does not rule the problem out. All trait types are affected (binary, quantitative
and survival were verified). For binary and survival traits SPA only re-tests variants whose
(inflated) |z| exceeds `--SPAcutoff`, so many affected variants were never corrected; quantitative
traits have no SPA step. SPA p-values at ALT-major variants that take the `SPA_fast` path (variants with a large fraction of zero genotypes) were also computed from the inflated variance and are not reliable in 1.5.2; at the other variants the SPA p-values were already correct, but BETA and SE are still too small.

Fix: `scoreTestFast_noadjCov()` now centres on the mean of the genotype vector actually tested.
Added `tests/test_allele_swap.R`, a regression test that requires identical results when REF
and ALT are swapped.

**What to do if you used 1.4.5-1.5.2 in an affected configuration:** check the step 2 log (`isSparseGRM`, `is_noadjCov`, `is_fastTest`) and, if affected, re-run step 2 with 1.5.3. Step 1 does not need to be
re-run. Workaround on older versions: `--is_noadjCov=FALSE`.

Reported in #197 and #206; thanks to Karen Oliver and Melanie Bahlo (Walter and Eliza Hall
Institute / University of Melbourne) for the detailed analysis.

## Bug fix 2: step 2 with `--sparseGRMFile` used only half of the sparse GRM

Sparse GRMs written by `createSparseGRM` are symmetric MatrixMarket files, which store only one
triangle. `setSparseSigma_new()` passed just those stored entries to the C++ code, which builds
Sigma from them as-is and solves against it. The matrix used was therefore not symmetric: about half
of the off-diagonal (relatedness) covariance was missing, which changes the variance of the score
statistic (and so p-values and SEs) in single-variant and set-based tests that use the sparse GRM.

Fix: expand to general storage (both triangles) after reading the file. New regression test
`tests/test_sparse_grm_symmetric.R` compares the step 2 variance with an exact dense computation.
On the bundled example data (quantitative trait, sparse GRM) the median relative error of the
variance was 36% (max about 400%, including a negative variance) before the fix and 0.1% (max 1%)
after. On the bundled binary example the effect was small (about 1% in the variance), so the
impact depends on the trait and on how related the cohort is.

**Who should re-run:** anyone who ran step 2 with `--sparseGRMFile` (including all set-based /
SAIGE-GENE+ runs that use a sparse GRM). Step 1 does not need to be re-run for this bug: with
`--useSparseGRMtoFitNULL` or `--useSparseGRMforVarRatio`, step 1 converts the sparse GRM to general
storage before passing it to the fitting code, so both triangles are used.

## Bug fix 3: uninitialised variable in the step 1 PLINK genotype packing

In `src/SAIGE_fitGLMM_fast.cpp`, the byte that packs four 2-bit genotypes (`geno2`) was declared
without an initial value, while `setGenotype()` only ORs bits in. The first packed byte of every
marker (samples 1-4) therefore started from stale stack memory; a non-carrier (0b00) could look like
a carrier. This affects the markers kept for the GRM and those kept for variance ratio estimation,
so the effect is on the null model and the variance ratios. #208 reports about 5% on the rare-variant
variance ratio; in our simulations the effect was at most 0.4% (quantitative and binary traits, also
with the corrupted samples placed in one family). The size depends on the compiler, the stack contents
and the data.

Fix: initialise `geno2` to 0. Verified on a PLINK set with 40 copies of one MAC-12 marker: with the
fix the variance ratios are identical with and without a compiler flag that fills uninitialised
locals with junk; without the fix they differ from the fixed result and between builds.

**Who should re-run:** results from step 1 with PLINK input may change slightly; re-fitting the null
model with 1.5.3 is recommended for studies where the variance ratios matter (for example rare
variants, categorical variance ratios).
