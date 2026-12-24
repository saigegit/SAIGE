# SAIGE 1.5.6 (2026-12-23)

Several errors corrected in this release gave wrong or missing results **without a message**. Please check the list below.

**Most single-variant analyses are not affected.** The exceptions are some runs with PLINK, BGEN, VCF or BCF input, runs with `--nThreads`
above 1, and interrupted runs that were continued. Most corrections concern set-based tests (`--groupFile`), with and without
`--condition`. Step 1 does not need to be re-run, unless it did not write a variance ratio file that you now need (item 6).

## Which results should be run again

The numbers are those of the items below. Except for item 14, the errors were reproduced by test in 1.5.5; the other versions come
from the source code.

| # | Check your results if you used | Versions | What to do |
|---|---|---|---|
| 1 | Set-based tests with **VCF, BCF or SAV** input, if the group file lists **variants that are not in the genotype file**, or several alleles at one position, or if a listed variant is **twice in the genotype file**; without or with `--condition` | 1.0.0 - 1.5.5 | Check the step 2 log (see the item); re-run step 2 |
| 2 | SKAT-O (`--r.corr=0`, the default) with `--condition`, **binary** trait, also with the default weights | 1.0.0 - 1.5.5 | Re-run the conditional step 2 |
| 3 | SKAT-O with `--condition`, ultra-rare variants, and weights in the group file or `--is_no_weight_in_groupTest=TRUE`; binary or quantitative trait | 1.0.0 - 1.5.5 | Re-run the conditional step 2 |
| 4 | Set-based tests with **weights in the group file**: small weights (0.2 or less) or very large weights, for masks with ultra-rare variants; small weights with a sparse GRM; or sets in which **all weights are 0**. Without or with `--condition` | 1.0.0 - 1.5.5 | Re-run step 2 (see the item for the exact conditions) |
| 5 | Burden-only tests (`--r.corr=1`), or the `.singleAssoc.txt` file of set-based tests, without `--condition` | 1.5.4 and 1.5.5 with the default options and no sparse GRM; from 1.4.8 (builds from June 22, 2025 on) with `--is_fastTest=TRUE` | Look for missing regions; re-run step 2 |
| 6 | Set-based tests with `--sparseGRMFile` but without `--varianceRatioFile` | 1.4.8 (builds from June 22, 2025 on) - 1.5.5 | Re-run step 2 with the variance ratio file |
| 7 | Step 2 with `--nThreads` of 2 or more | 1.4.2 - 1.5.5 | Re-run step 2 |
| 8 | Single-variant step 2 that was interrupted and continued with `--is_overwrite_output=FALSE` | 1.5.5; earlier versions not tested | Re-run from the beginning |
| 9 | SKAT-O with `--weights.beta` other than `1,25`, and no weights in the group file | 1.0.0 - 1.5.5 | Re-run step 2 |
| 10 | SKAT-O, or the marker list file, with VCF, BCF or SAV input, if the last set of the group file is not in the genotype file | 1.0.0 - 1.5.5 | Look for missing sets; re-run step 2 |
| 11 | VCF or BCF input with an ID list (`--idstoIncludeFile`) that has only one position on a chromosome, or with sets that only list several alleles at one position; in rare cases a variant at position 16,384 or a multiple of it | 1.5.5; earlier versions not tested | Look for missing variants or sets; run them again |
| 12 | PLINK input: only the first variant of the .bed file, and sets that contain it; also in RareEffect and `step3_LDmat.R` | 1.0.0 - 1.5.5 (see the item) | Re-run for this variant or these sets, if you use them |
| 13 | BGEN input with `--idstoIncludeFile` and `--chrom` (or `--LOCO=TRUE`) | 1.4.2 - 1.5.5 | Remove repeated rows and rows of other chromosomes; no re-run |
| 14 | Set-based tests of **survival** traits | all | Do not use these results; do not re-run them |

In the items, "not affected" always means "not affected by this error".

## Bug fixes

### 1. Set-based tests with VCF, BCF or SAV input: wrong annotations and weights if a listed variant is not in the file

If a set in the group file listed a variant that is not in the genotype file, every later variant of the set (by position) was tested
with the annotation and the weight of an earlier variant. Variants were therefore tested in the wrong masks. `--r.corr=0` and `1` are
affected, with and without weights in the group file. An entry with the right position but other alleles, for example with REF and ALT
exchanged, counts as not in the file.

The same could happen

- if a set lists several alleles at one position in another order than in the genotype file, and
- if a listed variant is twice in the genotype file (it was then tested twice, and the last variant of the set was not tested), or if two
  listed alleles are on one line of it. This concerns all later variants of the set.

*Example:* a set with two `lof` and two `missense` variants had the SKAT-O p-values 0.74 (`lof`) and 0.14 (`missense`). With one more `lof`
variant in the group file that is not in the VCF, 1.5.5 gave 0.54 and 0.73, because one `missense` variant was tested as `lof`.

- *Affected output:* all set-based results of these sets (p-values, BETA, SE, MAC, numbers of variants), the marker list
  (`--is_output_markerList_in_groupTest=TRUE`), and the rows of the collapsed marker in `.singleAssoc.txt` (`CHR` is `UR`).
- *Not affected:* BGEN, PLINK and PGEN input (PGEN according to the source code); single-variant tests; sets in which all listed variants
  are in the genotype file, once and in the same order. The values in the rows of single variants in `.singleAssoc.txt` are correct, but
  if a variant is twice in the genotype file, its row is repeated and the row of the last variant of the set is missing. If no variant of
  the set is twice in the genotype file, the set is also correct if the absent variants come after all others, or if all its variants have
  the same annotation and the same weight; only its marker list can then be wrong. Variants whose annotation is not in
  `--annotation_in_groupTest` do not matter.
- *How to check a finished run:* search the step 2 log for `marker failed`, for example `grep "marker failed" step2.log`. If a set lists
  variants that are not in the file, the log has a line such as `ERROR: Reading 12th marker failed.` (without `ERROR:` in 1.0.0 - 1.0.4)
  after the line `Analyzing Region ...` of this set, although step 2 ends without an error. The line does not appear in two cases: several
  alleles at one position in another order, and variants that are twice in the genotype file. Please check these in your files. The line
  can also be missing if a set has both an absent variant and one that is twice in the genotype file. It also appears for sets that are
  correct because the absent variants come last. If no variant of a set is in the file, the log has a warning instead, and the set has no
  results.
- *What to do:* run the set-based step 2 again for the affected group files. In earlier versions, first remove all variants that are not
  in the genotype file from the group file, list alleles at one position in the order of the genotype file, and remove repeated variants
  from the genotype file.
- *Now:* every variant is matched to its own entry in the group file by chromosome, position, REF and ALT. The log has one line for each
  set of which only some variants are in the file, for example `Set GENE1: 2 of 40 listed variants are not in the genotype file.` If a
  variant is twice in the genotype file, the first line of the file is used. If two listed alleles are on one line of the file, only one
  of them is tested, and the other is counted as not in the file. In earlier versions, the weight of an absent variant could also prevent
  the use of the exact test, even if this variant came last (binary traits; see "Remaining limits" in item 4). Results do not change if
  all listed variants are in the file as described above.
- *Limit, as before:* lines with several ALT alleles are not supported. Such a line is tested as one variant, with the first ALT allele in
  the output. Please split these lines first, for example with `bcftools norm -m -`.

### 2. Conditional SKAT-O tests of binary traits depended on the weights of the conditioning variants

**Not affected:** runs without `--condition`; quantitative traits; single-variant tests and Burden-only tests (`--r.corr=1`); runs
that gave the weight 1 to every conditioning variant (`--weights_for_condition=1`, or `1,1,...` for several). Unconditional results
are not affected.

- *What was wrong:* the weight of a conditioning variant should cancel. Its score was used without the weight and its variance with
  the weight, so the adjustment for the conditioning variant was multiplied by about the square root of the weight. With the default
  weights, beta(1,25) of the allele frequency, the adjustment was too small for common conditioning variants (about 0.07 times the
  correct one at MAF 0.30) and too large for rare ones (about 4 times at MAF 0.01).
- *Affected output:* `Pvalue_cond`, `Pvalue_Burden_cond`, `Pvalue_SKAT_cond`, `BETA_Burden_cond`, `SE_Burden_cond`, and the
  conditional Cauchy p-values.
- *Size of the error:* it can be very large. For simulated sets without an effect of their own, but in LD with a strong causal
  conditioning variant, 1.5.5 gave p < 0.05 for 95-100% of the sets. A signal that remained after conditioning may therefore come
  only from the conditioning variant. An independent signal can also be missed.
- *Workaround in earlier versions:* give the weight 1 to every conditioning variant. If the group file has weights, or with
  `--is_no_weight_in_groupTest=TRUE`, the error in item 3 remains, so use this version instead.

**Remaining limits**

- With several conditioning variants and an unbalanced trait, a small dependence on their relative weights remains (about 0.04 in
  -log10 p at most in our tests).
- For traits with few cases and a conditioning variant with a strong effect, conditional set-based p-values can still be too small.
  In simulations with 10% cases, one conditioning variant with an odds ratio of about 3, and sets in LD with it but without an effect
  of their own, 10-11% (SKAT-O), 12-13% (SKAT) and 4-7% (Burden) of the sets had p < 0.05. With 50% cases the rates were below 5%.
  The conditional test uses the null model fitted without the conditioning variant. For a finding that matters, confirm it by adding
  the conditioning variant as a covariate in step 1.
- Conditional results of masks without any ultra-rare variant can still be wrong; see "Known issues".

### 3. Conditional SKAT-O tests: ultra-rare variants were not adjusted correctly (#225)

Ultra-rare variants (MAC <= `--MACCutoff_to_CollapseUltraRare`, default 10) are collapsed into one marker. With weights from the
group file, or with `--is_no_weight_in_groupTest=TRUE`, the weight of this marker was never set in the conditional test. In our tests
it was read as 0, so the marker was not adjusted for the conditioning variants at all. The weight is now 1, because the weights are
already applied when the variants are collapsed.

- *Affected output:* the same columns as in item 2, for masks with ultra-rare variants, for binary and quantitative traits. The error
  can go in either direction. In one simulated example, `Pvalue_cond` was 0.089 instead of 0.20.
- *Not affected:* unconditional results, `--r.corr=1`, and runs with beta weights (no weights in the group file and no
  `--is_no_weight_in_groupTest=TRUE`).
- *Workaround in earlier versions:* none that gives the same test. For binary traits, this version corrects items 2 and 3 together.

### 4. Set-based tests with weights in the group file: small, very large or zero weights

Ultra-rare variants (MAC <= `--MACCutoff_to_CollapseUltraRare`, default 10) are collapsed into one marker, the largest value of
weight x genotype of each sample. This marker was then treated as if it were a dosage. With a sparse GRM, small weights caused a second
error. Binary and quantitative traits, and `--r.corr=0` and `1`, are affected, also with hard calls. Weights between 0 and 1, for
example prediction scores, are the most likely case.

| | Affected when | What happened |
|---|---|---|
| A. Small weights | the mask has ultra-rare variants, a carrier has weight x genotype of 0.2 or less (`--dosage_zerod_cutoff`), and the weighted MAC of the collapsed marker (the sum over all samples) is 10 or less (`--dosage_zerod_MAC_cutoff`) | These carriers were left out of the test |
| B. Small weights with a sparse GRM (`--sparseGRMFile`) | the sum of (weight x genotype)^2 over all samples is about 0.02 or less, for example one carrier with weight 0.14, or 15 carriers with weight 0.036. This concerns the collapsed marker, if its weighted MAC is 20.5 or less (always the case with such small weights, unless there are very many carriers), and with `--r.corr=1` the whole mask, if its MAC without weights is 20.5 or less, also without ultra-rare variants | The variance was calculated as 0. A little above the limit it was not accurate |
| C. Very large weights | the mask has ultra-rare variants, and the weighted MAC of the collapsed marker is larger than the number of samples | The marker was coded as 2 - weight x genotype |

A and C concern versions 1.0.0 - 1.5.5, B concerns 1.4.8 (builds from June 22, 2025 on) - 1.5.5.

- *A:* the p-values, BETA and SE of the mask were wrong. In our simulated examples the p-values were too large, so a signal can be
  missed (for example 0.048 instead of 0.0082), but this depends on which carriers are lost. If all carriers of the collapsed marker
  were lost, the result depended on the options. With `--r.corr=0`, binary traits: the p-values were `NA`, or, if the mask had no
  other variants, step 2 stopped with `missing value where TRUE/FALSE needed` and later sets were not tested. With `--r.corr=0`,
  quantitative traits, and with `--r.corr=1`: only the other variants were tested; without other variants, the p-values were 1, or the
  row of the mask was missing.
- *B:* with `--r.corr=1` the p-value was 1, or not accurate (in one example 1 instead of 0.62, for a mask with one variant with MAC 15 and
  weight 0.01). With `--r.corr=0`, this error mainly appears with `--dosage_zerod_cutoff=0`, because error A otherwise removes the same
  carriers first. The p-values were then 1 or `NA`, or, for masks with further variants, `NA` or too small.
- *C:* the p-values were wrong for masks that also contain variants with a higher MAC (in one example 0.91 instead of 0.0021). For masks
  with only ultra-rare variants, `BETA_Burden` had the wrong sign; the p-values were correct for quantitative traits with `--r.corr=0`, or
  if all weights of the mask are equal, but they could be wrong with different weights (`--r.corr=1`, and by the source code also binary
  traits with `--r.corr=0`). With a sparse GRM and `--r.corr=0`, the p-values can differ from this version in all these cases, because the
  wrong, often negative MAC changed whether the sparse GRM was used. With several variance ratios, they can differ slightly. In one
  example with `--r.corr=1` the p-value was 0.15 instead of 0.032. A negative `MAC` in the output is a clear sign of this error, but it is
  not always present.
- *Rows of the collapsed marker in `.singleAssoc.txt`* (`CHR` is `UR`): wrong with A and B; with C their p-values were correct, except
  that they can differ from this version with a sparse GRM, or slightly with several variance ratios. The rows of single variants are not
  affected.
- *Not affected:* group files without weights, `--is_no_weight_in_groupTest=TRUE`, and single-variant tests. Masks without ultra-rare
  variants are only affected by B with `--r.corr=1`.
- *Workaround in earlier versions:* multiply all weights by the same number, so that the smallest weight other than 0 is at least 1. This
  avoids A and B (tested in 1.5.5 with weights of 0.01 to 0.09, multiplied by 100). To avoid C, the weighted MAC of the collapsed marker
  must stay below the number of samples. If your weights differ too much for both, use this version. `--dosage_zerod_cutoff=0` alone is
  not enough with a sparse GRM. Multiplying all weights does not change the p-values, except as described under "Remaining limits". In
  particular, for SKAT-O with a sparse GRM, larger weights can raise the weighted MAC of the collapsed marker above 20.5. The sparse GRM
  is then not used for this marker, and the p-values can differ from those of this version with the original weights.
- *Now:* the cutoff and the change of allele are applied to each variant before it is weighted, but not to the collapsed marker. With a
  sparse GRM, the size of the weights no longer matters for the solver.

**Change in behaviour: masks with only weights of 0 are not tested.** If all tested variants of a mask have weight 0 in the group file,
the mask has no row in the output, and the log names it. A set without any tested mask has no Cauchy row. Variants
that are not ultra-rare are still in `.singleAssoc.txt`; there is no `UR` row for such a mask.

- If **all** weights of a set were 0, earlier versions ignored them without a message, used the default weights (`--weights.beta`), and
  gave p-values. Please do not use these p-values as results of your weights.
- If the weights of a mask, or of all its ultra-rare variants, were 0, but not all weights of the set, step 2 could stop with
  `--r.corr=0`.
- With `--r.corr=1`, a set with weights other than 1 and without any tested mask, for whatever reason, had a Cauchy row with p-value 0.5.
  This row is no longer written.
- Group files without weights and `--is_no_weight_in_groupTest=TRUE` are not changed.

**Remaining limits**

- *SKAT-O with a sparse GRM or several variance ratios:* the variance ratio of the collapsed marker, and whether the sparse GRM is used
  for it, are chosen from its weighted MAC. Multiplying all weights by a constant can then still change the p-values. In one simulated
  example with a sparse GRM (quantitative trait), the p-value was 8.0e-4 with all weights 0.1 and 2.6e-5 with all weights 1. For the
  whole mask, `--r.corr=1` uses the MAC without weights, so this does not apply; it does apply to the `UR` rows in `.singleAssoc.txt`.
- *Binary traits, collapsed marker or mask with MAC of 4 or less* (`--max_MAC_for_ER`): with weights, the exact test is only used if all
  weights of the set are 1. Otherwise the saddlepoint approximation is used, and the p-value can differ (in one example 0.00151 instead
  of 0.00169).
- *Binary traits, very large weights:* the p-values are not reliable with weights of about 10,000. Weights up to 270 gave the same results
  as small ones in our tests.
- *SKAT-O of binary traits:* the p-values are `NA` if a variant with MAC above 10 in the mask has weight 0, unless all weights of the mask
  are 0. Please leave such variants out of the group file instead.
- *SKAT-O of quantitative traits with `--condition`, masks with only one tested marker* (for example only ultra-rare variants):
  `BETA_Burden_cond` and `SE_Burden_cond` can be wrong (`Inf` with small weights), and with very large weights step 2 can stop because of
  memory. The conditional p-values are not affected (#226).
- *Output columns:* in the `UR` rows of `.singleAssoc.txt`, the allele counts and frequencies are calculated from weight x genotype, so a
  frequency can be above 1. `MAC`, `MAC_case` and `MAC_control` of a mask contain these weighted values as well.

### 5. Regions missing from the output of set-based tests (#213, #214)

There was no error or warning. The values in the rows that were written are not changed by this error; the problem is missing, or
sometimes repeated, rows.

| Version | Affected when |
|---|---|
| 1.5.4, 1.5.5 | no `--sparseGRMFile`, **with the default options** (also with `--is_fastTest=FALSE`, because step 2 switched it on) |
| 1.5.4, 1.5.5 | `--sparseGRMFile` with `--is_fastTest=TRUE` |
| 1.4.9 - 1.5.3, and source builds of 1.4.8 from June 22, 2025 on | only with `--is_fastTest=TRUE` |

- **Burden-only tests (`--r.corr=1`):** regions with a Cauchy p-value below 0.1, that is **the most significant ones**, are missing
  from the main output and from `.singleAssoc.txt`. Without a sparse GRM all of them are missing; with one, those whose last tested
  mask has a minor allele count (MAC) above the largest `--cateVarRatioMinMACVecExclude` value (20.5 by default).
- **SKAT-O (`--r.corr=0`):** the main output is complete. Rows of regions with a Cauchy p-value below 0.05 can be missing from
  `.singleAssoc.txt` if there is more than one mask. With a sparse GRM, rows can also appear there more than once.
- *Not affected:* single-variant tests; set-based tests with `--condition`, or without a variance ratio file (with a sparse GRM and
  no ratio file, see item 6); set-based tests with `--sparseGRMFile` and the default `--is_fastTest=FALSE`.
- *How to check a finished run:* it used the fast test if you gave `--is_fastTest=TRUE` or the step 2 log says
  `is_fastTest is set to TRUE`, unless the log also says `is_fastTest is not working`. For Burden-only tests, compare the regions in the
  group file with those in the output. A region without any tested variant can also be absent, which is not an error.
- *Workaround in earlier versions:* without a sparse GRM, use `--is_noadjCov=FALSE`; with a sparse GRM, do not use
  `--is_fastTest=TRUE`. The set-based statistics are the same.
- *Now:* `--is_fastTest` is only used for single-variant tests. For set-based tests it is switched off with a message; it gave no
  speed-up there.

### 6. Set-based tests with a sparse GRM now need `--varianceRatioFile`

Without the file, step 2 used a placeholder of -1 as the variance ratio for variants, collapsed ultra-rare variants and masks with MAC
above 20.5 (the last value of `--cateVarRatioMinMACVecExclude`). **Step 2 now stops with an error before any results are written**, also
if all masks have a low MAC. This did not affect you if you ran single-variant tests, set-based tests with `--varianceRatioFile`, or
set-based tests without a sparse GRM.

- *Burden-only tests (`--r.corr=1`):* for masks with MAC above 20.5, `Pvalue_Burden` was 1 and `BETA_Burden` had the wrong sign. The
  Cauchy p-value was therefore wrong too.
- *SKAT-O (`--r.corr=0`):* the p-values were `NA` for masks containing a variant, or a set of collapsed ultra-rare variants, with MAC
  above 20.5. The Cauchy p-value used only the remaining masks. In `.singleAssoc.txt`, rows with MAC above 20.5 had p-value 1, a
  negative variance and the wrong effect sign.
- *With `--condition`,* the conditional columns were wrong in the same way.
- *How to recognise an affected run:* its step 2 log contains `varianceRatioFile is not specified` and `isSparseGRM is  TRUE`.
- *What to do:* re-run step 2 with the variance ratio file from step 1 (`<outputPrefix>.varianceRatio.txt`). P-values of the other
  masks can change slightly, because a ratio of 1 was used for them.
- *If step 1 did not write this file* (no PLINK file, or `--skipVarianceRatioEstimation=TRUE`), or if step 2 says that it has no ratio
  for the sparse GRM: run the same step 1 command again (same `--outputPrefix`) with a PLINK file, `--sparseGRMFile`,
  `--sparseGRMSampleIDFile` and
  `--skipModelFitting=TRUE --skipVarianceRatioEstimation=FALSE --useSparseGRMforVarRatio=TRUE --isCateVarianceRatio=TRUE --IsOverwriteVarianceRatioFile=TRUE`.
  The null model is not fitted again. If step 1 stops because the PLINK file has too few variants in a MAC category, add more variants
  with a low MAC, or use `--isCateVarianceRatio=FALSE` to estimate one ratio from variants with MAC of 20 or more.

### 7. Missing rows in step 2 with `--nThreads` of 2 or more

Completed step 2 runs from the command line with the default `--nThreads=1` are not affected, and neither is `--nThreads` in step 1.

- **Single-variant tests with `--idstoIncludeFile`:** the last rows of each part of the ID list could be missing, although the run
  ended without an error. With a short list the output could be empty. For some combinations of list length and number of threads,
  further IDs were not tested. Errors in one of the parallel processes were not reported. For VCF and BCF input, a part with only one
  position on a chromosome could also lose the variants at that position.
- **Without `--idstoIncludeFile`:** nothing was tested and no output file was written.
- **With `--condition` and `--idstoIncludeFile`:** for PLINK input, only the part of the list that contains the conditioning variants
  was tested, and the rows of the other parts could be missing.
- **Set-based tests with `--idstoIncludeFile`:** the variants of a set could be divided between the parallel processes. The set is then
  in the output more than once, each time tested with only some of its variants. Please do not use these results.

Complete single-variant rows are not changed by this error, but a row can be cut off or joined to the next one, and this is not always
visible. The safest solution is to run the analysis again with this version or with `--nThreads=1`.

*How to check a finished single-variant run:* compare the variant IDs in the output with those in your list. Variants can also be
absent for normal reasons: they are not in the genotype file or not on the chromosome given by `--chrom`, or they do not pass the
filters (`--minMAF`, `--minMAC`, `--minInfo`, `--maxMissing`).

*Now:*
- With several threads, no rows are lost when the parts are joined. The rows follow the order of the ID list from part to part. A
  variant that is in the list with two different IDs is written once.
- If a parallel process fails, step 2 stops with its error message and does not write the output file.
- Without `--idstoIncludeFile`, for set-based tests and with `--condition`, step 2 uses one thread and says so in the log.
- `--nThreads` of 0 or less, or not a number, stops with a message.
- The files of the parts are named `<SAIGEOutputFile>.part_*` and can be deleted after the run. With `--is_overwrite_output=FALSE`,
  finished parts are used again only if the IDs, the options and the SAIGE version are the same. If an input file was replaced under
  the same name, please use `--is_overwrite_output=TRUE`.

For users who call `SPAGMMATtest()` from R: a second call in the same R session wrote an empty single-variant output file. This is
fixed too.

### 8. Interrupted single-variant runs, continued with `--is_overwrite_output=FALSE`

If step 2 was killed and then continued, rows could be missing or cut off, with any number of threads. For BGEN input, the continued run
also started again at the first variant instead of where it had stopped, so variants at the end were missing and earlier ones repeated.
Please start such analyses again from the beginning, and do not continue a run that was started with an earlier version.

In this version, a continued one-thread run with PLINK or BGEN input can test the last finished chunk again, so its rows can appear twice.
Please remove the repeated rows, or run the analysis from the beginning.

### 9. `--weights.beta` was ignored or only partly used in SKAT-O tests (#227)

One part of the calculation always used beta(1,25). For quantitative traits without `--condition`, the option had no effect; for binary
traits, and with `--condition`, the results mixed both weightings.

- *Affected output:* all set-based p-values, BETA and SE of SKAT-O runs with `--weights.beta` other than `1,25` and no weights in the
  group file.
- *Not affected:* the default weights, group files with weights, `--is_no_weight_in_groupTest=TRUE`, and `--r.corr=1`.
- *Workaround in earlier versions:* give the weights in the group file. Ultra-rare variants are then weighted before they are collapsed,
  so results can differ slightly. In earlier versions, item 4 then applies if weights are small or very large; with `--condition`,
  items 2 and 3 apply as well.

### 10. Set-based tests with VCF, BCF or SAV input could lose results

If the last set of the group file had no variant in the genotype file, the SKAT-O results (`--r.corr=0`, the default) of up to the last
99 sets were not written, without an error. With a group file of up to 100 sets, the output was empty. For VCF and BCF input this also
happened if the last set only listed several alleles at one position. The marker list (`--is_output_markerList_in_groupTest=TRUE`) could
be lost in the same way, also with `--r.corr=1`.

- *Not affected:* BGEN, PLINK and PGEN input, single-variant tests and the main output of `--r.corr=1`. The rows that were written are
  not changed by this error. In 1.5.5 it was tested with VCF input; BCF and SAV come from the source code.
- *How to check a finished run:* look at the step 2 log. If there is no line `write to output` after the last line
  `Analyzing Region ...`, results are missing. Without the log: variants of the last sets are in the `.singleAssoc.txt` file, but these
  sets are not in the main output.
- *What to do:* run step 2 again for the affected group files only. In earlier versions you can instead remove the last sets from the
  group file until it ends with a set that is in the genotype file.

Also fixed, for all input formats: the header line of the SKAT-O output was missing if no set of the first `--groups_per_chunk` sets had
a result.

### 11. VCF and BCF input could leave out variants

If an ID list (`--idstoIncludeFile`) had only one position on a chromosome, the variants at that position were not tested. Step 2 stopped
with "No markers are left in VCF" if nothing else was found; otherwise there was no message. Sets that only listed several alleles at one
position were left out as well. A listed variant at position 16,384 or a multiple of it could also be missed if it was the first one of
its chromosome in the list, or of its set.

SAV input was not affected in our test. The rows that were written are not changed by this error. To check a finished run, compare the
variants or sets in the output with your list or group file, and run the missing ones again with this version.

### 12. PLINK input: wrong genotype for the first variant of the .bed file (#210)

When another variant had been read before it, the first variant in the file was tested with the genotype of the variant that followed the
last one read. Its ID, position and alleles in the output were correct, so the row looked normal. With one .bed file per chromosome, this
concerns one variant per chromosome.

- *Single-variant tests* are affected with `--condition`, or if the first variant of the file is not the first one tested (for example two
  variants at the same position, which are tested in the order of their IDs). Without `--condition` this is unusual.
- *Set-based tests* are affected for sets that contain the variant, if the set is not the first one tested, with `--condition`, or if
  the set was calculated a second time by `--is_fastTest` (switched on automatically in 1.5.4 and 1.5.5 without a sparse GRM). In the
  first set, the variant can also be affected if another variant of the set has the same position.
- *If the variant is itself a conditioning variant* and is not listed first in `--condition`, all conditional results of that run are
  affected.
- *RareEffect* (from June 2024 on) and *LD matrices* (`step3_LDmat.R`, from 1.1.3 on) with PLINK input: the genes or sets that contain
  the variant, unless it was the first one read.
- *Workaround in earlier versions:* ignore the variant, or use PGEN or VCF input.

### 13. BGEN input with an ID list: repeated variants, and variants of other chromosomes (#216)

With `--idstoIncludeFile` and `--chrom` (or `--LOCO=TRUE`), the whole ID list was tested once per chunk (`--markers_per_chunk`, default
10,000), so lists longer than one chunk gave repeated rows. Variants listed by rsID or with swapped alleles were tested even if they
are on another chromosome; with `--LOCO=TRUE` they were tested with the model of the chromosome given by `--chrom`, so these results are
not valid.

- *What to do:* remove the repeated rows, and the rows whose `CHR` is not the requested chromosome. Take those variants from the run of
  their own chromosome. The other rows are not changed by this error.
- *Commands that worked before may now stop:* `--chrom` must match the chromosome name in the BGEN file exactly ("1", "01" and "chr1" are
  different). Single-variant tests now stop with an error if no variant, or no selected variant, is on that chromosome.

### 14. Set-based tests are not supported for survival traits

Step 2 now stops with a message if a set-based test (`--groupFile`) is requested for a survival (time-to-event) trait. Earlier versions
ran these tests without a warning, but the results are not reliable. **Please do not use set-based results for survival traits from any
earlier version**, including conditional ones. The advice in the NEWS of earlier versions to re-run conditional set-based tests for
survival traits no longer applies. Single-variant tests for survival traits are supported as before.

### 15. Step 2 stopped at very rare variants with 13 to 20 carriers, binary traits (#133, #139, #129)

This affected variants with MAC <= `--max_MAC_for_ER` (default 4) and 13 or more carriers (samples with non-zero dosage), mostly with
imputed dosages, in single-variant and set-based tests. The message was `vector::_M_range_check`. It was reproduced in 1.5.5; earlier
versions were not tested. Up to 20 carriers, step 2 now completes. With more than 20 carriers, which is not expected with the default
options, the exact test cannot be used: step 2 still stops, now with a message that names the variant or set and the options to change.

We found no case in which a wrong p-value was written, so runs that finished with one thread do not need to be repeated because of this
error. With `--nThreads` of 2 or more, it could go unnoticed and rows could be missing; see item 7.

## Known issues

- **ID lists (`--idstoIncludeFile`) with VCF, BCF or SAV input, variants on other chromosomes:** listed variants on other chromosomes than
  `--chrom` are tested as well, with `--LOCO=TRUE` using the model of the wrong chromosome. Please use one list per chromosome.
- **ID lists with VCF, BCF or SAV input that are not sorted by position:** variants can be left out without a message. Please sort the list
  as in the genotype file.
- **`--condition` with VCF, BCF or SAV input:** a conditioning variant that is not in the genotype file is ignored without an error, and
  so are variants that are not listed in the order of the file. `--weights_for_condition` can then be used for the wrong variant. Please
  check that all conditioning variants are in the file, and list them in its order.
- **LD matrices (`step3_LDmat.R`) with VCF, BCF or SAV input:** if a variant is twice in the genotype file, it is also twice in the
  matrix, and the last variant of the set is missing.
- **SKAT-O tests of binary traits, masks without ultra-rare variants** (`Number_ultra_rare` is 0 in the output): one step of the
  calculation uses a genotype sum that is not adjusted for the covariates. The p-values are usually too large, mainly for unbalanced
  traits, so a signal can be missed. In null simulations of the Burden test, the false-positive rate was not increased at 0.05, 0.01 or
  0.001. Conditional p-values of these masks can also be wrong, in either direction. A correction is planned for version 1.5.7. Not
  affected by this issue: quantitative traits, Burden-only runs (`--r.corr=1`), single-variant tests, and masks with at least one
  ultra-rare variant (MAC <= 10 by default), which is the case for most masks in large sequencing studies.
- **SKAT-O tests of binary traits, sets with only one variant or one collapsed marker that is tested with the exact test** (MAC <=
  `--max_MAC_for_ER`): the set p-value can be larger than the exact p-value of this marker in `.singleAssoc.txt`, also if
  `Number_ultra_rare` is above 0. In one simulated set it was 0.0029 instead of 0.0010. In the sets we compared (10 to 12 carriers),
  version 1.5.5 gives the same values.

New regression tests for these corrections are listed in `tests/README.md`.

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
