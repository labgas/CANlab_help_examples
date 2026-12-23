# Validation, benchmarks and reference runs

What the defaults in [`README.md`](README.md) rest on: engine comparisons, defects found,
null calibrations and reference runs, per analysis, under the same headings as the
README's [multivariate chapter](README.md#multivariate-models-shared-principles). For
what not to break when editing, see [`CLAUDE.md`](CLAUDE.md).

Every number here is a **dated measurement** on one dataset, mostly proj_eBPT_Yoni
model_1 (n = 195: 145 CLBP, 50 HC; GM mask, 62,664 voxels at 2.68 × 2.68 × 2.7 mm).
Re-derive a number before relying on it for a different design.

## Contents

- [MVPA on a covariate](#mvpa-on-a-covariate)
- [Within-person SVM](#within-person-svm)
- [Between-person SVM](#between-person-svm)
- [Single-trial regression](#single-trial-regression)
- [Multivariate mediation](#multivariate-mediation)
- [Bootstrap and stability selection](#bootstrap-and-stability-selection)
- [TFCE](#tfce)
- [Signature responses (`d` and `h`)](#signature-responses-d-and-h)
- [Figures](#figures)

## MVPA on a covariate

**The inner-CV design dominates the result.** `'legacy'` and `'predictive_model'` tune by a
round-robin over row index (`fit_lassopcr`: `cv_assignment = mod(0:n-1,5)'+1`), blind to
grouping and strata; `'tuned_nested'` rebuilds the inner folds from each training set
under the outer folds' constraints. On one real dataset with identical data, folds and
mask: **r = +0.0158 for both round-robin engines vs +0.1812 for `tuned_nested`**, which
became the default on 2026-10-05.

**Algorithms** (`mvpa_reg_cov_benchmark_algorithms`; untuned, so lower bounds):

| algorithm | r |
|---|---|
| lassopcr, `estimateparam` | 0.079 |
| linear_svr | 0.046 |
| ridge (registry) | 0.046 |
| pcr | 0.020 |

linear_svr and the registry's `ridge` are identical because the registry's `ridge` and
`lasso` set only the penalty: `fitrlinear`'s default learner is the SVR loss, so they
are L2- and L1-penalised SVR, not ridge or lasso regression. Pass `{'Learner',
'leastsquares'}` for the latter.

**Non-linear regressors give no weight map.** On 40 × 200 synthetic data `tree_regressor`,
`rf_regressor` and `nnet_regressor` return a `[0 0]` weight vector; `gp` returns `[1 1]`
(`RegressionGP`'s `Beta` is the explicit-basis coefficient), a wrong map rather than a
missing one. Hence refused.

**The `cv_pcr` + `lasso_num` trap.** `fit_pcr` and `fit_lassopcr` read options by name and
ignore the rest, so `cv_pcr` with the default `lasso_num` grid fitted the identical model
at all twelve grid points (weights identical to 0.000e+00) and reported `lasso_num = 1`
as chosen. Now refused before fitting. Only the first grid field is tuned.

**Seeding.** Before CanlabCore `b531ca83` (2026-12-01), `@predictive_model`'s `fit()`
re-seeded the global stream with `random_state` and the resamplers drew from it, so with
a seed every resample after the first was identical: collapsed bootstrap SEs, one-valued
permutation nulls, 0/1 stability frequencies. None of our reported runs was seeded; the
`predictive_model` engine with a seed on an older CanlabCore is invalid.

**Reference.** proj_discoverie model_2k, tuned `immune_PC1` pattern (`s6c1t` → `s7c`):
r = +0.181, p = .0445.

## Within-person SVM

**Why the pre-v9 engines disagreed** (`svm_contrasts_benchmark.m`,
`svm_contrasts_benchmark_C.m`; results in the two `svm_contrasts_benchmark*_results.csv`;
eBPT model_1, three stimulation-level contrasts, 3 fold seeds, identical folds):

| finding | numbers |
|---|---|
| all non-degenerate SVMs agree (fitclinear, fitcsvm C = 1, legacy `predict` C = 1) | forced choice about 91.5 / 72 / 81.5% |
| legacy `'EstimateParams'` picks C = eps, the class-mean-difference classifier | 9-10 points worse |
| the former `'pmobj'` engine's `cv_splitter.repeated_kfold` ignores subjects | pair leakage; engine dropped |
| nested vs fixed C, whole-brain mask (images separable) | no difference |
| nested vs fixed C, 500-2000 voxel ROIs | nested +2 points on average, up to +6, at ~11× the cost |
| raw vs `zscoreimages` | no consistent difference |
| subject centering | forced choice unchanged; single-interval accuracy/AUC become transductive; not offered |

Hence `tune_C_svm = 'auto'`: tune where the training images are not separable, where it
helps, and skip it where it cannot.

**Engine core** (v9.4, `svm_linear_path_gram`, shared with the between-person engine). Every
fit is computed in the span of its training images from one Gram matrix, which is exact
for the L2 SVM; 15-44× faster than fitting the voxel space, scores and weights equal to
direct fits within solver tolerance (`val_gram`). fitclinear's default tolerances stopped
at ~8× the minimum objective (weights r = .998 with the optimum), so all fits, the
all-image model included, run to `BetaTolerance` 0, `DeltaGradientTolerance` 1e-8,
`IterationLimit` 1e6, with a fixed seed: two runs give identical scores and nulls.

**C for the all-image model.** `mode()` of the per-fold choices returned the lowest C
whenever the folds disagreed (eBPT between-person: log10 C/c0 = [1.5 2 3 2.5 −3] → −3, a
far more regularised map than any fold used). Now the median.

**Reference run** (2026-12-22, v9.4; raw, `'auto'`, 10 repeats, 5000 permutations):

| contrast | forced choice | 95% CI | AUC | p | C tuned in |
|---|---|---|---|---|---|
| infl 4 > 2 | 92.3% | 87.6-95.6 | 0.866 | 0.0002 | 16 / 50 folds |
| infl 4 > 3 | 70.8% | 63.8-77.0 | 0.680 | 0.0002 | 48 / 50 |
| infl 3 > 2 | 84.6% | 78.8-89.4 | 0.753 | 0.0002 | 34 / 50 |

Permutations ~31 min per contrast; `c2`'s 5000 bootstrap resamples ~11 min per contrast,
1.4-3.3% of voxels at the p floor (no collapse). v9.0 (2026-12-18; nested C, one split,
1000 permutations) gave 91.8 / 74.4 / 81.5%.

**Searchlight.** Ridge, not the SVM, because permutation inference refits every sphere
per permutation and only a closed form makes that affordable: 62,664 spheres × 5000
permutations with TFCE in ~2.3 min per contrast on a parallel pool. Checks (2026-12-19):

| check | result |
|---|---|
| ridge vs per-sphere linear SVM (C = 1, leave one subject out), 500 spheres × 3 contrasts | r = .73-.82, as close as the SVM's 5-fold and leave-one-out estimates agree with each other (.76-.88); ridge 0.6-1.5 points higher |
| held-out formula vs brute-force refits | max difference 1e-15 |
| alpha 0.1 / 1 / 10 | within a point; 1 kept |
| familywise error, 100 sign-flipped null datasets (200 permutations each) | accuracy max-statistic 4%, t max-statistic 4%, TFCE 7% (nominal 5%, SE 2.2%) |
| model_1, radius 3 (median 91 voxels), 5000 permutations: voxels at TFCE / voxel-level FWE .05 | infl 4 > 2: 51,186 / 9,428; 4 > 3: 18,591 / 970; 3 > 2: 24,357 / 977 (max forced choice 96, 82, 83%) |
| same, TFCE FDR q < .05 (secondary) | 57,300 / 32,268 / 38,878 |

**K-fold searchlight option** (`searchlight_cv_svm = 'kfold'`, v9.5; 2026-12-22,
proj_eBPT_Yoni model_1, 195 subjects, GM mask 62,664 voxels, radius 3, alpha 1). Leave
one subject out stays the default: the maps barely differ, both are calibrated, and it is
about 4× faster with no fold-split randomness.

| check | result |
|---|---|
| k-fold closed form vs brute-force ridge refits, 300 spheres | max difference 5.8e-14; one subject per fold reproduces the leave-one-out formula (7e-16) |
| contrasts 4–6 at 5000 permutations, k-fold (whole-brain folds, repeat 1) vs leave one subject out: correlation of accuracy / t maps | .95 / .98, .89 / .95, .88 / .95 |
| same, median and maximum forced-choice accuracy | within 0.5 points (e.g. infl 4 > 2: 62.1 / 96.4 both) |
| same, voxels at TFCE FWE .05: LOSO / k-fold / both | 51,186 / 50,104 / 48,910; 18,591 / 17,121 / 15,399; 24,357 / 23,456 / 20,772 |
| same, voxel-level (accuracy max-statistic) FWE .05: LOSO / k-fold | 9,428 / 7,878; 970 / 716; 977 / 850 |
| run time per contrast, 5000 permutations, 18 workers | LOSO 2.3–2.5 min, k-fold 9.2–10.9 min |
| familywise error, 100 null datasets (random subjects' labels swapped), 500 permutations each: TFCE / accuracy max / t max | k-fold 8% / 2% / 5%; LOSO 7% / 3% / 3% (nominal 5%, SE 2.2%) |

Script and outputs: `~/claude_work/sl_kfold/val_sl_kfold.{m,log,mat}`, `val_sl_kfold_ebpt.csv`
(server).

## Between-person SVM

**Benchmark against LaBGAScore's TDT script** (`LaBGAScore_decoding_SVM_between_subjects`,
libsvm on a precomputed kernel), HC vs CLBP, infl 4 > infl 2, 5000 permutations,
2026-12-21:

| run | AUC | permutation p | time |
|---|---|---|---|
| TDT, C = 1 | 0.586 | 0.103 | 4 min |
| TDT, nested C | 0.585 | 0.262 | 4.5 min |
| engine v9.0, C = 1, TDT's folds | 0.590 | 0.065 | 10.6 min |
| engine v9.0, nested C, TDT's folds | 0.578 | 0.097 | 186 min |
| engine v9.0, nested C, its own folds | 0.635 | 0.009 | 200 min |
| engine v9.0, voxels z-scored, C = 1 | 0.600 | 0.033 | 12.5 min |
| searchlight, 5000 permutations | TDT (SVM per sphere): ~18 days projected; engine (ridge): 9.5 min | | |

The fold split moved the AUC more (0.58-0.64) than the pipeline or C did, hence 10
repeated splits by default; the Gram core then made the engine as fast as TDT's kernel.
TDT's remaining weaknesses: its scaling and nuisance residualisation see the test
subjects, it has no class weights, one split and no weight-map inference.

**Reference run** (2026-12-22, v9.2; raw, `'auto'`, 10 repeats, 5000 permutations; 22 min):
AUC 0.651 (DeLong 0.560-0.742), permutation p = 0.0028, balanced accuracy 61.1%
(sensitivity 84.1, specificity 38.0: the threshold is not calibrated); AUC over the 10
repeats 0.601-0.688; training subjects separable, C tuned in 2 of 50 folds. Searchlight:
TFCE FWE 350 voxels (6 clusters, max AUC 0.76), voxel-level FWE 7, TFCE FDR 6,795.
`c2b` bootstrap (7 min): 0.6% of voxels at the p floor, none at FDR q < .05.

**Nuisance tools** (in-fold residualisation, strata, site folds, nuisance benchmark,
`'zscorevoxels'`) were checked to leave results without nuisance variables unchanged;
in-fold residualisation follows LaBGAScore's `residualizeFold` rules.

## Single-trial regression

**Defect in `prep_3f` v3.4: trials could be paired with another trial's rating**
(audit 2026-12-22). Con images were sorted by file name (trial_10 before trial_2) while
the outcome rows kept their own order; the sanity checks ran `for row = height(...)`, a
loop over the last row only, so a misalignment passed silently. Also: `source_notes`
stored `fprintf`'s byte count instead of the text, an `idx_subj_st` typo crashed one
path, and the vif percentages were never printed. v4.0 identifies each trial by its
design column (con weight exactly 1 on it), its vif by the regressor name, and its
outcome by run + condition + onset (± `onset_tolerance_dat_st`), each match required
exactly once for every trial, else it lists all problems and stops without saving.
Objects built with v3.x must be rebuilt.

**`prep_3f` v4.0 reference run** (eBPT model_2_singletrial, 2026-12-22): 2925 trials of
195 subjects matched one-to-one (15 per subject: 5 each of infl_2–4), one subject without
task data skipped with a warning; 67 trials (2.3%) dropped for vif ≥ 4; 2858 trials ×
100,059 voxels (62,850 in the GM mask), no missing `group` or baseline values. 6.5 min.

**`c2f` v7.0 reference runs** (same object, lassopcr, 10 outer / 4 inner folds over
subjects, GM mask, 5000 permutations per scheme; r with permutation p):

| run | trials | outcome | overall | within subject | between subject |
|---|---|---|---|---|---|
| s5 | all 195 subjects | `vas_rating` | .084 (.004) | .065 (.001) | .172 (.009) |
| s5a | all | `vas_rating`, condition partialled out | .059 (.04) | .010 (.32) | .147 (.03) |
| s5b | all | `vas_rating_minus_baseline` | .059 (.008) | .108 (.0002) | .062 (.17) |
| s5c | 145 CLBP (`group_subset`) | `vas_rating` | .080 (.010) | .116 (.0002) | .052 (.22) |
| s5d | 145 CLBP | `vas_rating`, condition partialled out | .045 (.11) | .016 (.27) | .076 (.20) |
| s5e | 145 CLBP | `vas_rating_minus_baseline` | .108 (.0004) | .150 (.0002) | .104 (.09) |

None of the six runs has a voxel at bootstrap FDR q < .05 (5000 subject bootstraps each;
smallest voxel p .003–.02), so none has a stable weight map; stability selection was not
shown ('auto') in any. Two HC subjects rated
0 on every trial and are left out of the within-subject r (engine v1.1, below). In the
50 HC, 25% of trials are rated 0 (0.5% in CLBP); in HC, s5's mean out-of-fold prediction
was 37.1 on zero and 37.2 on non-zero trials, so the zeros do not drive the signature
(scratch analysis, `~/claude_work/st/zeros/`). s5c–s5e (the CLBP-only mirror of s5, s5a, s5b) were run with the eBPT copies' study-specific
subset; `c2f` v7.1 adds it as `group_subset_mvpa_reg_st`.

**`c2f` v7.2: the observed-versus-predicted plot's slope test.** Below the plot,
`line_plot_multisubject` prints a test of the mean per-subject slope of predicted on
observed rating. On s5 it read b = 0.41, t(192) = 0.87, p = .38, against c2f's own
within-subject test (mean Fisher z .065, t(192) = 2.75, p = .0065; permutation p .001).
Recomputed from the saved predictions: one subject with rating SD 0.13 (median 12.5)
has slope 87.9; the median slope is 0.05, 111 of 193 slopes are positive (sign test
p = .04, Wilcoxon p = .026). Its overall (.08), mean within (.06) and between (.17) r
agree with c2f's. v7.2 passes `'exclude_low_range_X'` (drops subjects whose observed
range is below the group's 5th percentile from the slope test only; on s5: 9 subjects,
b = 0.056, t(185) = 1.88, p = .061) and prints that the Fisher-z test is the primary one.

**`prep_3f` v4.1: the vif plots.** The v4.0 report's vif plots looked like "all vifs are
zero". They plotted all 2925 trials on a linear axis, and one vif is 70,572 (sub-9012,
infl_3 trial 4), so every other trial sat on the zero line. The values were right
(median 2.29; the 2858 kept trials 1.6–3.99). Of the 67 excluded, 61 lie between 4 and
6; 34 are the first trial of infl_2 or infl_4; 22 are from the 50 HC. v4.1 plots on a
log axis with the excluded trials in red, lists the ten highest vifs, and reprints the
trial counts after the exclusion (v4.0 printed them only before it).

**`c2f` v7.1 passes subject IDs instead of indices to the engine.** The engine sorts the
IDs; the trial table of a `prep_3f` v4.0 object is sorted by subject, so the folds are
unchanged: on the 24-subject test object predictions and folds were identical (max
difference 0), and the 195-subject eBPT object's subject order is sorted (2026-12-23).

**Engine equivalence** (`mvpa_st_predictive_model`, 2026-12-22, 24-subject eBPT test
object, 348 trials × 100,059 voxels): weights and cross-validated predictions equal
`@predictive_model` `fit`/`predict` with `fit_lassopcr`/`fit_pcr` per fold (~1e-13);
covariates partialled in-fold; trial weights equal duplicated trials; tuned runs with
permutations and bootstrap complete with and without covariates.

**Fixed 2026-12-22 (engine v1.1): subjects without a within-subject r.** A subject whose
outcome (or prediction) is constant has no within-subject correlation. v1.0 clipped r to
±(1 − 1e-12) before the Fisher transform, and MATLAB's `min`/`max` skip `NaN`, so such a
subject got r = 1 (z = 14.2) instead of being left out. On eBPT model_2 (195 subjects, two
of them rating 0 on every trial) this raised the mean within-subject z from 0.065 (193
subjects, recomputed from the same predictions) to 0.210, and shifted the `within` and
`two_level` permutation nulls by the same amount (null mean +0.149). Overall r, between-subject
r, weights and bootstrap were unaffected; so were the 24-subject numbers above and below,
whose test object has no such subject. v1.1 leaves these subjects out, reports
`n_within_excluded` and lists them; test T6 (`test_mvpa_st_predictive_model.m`) covers it.
Nothing was published or saved with v1.0: the eBPT s5 pilot was the only run.

**Which algorithms the engine accepts: only `'lassopcr'` and `'pcr'`, by decision**
(2026-12-22). Benchmarked against `@predictive_model`'s regression algorithms on the same
24-subject test object (348 trials, GM mask, 62,850 voxels; VAS rating): identical
subject-grouped outer folds (k 10, stratified) and inner folds (4), each algorithm tuned
on pooled inner r over a 7-point grid (Lambda `s/n_train·10^(-3:3)`, BoxConstraint
`10^(-3:3)/s`, `s` = median squared row norm), all-data model at the median chosen grid
point.

| algorithm | r within subject (p) | r overall | time | weight-map r with lassopcr |
|---|---|---|---|---|
| `lassopcr` (engine) | **0.23** (0.002) | 0.03 | 5 s | 1 |
| `pcr` (engine) | **0.24** (0.002) | −0.02 | 3 s | 0.70 |
| `svr` (fitrsvm, linear kernel) | **0.24** (0.005) | 0.01 | 554 s | 0.59 |
| lasso regression (fitrlinear, Learner leastsquares) | 0.16 (0.03) | 0.13 | 273 s | 0.66 |
| `linear_svr` (fitrlinear) | 0.14 (0.08) | 0.06 | 202 s | 0.52 |
| registry `ridge` | 0.12 (0.14) | 0.01 | 217 s | 0.57 |
| ridge regression (Learner leastsquares) | 0.12 (0.11) | 0.10 | 183 s | 0.69 |
| registry `lasso` | no model: all weights 0 | | 127 s | |

- The engine's two algorithms predict as well as the best alternative at 100–200× less
  time; every model predicts within subjects, none between them (r between subjects ≤ 0.11).
- **Every fitrlinear-based fit is irreproducible as run**: its stochastic solver is not
  seeded on the parallel workers, and two runs differed (lasso regression r within 0.10,
  p 0.16, then 0.16, p 0.03). `lassopcr`, `pcr` and `svr` were identical across runs.
- The registry's `ridge`/`lasso` are SVR loss with that penalty (fitrlinear's default
  Learner is `'svm'`, see [MVPA on a covariate](#mvpa-on-a-covariate)); registry `lasso`
  shrank every weight to 0, its predictions constant to 1e-14.
- Weight maps of the SVR-loss models resemble each other (r 0.90–0.96) more than
  `lassopcr` (0.52–0.59); ridge regression is closest to `pcr` (0.84).
- Tree, random-forest, neural-net and GP regressors return no voxel weights, so they
  cannot produce a signature map.

To be repeated on the full 195-subject object.
Script and outputs: `~/claude_work/st/bench/bench_c2f_algorithms.{m,csv,mat}` (server).

## Multivariate mediation

**Defect in `c2g` up to v2.1: X was constant** (found 2026-12-22). The treatment X was
recoded inside each condition's block of trials (max → 1, then min → −1); a block holds
one condition, so every trial became 1 and then −1. Replicated in MATLAB: X = −1 for
every trial. Every PDM estimated with these versions had a constant treatment and is not
interpretable. Known study copies with the same lines: erythritol 4a/4b (c2g v1.4).
v3.0 takes X from `contrasts_pdm` (or the signs of two-condition `DAT.contrasts` rows),
matches conditions exactly (v2.1's `contains()` matched `infl_2` to `infl_20`), takes Y
from `fmri_dat.Y`, resamples the mask with `plugin_resample_mask_to_data` and reads the
v4.0 `subject`/`condition` columns.

**`c2g` v3.0/v3.1 smoke test** (24-subject eBPT test object, 2026-12-22/23): two
treatments, `infl 4 vs infl 2` ([1 −1]) and `infl 2-3-4 linear` ([−1 0 1]), GM mask,
100 bootstrap samples, source reconstruction; both ran to the end. The first run crashed
in `montage([])` (MATLAB's image `montage`) for a PDM without FDR-surviving regions;
v3.1 skips montage and tables with a message instead.

**`c2h` v1.1 → v1.2** (audit 2026-12-22):

- The number of PDMs: v1.1 passed `nPDM_svd` after `'svd'`, which takes no value, and the
  toolbox sets nPDM = min(20, B) anyway. DISCOVERIE m2h's results file holds 20 estimated
  PDMs (Wfull) and 3 bootstrapped, so its reported PDMs 1–3 stand; only the header was
  wrong. v1.2 names the options for what they do (`ncomp_pdm_bp`, `npdm_boot_pdm_bp`).
- Shared option names: a2's c2g block (`dobootstrap_pdm = false`) switched c2h's
  bootstrap off. v1.2's options end in `_pdm_bp`; tested on eBPT model_1 with the c2g block
  present: the bootstrap ran.
- Seed: v1.1 set none. With `seed_pdm_bp` a rerun gave identical results (max difference 0).

**`c2h` v1.2 reference run** (eBPT model_1, 2026-12-22): X = group (145 CLBP / 50 HC),
M = `infl 4 > infl 2`, Y = mean VAS infl_4 − infl_2, raw scaling, GM mask (62,664
voxels), 5000 bootstraps, 72.7 min. PDM 1–3: ab = 1.62, −1.30, 0.39; 30, 1148 and 372
voxels at bootstrap FDR q < .05.

## Bootstrap and stability selection

eBPT model_1 within-person SVM, 5000 resamples, p = 62,664; every stable voxel also in
the FDR map at π = 0.9:

| E(V) budget (π = 0.9) | k | c4 | c5 | c6 |
|---|---|---|---|---|
| bootstrap FDR q < .05 (for reference) | - | 4108 | 1232 | 1547 |
| **1 (default)** | 223 | **46** | **0** | **13** |
| 10 | 708 | 112 | 9 | 21 |
| 50 | 1583 | 214 | 36 | 50 |
| 200 | 3166 | 384 | 113 | 121 |
| CANlab tutorials: k = 2000, π = 0.6 (E(V) ≤ 319) | 2000 | 704 | 355 | 457 |

CanlabCore's `stability_selection` default (k = 10% of p, π = 0.6) would imply
E(V) ≤ 3133 here; for MVPA on a covariate at p ≈ 149k the class defaults (k = 2000,
π = 0.6) bound E(V) at 134, while the derived k ≈ 345 gives 1.

## TFCE

- **Calibration of the `'regression'` null** (simulated): 5.0% rejections with no
  covariate (200 datasets), 4.8% with a covariate correlated .5 with the predictor (800),
  100% for a true slope of .5 (200).
- **The 2026 LaBGAScore TFCE overhaul** found the stack calling pTFCE, a different
  algorithm, with mismatched arguments, and repaired both permutation schemes: the
  two-sample null had been degenerate (residuals and labels permuted by the same index),
  and one-sample with covariates could never reject (the intercept sat in the nuisance
  design, so Freedman-Lane returned the effect to every permuted dataset).
- **Group design with `nuisance_covs`, before 2026-12-16:** its TFCE map was the
  unadjusted two-sample t.
- **Extent thresholds.** In one analysis `k >= 50` removed all 42 surviving TFCE voxels;
  in another, four clusters held 91.5% of the surviving voxels and the fifth had 29.
- **Sign** (2026-12-17): before, every two-sided TFCE cluster was listed as positive.

## Signature responses (`d` and `h`)

**`h` v1.2 equals v1.1** (eBPT model_1 s14, 2026-12-23): v1.1 and v1.2 run on the same
DAT (cosine similarity, raw; NPS, SIIPS, Rejection, GSR, Heart and the five MPA2 maps;
CLBP 145 vs CON 50; 6 contrasts) wrote identical `.csv` tables (6 × 10 rows × 19
columns) and an identical `.mat` (`SIGSUM` incl. UserData, `sig_fdr`). Only the figures
changed: v1.1 drew the violins in test order and labelled and marked them in the
table's p order, so a label could sit on another signature's data; v1.2 orders the
data like the table and prints underscores in signature names literally. One family
survives correction: SIIPS, infl 3 > infl 2, CLBP > CON, d = 0.49, p = .0036,
q_BH = .036.

**`d` v2.0 reference run** (eBPT model_1 s13, same DAT, group as covariate): the
adjusted test reproduces `barplot_columns(..., 'covs', group, 'wh_reg', 0)` to its
printed precision (NPS: t = −5.822 for infl 2 > baseline and p = .035882 for infl 3 >
baseline in both). NPS rises with inflation (infl 4 − infl 2: +.041, t = 7.36;
q_BH < .05 in every within-subject contrast), SIIPS likewise from infl 3; the infl 4 >
baseline condition has no signature at q_BH < .05. Its first run placed every table
and figure under the report's last heading: in R2021a `publish()` moves the output of a
cell that calls a script-local function to the end (reproduced with a three-cell test
script; `h` happens not to trigger it). v2.0 has no local functions; the rerun's tables
are byte-identical and in place.

## Figures

**The overlapping montages were a template bug, not a headless artefact** (2026-12-23).
CanlabCore's default `'compact'` montage draws into the current figure. Published
headless (`-nodisplay`): a histogram, then `montage(r)` drew the brain over the
histogram; with `figure;` before the montage, two clean figures and no blank one. The
eBPT model_1 s8–s11 reports showed it (permutation histogram, ROC curve, regioncenters
figure); the model_2 c2f reports did not, because their bootstrap maps were empty and
the montage call was never reached. `'regioncenters'` opens its own tagged figure
(`create_figure('fmridisplay_regioncenters')`); `'multirow'` too.

