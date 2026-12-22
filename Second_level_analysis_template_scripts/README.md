# Second-Level Analysis Template Scripts — LaBGAS Usage Guide

This document describes how **LaBGAS** (Laboratory for Brain-Gut Axis Studies, KU Leuven) uses the second-level (group) fMRI analysis scripts in this directory. It covers only the scripts LaBGAS actively maintains and runs — not the full ~80-script generic CANlab toolbox this directory also contains. For that broader background, see `a0_begin_here_readme.m` and `list_of_scripts_and_workflow.m`.

If you are new to this repo, read this file top to bottom once, then use the [script reference table](#script-reference) as a lookup when running or editing a specific script.

## Contents

- [What this is](#what-this-is)
- [Directory structure and naming convention](#directory-structure-and-naming-convention)
- [The two script groups](#the-two-script-groups)
- [Per-study workflow](#per-study-workflow)
- [Shared data model](#shared-data-model)
- [Masks and the data grid](#masks-and-the-data-grid)
- [`a2_set_default_options.m` and the capitalization convention](#a2_set_default_optionsm-and-the-capitalization-convention)
- [Within-subject SVM: engine, inference and benchmark](#within-subject-svm-engine-inference-and-benchmark)
- [Between-person SVM: engine, nuisance variables and benchmark](#between-person-svm-engine-nuisance-variables-and-benchmark)
- [Script reference](#script-reference)
- [What you need on the MATLAB path](#what-you-need-on-the-matlab-path)
- [The `LaBGAScore` dependency](#the-labgascore-dependency)
- [Out of scope](#out-of-scope)

## What this is

`CANlab_help_examples/Second_level_analysis_template_scripts` is a template-script framework (not a software package — no build system, linter, or test suite) for running group-level analyses on first-level beta/contrast images: univariate GLMs, cross-validated SVMs, CANlab "signature" pattern responses (NPS, SIIPS1, etc.), searchlight correlations, and single-trial/runwise MVPA and mediation analyses. This working copy is a **LaBGAS lab fork** of the generic CANlab template. LaBGAS uses a curated, actively-maintained subset of the scripts (listed below); the rest of the toolbox is generic CANlab machinery that LaBGAS does not currently use in this form.

Every in-scope script follows one shape: a MATLAB comment header (USAGE/OPTIONS/NOTES), a call to `a_set_up_paths_always_run_first` (which sets up paths and options), optional custom-option overrides, a guarded reload of any `.mat` files it needs, the actual computation, then save/publish. Scripts are meant to be run as MATLAB `.m` scripts (cell-by-cell or with `publish()`), not called as functions — and, per the convention below, never run directly from this repo.

## Directory structure and naming convention

Every LaBGAS project is organized as a **DataLad superdataset** `proj_xxx`, with subdatasets `sourcedata`, `BIDS`, `derivatives`, `code`, `firstlevel`, and `secondlevel`. This framework's scripts mainly touch `firstlevel`, `secondlevel`, `code`, and `BIDS` (for phenotype data).

For any given second-level model, there is a matching pair of folders: `code/secondlevel/model_x/` (the scripts) and `secondlevel/model_x/` (the scripts' outputs — results, masks, figures, published HTML). `a_set_up_paths_always_run_first.m` builds the `secondlevel/model_x/` side of this (creating `masks/`, `results/`, `results/figures/`, `results/notes/`, `results/html/` if missing).

**None of the scripts documented here are ever run directly from this GitHub repo.** Every script — both the 4 Group 1 scripts and all Group 2 scripts — is copied into the study's `code/secondlevel/model_x/` folder and renamed:

```
<proj>_secondlevel_m<M><letter>_s<N>_scriptname.m
```

where `M` is the number of the **first-level** model the second-level model is built on, `<letter>` distinguishes second-level models built on the same first-level model, and `N` is the script's sequential order within that model — e.g. `cfs_secondlevel_m2a_s6_prep_3a_run_second_level_regression_and_save.m`. The model folder follows the same rule; see [the naming convention in `LaBGAS_fMRI_analysis_workflow.md`](https://github.com/labgas/LaBGAScore/blob/main/LaBGAS_fMRI_analysis_workflow.md#naming-convention), which is authoritative. Models created before that convention keep their old names. The `core_scripts_to_run_without_modifying/` directory name refers to not changing the *analysis logic* of Group 2 scripts, not to running them in place from the repo.

- **Group 1 copies** are substantively edited per study (paths, conditions, contrasts, behavioral data).
- **Group 2 copies** are only *lightly* edited — typically just the first section, updating the call to `a_set_up_paths_always_run_first` to point at the study's own renamed copy of that script.
- **Versioning within a model:** if the same analysis needs to run multiple times with different options (e.g. voxelwise vs. parcelwise second-level regression via `prep_3a`/`c2a`), a single `a2_set_default_options.m` is maintained per model, holding the defaults for the primary variant. Additional variants are separate copies of just the varying script, with a letter appended to the **sequence number** rather than the script's own name — e.g. `..._s5_prep_3a...` (variant 1), `..._s5a_prep_3...` (variant 2), `..._s5b_prep_3a...` (variant 3). Each variant overrides only the options that differ from `a2`'s defaults, in its own "SET CUSTOM OPTIONS" section near the top of the script.

## The two script groups

**Group 1 — user-edited entry points**, in `b_copy_to_local_scripts_dir_and_modify/`:

- `a_set_up_paths_always_run_first.m`
- `a2_set_default_options.m`
- `prep_1_set_conditions_contrasts_colors.m`
- `prep_1b_prep_behavioral_data.m`

**Group 2 — core analysis scripts**, in `core_scripts_to_run_without_modifying/` (17 scripts, listed in full in the [script reference](#script-reference) below).

Both directories also contain many other scripts not covered here — see [Out of scope](#out-of-scope).

Not every script gets copied into every study's model folder: the 4 Group 1 scripts plus `prep_2_load_image_data_and_save.m` and `prep_3_calc_univariate_contrast_maps_and_save.m` are always needed (core setup and image/contrast loading, a prerequisite for everything else). The remaining 15 Group 2 scripts are added only as a given model's specific analyses require them.

## Per-study workflow

1. Copy the always-needed scripts (4 Group 1 + `prep_2` + `prep_3`) into `code/secondlevel/model_x/`, renamed per the convention above.
2. Edit the Group 1 copies substantively: `a_set_up_paths_always_run_first.m` (paths, calls `LaBGAScore_prep_s0_define_directories` + `LaBGAScore_firstlevel_s1_options_dsgn_struct`) and `a2_set_default_options.m` (all per-script defaults, in one place, capitalized-header convention explained [below](#a2_set_default_optionsm-and-the-capitalization-convention)).
3. Run `prep_1_set_conditions_contrasts_colors.m` (defines `DAT`), optionally `prep_1b_prep_behavioral_data.m` (attaches `DAT.BEHAVIOR`/`DAT.BETWEENPERSON` — required for group definitions). Unlike `a_set_up_paths_always_run_first.m` and `a2_set_default_options.m`, these two scripts are where the study's conditions, contrasts, colors, behavioral variables, and between-person groups are actually defined, so they typically need **extensive**, not light, study-specific editing — the checked-in versions are worked examples for one study's design, not templates to run with minor tweaks. Many more worked examples are available in LaBGAS's project folders on the KU Leuven server and in LaBGAS's GIN/GitHub repos.
4. Lightly edit the `prep_2`/`prep_3` copies' first section (the `a_set_up_paths_always_run_first` call).
5. Run `prep_2_load_image_data_and_save.m` → `prep_3_calc_univariate_contrast_maps_and_save.m`.
6. Copy in and run whichever further Group 2 scripts the model needs, lightly edited as above, in roughly this dependency order:
   - **Univariate GLM:** `prep_3a_run_second_level_regression_and_save.m` → `c2a_second_level_regression.m`
   - **SVM:** `prep_3c_run_SVMs_on_contrasts_masked.m` → `c2_SVM_contrasts_masked.m`
   - **Between-person SVM (groups):** `prep_3d_run_SVM_betweenperson_contrasts.m` → `c2b_SVM_betweenperson_contrasts.m`
   - **Signatures:** `prep_4_apply_signatures_and_save.m` → `d_signature_responses_generic.m` / `d10_signature_riverplots.m` / `h_signature_responses_group_diff.m`
   - **Searchlight correlation:** `e1_corr_patterns.m` (no `prep_4` dependency)
   - **Single-trial / runwise MVPA & mediation:** `prep_3f_create_fmri_data_single_trial_object.m` or `prep_3g_create_fmri_data_runwise_contrast_object.m` → `c2f_run_MVPA_regression_single_trial.m` / `c2g_run_multivariate_mediation_single_trial.m`. These additionally require single-trial con images already produced by `LaBGAScore_firstlevel_s2_fit_model.m` (first-level, not part of this repo).
7. For a script that must run multiple times within the model with different options, add a lettered sequence-number copy (`..._s5a_...`, `..._s5b_...`) rather than duplicating `a2_set_default_options.m`; override only the differing options in that copy's own "SET CUSTOM OPTIONS" section.

You do **not** need to explicitly reload `.mat` files before Group 2 scripts. From `prep_1b` onward (and in every lettered on-demand script), each script contains its own guarded reload — `if ~exist('DAT','var') ... load(...)`, etc. — so it transparently reloads `image_names_and_setup.mat`, `data_objects.mat`/`data_objects_scaled.mat`, and `contrast_data_objects.mat` as needed.

**Two places where the workspace still matters, and the guard does not help.** `prep_1` builds `DAT` and `prep_1b` extends it; `prep_1b`'s guard reloads a *saved* `DAT`, so if `prep_1` has run but not yet saved, the two must share a MATLAB session. And `c2a_second_level_regression` reads `regression_stats_results` straight from the workspace, so it must follow its `prep_3a` in the same session — which is what the note on running several `prep_3a` variants is really about.

**If you adapt a Group 1 script, keep the guard.** A study copy that replaces the guarded reload with a bare call to its own `s0` path script gets paths but no `DAT`, and then fails on the first `isfield(DAT, ...)` with `Unrecognized function or variable 'DAT'` whenever it is run on its own. Setting paths is not the same as loading data. The generic template's `b_reload_saved_matfiles.m` is only relevant earlier/manually (e.g., if you want a fresh MATLAB session to have `DAT` in the workspace before editing `prep_1b` interactively).

> **Build these from the repo, not from another study's copies.** Copying a
> previous study's renamed scripts and search-replacing the prefix is tempting,
> because they already carry the study-specific settings - but those copies were
> frozen when made and drift. Measured 2026-10-01, one study's second-level copies
> were 66-628 lines behind the current templates, two of them
> `core_scripts_to_run_without_modifying` missing more than half their current
> content plus two upstream fixes. Download fresh and port only the genuinely
> study-specific values; check the template's history
> (`git log -L '/^<option> /,+1:<file>'`) to tell a real study choice from a
> default that has since moved on.

## Shared data model

- **`DAT`** — one struct threaded through the whole pipeline: `conditions`, `contrasts`, `contrastnames`, `colors`/`contrastcolors`, `subfolders`/`functional_wildcard` (set in `prep_1`), `BEHAVIOR`/`BETWEENPERSON` (set in `prep_1b`), `SIG_conditions`/`SIG_contrasts`/`NPSsubregions`/`npsresponse`/`npscontrasts` (set in `prep_4`).
- **`DATA_OBJ`** / **`DATA_OBJsc`** — cell arrays (one cell per condition) of CanlabCore `fmri_data`/`fmri_data_st` objects, raw and z-scored respectively.
- **`DATA_OBJ_CON`** / **`DATA_OBJ_CONsc`** / **`DATA_OBJ_CONscc`** — same, per contrast: raw, z-scored-before-contrast, and l2norm-scaled-after-contrast.
- Persisted across scripts as `image_names_and_setup.mat` (DAT, DSGN, directory names, helper function handles `printhdr`/`printstr`), `data_objects.mat` + `data_objects_scaled.mat` (`DATA_OBJ`/`DATA_OBJsc`), and `contrast_data_objects.mat` (`DATA_OBJ_CON*`), all under `resultsdir`.

Because `secondlevel/model_x/results/` is DataLad/git-annex managed, some scripts explicitly `git annex unannex` a `.mat` file before overwriting it (e.g. `prep_1b_prep_behavioral_data.m`, `prep_4_apply_signatures_and_save.m`) to avoid write-permission errors on already-annexed files.

## Masks and the data grid

A mask (`maskname_glm`, `maskname_svm`, `maskname_pdm`) is brought into the space of
the data by `plugin_resample_mask_to_data` (in `core_scripts_to_run_without_modifying/`),
called by `prep_3a`, `c2a`, `c2h` and `c2i`. It resamples the mask whenever CanlabCore's
`compare_space` reports a different grid (dimensions or affine, not only voxel size),
re-binarizes it at >= 0.5, and prints the mask's voxel count in the report. Check that
count: on data at the mask's own resolution and grid (fmriprep's 2 mm 97x115x97 grid with
the CANlab 2 mm masks) the mask is used as is; on any other grid the count tells you what
the analysis actually covers.

## `a2_set_default_options.m` and the capitalization convention

`a2_set_default_options.m` centralizes every option consumed by Group 2 scripts, one `%%` section per script. Per the file's own convention comment: *"If the title of the section below is capitalized, the scripts and their options have been revamped by @lukasvo76 already."* Capitalized sections mark scripts LaBGAS actively maintains — this is exactly how the Group 2 list above was derived. Lowercase sections (`z_batch_publish_everything, z_batch_publish_analyses options`) are explicitly **not** revamped and out of scope here. (`prep_3d`/`c2b` got a capitalized section with their v9.0 rewrite, 2026-12.)

One exception worth knowing: `h_signature_responses_group_diff.m` takes `keyword_sigs`, `myscaling_sigs` and `similarity_metric_sigs` straight from the `PREP_4_APPLY_SIGNATURES_AND_SAVE` section rather than having its own entries for them, but it does set three options of its own at the top of the script: `subsets_i_want` (which signatures to report), `adjust_for_covs` (covariates to residualise the group comparison on, fold-free — it is a straight GLM adjustment here) and `corrections_i_want` (which multiple-comparison corrections to tabulate).

**Options a script gains later.** A script's `options_needed` lists only options that
every study's copy of `a2` defines. If one is missing,
`plugin_get_options_for_analysis_script` runs the generic `a2_set_default_options`,
which resets EVERY option to its generic value, not just the missing one. Options added
to a script later therefore get a guarded default in the script itself
(`if ~exist('x','var'), x = default; end`), as in `prep_3a` and `prep_3c` v9.0, and an
entry in the fork's `a2` template for new models. The first version of a script in a
model takes its options from the study's `a2`; lettered copies (b, c, ...) override them
in their own option block.

## MVPA on a covariate: engines, masking and pattern inference

`prep_3a`'s `domvpa_reg_cov` block asks whether a multivariate brain pattern
predicts a continuous design column out of sample. Three things about it are
easy to get wrong and are now options rather than assumptions.

**`mvpa_engine` selects how the inner CV is built**, and that choice dominates
the result. `'legacy'` and `'predictive_model'` both tune by a round-robin over
row index, blind to the outer folds' structure; `'tuned_nested'` rebuilds the
inner splitter from the training subset's strata per outer fold, as CanlabCore's
tutorials teach. Measured on one real dataset with identical data, folds and
mask: **+0.0158 for both round-robin engines against +0.1812 for
`tuned_nested`**. On that evidence `'tuned_nested'` became the default on
2026-10-05; `'legacy'` was the default before, so **a model fitted earlier and
reporting a null MVPA result may be reporting the engine rather than the data**,
and is worth refitting before it is believed.

**The defaults are a recommended SET, not independent knobs.** `a2` now ships
proj_discoverie model_2k's configuration, documented in full in `prep_3a`'s
header under *THE RECOMMENDED CONFIGURATION*:

| option | default | why it is part of the set |
|---|---|---|
| `mvpa_engine` | `'tuned_nested'` | the inner-CV design above |
| `algorithm_mvpa_reg_cov` | `'cv_lassopcr'` | the grid tunes `lasso_num`, the L1 path step, which exists only for lassopcr — change one and you must change the other (see the table below) |
| `grid_mvpa_reg_cov` | `struct('lasso_num', 1:12)` | the path step, which is what the tutorials tune |
| `inner_k_mvpa_reg_cov` | `4` | chosen independently of `nfolds_mvpa_reg_cov` |
| `holdout_set_method_mvpa_reg_cov` | `'strata'` | the only method that balances folds on a design column, which is what `tuned_nested`'s inner splitter needs |
| `cv_strata_mvpa_reg_cov` | `{}` — **the one value a study must supply** | which column carries the structure (site, cohort, batch) has no generic answer; `tuned_nested` **errors** rather than fitting untuned |
| `cv_seed_mvpa_reg_cov` / `tuned_seed_mvpa_reg_cov` | `20260923` / `20260925` | fixed, and deliberately distinct — see below |
| `nperm_mvpa_reg_cov` | `0` | **not a reportable state**: see the caveat below |

Two consequences of changing one value in isolation: `'cv_pcr'` with the default
grid silently un-tunes the model (now guarded — see below), and
`'no_group'`/`'group'` silently removes the structure the inner splitter is built
from.

**Which algorithms `tuned_nested` accepts, and the grid each one needs.**
lassopcr is the default and the only one exercised on real data, but not the only
one that works. The grid's *field name* must be a hyperparameter that algorithm
accepts, under exactly that name:

| `algorithm_mvpa_reg_cov` | `grid_mvpa_reg_cov` field | |
|---|---|---|
| `'cv_lassopcr'` | `lasso_num` | **default** |
| `'cv_pcr'` | `numcomponents` | works |
| `'linear_svr'`, `'lasso'`, `'ridge'` | `Lambda` | works (`fitrlinear`) |
| `'svr'` | `BoxConstraint`, `Epsilon` or `KernelScale` | works, **linear kernel only** |

**Refused up front:** `tree_regressor`, `rf_regressor`, `nnet_regressor`, `gp`.
None exposes one coefficient per voxel, so there is no weight map to build and
nothing for `c2a` to bootstrap. Measured on 40 × 200 synthetic data, the first
three return a `[0 0]` weight vector; `gp` returns `[1 1]`, because
`RegressionGP`'s `Beta` holds the explicit-basis coefficient rather than
per-feature weights — so its map would be *wrong* rather than missing. For a
non-linear regressor the honest route is a permutation test on prediction
accuracy with no weight map, which this engine does not do. Classification
algorithms are not candidates at all: the task is hardcoded to regression, and
this block predicts a continuous covariate — use `prep_3c`/`c2` for groups.

**The trap this closes.** `fit_pcr` and `fit_lassopcr` read their option *by
name* and ignore everything else, so `'cv_pcr'` with the default `lasso_num` grid
fitted the **identical** model at all twelve grid points — verified, weights
identical to 0.000e+00 — scored them identically, and reported `lasso_num = 1` as
"chosen", with no error and no tuning at all. That pairing is now refused before
any fitting. The registry algorithms were never exposed to it, since MATLAB's
`fit*()` functions reject an unknown parameter name outright. Related: **only the
first field of the grid is tuned**, and a multi-field grid now warns.

**`nperm_mvpa_reg_cov = 0` is a starting point, not a recommendation.** With no
null, `predict()` returns `pred_outcome_r`, `mse`, `rmse`, `meanabserr` and
`cverr` — none of which is inferential — so the correlation cannot be tested.
Before reporting, either set it `> 0` (it re-runs the whole CV per permutation;
check the printed time estimate) or obtain the null elsewhere, as
proj_discoverie does in its `s7c`. It stays `0` in the defaults because the cost
is large and the choice should be deliberate.

**`domask_mvpa_reg_cov` (default true) masks the features.** The univariate
branch masks the statistic image *after* fitting, which is correct because each
voxel's test is independent. MVPA is different — the decomposition runs over
every included voxel, so unmasked non-brain tissue shapes the components and the
prediction, and no post-hoc mask undoes it. Leaving this off means fitting on
~36% white matter, CSF and edge.

**`cv_seed_mvpa_reg_cov` and `tuned_seed_mvpa_reg_cov` are separate.** The first
seeds the outer partition, the second the inner tuning folds. One value for both
cannot reproduce a run that used different ones, and the failure is silent — the
fit still runs and still looks reasonable, on a different hyperparameter. Both
now default to a **fixed integer rather than `[]`**: unseeded, the fold split and
therefore `pred_outcome_r` change on every run, which is the wrong default for
anything reportable. The particular values are arbitrary — change them
deliberately, not by accident.

**Pattern inference belongs in `c2a`, not `prep_3a`.** `prep_3a` answers *is the
model better than chance*; only if that is significant is *which voxels* worth
the cost. So `dobootstrap_mvpa_reg_cov` in `c2a` runs the bootstrap and stability
selection, and `mvpa_engine` there picks which bootstrap — exclusively, never
both. `tuned_nested` and `predictive_model` take the same path, bootstrapping the
saved `@predictive_model` object rather than refitting: this is how
proj_discoverie model_2k's tuned `immune_PC1` pattern was bootstrapped
(`s6c1t` → `s7c`, r = +0.181, p = .0445), where the study script had to pin
`mvpa_engine = 'predictive_model'` by hand to reach that branch while reading
`s6c1t`'s results. Routing `tuned_nested` there removes the manual step. Three
cautions:

- **Seeded resampling needs CanlabCore `b531ca83` (2026-12-01) or later.** Before
  it, `@predictive_model`'s `fit()` re-seeded the global random stream with
  `random_state` and the resampling methods drew from that stream, so with a seed
  set every resample after the first was identical: collapsed bootstrap SEs,
  one-valued permutation nulls, 0/1 stability frequencies. Since it, each
  resample has its own substream and `parfor` runs only when `use_parallel` is
  set. `c2a` (v8.7) therefore sets `use_parallel = true` and seeds the bootstrap
  with `boot_seed_mvpa_reg_cov`, and refuses to seed on an older CanlabCore.
  None of our reported runs was seeded (the `tuned_nested` refit carried no
  `random_state`), so none was hit directly. Results from the `predictive_model`
  engine with a seed on an older CanlabCore are invalid.
- **Bootstrap z/p collapse on strongly regularised models.** Weights come out
  near-identical across resamples, the empirical p floors at `2/(nboot+1)` for
  every voxel, and the FDR mask means nothing. `c2a` counts voxels at the floor
  and says so in the report; stability selection is the inference to read there.
  Since `c2a` v9.2 that is also when it runs: `dostabilityselection_mvpa_reg_cov =
  'auto'` (default) runs it only when more than half the voxels sit at the floor;
  `true`/`false` force it. `nstab_mvpa_reg_cov` now only caps how many bootstrap
  columns it uses (empty or ≤ 0 = all); the template's 0, meant for `prep_3a`,
  used to make the saved-object path error.
  This warning comes from the `@predictive_model` class documentation, not from a
  measurement on our data, and identical resamples are exactly what the seeding
  defect above produced - check the distinct-resample count before attributing
  a collapse to regularisation.
- **Stability selection's threshold and top-`k` are coupled.** Meinshausen &
  Bühlmann (2010) bound `E(V) ≤ k²/((2π−1)p)` for `π > 0.5`. The class defaults
  (`k = 2000`, `π = 0.6`) control nothing at brain scale — at `p ≈ 149k` they
  bound `E(V)` at 134. Leave `stab_k_mvpa_reg_cov` empty and `c2a` derives it
  from `stab_threshold_mvpa_reg_cov` (0.9) and `stab_EV_mvpa_reg_cov` (1),
  giving `k ≈ 345`. The implied `E(V)` is always printed.

## Within-subject SVM: engine, inference and benchmark

`prep_3c` classifies the two conditions of a within-subject contrast (one image per
subject per condition) with a linear SVM; `c2` reports and maps the result. Since v9.0
(2026-12) the default engine is `ml_method_svm = 'predictive_model'`
(`svm_contrasts_predictive_model.m`):

- **Folds** are grouped by subject (both images of a subject in one fold) and
  stratified on `DAT.BETWEENPERSON.group` when it exists.
- **C** (`tune_C_svm`, default `'auto'` since v9.4): nested CV on fitclinear's Lambda
  path, inner grouped folds rebuilt from the training subjects, criterion d_within, but
  only in outer folds whose training images are NOT separable at C = 1; separable folds
  (the usual whole-brain case) keep C = 1. `true` always tunes, `false` fixes C = 1. The
  all-image model takes the median log10 C over the outer folds (v9.3; `mode()` returned
  the lowest C whenever the folds disagreed).
- **Repeated CV** (`repeat_folds_svm`, default 10 since v9.4): forced choice of the
  decision values averaged over 10 fold splits, because one split of ~200 subjects is
  noisy; the permutation test repeats the whole repeated procedure.
- **Engine core** (v9.4, `svm_linear_path_gram.m`, shared with `prep_3d`): every fit in
  the span of its training images from one Gram matrix, exact for the L2 SVM and 15-44x
  faster. fitclinear is run to the optimum (`'BetaTolerance'` 0,
  `'DeltaGradientTolerance'` 1e-8, `'IterationLimit'` 1e6) with a fixed seed, and so is
  the all-image model `c2` bootstraps: the defaults stopped at ~8x the minimum objective
  (weights r = .998 with the optimum).
- **Primary metric: forced choice**, the share of subjects whose +1 image scores above
  their -1 image, with a binomial p and Clopper-Pearson CI. Single-interval balanced
  accuracy and AUC are reported too.
- **Permutation test of the whole procedure** (`nperm_svm`, default 1000, 5000 for
  publication): labels are swapped within subjects and the tuning is redone.
- **Weight-map inference runs in `c2`**, as for `prep_3a`/`c2a`: a bootstrap of the
  saved full-data model with whole subjects resampled (`dobootstrap_svm`, `boot_n_svm`,
  `cons2boot_svm`), and stability selection from the bootstrap weights, with k derived
  from `stab_threshold_svm` and a target number of false selections `stab_EV_svm`, at
  no extra fits. It is only worth running once the permutation test says the classifier
  beats chance. Since `c2` v9.2, `dostabilityselection_svm = 'auto'` (default) runs
  stability selection only when the bootstrap collapses (see below); `true`/`false`
  force it.

**Reading the bootstrap and stability maps.** The bootstrap FDR map is the primary
weight-map inference. Stability selection asks something stricter: is the voxel among
the top k |weights| in at least π of the resamples? With the defaults (π = 0.9,
E(V) = 1) the Meinshausen-Bühlmann bound allows one false voxel in expectation, a
familywise-type criterion, where FDR allows 5% of the selected voxels; and a dense
L2-SVM spreads its weight over thousands of voxels, so a top-k of a few hundred is
harsh. Expect far fewer stable than FDR voxels. Measured on proj_eBPT_Yoni model_1
(5000 boots, p = 62,664; every stable voxel also in the FDR map at π = 0.9):

| E(V) budget (π = 0.9) | k | c4 | c5 | c6 |
|---|---|---|---|---|
| bootstrap FDR q < .05 (for reference) | - | 4108 | 1232 | 1547 |
| **1 (default)** | 223 | **46** | **0** | **13** |
| 10 | 708 | 112 | 9 | 21 |
| 50 | 1583 | 214 | 36 | 50 |
| 200 | 3166 | 384 | 113 | 121 |
| CANlab tutorials: k = 2000, π = 0.6 (E(V) ≤ 319) | 2000 | 704 | 355 | 457 |

CanlabCore's own `stability_selection` default (k = 10% of p, π = 0.6) would imply
E(V) ≤ 3133 here. Only 1.4-3.4% of voxels were at the bootstrap p floor, so the
bootstrap did not collapse and the FDR map is the one to read. Stability selection
earns its place when the bootstrap does collapse: the CanlabCore docs warn that
strongly regularised linear SVMs give near-identical weights on every resample, so
nearly every voxel sits at the p floor and FDR cannot rank them, while their |w| ranks
still can. Hence `'auto'`. The defaults are kept; raise `stab_EV_svm` for a more
liberal map, and report the printed E(V) with it. Caveat for a methods section: the
bound assumes subsampling at n/2, and these resamples are drawn with replacement
(Shah & Samworth 2013), so read E(V) as an order of magnitude.

**Benchmark** (`svm_contrasts_benchmark.m`, `svm_contrasts_benchmark_C.m`; results in
`svm_contrasts_benchmark_results.csv` and `svm_contrasts_benchmark_C_results.csv`):
proj_eBPT_Yoni model_1, n = 195, three stimulation-level contrasts, 3 fold seeds, the
same folds for every engine.

| finding | numbers |
|---|---|
| all non-degenerate SVMs agree (fitclinear, fitcsvm C = 1, legacy `predict` C = 1) | forced choice about 91.5 / 72 / 81.5% |
| legacy `'EstimateParams'` picks C = eps, the class-mean-difference classifier | 9-10 points worse |
| the former `'pmobj'` engine's `cv_splitter.repeated_kfold` ignores subjects | pair leakage; engine dropped |
| nested vs fixed C, whole-brain mask (images separable) | no difference |
| nested vs fixed C, 500-2000 voxel ROIs | nested +2 points on average, up to +6, at ~11x the cost |
| raw vs `zscoreimages` | no consistent difference |
| subject centering | forced choice unchanged; single-interval accuracy/AUC become transductive. Not offered |

Nested tuning is the default because it costs little where it does not matter and
helps where it does. The report prints the training accuracy at C = 1, which shows
which case applies.

**Reference run**, proj_eBPT_Yoni model_1 (2026-12-22, v9.4; GM mask, 62,664 voxels,
raw, `tune_C_svm = 'auto'`, 10 repeats, 5000 permutations): forced choice 92.3%
(infl 4 > 2), 70.8% (4 > 3) and 84.6% (3 > 2), all permutation p = 0.0002; C was tuned in
16, 48 and 34 of the 50 outer folds. The permutations took ~31 min per contrast on a
parallel pool; `c2`'s 5000 bootstrap resamples ~11 min per contrast (1.4-3.3% of voxels
at the p floor, so stability selection was skipped). v9.0 (2026-12-18; nested C, one
split, 1000 permutations) gave 91.8 / 74.4 / 81.5%.

**Searchlight** (v9.1, `svm_contrasts_searchlight.m`; `dosearchlight_svm`,
`searchlight_radius_svm` default 3, `cons2searchlight_svm`, `searchlight_alpha_svm`
default 1). Per sphere, ridge regression of y = 1 on the subjects' paired differences
(image + minus image -), no intercept, leave one subject out; forced choice per sphere,
the whole-brain metric. Inference: `nperm_svm` sign-flip permutations (flipping a
subject's difference is swapping its labels), FWE over the mask by TFCE of the t map of
the held-out predictions and by the voxel-level maximum of forced choice. `c2` shows
forced choice at both FWE thresholds, with montages and region tables; TFCE is the more
sensitive, but with a widespread effect its clusters merge into one, so the voxel-level
map is the one that localises.

Why ridge and not the SVM: permutation inference refits every sphere for every
permutation. Ridge has closed-form leave-one-subject-out predictions, and all
permutations of a sphere are one matrix product: 62,664 spheres x 1000 permutations with
TFCE in < 1 min (32 workers), where a per-sphere SVM takes hours for one unpermuted map.
Checks on proj_eBPT_Yoni (2026-12-19):

| check | result |
|---|---|
| ridge vs per-sphere linear SVM (C = 1, leave one subject out), 500 random spheres x 3 contrasts | r = .73-.82, as close as the SVM's 5-fold and leave-one-subject-out estimates agree with each other (.76-.88); ridge 0.6-1.5 points higher |
| alpha 0.1 / 1 / 10 | within a point; 1 kept |
| familywise error, 100 sign-flipped null datasets (200 permutations each) | accuracy max-statistic 4%, t max-statistic 4%, TFCE 7% (nominal 5%, SE 2.2%) |
| model_1, radius 3 (median 91 voxels), 5000 permutations: voxels at TFCE / voxel-level FWE .05 | infl 4 > 2: 51,186 / 9,428; 4 > 3: 18,591 / 970; 3 > 2: 24,357 / 977 (max forced choice 96, 82, 83%) |
| same, TFCE FDR q < .05 (secondary) | 57,300 / 32,268 / 38,878 |

Since v9.3 the searchlight also returns TFCE p_unc and FDR q per voxel; `c2`'s
`tfce_correction_svm` (`'fwe'` default, `'fdr'`) picks the TFCE map shown, as
`tfce_correction` in `c2a`. FWE stays primary; report an FDR map as secondary.

**Update mode** (`refit_from_saved_svm = true`, set in a study copy for one run, never
in `a2`): brings results saved by an older `prep_3c` up to date (C_best, searchlight)
without rerunning the cross-validation and permutations. A normal run never needs it.

The legacy engines' searchlight uses CanlabCore's `searchlight_disti_Lukas`, which
canlab/CanlabCore#95 removes; `prep_3c` then skips it with a warning.

## Between-person SVM: engine, nuisance variables and benchmark

`prep_3d` classifies subjects into two groups (`DAT.BETWEENPERSON` coded 1 / -1, e.g.
patients vs controls) from one image per subject: a contrast
(`mygroupnamefield_svm_between = 'contrasts'`, default) or a condition (`'conditions'`,
which replaced the retired `prep_3e`). `c2b` reports and maps the result. Both were
rewritten in v9.0 (2026-12) on `svm_betweenperson_predictive_model.m`, on the same Gram
core as `prep_3c` (`svm_linear_path_gram.m`):

- **Folds** stratified on group (and on `cv_strata_svm_between` columns, e.g. site),
  seeded; `repeat_folds_svm_between` (default 10) averages decision values over fold
  splits. `folds_var_svm_between` names a column that defines the folds instead
  (leave-one-site-out; one repeat).
- **C**: `tune_C_svm_between = 'auto'` as within-subject, inner criterion AUC; median
  log10 C for the all-subject model.
- **Class imbalance**: `balance_svm_between = true` weights the classes equally
  (`'Prior','uniform'`). **AUC (DeLong CI) is the primary metric**; balanced accuracy,
  sensitivity and specificity at threshold 0 are reported but not calibrated.
- **Permutation test of the whole repeated procedure** (`nperm_svm_between`, 1000; 5000
  for publication), labels shuffled within folds.
- **Nuisance variables** (all off by default; results without them are unchanged):
  `covs_svm_between` regresses columns of `DAT.BETWEENPERSON` out of the images INSIDE
  every fold, coefficients from the training subjects only (`svm_residualize_map`, the
  rules of LaBGAScore's `residualizeFold`; whole brain and searchlight). The report
  prints a nuisance benchmark: how well the nuisance variables alone predict group
  (cross-validated AUC and a likelihood-ratio test), which says how much they could be
  doing the work. `myscaling_svm_between = 'zscorevoxels'` z-scores voxels across
  subjects.
- **Searchlight** (`dosearchlight_svm_between`): ridge per sphere, closed-form CV on the
  same folds, label permutations, TFCE and max-statistic FWE, TFCE FDR secondary
  (`tfce_correction_svm_between`), as the within-subject searchlight.
- **`c2b`**: subject bootstrap of the all-subject model (`boot_n_svm_between`), the
  p-floor check and `'auto'` stability selection as `c2`, FDR and uncorrected maps,
  searchlight maps and region tables. With `covs_svm_between`, the bootstrap runs on
  images residualised on all subjects, as `prep_3d`'s all-subject model.

**Benchmark against LaBGAScore's TDT script** (`LaBGAScore_decoding_SVM_between_subjects`,
libsvm on a precomputed kernel), proj_eBPT_Yoni model_1, HC (50) vs CLBP (145), infl 4 >
infl 2, 5000 permutations, 2026-12-21:

| run | AUC | permutation p | time |
|---|---|---|---|
| TDT, C = 1 | 0.586 | 0.103 | 4 min |
| TDT, nested C | 0.585 | 0.262 | 4.5 min |
| engine v9.0, C = 1, TDT's folds | 0.590 | 0.065 | 10.6 min |
| engine v9.0, nested C, TDT's folds | 0.578 | 0.097 | 186 min |
| engine v9.0, nested C, its own folds | 0.635 | 0.009 | 200 min |
| engine v9.0, voxels z-scored, C = 1 | 0.600 | 0.033 | 12.5 min |
| searchlight, 5000 permutations | TDT (SVM per sphere): ~18 days projected; engine (ridge): 9.5 min | | |

The fold split moved the AUC more (0.58-0.64) than the pipeline or C did, hence repeated
CV by default; the Gram core (v9.1) then made the engine as fast as TDT's kernel. The TDT
script is LEGACY from 2026-12: kept for reproducing earlier analyses (DISCOVERIE, CFS),
not developed further. Its scaling sees the test subjects, it has no class weights, one
split and no weight-map inference.

**Reference run**, proj_eBPT_Yoni model_1 (2026-12-22, v9.2; GM mask, 62,664 voxels, raw,
`'auto'`, 10 repeats, 5000 permutations; 22 min): AUC 0.651 (DeLong CI 0.560-0.742),
permutation p = 0.0028, balanced accuracy 61.1% (sensitivity 84.1, specificity 38.0);
the training subjects were separable, C tuned in 2 of 50 folds. Searchlight: TFCE FWE
350 voxels (6 clusters, max AUC 0.76), TFCE FDR 6,795. `c2b` bootstrap (7 min): 0.6% of
voxels at the p floor, none at FDR q < .05.

## Site harmonisation with ComBat

`a2_set_default_options` carries three independent switches for *where* ComBat is applied, all
`false` by default. They are mutually exclusive in practice — pick one:

| Option | Harmonises | Applied in |
|---|---|---|
| `docombat` | the **raw** condition images, before scaling and before contrasts | `prep_2` |
| `docombat_conditions` | the **scaled** condition images (`DATA_OBJ`/`DATA_OBJsc`), before contrasts | `prep_3` |
| `docombat_contrasts` | the **contrast** images, after they are formed | `prep_3` |

Shared settings: `combat_batch` (site column, e.g. `'center'`), `combat_mod` (effects to
**preserve**, e.g. `{'group'}`), `combat_ref_batch` (harmonise towards one site rather than the
grand mean), `combat_parametric`, and `combat_prescale_sites`.

Two things worth knowing before choosing:

**Harmonising conditions is generally preferable to harmonising contrasts.** ComBat estimates site
location and scale per feature; on condition images it sees twice the observations and a simpler
signal, whereas on a contrast it must model the site effect in a difference where the two halves'
site effects have already partly cancelled.

**`combat_mod = {'group'}` preserves the group effect, which makes it unsafe for decoding.** It is
correct for a group-difference GLM, but telling ComBat to protect the very variable a classifier
will then predict leaks labels into the features. For decoding, harmonise label-blind
(`combat_mod = {}`) and do it inside the cross-validation structure — see
`LaBGAScore_decoding_SVM_between_subjects.m` (legacy since 2026-12), which does exactly that.
`prep_3d` does not run ComBat itself; it can read ComBat-harmonised contrast objects, and
regresses nuisance variables out inside each fold (`covs_svm_between`).

Per-image z-scoring (`myscaling_glm = 'scaled'`) removes each subject's global signal scale, which
is often the largest single site difference, so it does part of ComBat's job before ComBat runs.
Expect the scaling choice to affect results at least as much as the ComBat placement does.

## Script reference

### Group 1

| Script                                       | Role                                                                                                                                                                                                                                                                                                                                                                                               |
| -------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `a_set_up_paths_always_run_first.m`        | Must run first (directly or via another script calling it). Verifies/creates`rootdir`/`DSGN` via LaBGAScore functions, calls `a2_set_default_options`, ensures CanlabCore/CanlabPrivate/CANlab_help_examples/canlab_single_trials are cloned and on path, builds the standard `secondlevel/model_x` subdirectory tree, defines the `printhdr`/`printstr` helpers used everywhere else. |
| `a2_set_default_options.m`                 | All default options for every Group 2 script, in one file, organized by capitalized`%%` section per script (see above). Auto-called by `a_set_up_paths_always_run_first.m`; rarely run standalone.                                                                                                                                                                                             |
| `prep_1_set_conditions_contrasts_colors.m` | Defines`DAT.conditions` (with file-location wildcards for `prep_2` to use), `DAT.contrasts`/`contrastnames` (within-person contrast matrix), and `DAT.colors`/`contrastcolors`. Saves `image_names_and_setup.mat`. Study-specific by design — see [workflow step 3](#per-study-workflow) — the checked-in version is one worked example, not a generic template.                            |
| `prep_1b_prep_behavioral_data.m`           | Optional. Reads BIDS`phenotype/*.tsv` files, builds/z-scores behavioral variables, stores raw tables in `DAT.BEHAVIOR`, and builds `DAT.BETWEENPERSON.group` (single group vector, 1/-1 coded) and/or per-condition/per-contrast covariate tables in `DAT.BETWEENPERSON.conditions`/`.contrasts`. Study-specific by design — see [workflow step 3](#per-study-workflow).                   |

### Group 2

Always copied in alongside Group 1: `prep_2_load_image_data_and_save.m`, `prep_3_calc_univariate_contrast_maps_and_save.m`. The remaining 17 are added per model as needed.

| Script                                                 | Category         | Role                                                                                                                                                                                                                                                                                                                                                       | Key options (in`a2_set_default_options.m`)                                                                                                                                                                                                                                                                                                                                                                                                      |
| ------------------------------------------------------ | ---------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `prep_2_load_image_data_and_save.m`                  | `prep_`        | Loads first-level beta/con images per`DAT.conditions`/wildcards into `fmri_data_st` objects, runs QC and z-scoring, saves `data_objects*.mat`, publishes an HTML report.                                                                                                                                                                             | `dofullplot`, `omit_histograms`, `dozipimages`, `maskname_brain`, `subjs2exclude_data`                                                                                                                                                                                                                                                                                                                                                  |
| `prep_3_calc_univariate_contrast_maps_and_save.m`    | `prep_`        | Computes`DATA_OBJ_CON*` from `prep_2`'s condition objects per `DAT.contrasts`, l2norm-rescales, QC, saves `contrast_data_objects.mat`.                                                                                                                                                                                                             | (shares the`prep_2` section above)                                                                                                                                                                                                                                                                                                                                                                                                              |
| `prep_3a_run_second_level_regression_and_save.m`     | `prep_`        | Group-level regression per condition/contrast: voxelwise (`regress()`, optionally robust/TFCE — see the TFCE note below) or parcelwise (`robfit_parcelwise()`, atlas-defined parcels). Optional Bayes Factor conversion, ROI-average extraction, neurotransmitter-map similarity, and MVPA regression of covariates from between-subject brain data.                             | `maskname_glm`, `atlasname_glm`/`atlas_granularity`, `myscaling_glm`, `design_matrix_type`, `dorobust`, `dorobfit_parcelwise` (+ `csf_wm_covs`, `remove_outliers`), `doBayes`, `doTFCE` (+ perm/sidedness/tail), `doroi_analysis` (+ `roi_names`/`roi_modelname`/`roi_set_name`), `doneurotransmitter_maps`, `domvpa_reg_cov` (+ algorithm/holdout/folds), **`mvpa_engine`** (`tuned_nested` **default** since 2026-10-05, was `legacy` — the inner-CV design, which dominates the result), **`domask_mvpa_reg_cov`** (default true; MVPA must mask the FEATURES, unlike the univariate path), **`tuned_seed_mvpa_reg_cov`** (inner-fold seed, separate from `cv_seed_mvpa_reg_cov` which seeds the outer partition; both now fixed integers, not `[]`), `grid_mvpa_reg_cov`/`inner_k_mvpa_reg_cov`, `cv_strata_mvpa_reg_cov` (**required** by `tuned_nested`), `nboot_mvpa_reg_cov`/`nstab_mvpa_reg_cov` (`predictive_model` only). All seventeen are in `a2` as a coupled recommended SET — see [above](#mvpa-on-a-covariate-engines-masking-and-pattern-inference)                                                       |
| `c2a_second_level_regression.m`                      | lettered (`c`) | Displays/thresholds`prep_3a` results (FDR-q via CanlabCore's `FDR.m`, i.e. plain Benjamini-Hochberg; uncorrected-p, extent, Bayes Factor thresholds). Also carries the PATTERN INFERENCE for MVPA-on-covariates — bootstrap and stability selection — which lives here rather than in `prep_3a` because it is only worth paying for once `prep_3a`'s permutation test says the model beats chance. Since v8.6 (2026-12-03) its region objects, region tables and TFCE thresholded images go to their own `c2a_regions_<prep_3a results file>.mat`, and the MVPA bootstrap to `c2a_mvpa_bootstrap_<...>.mat`; before, both were appended to `prep_3a`'s files and lost on any later `prep_3a` run.                                                                                                                                                                                       | `save_figures_glm`, `q_threshold_glm`, `p_threshold_glm`, `k_threshold_glm`, `BF_threshold_glm`, `dobootstrap_mvpa_reg_cov` (+ boot_n/parallel/cons2boot), **`dostabilityselection_mvpa_reg_cov`** (`'auto'` default, v9.2: only when the bootstrap collapses; `true`/`false`), `q_threshold_mvpa_reg_cov`, `k_threshold_mvpa_reg_cov`, **`mvpa_engine`** (EXCLUSIVE — selects which bootstrap runs, never both; must MATCH the engine `prep_3a` ran. `tuned_nested` (the default since 2026-10-05) and `predictive_model` share one path: both bootstrap the `@predictive_model` object `prep_3a` saved on `mvpa_stats.pm`, which for `tuned_nested` is the full-data refit at the modal tuned hyperparameter — no refit, no hyperparameter guessing. `legacy` instead re-runs `predict()` at its own default shrinkage, unregularised PCR for `cv_lassopcr`, so it is not the way to bootstrap a tuned fit; a tuned result with no `.pm` now errors rather than being quietly rebuilt with `estimateparam`), **`nstab_mvpa_reg_cov`** (bootstrap columns used; empty or ≤ 0 = all), **`stab_threshold_mvpa_reg_cov`** (0.9, must exceed 0.5), **`stab_EV_mvpa_reg_cov`** (false-selection budget), **`stab_k_mvpa_reg_cov`** (leave EMPTY to derive k from the Meinshausen-Buhlmann bound — the class default of 2000 controls nothing at brain scale)                                                                                                                                                                                                                 |
| `prep_3c_run_SVMs_on_contrasts_masked.m`             | `prep_`        | Within-subject linear SVM per contrast (masked; one image per subject per condition). Default engine `predictive_model` since v9.0: subject-grouped folds stratified on `DAT.BETWEENPERSON.group`, nested C tuning, forced-choice accuracy with binomial CI, permutation test of the whole procedure; saves the full-data model for `c2`. Legacy engines `oofmridataobj`/`predict` kept to reproduce older results. See [below](#within-subject-svm-engine-inference-and-benchmark). | `ml_method_svm` (`predictive_model` default), `tune_C_svm`, `inner_k_svm`, `nfolds_svm`, `repeat_folds_svm`, `cv_seed_svm`, `nperm_svm`, `parallelstr_svm`, `maskname_svm`, `myscaling_svm`, `dosavesvmstats`; legacy engines only: `holdout_set_method_svm`/`holdout_set_type_svm`, `dobootstrap_svm` (+ boot_n/cons2boot), `dostabilityselection_svm` (+ boot_n_ss/cons2ss/k_ss/threshold_ss; legacy engines only for `true`, v9.2); both engines: `dosearchlight_svm` (+ `searchlight_radius_svm`, `cons2searchlight_svm`; `searchlight_alpha_svm` for `predictive_model`, v9.1) |
| `c2_SVM_contrasts_masked.m`                          | lettered (`c`) | Reports `prep_3c` results: forced choice, two-choice ROC, cross-classification across contrasts. For the `predictive_model` engine also the weight-map inference: bootstrap of the saved full-data model with whole subjects resampled, and stability selection from the bootstrap weights, saved to `c2_svm_bootstrap_<prep_3c results file>.mat`; searchlight forced choice at TFCE and voxel-level FWE .05 (v9.1), regions saved to `c2_svm_searchlight_regions_<prep_3c results file>.mat`. Atlas-based region labels; uses `LaBGAScore_atlas_binary_mask_from_atlas.m`-generated masks when a custom atlas is specified. | `save_figures_svm`, `q_threshold_svm`, `p_threshold_svm`, `k_threshold_svm`, `atlasname_svm`, `dobootstrap_svm` (+ `boot_n_svm`, `cons2boot_svm`, `boot_seed_svm`), `dostabilityselection_svm` (`'auto'` default, v9.2: only when the bootstrap collapses; + `stab_threshold_svm`, `stab_EV_svm`, `stab_k_svm`), `dosearchlight_svm` (+ `cons2searchlight_svm`) |
| `prep_3d_run_SVM_betweenperson_contrasts.m`          | `prep_`        | Between-person linear SVM: two groups from `DAT.BETWEENPERSON`, one contrast or condition image per subject (v9.0, replaces the retired `prep_3e`). Stratified, repeated folds; C `'auto'`; class weighting; AUC with DeLong CI; permutation test of the whole procedure; optional in-fold nuisance residualisation, site-defined folds and ridge searchlight; saves the all-subject model for `c2b`. See [Between-person SVM](#between-person-svm-engine-nuisance-variables-and-benchmark). | `*_svm_between` options |
| `c2b_SVM_betweenperson_contrasts.m`                  | lettered (`c`) | Reports `prep_3d` results and carries its pattern inference: subject bootstrap of the all-subject model, `'auto'` stability selection, FDR / uncorrected maps, searchlight TFCE / FWE maps with region tables. | `dobootstrap_svm_between`, `boot_n_svm_between`, `dostabilityselection_svm_between`, `q_/p_/k_threshold_svm_between`, `tfce_correction_svm_between` |
| `prep_3f_create_fmri_data_single_trial_object.m`     | `prep_`        | Builds a single-trial`fmri_data_st` object from single-trial con images produced by `LaBGAScore_firstlevel_s2_fit_model.m`, attaching per-trial ratings and VIF-based outlier flags.                                                                                                                                                                   | `cons2exclude_dat_st`, `behav_outcome_dat_st`, `subj_identifier_dat_st`, `cond_identifier_dat_st`, `group_identifier_dat_st` (optional), `vif_threshold_dat_st`                                                                                                                                                                                                                                                                       |
| `prep_3g_create_fmri_data_runwise_contrast_object.m` | `prep_`        | Builds an`fmri_data_st` object of runwise contrasts from condition betas, attaching runwise phenotype metadata read from a CSV in the BIDS subdataset.                                                                                                                                                                                                   | `phenofile_dat_rw`, `cons2include_dat_rw`, `behav_outcome_dat_rw`, `subj_identifier_dat_rw`, `run_included_dat_rw`, `group_identifier_dat_rw` (optional)                                                                                                                                                                                                                                                                              |
| `c2f_run_MVPA_regression_single_trial.m`             | lettered (`c`) | MVPA regression (default cross-validated PCR) predicting a continuous outcome from the`prep_3f_` single-trial object; optional bootstrapping, permutation testing, and source reconstruction ("structure coefficients").                                                                                                                                 | `ml_method_mvpa_reg_st`, `algorithm_mvpa_reg_st`, `holdout_set_method_mvpa_reg_st`, `nfolds_mvpa_reg_st`, `zscore_outcome_mvpa_reg_st`, `maskname_mvpa_reg_st`, `myscaling_mvpa_reg_st`, `dobootstrap_mvpa_reg_st` (+ boot_n/parallel), `doperm_mvpa_reg_st` (+ perm_n/sidedness), `dosourcerecon_mvpa_reg_st` (+ perm variant), `q_threshold_mvpa_reg_st`, `k_threshold_mvpa_reg_st`, `domultilevel_mvpa_reg_st` (WIP) |
| `c2g_run_multivariate_mediation_single_trial.m`      | lettered (`c`) | Multivariate (PDM) mediation analysis on a continuous outcome, on the`prep_3f_` single-trial object.                                                                                                                                                                                                                                                     | `save_figures_pdm`, `zscore_outcome_pdm`, `maskname_pdm`, `myscaling_pdm`, `nPDM`, `dobootstrap_pdm` (+ boot_n/k_threshold), `dosourcerecon_pdm`, `dosavepdmstats`                                                                                                                                                                                                                                                                |
| `c2h_run_multivariate_mediation.m`                   | lettered (`c`) | Single-level multivariate (PDM) mediation on second-level CONTRAST images: does a brain pattern mediate the effect of a between-person X (group, from `DAT.BETWEENPERSON.group`) on a between-person outcome Y? The single-level counterpart of `c2g_`, and unlike `c2g_` it needs no `prep_` step of its own — contrast images are already part of the standard pipeline, so it reads what `prep_3` saved and the design `prep_1b` built. Y is resolved in order from a column of `DAT.BETWEENPERSON.contrasts{c}`, a field of `DAT.BETWEENPERSON`, then `BIDS/phenotype.csv`; the first two are aligned to image order by construction, the third relies on row order. `maskname_pdm` masks the mediator BEFORE the PDM, because the mask defines the feature space the components are estimated in — an analysis decision here, not a display one. | `myscaling_pdm` selects the same object `myscaling_glm` does in `prep_3a`, so the mediation runs on the images its GLM ran on |
| `c2i_dice_conjunction.m`                             | lettered (`c`) | Signed Dice and conjunction of two voxel-wise t-maps over a range of thresholds (uncorrected p, FDR q, TFCE p_FWE and PROPORTIONAL: the top x% of voxels by \|t\| in each map, which removes the dependence of Dice on the two maps' power, e.g. unequal group sizes), via LaBGAScore's `LaBGAScore_dice_conjunction` and CanlabCore's `@statistic_image/conjunction`. Mode `within_groups` fits the contrast within each of two groups of one model, in one cell-means GLM with covariates centred at the WHOLE-SAMPLE mean (so both maps share a reference point), plus a one-sample TFCE per group on covariate-adjusted images; mode `vs_reference` (v1.2) takes two groups each against a shared reference group of one model (e.g. two patient groups vs healthy controls; TFCE per group-vs-reference slope) and reports the CONJUNCTION ONLY, since the shared reference correlates the two maps and inflates Dice; mode `two_results` takes one image from each of two `prep_3a` results files. Dice describes similarity (no p-value); a conjunction voxel is significant, with the same sign, in both maps (conjunction null). Writes `dice_conjunction_<scaling>[_<dc_suffix>].mat`, a Dice CSV per contrast and +1/-1 conjunction NIfTIs. | `atlasname_glm`/`atlas_granularity` label the conjunction region tables as in c2a (since v1.1); `dc_mode`, `dc_cons`, `dc_group_var`/`_levels`/`_labels`, `dc_ref_level`/`dc_ref_label` (vs_reference), `dc_covs`, `dc_results_files`, `dc_image_idx`, `dc_labels`, `dc_p_unc`, `dc_q_fdr`, `dc_p_fwe`, `dc_prop`, `dc_report`, `dc_suffix`, `dc_outdir`; also `myscaling_glm`, `maskname_glm`, `dorobust`, `doTFCE`, `perm_n_tfce`, `tfce_seed`, `tfce_sidedness` |
| `prep_4_apply_signatures_and_save.m`                 | `prep_`        | Applies selected CANlab signature patterns (e.g. NPS, SIIPS1) to conditions and contrasts via`apply_all_signatures`, saving results into `DAT.SIG_conditions`/`DAT.SIG_contrasts`; computes NPS subregion responses when `nps`/`'all'` is among the selected signatures. Appends to `image_names_and_setup.mat` (`git annex unannex` first). | `myscaling_sigs`, `similarity_metric_sigs`, `keyword_sigs`                                                                                                                                                                                                                                                                                                                                                                                  |
| `d_signature_responses_generic.m`                    | lettered (`d`) | Plots and tests significance of signature responses from`prep_4_`, for individual signatures or groups, via `plugin_signature_condition_contrast_plot`.                                                                                                                                                                                                | `signatures_to_plot` (shared with `d10`)                                                                                                                                                                                                                                                                                                                                                                                                      |
| `d10_signature_riverplots.m`                         | lettered (`d`) | Cosine-similarity riverplots of signature responses vs. conditions/contrasts. Unlike`d_signature_responses_generic.m`, only works on signature *groups* as defined by `load_image_set`, not individual signatures.                                                                                                                                   | `signatures_to_plot` (shared with `d`)                                                                                                                                                                                                                                                                                                                                                                                                        |
| `h_signature_responses_group_diff.m`                 | lettered (`h`) | Two-sample t-test per contrast on signature responses (one figure per contrast, loops over signatures), optionally repeated adjusted for covariates named in `adjust_for_covs`. Corrects across the signature family with the methods listed in `corrections_i_want` (**BH, Storey and `adaptiveFDR` by default** since 2026-10-02, matching the correction set `prep_3a` writes into its ROI table; `BKY` and the FWER `holmSidak` are opt-in), and writes a summary table — per-signature means, difference, t, Cohen's d, every requested correction, and **`pi0_unadj`/`storey_reliable_unadj`** so the Storey column can be judged from the `.csv` alone — to `.csv` and `.mat`, plus violin panels of the unadjusted and adjusted responses. **Also contains a live NPS-subregion decomposition section**, gated on `do_nps_subregions` (default **false**): the decomposition is only warranted when NPS is significant *unadjusted* in the first pass, so it belongs in a second run of this same script — conventionally a study copy named `<prefix>_s9a_h1_NPS_decomposition` — with `subsets_i_want = {'NPSpos','NPSneg'}`, `sig_results_tag = '_NPSdecomp'` and the flag set true. When it is skipped the script prints NPS's unadjusted p, says whether the decomposition is warranted, and lists those three settings. (An earlier version of this row said the subregion code was "commented out" — it is not, and four commented-out drafts that made it look that way were deleted on 2026-10-02.) Group membership from`DAT.BETWEENPERSON.group` or the condition/contrast-specific fields set in `prep_1b_prep_behavioral_data.m`. Requires `prep_1b` to have been run with a real group variable.      | Reuses`keyword_sigs`/`myscaling_sigs`/`similarity_metric_sigs` from the `prep_4` section — no dedicated section (see [above](#a2_set_default_optionsm-and-the-capitalization-convention))                                                                                                                                                                                                                                                 |
| `e1_corr_patterns.m`                                 | lettered (`e`) | Pairwise searchlight correlation maps between all condition or contrast images, optionally masked/restricted to an atlas, via `plugin_searchlight_correlation`. `corr_level_corr = 'group'` (default) correlates the group-mean images (descriptive, thresholded on r); `'within'` correlates within each subject and tests the Fisher-z maps across subjects (FDR). Since v1.3; earlier versions called CanlabCore's `searchlight_correlation()`, which used subject 1's images only. Independent of `prep_4`/signatures. | `r_threshold_corr`, `corr_type`, `corr_level_corr`, `searchlight_radius_corr`, `q_threshold_corr` |

## What you need on the MATLAB path

None of these dependencies is vendored, and none is installed by a package manager —
clone each one and put it on the path before running anything. `a_set_up_paths_always_run_first`
clones and adds four of them if they are missing (CanlabCore, CanlabPrivate,
CANlab_help_examples, canlab_single_trials); the rest are on you.

The table is **derived from [`DEPENDENCIES.md`](DEPENDENCIES.md)**, which is generated by
static analysis of the 23 documented scripts — so it reflects what the code actually calls,
not what someone remembered to write down. Regenerate both when the documented set changes.

| Repository | Needed for | Call edges |
|---|---|---:|
| **CanlabCore** | everything — the `fmri_data`/`statistic_image`/`atlas` object model the whole framework is built on | 170 |
| **LaBGAScore** | directory setup, first-level `DSGN`, atlas/ROI masks, TFCE, parallel pool, region tables — see [below](#the-labgascore-dependency) | 25 |
| **ooFmriDataObjML** | `prep_3c_run_SVMs_on_contrasts_masked`, `c2f_run_MVPA_regression_single_trial` (only with the legacy `ml_method_svm = 'oofmridataobj'`) | 15 |
| **canlab_single_trials** | `prep_2`, `prep_3f`, `prep_3g` — the `fmri_data_st` subclass | 4 |
| **MediationToolbox** | the two PDM mediation scripts, `c2g_` and `c2h_` | 3 |
| **SPM12** | `prep_2` (image reading); should be FIRST on the path | 3 |
| **ComBatHarmonization** | `prep_2` and `prep_3`, only when a ComBat switch is on — see [Site harmonisation with ComBat](#site-harmonisation-with-combat) | 2 |
| **MasksPrivate**, **Neuroimaging_Pattern_Masks** | `prep_4_apply_signatures_and_save` — the signature patterns themselves | 1 each |
| **CanlabPrivate** | cloned by `a_set_up_paths_...`; no direct call edge from the documented 23, but several CanlabCore paths reach into it | — |

A script only needs the dependencies of the analyses you actually run: a model that does no
mediation needs no MediationToolbox, and a model with every ComBat switch off needs no
ComBatHarmonization. The per-script rows in `DEPENDENCIES.md` say which is which.

`DEPENDENCIES.md` also records, per call, how confidently the name was resolved
(`resolved` / `ambiguous` / `dotcall` / `dynamic` / `unparseable`). Read the caveat count in
its summary table before treating any row as exhaustive — MATLAB makes some of this
genuinely undecidable, and the tooling reports that rather than guessing.

## The `LaBGAScore` dependency

Several Group 1/2 scripts call into a separate sibling repo, **LaBGAScore** (local path `/data/master_github_repos/LaBGAScore` in this environment; upstream `github.com/labgas/LaBGAScore`), for study-specific setup that lives outside this repo:

| Function/script                                  | Called from                                                                                           | Purpose                                                                                                                                                          |
| ------------------------------------------------ | ----------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `LaBGAScore_prep_s0_define_directories`        | `a_set_up_paths_always_run_first.m`                                                                 | Defines`rootdir`, `githubrootdir`, `codedir`, `BIDSdir`, `spmrootdir`, etc. for the current study.                                                     |
| `LaBGAScore_firstlevel_s1_options_dsgn_struct` | `a_set_up_paths_always_run_first.m`                                                                 | Builds the first-level`DSGN` struct (model/condition definitions) this framework reads `DSGN.modeldir`/`DSGN.conditions`/`DSGN.contrastnames` from.      |
| `LaBGAScore_firstlevel_s2_fit_model.m`         | (upstream of`prep_3f_...`, not called by it)                                                        | Fits first-level models and produces the single-trial con images`prep_3f_create_fmri_data_single_trial_object.m` consumes.                                     |
| `LaBGAScore_atlas_binary_mask_from_atlas.m`    | referenced by`atlasname_glm`/`atlasname_svm` options in `a2_set_default_options.m`              | Generates custom`.mat` atlas/mask objects (`combined_atlas` variable) usable as `atlasname_glm`/`atlasname_svm`/`e1_corr_patterns.m`'s masking option. |
| `LaBGAScore_atlas_rois_from_atlas.m`           | referenced by`roi_names`/`roi_modelname`/`roi_set_name` options in `a2_set_default_options.m` | Generates the per-ROI atlas objects `prep_3a` extracts ROI averages from. **Must be run first**, from the superdataset root: `prep_3a` loads `<maskdir>/<roi_modelname>_rois_<roi_set_name>.mat` and does not create it. `roi_modelname` is only a filename prefix — the file is loaded from the maskdir of the model being run, so reusing a set across models means copying the `.mat`. |

Three further LaBGAScore functions are called from these scripts and were missing from the
table above until the dependency tooling found them:

| Function                                        | Called from                                                                                          | Purpose                                                     |
| ----------------------------------------------- | ---------------------------------------------------------------------------------------------------- | ------------------------------------------------------------- |
| `plugin_set_figure_size.m`                    | 11 of the scripts above                                                                            | Sizes figures in inches for capture into a `publish()` report. Lived here until first level adopted it; a general-purpose figure helper belongs in the core repo, and the name was kept so none of its 144 call sites needed editing. |
| `LaBGAScore_smart_parallel_pool_setup.m`      | `c2a_second_level_regression.m`, `c2i_dice_conjunction.m`, `prep_3a_...`, `prep_3c_run_SVMs_on_contrasts_masked.m`, `prep_3d_run_SVM_betweenperson_contrasts.m` | Sets up the parallel pool before bootstrapping/permutation. |
| `group_tfce_from_subject_maps.m`              | `prep_3a_run_second_level_regression_and_save.m`                                                   | Group TFCE from subject-level maps.                         |
| `thresholded_fmri_data_from_statistic_image.m` | `prep_3a_run_second_level_regression_and_save.m`, `c2_SVM_contrasts_masked.m`                    | Thresholded `fmri_data` object from a `statistic_image`.  |
| `tfce_fwe_from_null.m`                        | `c2a_second_level_regression.m`                                                                    | Max-statistic FWE p-values from a saved TFCE permutation null, so runs saved before FWE existed can be corrected without re-permuting. |
| `LaBGAScore_region_table.m`                   | `c2a_second_level_regression.m`                                                                    | Region table vendored from CanlabCore's `@region/table`, with the clipping of large values removed. Upstream's `get_signed_max` ends with `maxZ = norminv(1 - 1E-12)` (= 7.0345) and clips **every** value above it, not only the infinities its comment describes, so any peak above 7.0345 is silently flattened. As of c2a v8.5 all five table branches use this copy. Before that only the TFCE branches did — the assumption being that t and BF maps stay under the ceiling, which they do not: model_2i's Bayes factor map reaches 2·ln(BF) = 107 and its t-map |t| = 14.8. Peak column only; no inference was affected. |
| `LaBGAScore_region_table_safe.m`              | `c2a_second_level_regression.m`                                                                    | Wrapper guaranteeing three outputs, so a contrast with nothing displayable does not abort the whole report. |
| `LaBGAScore_bf_regression.m`                  | `prep_3a_run_second_level_regression_and_save.m`                                                   | Bayes factor maps (`doBayes`) since prep_3a v9.6: JZS Bayes factor per regressor with its effective n from the design. `estimateBayesFactor(t,'t')`, used before, applies a one-sample test with all N to every regressor and overstates the evidence for H0 of a group effect. |
| `LaBGAScore_dice_conjunction.m`               | `c2i_dice_conjunction.m`                                                                           | Signed Dice (positive, negative, both) and CanlabCore conjunction of two t-maps at every threshold; checks that the conjunction's voxel count equals the signed overlap. |

This is intentionally a high-level summary — LaBGAScore's own internals are out of scope here. For them, see LaBGAScore's [`firstlevel/README.md`](https://github.com/labgas/LaBGAScore/blob/main/firstlevel/README.md), the reference guide for the first-level chain that produces the `DSGN` struct and the con images these scripts consume (and [`firstlevel/README_phMRI.md`](https://github.com/labgas/LaBGAScore/blob/main/firstlevel/README_phMRI.md) for the pharmacological-challenge variant, which does not feed this framework).

One point from that guide matters directly here: the `con_000N` numbering that `DAT.functional_wildcard` hardcodes in `prep_1_set_conditions_contrasts_colors.m` is fixed by the **order of `DSGN.contrasts`** in the first-level script. Inserting or reordering a first-level contrast silently remaps every analysis in this repo onto different images — no error, just different results. If the first-level contrast list changes, re-check `DAT.functional_wildcard` and `DAT.conditions`.

## Dependency and provenance documentation

[`DEPENDENCIES.md`](DEPENDENCIES.md) documents what each script calls and which repository
each of those lives in. It covers the **21 scripts listed above** (4 Group 1 + 17
Group 2) plus the six `mvpa_reg_cov_*` helpers they call, so 27 files in all — the
set LaBGAS actively uses and maintains — not the ~113 scripts in this
folder, the rest of which are generic CANlab machinery LaBGAS does not document.

That file, along with `dependencies.tsv` and `dependencies.yml`, is **generated** by
`LaBGAScore_dep_report` (in LaBGAScore's `clean/` folder) — regenerate rather than edit.

Because these templates are copied and renamed per study, the version of CanlabCore they
ran against is not recorded anywhere by default. LaBGAScore's `clean/LaBGAScore_prov_*`
tooling closes that gap:

- **Going forward** — publish with `LaBGAScore_prov_publish` instead of `publish`, or with
  `LaBGAScore_run_reports` / `labgascore_run_headless.sh`, which call it for you. The
  report gains a Provenance section naming the commit of every dependency the script
  reaches, plus the screen and figure dimensions it was produced at.
- **Looking back** — `LaBGAScore_prov_resolve_retrospective` reconstructs the same record
  from each artifact's embedded date and each clone's git reflog, covering the `.mat` files
  the `prep_` scripts write as well as the reports the others publish. It has been run over
  `proj_cfs` and `proj_discoverie`.

Two things follow for anyone editing these scripts:

- **`publish()` catches a script's error into the report and returns normally**, so a
  crashed run is indistinguishable from a successful one — no exception, exit status 0.
  Run these scripts through `labgascore_run_headless.sh` or `LaBGAScore_run_reports`
  (LaBGAScore `clean/`), which read the report back and fail on the error markup, and can
  assert that the expected `.mat` was actually written. Several silent failures in these
  templates were found only that way.
- **Figure sizing depends on how you run the script.** Headless — now the default —
  `publish` *prints* figures, so size is not limited by any screen. Interactively it
  *captures* them from the screen, so a figure larger than the X2go session is captured at
  display size; `plugin_set_figure_size` (LaBGAScore `figures/`) fits the request to the display, preserving aspect
  ratio. See the note in [`CLAUDE.md`](CLAUDE.md), and section 2 of
  [`LaBGAS_fMRI_analysis_workflow.md`](https://github.com/labgas/LaBGAScore/blob/main/LaBGAS_fMRI_analysis_workflow.md)
  for both routes and the X2go settings per screen.
- **Renaming a script per study is fine** — the tooling maps a study's renamed copy back
  onto the template it came from, by token overlap on the step designator.

See [`clean/README_provenance.md`](https://github.com/labgas/LaBGAScore/blob/main/clean/README_provenance.md)
for the full guide.

## Out of scope

This README documents only the 4 Group 1 + 19 Group 2 scripts listed above. The rest of `core_scripts_to_run_without_modifying/` and `b_copy_to_local_scripts_dir_and_modify/` — including the `z_batch_publish_*` orchestration scripts, all `plugin_*` internal helpers, and the many other `b1`/`c3`–`c5`/`d1`–`d15` (except `d10`)/`f2`/`g2`/`h1`–`h3`/`j1`/`k1`–`k2` scripts — is generic CANlab machinery LaBGAS does not currently document here. See `list_of_scripts_and_workflow.m` for the full menu and `a0_begin_here_readme.m` for the generic template's own walkthrough.

---

## A note on TFCE

`doTFCE` in `prep_3a_run_second_level_regression_and_save.m` runs **classic
threshold-free cluster enhancement** (Smith & Nichols 2009) through LaBGAScore's
`group_tfce_from_subject_maps`, with a sign-flip permutation null for
`'onesample'`, a label-exchange null for `'twosample'`, and a permutation of the
residuals with the predictor held fixed for `'regression'`. `prep_3a` v9.7 uses
`'regression'` for a custom design with an empty `DAT.BETWEENPERSON.group`, once per
non-nuisance column with all other columns as covariates (continuous or binary, so a
multi-group design dummy-coded against a reference gets one TFCE map per group;
`tfce_regression_stats_results{c}` is then a struct array, reported in turn by `c2a`
v8.9). Nuisance covariates, when supplied, are handled by Freedman-Lane. **A group
design with `nuisance_covs` is tested by the covariate-adjusted OLS t since
2026-12-16** (LaBGAScore's `group_tfce_from_subject_maps` runs `'twosample'` with
covariates as `'regression'`); before, its TFCE map was the unadjusted two-sample t,
so such results need a rerun. The
`'regression'` null was calibrated on simulated data: 5.0% rejections with no
covariate (200 datasets), 4.8% with a covariate correlated .5 with the predictor
(800), 100% for a true slope of .5 (200); details in the function header.

The searchlight of `prep_3c_run_SVMs_on_contrasts_masked.m` (v9.1,
`svm_contrasts_searchlight`) uses the same `tfce_volume` (H 2, E 0.5, 26-connectivity,
one-sided positive) on the t map of held-out predictions, with a sign-flip null; see
[Within-subject SVM](#within-subject-svm-engine-inference-and-benchmark). The legacy
path used classic TFCE via CanlabCore's `searchlight_disti_Lukas`.

**Sign.** A two-sided TFCE is `max(TFCE(+t), TFCE(-t))`, always >= 0. Since
2026-12-17 `group_tfce_from_subject_maps` returns the display map `tfce_dat` signed by
the observed t (positive = higher group code higher for `'twosample'`), so `prep_3a`
v9.8 and `c2a` v9.0 draw TFCE in two colour scales (positive dark red -> yellow,
negative dark blue -> cyan, as `LaBGAScore_brain_figure`) and split the region tables
into positive and negative effects. `c2a` v9.0 signs older results from the GLM t-map
of the same regressor. Before, every TFCE cluster was listed as positive.

**Reporting.** `prep_3a` computes TFCE and saves both an FDR- and an FWE-thresholded
object; `c2a` reports one of them, chosen with `tfce_correction` (`'fwe'` by default,
thresholded at `p_threshold_fwe`), and only the reported one gets montages and region
tables. `cons2tfce` restricts the computation to a subset of contrasts — worth using, since
the permutation null dominates `prep_3a`'s runtime.

**Do not put an extent threshold on TFCE.** `k_threshold_tfce` defaults to 0 and is
deliberately separate from `k_threshold_glm`: TFCE already integrates cluster extent into
the statistic, so a `k` on top of a voxelwise FWE correction corrects twice. In one
real analysis `k >= 50` removed every one of the 42 surviving voxels and reported an empty
map. Cluster-size distributions from TFCE tend to be strongly bimodal — in another, four
clusters held 91.5% of surviving voxels and the fifth was 29 voxels — so an extent
threshold buys almost nothing and can cost everything.

**Nuisance covariates must be declared.** `a2_set_default_options` defines `nuisance_covs = {}`,
so the default state is *unset*. `prep_3a` passes `X(:,wh_nuisance)` to the
permutation test only when `nuisance_covs` is set; leaving it unset silently runs the TFCE
with **no covariates at all**, even though the voxelwise GLM still adjusts for them, and
even though the report may look fine. Check `tfce_info.nuisance_rank` in the saved results:
it is the rank of the nuisance model, and **0 means nothing was controlled for**.

**Results produced before the 2026 LaBGAScore TFCE overhaul should be re-run.**
That work found the TFCE stack calling pTFCE — a different algorithm — with
mismatched arguments, and repaired both permutation schemes. The two-sample
null had been effectively degenerate (permuting the residuals and the group
labels by the same index changes nothing), and one-sample with covariates could
never reject, because the intercept sat in the nuisance design and
Freedman-Lane returned the effect of interest to every permuted dataset.
