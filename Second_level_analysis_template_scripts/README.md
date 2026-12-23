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
- [Multivariate models: shared principles](#multivariate-models-shared-principles)
- [Multivariate mediation (`c2g` and `c2h`)](#multivariate-mediation-c2g-and-c2h)
- [TFCE](#tfce)
- [Site harmonisation with ComBat](#site-harmonisation-with-combat)
- [Script reference](#script-reference)
- [What you need on the MATLAB path](#what-you-need-on-the-matlab-path)
- [The `LaBGAScore` dependency](#the-labgascore-dependency)
- [Dependency and provenance documentation](#dependency-and-provenance-documentation)
- [Out of scope](#out-of-scope)

Benchmarks, defects found, null calibrations and reference runs behind the defaults are in
[`VALIDATION.md`](VALIDATION.md); what not to break when editing the scripts is in
[`CLAUDE.md`](CLAUDE.md).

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

**Group 2 — core analysis scripts**, in `core_scripts_to_run_without_modifying/` (19 scripts, listed in full in the [script reference](#script-reference) below).

Both directories also contain many other scripts not covered here — see [Out of scope](#out-of-scope).

Not every script gets copied into every study's model folder: the 4 Group 1 scripts plus `prep_2_load_image_data_and_save.m` and `prep_3_calc_univariate_contrast_maps_and_save.m` are always needed (core setup and image/contrast loading, a prerequisite for everything else). The remaining 17 Group 2 scripts are added only as a given model's specific analyses require them.

## Per-study workflow

1. Copy the always-needed scripts (4 Group 1 + `prep_2` + `prep_3`) into `code/secondlevel/model_x/`, renamed per the convention above.
2. Edit the Group 1 copies substantively: `a_set_up_paths_always_run_first.m` (paths, calls `LaBGAScore_prep_s0_define_directories` + `LaBGAScore_firstlevel_s1_options_dsgn_struct`) and `a2_set_default_options.m` (all per-script defaults, in one place, capitalized-header convention explained [below](#a2_set_default_optionsm-and-the-capitalization-convention)).
3. Run `prep_1_set_conditions_contrasts_colors.m` (defines `DAT`), optionally `prep_1b_prep_behavioral_data.m` (attaches `DAT.BEHAVIOR`/`DAT.BETWEENPERSON` — required for group definitions). Unlike `a_set_up_paths_always_run_first.m` and `a2_set_default_options.m`, these two scripts are where the study's conditions, contrasts, colors, behavioral variables, and between-person groups are actually defined, so they typically need **extensive**, not light, study-specific editing — the checked-in versions are worked examples for one study's design, not templates to run with minor tweaks. Many more worked examples are available in LaBGAS's project folders on the KU Leuven server and in LaBGAS's GIN/GitHub repos.
4. Lightly edit the `prep_2`/`prep_3` copies' first section (the `a_set_up_paths_always_run_first` call).
5. Run `prep_2_load_image_data_and_save.m` → `prep_3_calc_univariate_contrast_maps_and_save.m`.
6. Copy in and run whichever further Group 2 scripts the model needs, lightly edited as above, in roughly this dependency order (the four multivariate analyses are described together under [Multivariate models](#multivariate-models-shared-principles)):
   - **Univariate GLM:** `prep_3a_run_second_level_regression_and_save.m` → `c2a_second_level_regression.m`
   - **Within-person SVM (conditions):** `prep_3c_run_SVMs_on_contrasts_masked.m` → `c2_SVM_contrasts_masked.m`
   - **Between-person SVM (groups):** `prep_3d_run_SVM_betweenperson_contrasts.m` → `c2b_SVM_betweenperson_contrasts.m`
   - **Signatures:** `prep_4_apply_signatures_and_save.m` → `d_signature_responses_generic.m` / `d10_signature_riverplots.m` / `h_signature_responses_group_diff.m`
   - **Searchlight correlation:** `e1_corr_patterns.m` (no `prep_4` dependency)
   - **Single-trial / runwise MVPA & mediation:** `prep_3f_create_st_object.m` or `prep_3g_create_fmri_data_runwise_contrast_object.m` → `c2f_run_MVPA_regression_st.m` / `c2g_run_mediation_st.m`. These additionally require single-trial con images already produced by `LaBGAScore_firstlevel_s2_fit_model.m` (first-level, not part of this repo).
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

A mask (`maskname_glm`, `maskname_svm`, `maskname_mvpa_reg_st`, `maskname_pdm`, `maskname_pdm_bp`) is brought into the space of
the data by `plugin_resample_mask_to_data` (in `core_scripts_to_run_without_modifying/`),
called by `prep_3a`, `c2a`, `prep_3c`, `prep_3d`, `c2f`, `c2g`, `c2h` and `c2i`. It resamples the mask whenever CanlabCore's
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

## Multivariate models: shared principles

Four analyses fit a multivariate model to brain images and ask whether it predicts
something out of sample. They differ in what is predicted from what, but since 2026-12
they are built to the **same principles**, so a result from one can be read like a result
from another:

| | MVPA on a covariate | Within-person SVM | Between-person SVM | Single-trial regression |
|---|---|---|---|---|
| scripts | `prep_3a` → `c2a` | `prep_3c` → `c2` | `prep_3d` → `c2b` | `prep_3f` → `c2f` |
| predicts | a continuous between-person variable | which of two conditions an image is | which of two groups a subject is in | a trial-wise rating |
| from | one image per subject | two images per subject | one image per subject | one image per trial |
| model | lasso-PCR (tuned) | linear SVM (L2) | linear SVM (L2), classes weighted | lasso-PCR (tuned) |
| primary metric | r (observed vs predicted) | forced choice | AUC with DeLong CI | r overall, within and between subjects |
| permutation | outcome shuffled | labels swapped within subjects | labels shuffled within folds | trials within subjects, subject means between them |
| searchlight | — | ridge, sign-flip null | ridge, label null | — |
| engine | `mvpa_reg_cov_tuned_nested` | `svm_contrasts_predictive_model` | `svm_betweenperson_predictive_model` | `mvpa_st_predictive_model` (v7) |

**The shared principles:**

1. **Folds are grouped and stratified.** All images of a subject are in the same fold;
   folds are balanced on the between-person group (and on any column you name), and
   seeded, so a rerun gives the same split.
2. **Tuning is nested.** The hyperparameter (lasso path step, SVM C) is chosen on inner
   folds rebuilt from the training subjects of each outer fold, so the test fold never
   informs it. For the SVMs, `'auto'` tunes only when the training images are not
   separable at C = 1; whole-brain images almost always are, and then C does not matter.
3. **The permutation test reruns the whole procedure**, tuning included, with the same
   folds. Its p-value is the test of "better than chance"; report it with the metric.
4. **One split is noisy.** The SVMs average decision values over 10 repeated splits by
   default; the others report one split, seeded.
5. **Two questions, two scripts.** The `prep_` script answers *does the model predict?*
   and saves the model refitted on all data. Only if it does is *which voxels?* worth the
   cost, and the `c` script answers that: a bootstrap of the saved model with whole
   subjects resampled, an FDR map of the bootstrap p-values, and stability selection
   when the bootstrap collapses (`'auto'`; see [below](#reading-the-bootstrap-and-stability-maps)).
6. **Masks are applied to the features before fitting**, through
   `plugin_resample_mask_to_data` (see [Masks](#masks-and-the-data-grid)): the mask
   defines what the model can use, not only what is displayed.
7. **Searchlights use closed-form ridge**, because permutation inference refits every
   sphere for every permutation. Maps are corrected by TFCE FWE (primary) and the voxel
   maximum; TFCE FDR is a secondary option.
8. **Nuisance variables are removed inside each fold**, coefficients from the training
   subjects only, where the design allows (between-person SVM, single-trial regression).

Measured support for each of these choices is in [`VALIDATION.md`](VALIDATION.md); what
not to break when editing the engines is in [`CLAUDE.md`](CLAUDE.md).

Each analysis below is described under the same headings: **question, cross-validation,
model and tuning, is it better than chance, which voxels, searchlight, key options**.

### MVPA on a covariate (`prep_3a` → `c2a`)

- **Question.** Does a brain pattern predict a continuous between-person design column
  (`domvpa_reg_cov`)? One image per subject (a condition or contrast).
- **Cross-validation.** Outer folds stratified on `cv_strata_mvpa_reg_cov` (**the one
  value a study must supply**: site, cohort or batch; the default engine errors without
  it), seeded by `cv_seed_mvpa_reg_cov`; inner folds (`inner_k_mvpa_reg_cov`, 4) rebuilt
  from each training set, seeded separately by `tuned_seed_mvpa_reg_cov`.
- **Model and tuning.** `mvpa_engine = 'tuned_nested'` (default since 2026-10-05) with
  `algorithm_mvpa_reg_cov = 'cv_lassopcr'` and `grid_mvpa_reg_cov = struct('lasso_num', 1:12)`.
  These defaults are a **set**: the grid field must be a hyperparameter of the chosen
  algorithm, under exactly that name:

  | `algorithm_mvpa_reg_cov` | `grid_mvpa_reg_cov` field | |
  |---|---|---|
  | `'cv_lassopcr'` | `lasso_num` | **default** |
  | `'cv_pcr'` | `numcomponents` | works |
  | `'linear_svr'`, `'lasso'`, `'ridge'` | `Lambda` | works (`fitrlinear`) |
  | `'svr'` | `BoxConstraint`, `Epsilon` or `KernelScale` | works, linear kernel only |

  Refused: `tree_regressor`, `rf_regressor`, `nnet_regressor`, `gp` (no weight per voxel,
  so no map). A mismatched grid (e.g. `cv_pcr` with `lasso_num`) is refused before
  fitting. `domask_mvpa_reg_cov` (default true) masks the features.
- **Is it better than chance?** `nperm_mvpa_reg_cov` permutations of the whole nested
  procedure. The default `0` is **not a reportable state**: without a null the
  correlation cannot be tested. Set it before reporting (the report prints a time
  estimate).
- **Which voxels?** `c2a`: `dobootstrap_mvpa_reg_cov` bootstraps the saved
  `@predictive_model`; `dostabilityselection_mvpa_reg_cov = 'auto'`. Needs CanlabCore
  `b531ca83` (2026-12-01) or later for seeded resampling; `c2a` refuses to seed on an
  older one.
- **Searchlight.** None.
- **Key options.** `mvpa_engine`, `algorithm_mvpa_reg_cov`, `grid_mvpa_reg_cov`,
  `cv_strata_mvpa_reg_cov`, `inner_k_mvpa_reg_cov`, `nperm_mvpa_reg_cov`, the two seeds;
  in `c2a` `dobootstrap_mvpa_reg_cov`, `boot_seed_mvpa_reg_cov`,
  `dostabilityselection_mvpa_reg_cov`, `stab_threshold_mvpa_reg_cov`, `stab_EV_mvpa_reg_cov`.
  `mvpa_engine` in `c2a` must match the engine `prep_3a` ran.

A model fitted before 2026-10-05 with the then-default `'legacy'` engine and a null MVPA
result may be reporting the engine rather than the data: refit it.

### Within-person SVM (`prep_3c` → `c2`)

- **Question.** Can a linear classifier tell the two sides of a within-subject contrast
  apart (one image per subject per condition)?
- **Cross-validation.** `nfolds_svm` (5) outer folds over subjects, stratified on
  `DAT.BETWEENPERSON.group` when it exists, seeded by `cv_seed_svm`; `repeat_folds_svm`
  (10) repeated splits with the decision values averaged.
- **Model and tuning.** Linear SVM, `ml_method_svm = 'predictive_model'` (default since
  v9.0; `'oofmridataobj'`/`'predict'` only reproduce older results). `tune_C_svm = 'auto'`:
  nested C (inner criterion: separation of the paired decision values) only where the
  training images are not separable at C = 1. The all-image model takes the median
  log10 C over the folds.
- **Is it better than chance?** Forced choice: the share of subjects whose + image scores
  above their − image, with binomial p and Clopper-Pearson CI; single-interval balanced
  accuracy and AUC are also reported. `nperm_svm` (1000; 5000 for publication)
  permutations swap labels within subjects and redo everything.
- **Which voxels?** `c2`: `dobootstrap_svm` (`boot_n_svm`, `cons2boot_svm`),
  `dostabilityselection_svm = 'auto'`; also two-choice ROC and cross-classification
  between contrasts.
- **Searchlight.** `dosearchlight_svm`: per sphere, ridge on the subjects' paired
  differences, forced choice per sphere; `nperm_svm` sign flips; TFCE FWE (primary),
  voxel-level FWE, TFCE FDR (`tfce_correction_svm = 'fdr'` in `c2`). Leave one subject
  out by default; `searchlight_cv_svm = 'kfold'` uses the whole-brain model's folds
  instead (v9.5): near-identical maps, about 4× the run time
  ([validation](VALIDATION.md#within-person-svm)). With a widespread effect TFCE merges into one cluster, so the
  voxel-level map is the one that localises.
- **Key options.** `ml_method_svm`, `maskname_svm`, `myscaling_svm`, `tune_C_svm`,
  `nfolds_svm`, `inner_k_svm`, `repeat_folds_svm`, `cv_seed_svm`, `nperm_svm`,
  `dosearchlight_svm` (+ `searchlight_radius_svm`, `searchlight_alpha_svm`,
  `searchlight_cv_svm`, `cons2searchlight_svm`); in `c2` the bootstrap, stability and
  threshold options.
- **Update mode.** `refit_from_saved_svm = true`, set in a study copy for one run and
  never in `a2`, brings results saved by an older `prep_3c` up to date without rerunning
  the cross-validation and permutations. A normal run never needs it.

### Between-person SVM (`prep_3d` → `c2b`)

- **Question.** Can a linear classifier tell two groups of subjects apart (e.g. patients
  vs controls, `DAT.BETWEENPERSON` coded 1 / −1) from one image per subject: a contrast
  (`mygroupnamefield_svm_between = 'contrasts'`, default) or a condition (`'conditions'`,
  which replaces the retired `prep_3e`)?
- **Cross-validation.** `nfolds_svm_between` (5) folds stratified on group and on any
  `cv_strata_svm_between` columns (e.g. site), seeded; `repeat_folds_svm_between` (10)
  repeated splits. `folds_var_svm_between` names a column that defines the folds instead
  (leave one site out).
- **Model and tuning.** Linear SVM, classes weighted equally
  (`balance_svm_between = true`); `tune_C_svm_between = 'auto'` with inner criterion AUC;
  median log10 C for the all-subject model.
- **Is it better than chance?** **AUC with DeLong CI** is the primary metric; balanced
  accuracy, sensitivity and specificity at threshold 0 are reported but the threshold is
  not calibrated. `nperm_svm_between` (1000; 5000 for publication) permutations shuffle
  labels within folds and redo everything.
- **Nuisance variables** (all off by default). `covs_svm_between` regresses
  `DAT.BETWEENPERSON` columns out of the images inside every fold (training subjects'
  coefficients; whole brain and searchlight). The report then prints a **nuisance
  benchmark**: how well the nuisance variables alone predict group, i.e. how much they
  could be doing the work. `myscaling_svm_between = 'zscorevoxels'` z-scores voxels
  across subjects.
- **Which voxels?** `c2b`: subject bootstrap of the all-subject model
  (`dobootstrap_svm_between`, `boot_n_svm_between`), `'auto'` stability selection, FDR
  and uncorrected maps with region tables.
- **Searchlight.** `dosearchlight_svm_between`: ridge per sphere on the whole-brain
  model's folds, AUC per sphere, label permutations within folds; TFCE FWE (primary),
  voxel-level FWE, TFCE FDR (`tfce_correction_svm_between`).
- **Key options.** All `*_svm_between` options in `a2`'s PREP_3D & C2B section.

LaBGAScore's TDT script `LaBGAScore_decoding_SVM_between_subjects` is legacy since
2026-12: use it only to reproduce earlier analyses (DISCOVERIE, CFS).

### Single-trial regression (`prep_3f` → `c2f`)

> **Rebuild objects made with `prep_3f` before v4.0.** v3.4 paired con images (sorted by
> name, so trial_10 before trial_2) with outcome rows in their own order, and its checks
> tested only the last row, so a trial's image could carry another trial's rating.
> v4.0 matches every trial explicitly and stops on any ambiguity
> ([details](VALIDATION.md#single-trial-regression)).

- **Question.** Does a brain pattern predict a trial-wise outcome (e.g. a pain rating)
  from single-trial images, and does it do so **within** subjects (trial to trial),
  **between** subjects (subject means), or both? The model is trained on all trials, so
  the two are reported separately.
- **The object (`prep_3f` v4.0).** One image per trial, from the first level's
  single-trial con images. The outcome comes from the events files (default) or a
  phenotype table. `baseline_conds_dat_st` names conditions that are not modelled as
  single trials (e.g. an implicit baseline): their mean per subject and each trial's
  outcome minus it become trial-table columns, which `outcome_column_mvpa_reg_st` can
  then predict instead.
- **Cross-validation.** `nfolds_mvpa_reg_st` (10) folds over subjects, all trials of a
  subject in one fold, balanced on the group column with `holdout_set_method_mvpa_reg_st
  = 'group'`; inner folds (4) rebuilt from the training subjects.
- **Model and tuning.** Lasso-PCR (`algorithm_mvpa_reg_st = 'lassopcr'`, tuned path step)
  or PCR (tuned number of components), computed from one trial-by-trial Gram matrix,
  identical to CanlabCore's `fit_lassopcr`/`fit_pcr`. These are the only two: the other
  `@predictive_model` regressors predicted no better, were 40–200× slower, and the
  fitrlinear-based ones are not reproducible ([benchmark](VALIDATION.md#single-trial-regression)).
  Trial-level nuisance variables
  (`covariates_mvpa_reg_st`, e.g. the stimulus level) are partialled out inside each
  fold, so the model predicts the outcome beyond them.
- **Is it better than chance?** r overall, mean within-subject r (Fisher z, t-test across
  subjects) and r of subject means, each with its own permutation null: trials shuffled
  within subjects (within), subject means shuffled (between), both (overall). Subjects
  without a within-subject r (constant outcome, e.g. all ratings 0) are left out of the
  within-subject mean and listed by ID.
- **Which voxels?** `c2f` itself: subject bootstrap of the all-trial model, `'auto'`
  stability selection, source reconstruction.
- **Searchlight.** None.
- **Subsets.** `group_subset_mvpa_reg_st` trains and tests on one group only (e.g.
  patients), with `'onesample'` folds. The object is reloaded from disk on every run,
  because `c2f` changes it in place (outcome column, mask, scaling, subset).
- **Key options.** `algorithm_mvpa_reg_st`, `nfolds_mvpa_reg_st`, `covariates_mvpa_reg_st`,
  `outcome_column_mvpa_reg_st`, `group_subset_mvpa_reg_st`, `doperm_mvpa_reg_st`,
  `dobootstrap_mvpa_reg_st`, `maskname_mvpa_reg_st`.

### Reading the bootstrap and stability maps

The bootstrap FDR map is the primary weight-map inference in every `c` script above.
Stability selection asks something stricter: is the voxel among the top k |weights| in
at least π of the resamples? With the defaults (π = 0.9, target false selections
E(V) = 1, k derived from both by the Meinshausen-Bühlmann bound) it allows about one
false voxel, a familywise-type criterion, where FDR allows 5% of the selected voxels. A
dense model spreads its weight over thousands of voxels, so expect far fewer stable than
FDR voxels.

Stability selection earns its place when the bootstrap **collapses**: strongly
regularised models give near-identical weights on every resample, nearly every voxel
sits at the p floor `2/(nboot+1)`, and FDR cannot rank them while |w| ranks still can.
Hence `'auto'`: it runs only when more than half the voxels are at the floor, and the
report says which case applies. Raise `stab_EV_*` for a more liberal map and report the
printed E(V) with it; the bound assumes subsampling at n/2 and these resamples are drawn
with replacement, so read E(V) as an order of magnitude.

Do not leave `stab_k_*` at CanlabCore's class default (k = 2000 or 10% of voxels,
π = 0.6): at brain scale that bounds E(V) in the hundreds or thousands, i.e. controls
nothing.


## Multivariate mediation (`c2g` and `c2h`)

Both scripts run CANlab's PDM (`multivariateMediation`, MediationToolbox): which brain
pattern M mediates the effect of a treatment X on an outcome Y?

| | `c2g_run_mediation_st` | `c2h_run_mediation_betweenperson` |
|---|---|---|
| level | within person (multilevel) | between person (single level) |
| X | the trial's condition, coded by `contrasts_pdm` | group (`DAT.BETWEENPERSON.group`) |
| M | single-trial image (`prep_3f` object) | the subject's contrast image (`prep_3`) |
| Y | the trial's outcome (`fmri_dat.Y`) | a between-person variable, `behav_outcome_pdm_bp` |
| options | `*_pdm` | `*_pdm_bp` (own names since v1.2, so the c2g defaults cannot switch c2h's bootstrap off) |

- **`contrasts_pdm`** defines X, one row per analysis: `{name, {conditions}, [X values]}`,
  e.g. `{'infl 4 vs infl 2', {'infl_4','infl_2'}, [1 -1]; 'infl 2-3-4 linear',
  {'infl_2','infl_3','infl_4'}, [-1 0 1]}`. Condition names must match the trial table
  exactly. Left empty, it takes the rows of `DAT.contrasts` with two weights of opposite
  sign whose conditions are trial conditions, and errors if there are none.
- **Rerun PDM results from `c2g` before v3.0.** v2.1 and earlier recoded X inside each
  condition's block of trials, so X was the same (−1) for every trial and the PDMs
  estimated nothing interpretable ([details](VALIDATION.md#multivariate-mediation)).
- **`c2h`** estimates min(20, `ncomp_pdm_bp`) PDMs and bootstraps the first
  `npdm_boot_pdm_bp` (3), plus the joint PDM; runs are seeded (`seed_pdm_bp`).

## TFCE

`doTFCE` in `prep_3a` runs classic threshold-free cluster enhancement (Smith & Nichols
2009) through LaBGAScore's `group_tfce_from_subject_maps`: a sign-flip null for
`'onesample'`, label exchange for `'twosample'`, and permutation of the residuals with
the predictor held fixed for `'regression'` (a custom design with an empty
`DAT.BETWEENPERSON.group`, once per non-nuisance column, all other columns as
covariates; `c2a` reports each in turn). Nuisance covariates are handled by
Freedman-Lane, and a group design with `nuisance_covs` is tested on the
covariate-adjusted t. The SVM searchlights use the same `tfce_volume` (H 2, E 0.5,
26-connectivity) on their own statistic maps.

- **Sign.** Two-sided TFCE is signed by the observed t: `prep_3a`/`c2a` draw positive
  and negative effects in two colour scales and split the region tables accordingly.
- **Reporting.** `prep_3a` saves an FDR- and an FWE-thresholded TFCE object; `c2a`
  reports one, chosen with `tfce_correction` (`'fwe'` default, at `p_threshold_fwe`).
  `cons2tfce` restricts TFCE to a subset of contrasts; the permutation null dominates
  `prep_3a`'s runtime.
- **Do not put an extent threshold on TFCE.** `k_threshold_tfce` defaults to 0 and is
  separate from `k_threshold_glm`: TFCE already integrates cluster extent, so a `k` on
  top corrects twice and can empty a map.
- **Nuisance covariates must be declared.** `nuisance_covs = {}` is the default; left
  unset, the TFCE runs with **no covariates**, although the voxelwise GLM still adjusts
  for them. `tfce_info.nuisance_rank` in the saved results is 0 when nothing was
  controlled for.
- **Rerun results produced before the 2026 LaBGAScore TFCE overhaul**, and group designs
  with `nuisance_covs` run before 2026-12-16: see [`VALIDATION.md`](VALIDATION.md#tfce)
  for what was wrong.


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
| `prep_3a_run_second_level_regression_and_save.m`     | `prep_`        | Group-level regression per condition/contrast: voxelwise (`regress()`, optionally robust/TFCE — see the TFCE note below) or parcelwise (`robfit_parcelwise()`, atlas-defined parcels). Optional Bayes Factor conversion, ROI-average extraction, neurotransmitter-map similarity, and MVPA regression of covariates from between-subject brain data.                             | `maskname_glm`, `atlasname_glm`/`atlas_granularity`, `myscaling_glm`, `design_matrix_type`, `dorobust`, `dorobfit_parcelwise` (+ `csf_wm_covs`, `remove_outliers`), `doBayes`, `doTFCE` (+ perm/sidedness/tail), `doroi_analysis` (+ `roi_names`/`roi_modelname`/`roi_set_name`), `doneurotransmitter_maps`, `domvpa_reg_cov` (+ algorithm/holdout/folds), **`mvpa_engine`** (`tuned_nested` **default** since 2026-10-05, was `legacy` — the inner-CV design, which dominates the result), **`domask_mvpa_reg_cov`** (default true; MVPA must mask the FEATURES, unlike the univariate path), **`tuned_seed_mvpa_reg_cov`** (inner-fold seed, separate from `cv_seed_mvpa_reg_cov` which seeds the outer partition; both now fixed integers, not `[]`), `grid_mvpa_reg_cov`/`inner_k_mvpa_reg_cov`, `cv_strata_mvpa_reg_cov` (**required** by `tuned_nested`), `nboot_mvpa_reg_cov`/`nstab_mvpa_reg_cov` (`predictive_model` only). A coupled recommended SET — see [MVPA on a covariate](#mvpa-on-a-covariate-prep_3a--c2a)                                                       |
| `c2a_second_level_regression.m`                      | lettered (`c`) | Displays/thresholds`prep_3a` results (FDR-q via CanlabCore's `FDR.m`, i.e. plain Benjamini-Hochberg; uncorrected-p, extent, Bayes Factor thresholds). Also carries the PATTERN INFERENCE for MVPA-on-covariates — bootstrap and stability selection — which lives here rather than in `prep_3a` because it is only worth paying for once `prep_3a`'s permutation test says the model beats chance. Since v8.6 (2026-12-03) its region objects, region tables and TFCE thresholded images go to their own `c2a_regions_<prep_3a results file>.mat`, and the MVPA bootstrap to `c2a_mvpa_bootstrap_<...>.mat`; before, both were appended to `prep_3a`'s files and lost on any later `prep_3a` run.                                                                                                                                                                                       | `save_figures_glm`, `q_threshold_glm`, `p_threshold_glm`, `k_threshold_glm`, `BF_threshold_glm`, `dobootstrap_mvpa_reg_cov` (+ boot_n/parallel/cons2boot), **`dostabilityselection_mvpa_reg_cov`** (`'auto'` default, v9.2: only when the bootstrap collapses; `true`/`false`), `q_threshold_mvpa_reg_cov`, `k_threshold_mvpa_reg_cov`, **`mvpa_engine`** (EXCLUSIVE — selects which bootstrap runs, never both; must MATCH the engine `prep_3a` ran. `tuned_nested` (the default since 2026-10-05) and `predictive_model` share one path: both bootstrap the `@predictive_model` object `prep_3a` saved on `mvpa_stats.pm`, which for `tuned_nested` is the full-data refit at the modal tuned hyperparameter — no refit, no hyperparameter guessing. `legacy` instead re-runs `predict()` at its own default shrinkage, unregularised PCR for `cv_lassopcr`, so it is not the way to bootstrap a tuned fit; a tuned result with no `.pm` now errors rather than being quietly rebuilt with `estimateparam`), **`nstab_mvpa_reg_cov`** (bootstrap columns used; empty or ≤ 0 = all), **`stab_threshold_mvpa_reg_cov`** (0.9, must exceed 0.5), **`stab_EV_mvpa_reg_cov`** (false-selection budget), **`stab_k_mvpa_reg_cov`** (leave EMPTY to derive k from the Meinshausen-Buhlmann bound — the class default of 2000 controls nothing at brain scale)                                                                                                                                                                                                                 |
| `prep_3c_run_SVMs_on_contrasts_masked.m`             | `prep_`        | Within-subject linear SVM per contrast (masked; one image per subject per condition). Default engine `predictive_model` since v9.0: subject-grouped folds stratified on `DAT.BETWEENPERSON.group`, nested C tuning, forced-choice accuracy with binomial CI, permutation test of the whole procedure; saves the full-data model for `c2`. Legacy engines `oofmridataobj`/`predict` kept to reproduce older results. See [Within-person SVM](#within-person-svm-prep_3c--c2). | `ml_method_svm` (`predictive_model` default), `tune_C_svm`, `inner_k_svm`, `nfolds_svm`, `repeat_folds_svm`, `cv_seed_svm`, `nperm_svm`, `parallelstr_svm`, `maskname_svm`, `myscaling_svm`, `dosavesvmstats`; legacy engines only: `holdout_set_method_svm`/`holdout_set_type_svm`, `dobootstrap_svm` (+ boot_n/cons2boot), `dostabilityselection_svm` (+ boot_n_ss/cons2ss/k_ss/threshold_ss; legacy engines only for `true`, v9.2); both engines: `dosearchlight_svm` (+ `searchlight_radius_svm`, `cons2searchlight_svm`; `searchlight_alpha_svm` for `predictive_model`, v9.1) |
| `c2_SVM_contrasts_masked.m`                          | lettered (`c`) | Reports `prep_3c` results: forced choice, two-choice ROC, cross-classification across contrasts. For the `predictive_model` engine also the weight-map inference: bootstrap of the saved full-data model with whole subjects resampled, and stability selection from the bootstrap weights, saved to `c2_svm_bootstrap_<prep_3c results file>.mat`; searchlight forced choice at TFCE and voxel-level FWE .05 (v9.1), regions saved to `c2_svm_searchlight_regions_<prep_3c results file>.mat`. Atlas-based region labels; uses `LaBGAScore_atlas_binary_mask_from_atlas.m`-generated masks when a custom atlas is specified. | `save_figures_svm`, `q_threshold_svm`, `p_threshold_svm`, `k_threshold_svm`, `atlasname_svm`, `dobootstrap_svm` (+ `boot_n_svm`, `cons2boot_svm`, `boot_seed_svm`), `dostabilityselection_svm` (`'auto'` default, v9.2: only when the bootstrap collapses; + `stab_threshold_svm`, `stab_EV_svm`, `stab_k_svm`), `dosearchlight_svm` (+ `cons2searchlight_svm`) |
| `prep_3d_run_SVM_betweenperson_contrasts.m`          | `prep_`        | Between-person linear SVM: two groups from `DAT.BETWEENPERSON`, one contrast or condition image per subject (v9.0, replaces the retired `prep_3e`). Stratified, repeated folds; C `'auto'`; class weighting; AUC with DeLong CI; permutation test of the whole procedure; optional in-fold nuisance residualisation, site-defined folds and ridge searchlight; saves the all-subject model for `c2b`. See [Between-person SVM](#between-person-svm-prep_3d--c2b). | `*_svm_between` options |
| `c2b_SVM_betweenperson_contrasts.m`                  | lettered (`c`) | Reports `prep_3d` results and carries its pattern inference: subject bootstrap of the all-subject model, `'auto'` stability selection, FDR / uncorrected maps, searchlight TFCE / FWE maps with region tables. | `dobootstrap_svm_between`, `boot_n_svm_between`, `dostabilityselection_svm_between`, `q_/p_/k_threshold_svm_between`, `tfce_correction_svm_between` |
| `prep_3f_create_st_object.m`                       | `prep_`        | Builds a single-trial `fmri_data_st` object from the single-trial con images of `LaBGAScore_firstlevel_s2_fit_model.m` (v4.1: vif plots on a log axis, excluded trials in red). Each trial is matched to its design column, con image, vif and outcome row (events.tsv of the same run, condition and onset) with exactly one match required, or the script stops; trials with vif ≥ threshold are dropped. Adds `subject`, `condition`, `group` and optional baseline columns to the trial table, and writes it as `_metadata.tsv`. | `behav_outcome_dat_st`, `ratings_source_dat_st`, `events_filepattern_dat_st`, `events_rating_row_dat_st`, `baseline_conds_dat_st`, `cons2exclude_dat_st`, `group_identifier_dat_st`, `vif_threshold_dat_st`, `onset_tolerance_dat_st` |
| `prep_3g_create_fmri_data_runwise_contrast_object.m` | `prep_`        | Builds an`fmri_data_st` object of runwise contrasts from condition betas, attaching runwise phenotype metadata read from a CSV in the BIDS subdataset.                                                                                                                                                                                                   | `phenofile_dat_rw`, `cons2include_dat_rw`, `behav_outcome_dat_rw`, `subj_identifier_dat_rw`, `run_included_dat_rw`, `group_identifier_dat_rw` (optional)                                                                                                                                                                                                                                                                              |
| `c2f_run_MVPA_regression_st.m`                     | lettered (`c`) | Single-trial regression (v7.2, engine `mvpa_st_predictive_model`): nested, subject-grouped lasso-PCR or PCR predicting a trial-wise outcome; r overall, within and between subjects, each with its own permutation null; subject bootstrap with `'auto'` stability selection; source reconstruction. Legacy `fmri_data/predict` kept as `ml_method_mvpa_reg_st = 'predict'`. See [Single-trial regression](#single-trial-regression-prep_3f--c2f). | `algorithm_mvpa_reg_st`, `holdout_set_method_mvpa_reg_st`, `nfolds_mvpa_reg_st`, `covariates_mvpa_reg_st`, `outcome_column_mvpa_reg_st`, `group_subset_mvpa_reg_st`, `doperm_mvpa_reg_st` (+ perm_n), `dobootstrap_mvpa_reg_st` (+ boot_n), `dosourcerecon_mvpa_reg_st`, `maskname_mvpa_reg_st`, `myscaling_mvpa_reg_st` |
| `c2g_run_mediation_st.m`                           | lettered (`c`) | Multilevel (within-person) multivariate mediation (PDM) on the `prep_3f` single-trial object: X = the trial's condition, coded by `contrasts_pdm`; M = the single-trial image; Y = the trial's outcome (v3.2). See [Multivariate mediation](#multivariate-mediation-c2g-and-c2h). | `contrasts_pdm`, `save_figures_pdm`, `zscore_outcome_pdm`, `maskname_pdm`, `myscaling_pdm`, `nPDM`, `dobootstrap_pdm` (+ boot_n/k_threshold), `dosourcerecon_pdm`, `dosavepdmstats` |
| `c2h_run_mediation_betweenperson.m`                | lettered (`c`) | Between-person multivariate (PDM) mediation on second-level CONTRAST images: does a brain pattern mediate the effect of a between-person X (group, from `DAT.BETWEENPERSON.group`) on a between-person outcome Y? The between-person counterpart of `c2g`; it needs no `prep_` step of its own, because it reads what `prep_3` saved and the design `prep_1b` built. Y is resolved in order from a column of `DAT.BETWEENPERSON.contrasts{c}`, a field of `DAT.BETWEENPERSON`, then `BIDS/phenotype.csv`; the first two are aligned to image order by construction, the third relies on row order. The mask is applied to the mediator BEFORE the PDM, because it defines the feature space the components are estimated in (v1.2). | `behav_outcome_pdm_bp` (required), `myscaling_pdm_bp` (selects the same object `myscaling_glm` does in `prep_3a`), `maskname_pdm_bp`, `contrasts2include_pdm_bp`, `covs_pdm_bp`, `ncomp_pdm_bp`, `npdm_boot_pdm_bp`, `seed_pdm_bp`, `dobootstrap_pdm_bp` (+ boot_n) |
| `c2i_dice_conjunction.m`                             | lettered (`c`) | Signed Dice and conjunction of two voxel-wise t-maps over a range of thresholds (uncorrected p, FDR q, TFCE p_FWE and PROPORTIONAL: the top x% of voxels by \|t\| in each map, which removes the dependence of Dice on the two maps' power, e.g. unequal group sizes), via LaBGAScore's `LaBGAScore_dice_conjunction` and CanlabCore's `@statistic_image/conjunction`. Mode `within_groups` fits the contrast within each of two groups of one model, in one cell-means GLM with covariates centred at the WHOLE-SAMPLE mean (so both maps share a reference point), plus a one-sample TFCE per group on covariate-adjusted images; mode `vs_reference` (v1.2) takes two groups each against a shared reference group of one model (e.g. two patient groups vs healthy controls; TFCE per group-vs-reference slope) and reports the CONJUNCTION ONLY, since the shared reference correlates the two maps and inflates Dice; mode `two_results` takes one image from each of two `prep_3a` results files. Dice describes similarity (no p-value); a conjunction voxel is significant, with the same sign, in both maps (conjunction null). Writes `dice_conjunction_<scaling>[_<dc_suffix>].mat`, a Dice CSV per contrast and +1/-1 conjunction NIfTIs. | `atlasname_glm`/`atlas_granularity` label the conjunction region tables as in c2a (since v1.1); `dc_mode`, `dc_cons`, `dc_group_var`/`_levels`/`_labels`, `dc_ref_level`/`dc_ref_label` (vs_reference), `dc_covs`, `dc_results_files`, `dc_image_idx`, `dc_labels`, `dc_p_unc`, `dc_q_fdr`, `dc_p_fwe`, `dc_prop`, `dc_report`, `dc_suffix`, `dc_outdir`; also `myscaling_glm`, `maskname_glm`, `dorobust`, `doTFCE`, `perm_n_tfce`, `tfce_seed`, `tfce_sidedness` |
| `prep_4_apply_signatures_and_save.m`                 | `prep_`        | Applies selected CANlab signature patterns (e.g. NPS, SIIPS1) to conditions and contrasts via`apply_all_signatures`, saving results into `DAT.SIG_conditions`/`DAT.SIG_contrasts`; computes NPS subregion responses when `nps`/`'all'` is among the selected signatures. Appends to `image_names_and_setup.mat` (`git annex unannex` first). | `myscaling_sigs`, `similarity_metric_sigs`, `keyword_sigs`                                                                                                                                                                                                                                                                                                                                                                                  |
| `d_signature_responses_generic.m`                    | lettered (`d`) | Tests every signature response from `prep_4_` against zero, per condition and per contrast (v2.0, rebuilt 2026-12-23 to match `h`): one-sample t-test, and with `adjust_for_group` (default true, as v1.2's bar plots did) or `adjust_for_covs` the intercept of response ~ 1 + centred covariates, which is the test corrected. Each condition or contrast is a family, corrected across its signatures with `corrections_i_want` (BH, Storey, `adaptiveFDR` by default) through `plugin_signature_family_correct`, the function `h` uses (the test itself is `plugin_signature_onesample_test`); one table per field to `.csv` and `.mat`, one violin panel per condition/contrast (`plugin_signature_family_violin`), bar plots per signature group as before, and the same gated NPS-subregion pass as `h`. | `subsets_i_want`, `sig_fields_i_want`, `adjust_for_group`, `adjust_for_covs`, `corrections_i_want`, `sig_results_tag`, `do_nps_subregions` (set in the script, as in `h`); a2's `signatures_to_plot` (shared with `d10`) is used when `subsets_i_want` is empty |
| `d10_signature_riverplots.m`                         | lettered (`d`) | Cosine-similarity riverplots of signature responses vs. conditions/contrasts. Unlike`d_signature_responses_generic.m`, only works on signature *groups* as defined by `load_image_set`, not individual signatures.                                                                                                                                   | `signatures_to_plot` (shared with `d`)                                                                                                                                                                                                                                                                                                                                                                                                        |
| `h_signature_responses_group_diff.m`                 | lettered (`h`) | Two-sample t-test per contrast on signature responses (one figure per contrast, loops over signatures), optionally repeated adjusted for covariates named in `adjust_for_covs`. Corrects across the signature family with the methods listed in `corrections_i_want` (**BH, Storey and `adaptiveFDR` by default** since 2026-10-02, matching the correction set `prep_3a` writes into its ROI table; `BKY` and the FWER `holmSidak` are opt-in), and writes a summary table — per-signature means, difference, t, Cohen's d, every requested correction, and **`pi0_unadj`/`storey_reliable_unadj`** so the Storey column can be judged from the `.csv` alone — to `.csv` and `.mat`, plus violin panels of the unadjusted and adjusted responses. **Also contains a live NPS-subregion decomposition section**, gated on `do_nps_subregions` (default **false**): the decomposition is only warranted when NPS is significant *unadjusted* in the first pass, so it belongs in a second run of this same script — conventionally a study copy named `<prefix>_s9a_h1_NPS_decomposition` — with `subsets_i_want = {'NPSpos','NPSneg'}`, `sig_results_tag = '_NPSdecomp'` and the flag set true. When it is skipped the script prints NPS's unadjusted p, says whether the decomposition is warranted, and lists those three settings. Group membership from`DAT.BETWEENPERSON.group` or the condition/contrast-specific fields set in `prep_1b_prep_behavioral_data.m`. Requires `prep_1b` to have been run with a real group variable. Since v1.2 the correction columns and violins come from `plugin_signature_family_correct` / `plugin_signature_family_violin`, shared with `d`; v1.1's violins could put a signature's label and marks on another signature's data.      | Reuses`keyword_sigs`/`myscaling_sigs`/`similarity_metric_sigs` from the `prep_4` section — no dedicated section (see [above](#a2_set_default_optionsm-and-the-capitalization-convention))                                                                                                                                                                                                                                                 |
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
| **CanlabCore** | everything — the `fmri_data`/`statistic_image`/`atlas` object model the whole framework is built on | 293 |
| **LaBGAScore** | directory setup, first-level `DSGN`, atlas/ROI masks, TFCE, parallel pool, region tables — see [below](#the-labgascore-dependency) | 44 |
| **ooFmriDataObjML** | `prep_3c_run_SVMs_on_contrasts_masked` (only with the legacy `ml_method_svm = 'oofmridataobj'`); `c2f_run_MVPA_regression_st` only in its legacy `'predict'` branch (`cvpartition2` folds) and the unfinished multilevel branch (v7.0 removed the `'oofmridataobj'` branch) | 22 |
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
| `LaBGAScore_firstlevel_s2_fit_model.m`         | (upstream of `prep_3f`, not called by it)                                                        | Fits first-level models and produces the single-trial con images `prep_3f_create_st_object.m` consumes.                                     |
| `LaBGAScore_atlas_binary_mask_from_atlas.m`    | referenced by`atlasname_glm`/`atlasname_svm` options in `a2_set_default_options.m`              | Generates custom`.mat` atlas/mask objects (`combined_atlas` variable) usable as `atlasname_glm`/`atlasname_svm`/`e1_corr_patterns.m`'s masking option. |
| `LaBGAScore_atlas_rois_from_atlas.m`           | referenced by`roi_names`/`roi_modelname`/`roi_set_name` options in `a2_set_default_options.m` | Generates the per-ROI atlas objects `prep_3a` extracts ROI averages from. **Must be run first**, from the superdataset root: `prep_3a` loads `<maskdir>/<roi_modelname>_rois_<roi_set_name>.mat` and does not create it. `roi_modelname` is only a filename prefix — the file is loaded from the maskdir of the model being run, so reusing a set across models means copying the `.mat`. |

Three further LaBGAScore functions are called from these scripts and were missing from the
table above until the dependency tooling found them:

| Function                                        | Called from                                                                                          | Purpose                                                     |
| ----------------------------------------------- | ---------------------------------------------------------------------------------------------------- | ------------------------------------------------------------- |
| `plugin_set_figure_size.m`                    | 11 of the scripts above                                                                            | Sizes figures in inches for capture into a `publish()` report. Lived here until first level adopted it; a general-purpose figure helper belongs in the core repo, and the name was kept so none of its 144 call sites needed editing. |
| `LaBGAScore_smart_parallel_pool_setup.m`      | `c2a_second_level_regression.m`, `c2f_run_MVPA_regression_st.m`, `c2i_dice_conjunction.m`, `prep_3a_...`, `prep_3c_run_SVMs_on_contrasts_masked.m`, `prep_3d_run_SVM_betweenperson_contrasts.m` | Sets up the parallel pool before bootstrapping/permutation. |
| `group_tfce_from_subject_maps.m`              | `prep_3a_run_second_level_regression_and_save.m`                                                   | Group TFCE from subject-level maps.                         |
| `thresholded_fmri_data_from_statistic_image.m` | `prep_3a_run_second_level_regression_and_save.m`, `c2_SVM_contrasts_masked.m`                    | Thresholded `fmri_data` object from a `statistic_image`.  |
| `tfce_fwe_from_null.m`                        | `c2a_second_level_regression.m`                                                                    | Max-statistic FWE p-values from a saved TFCE permutation null, so runs saved before FWE existed can be corrected without re-permuting. |
| `LaBGAScore_region_table.m`                   | `c2a_second_level_regression.m`                                                                    | Region table vendored from CanlabCore's `@region/table`, with the clipping of large values removed. Upstream's `get_signed_max` ends with `maxZ = norminv(1 - 1E-12)` (= 7.0345) and clips **every** value above it, not only the infinities its comment describes, so any peak above 7.0345 is silently flattened. As of c2a v8.5 all five table branches use this copy. Before that only the TFCE branches did — the assumption being that t and BF maps stay under the ceiling, which they do not: model_2i's Bayes factor map reaches 2·ln(BF) = 107 and its t-map |t| = 14.8. Peak column only; no inference was affected. |
| `LaBGAScore_region_table_safe.m`              | `c2a_second_level_regression.m`                                                                    | Wrapper guaranteeing three outputs, so a contrast with nothing displayable does not abort the whole report. |
| `LaBGAScore_bf_regression.m`                  | `prep_3a_run_second_level_regression_and_save.m`                                                   | Bayes factor maps (`doBayes`) since prep_3a v9.6: JZS Bayes factor per regressor with its effective n from the design. `estimateBayesFactor(t,'t')`, used before, applies a one-sample test with all N to every regressor and overstates the evidence for H0 of a group effect. |
| `LaBGAScore_dice_conjunction.m`               | `c2i_dice_conjunction.m`                                                                           | Signed Dice (positive, negative, both) and CanlabCore conjunction of two t-maps at every threshold; checks that the conjunction's voxel count equals the signed overlap. |
| `LaBGAScore_Storey_FDR.m`                     | `prep_3a_...`, `d_signature_responses_generic.m`, `h_signature_responses_group_diff.m`, `plugin_signature_family_correct.m` | FDR and FWER corrections behind one interface (Storey q-values, BH, adaptive FDR, step-down); used for the q-values of ROI and signature families. See LaBGAScore's [`stats_tools/README.md`](https://github.com/labgas/LaBGAScore/blob/main/stats_tools/README.md). |
| `LaBGAScore_dummy_code.m`                     | `prep_3a_run_second_level_regression_and_save.m`                                                   | Expands a phenotype column into k-1 indicator columns, for an unordered factor such as scanning site in the design matrix. |
| `LaBGAScore_pdm_report.m`                     | `c2h_run_mediation_betweenperson.m`                                                                | Montage and region tables for a PDM mediation result, as `c2a` gives a GLM result. |
| `tfce_volume.m`                               | `svm_contrasts_searchlight.m`, `svm_betweenperson_searchlight.m`                                   | TFCE of a searchlight map, for its permutation FWE. |

This is intentionally a high-level summary — LaBGAScore's own internals are out of scope here. For them, see LaBGAScore's [`firstlevel/README.md`](https://github.com/labgas/LaBGAScore/blob/main/firstlevel/README.md), the reference guide for the first-level chain that produces the `DSGN` struct and the con images these scripts consume (and [`firstlevel/README_phMRI.md`](https://github.com/labgas/LaBGAScore/blob/main/firstlevel/README_phMRI.md) for the pharmacological-challenge variant, which does not feed this framework).

One point from that guide matters directly here: the `con_000N` numbering that `DAT.functional_wildcard` hardcodes in `prep_1_set_conditions_contrasts_colors.m` is fixed by the **order of `DSGN.contrasts`** in the first-level script. Inserting or reordering a first-level contrast silently remaps every analysis in this repo onto different images — no error, just different results. If the first-level contrast list changes, re-check `DAT.functional_wildcard` and `DAT.conditions`.

## Dependency and provenance documentation

[`DEPENDENCIES.md`](DEPENDENCIES.md) documents what each script calls and which repository
each of those lives in. It covers the **23 scripts listed above** (4 Group 1 + 19
Group 2) plus the helpers they call (`mvpa_reg_cov_*`, `mvpa_st_predictive_model`, `svm_*`, five `plugin_*`), 46 files in
all — the set LaBGAS actively uses and maintains — not the ~113 scripts in this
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
