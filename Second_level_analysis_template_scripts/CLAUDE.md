# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A MATLAB template-script framework (part of `CANlab_help_examples`) for second-level (group) fMRI analysis on beta/contrast images. This working copy is a **LaBGAS lab fork** of the generic CANlab template, with a local customization layer on top.

This is not a conventional software package: there is no build system, linter, or automated test suite, and none should be added. It's a curated collection of runnable/copyable `.m` scripts, most of which produce figures/tables and can be run via MATLAB's `publish()` to generate timestamped HTML reports.

## State of the work in this repo

**Documentation.** Split in two since 2026-12-22. `README.md` is for people running the
scripts: workflow, conventions, what each analysis asks and which options matter, and the
dependency on the sibling `LaBGAScore` repo. `VALIDATION.md` holds the evidence behind the
defaults: benchmarks, defects found, null calibrations, reference runs, under the same
headings. Keep them apart: a new measurement goes in `VALIDATION.md` with its date, and
the README gets at most the one-line conclusion. The four multivariate analyses (`prep_3a`
MVPA on a covariate, `prep_3c`, `prep_3d`, `c2f`) share one README chapter with identical
sub-headings; keep a new option or analysis in that structure. Script header
comments (USAGE/OPTIONS/NOTES) are maintained alongside the code; when you add an option,
document it in the header of the script that consumes it, in the same `% * name` style.

**Figure consistency across sessions.** The prevailing pattern of `set(gcf,'WindowState',
'maximized')` tied a figure's pixel dimensions to whichever X2go client happened to be
connected, and since these scripts use exclusively default, point-based font sizes, that
made published text inconsistently large or small per person. It is replaced by
`plugin_set_figure_size.m` (which now lives in **LaBGAScore** `figures/`, since first level uses it too), which sizes in INCHES (not pixels: MATLAB font sizes are in
points, a physical unit, so an inch-anchored canvas keeps the font-to-canvas ratio constant
across sessions of differing DPI). Points worth not relitigating:

- The requested size is a **maximum**, not a fixed value. Interactively, `publish()`
  captures what is on screen, so a figure larger than the display was previously captured
  at display size *and at the wrong aspect ratio*, silently — `get(fh,'Position')` still
  reported the requested size. Both dimensions are now scaled by one factor, so aspect
  always holds, and the window is repositioned fully on screen.
- The **default is 12x7.5 in**, not 16x10 (same 16:10 aspect). 16x10 is unreachable on any
  lab laptop; a default nobody can achieve guarantees the inconsistency this exists to
  remove.
- `plugin_set_figure_size` also takes `'fig'` (size a figure a drawing call opened, since
  `canlab_results_fmridisplay 'multirow'`, `@region/montage` and `histogram(...,'byimage')`
  all open their own), `'titlescale'` (default 2/3), `'keepaspect'`, and `'minpanel'`
  (grow the canvas until each panel of a grid is legible, bounded at 20x30 in and 3:1).

**Headless is now the default way to run these scripts**, via LaBGAScore's
`clean/labgascore_run_headless.sh`. Consequences for anyone editing here:

- Headless, `publish()` **prints** figures rather than capturing them, so figure size is
  NOT limited by the 1024x768 / 72 dpi virtual screen. The screen-fitting logic is lifted
  headless only when `'minpanel'` is given, so no other figure changes size.
- `matlab -batch` **cannot** `publish()`. Use `-nodisplay` with `-r`, stdin from
  `/dev/null`.
- `LaBGAScore_check_display` and the X2go DPI table apply to the interactive route only.

**`publish()` swallows errors — this is the main hazard in this repo.** It catches a
script's error into the html and returns normally: no exception, exit status 0, report file
present. Chains of these scripts have repeatedly appeared to complete while one had died,
sometimes after an hour of computation and before anything was saved. Every failure found
in this repo recently was of that shape: unguarded optional variables (`idx_nuisance`,
`bayesian_results`, `tfce_results`, `summary()`), parcelwise branches assuming
Bayes/TFCE results exist, and `char()` on a multi-element `wh_interest` dying in `horzcat`.
So:

- Run scripts through `LaBGAScore_run_reports` / `labgascore_run_headless.sh`, which read
  the report back and fail on `<pre class="codeoutput error">`, and assert the expected
  `.mat` exists. Never trust a chain that merely "finished".
- When you add code that reads an option variable, assume it may not exist. `exist(...,
  'var')` guards are why several of these scripts now survive configurations they used to
  crash on.
- Detect errors from report **markup**, never by searching report text for "Error in" —
  that phrase occurs in ordinary comments, which `publish` renders as prose.

**This documentation effort is scoped to a specific subset of scripts only** — not the full toolbox (~80 scripts). Do not analyze or document scripts outside this list unless explicitly asked to expand scope:

**Group 1 — user-edited entry points, in `b_copy_to_local_scripts_dir_and_modify/`:**
- `a_set_up_paths_always_run_first.m`
- `a2_set_default_options.m`
- `prep_1_set_conditions_contrasts_colors.m`
- `prep_1b_prep_behavioral_data.m`

**Group 2 — core analysis scripts, in `core_scripts_to_run_without_modifying/`.** These are exactly the scripts referenced by the ALL-CAPS `%%` section headers in `a2_set_default_options.m` (per that file's own convention: *"If the title of the section below is capitalized, the scripts and their options have been revamped by @lukasvo76 already"*). One lowercase (non-revamped) header in that file — the `z_batch_publish_*` options — is **excluded**, along with every other script in `core_scripts_to_run_without_modifying/` not listed below. (`prep_3d`/`c2b` were lowercase until their v9.0 rewrite, 2026-12-21; `prep_3e` was retired then.)

| Script | Role |
|---|---|
| `prep_2_load_image_data_and_save.m` | Loads first-level beta/con images into `fmri_data_st` objects, QC + z-scoring, saves to `.mat`, publishes HTML report |
| `prep_3_calc_univariate_contrast_maps_and_save.m` | Calculates contrast images from prep_2 condition images, l2norm-rescales, QC, saves |
| `prep_3a_run_second_level_regression_and_save.m` | Group-level regression per contrast/condition, voxel-wise (`regress()`) or parcel-wise (`robfit_parcelwise()`); optional Bayes Factor conversion and MVPA regression on covariates |
| `c2a_second_level_regression.m` | Displays/thresholds results from `prep_3a_...` |
| `prep_3c_run_SVMs_on_contrasts_masked.m` | Within-subject SVM per contrast, masked (`predictive_model` engine since v9.0); saves results |
| `c2_SVM_contrasts_masked.m` | Reports SVM results from `prep_3c_...`; bootstrap and stability selection of the weights for the `predictive_model` engine |
| `prep_3d_run_SVM_betweenperson_contrasts.m` | Between-person SVM (two groups from `DAT.BETWEENPERSON`) on one contrast or condition image per subject (v9.0, `svm_betweenperson_predictive_model` engine; replaces `prep_3e`); saves results and the all-subject model |
| `c2b_SVM_betweenperson_contrasts.m` | Reports `prep_3d` results; subject bootstrap and stability selection of the weights; searchlight maps |
| `prep_3f_create_st_object.m` | Builds an `fmri_data_st` single-trial object from single-trial con images (produced by `LaBGAScore_firstlevel_s2_fit_model.m`); v4.0 matches each trial to design column, con, vif and events row explicitly, and adds `subject`/`condition`/`group`/baseline columns |
| `prep_3g_create_fmri_data_runwise_contrast_object.m` | Builds an `fmri_data_st` object of runwise contrasts from condition betas, attaching runwise phenotype metadata |
| `c2f_run_MVPA_regression_st.m` | Single-trial regression (v7.x, `mvpa_st_predictive_model` engine): nested subject-grouped lasso-PCR/PCR; r overall/within/between with matching permutation nulls; subject bootstrap |
| `c2g_run_mediation_st.m` | Multilevel (within-person) PDM on the `prep_3f` object; X from `contrasts_pdm` (v3.x) |
| `c2h_run_mediation_betweenperson.m` | Between-person PDM on second-level CONTRAST images: X = group from `DAT.BETWEENPERSON.group`, M = the subject's contrast image, Y = a between-person outcome. Counterpart of `c2g`, needing no `prep_` step of its own because contrast images are already part of the standard pipeline; options `*_pdm_bp` (v1.2) |
| `c2i_dice_conjunction.m` | Signed Dice and conjunction of two voxel-wise t-maps over uncorrected, FDR, TFCE-FWE and proportional (top x% \|t\|) thresholds, via `LaBGAScore_dice_conjunction`. `within_groups`: the contrast within each of two groups of one model (cell-means GLM, covariates centred at the whole-sample mean; TFCE per group on covariate-adjusted images); `vs_reference` (v1.2): two groups each against a shared reference group, conjunction only (the shared reference inflates Dice); `two_results`: one image from each of two `prep_3a` results files |
| `prep_4_apply_signatures_and_save.m` | Applies selected CANlab signature patterns to conditions/contrasts, saves to `DAT.SIG_conditions`/`DAT.SIG_contrasts` |
| `d_signature_responses_generic.m` | Tests signature responses from `prep_4_...` against zero per condition and contrast (v2.0, built like `h`): one-sample and covariate-adjusted tests, family corrections, csv/mat tables, violin and bar panels |
| `d10_signature_riverplots.m` | Riverplots of signature responses (cosine similarity) from `prep_4_...`; works only on signature *groups*, not individual signatures |
| `h_signature_responses_group_diff.m` | Group comparison of signature responses from `prep_4_...`, unadjusted and optionally covariate-adjusted; corrects across the signature family with the methods named in `corrections_i_want` and writes a summary table plus violin panels (v1.2: through the plugins shared with `d`) |
| `e1_corr_patterns.m` | Pairwise searchlight correlation maps between condition/contrast images (`plugin_searchlight_correlation`, group-mean or within-subject level) |

## Script-category convention (background)

- `prep_*` — one-time setup: load data, build contrasts, apply signatures/parcellations.
- Lettered scripts (`a_`/`b_`/`c_`/…/`k_`) — on-demand analysis/reporting, runnable in any order once prep has run.
- `z_batch_*` — orchestration; `*publish*` variants render timestamped HTML into `results/published_output`.
- `plugin_*` — internal helpers, not meant to be run or edited directly.

## Group 1 details and the shared data model

`a_set_up_paths_always_run_first.m` must be run first; it auto-calls `a2_set_default_options.m` and depends on two functions from the sibling **LaBGAScore** repo (`LaBGAScore_prep_s0_define_directories`, `LaBGAScore_firstlevel_s1_options_dsgn_struct`) — see below. `prep_1_set_conditions_contrasts_colors.m` defines `DAT` (conditions, contrasts, colors) and calls `a_set_up_paths_always_run_first` itself. `prep_1b_prep_behavioral_data.m` is optional and attaches behavioral/grouping data to `DAT.BEHAVIOR` / `DAT.BETWEENPERSON`.

Data model shared across all in-scope scripts:
- `DAT` struct — conditions, contrasts, contrastnames, colors, behavioral/group data, signature results.
- `DATA_OBJ` / `DATA_OBJ_CON` — cell arrays of CanlabCore `fmri_data`/`fmri_data_st` objects (per-condition / per-contrast).
- Persisted to `image_names_and_setup.mat` and `data_objects.mat`. Scripts from `prep_3a` onward, and the lettered on-demand scripts, **automatically reload these saved `.mat` files internally** — `b_reload_saved_matfiles.m` is not a required explicit step before every in-scope script, only earlier in the generic workflow.

`a2_set_default_options.m` centralizes the default options (masks, thresholds, scaling, cross-validation settings, etc.) consumed by each Group 2 script, organized into one section per script (capitalized section title = script is in scope / revamped for LaBGAS use).

## LaBGAScore dependency

Several in-scope scripts depend on a separate sibling repo, `LaBGAScore` (local path `/data/master_github_repos/LaBGAScore`; upstream `github.com/labgas/LaBGAScore`), for:
- Directory setup: `LaBGAScore_prep_s0_define_directories`
- First-level design options: `LaBGAScore_firstlevel_s1_options_dsgn_struct`
- Fitting first-level models (source of single-trial con images consumed by `prep_3f`): `LaBGAScore_firstlevel_s2_fit_model.m`
- Atlas/ROI mask generation referenced in `a2_set_default_options.m`: `LaBGAScore_atlas_binary_mask_from_atlas.m`, `LaBGAScore_atlas_rois_from_atlas.m`

- Parallel pool setup before bootstrap/permutation: `LaBGAScore_smart_parallel_pool_setup.m` (called from `c2a_second_level_regression.m`, `c2f_run_MVPA_regression_st.m`, `c2i_dice_conjunction.m`, `prep_3a_...`, `prep_3c_run_SVMs_on_contrasts_masked.m`, `prep_3d_run_SVM_betweenperson_contrasts.m`)
- Dice and conjunction of two t-maps: `LaBGAScore_dice_conjunction.m` (called from `c2i_dice_conjunction.m`)
- Bayes factor maps: `LaBGAScore_bf_regression.m` (called from `prep_3a_...` since v9.6; replaces `estimateBayesFactor(t,'t')`, whose one-sample formula overstates H0 evidence for between-subject regressors)
- Group TFCE: `group_tfce_from_subject_maps.m` (called from `prep_3a_...`, `c2i_dice_conjunction.m`)
- Thresholded `fmri_data` from a `statistic_image`: `thresholded_fmri_data_from_statistic_image.m` (called from `prep_3a_...`, `c2_SVM_contrasts_masked.m`)
- Multiple-comparison corrections: `LaBGAScore_Storey_FDR.m` (called from `prep_3a_...`, `d_signature_responses_generic.m`, `h_signature_responses_group_diff.m`, `plugin_signature_family_correct.m`)
- Dummy coding of a factor for the design matrix: `LaBGAScore_dummy_code.m` (called from `prep_3a_...`)
- PDM mediation report: `LaBGAScore_pdm_report.m` (called from `c2h_run_mediation_betweenperson.m`)
- Searchlight TFCE: `tfce_volume.m` (called from `svm_contrasts_searchlight.m`, `svm_betweenperson_searchlight.m`)

`DEPENDENCIES.md` lists every LaBGAScore call with its callers; the list above is the high-level summary.

Document this dependency at a high level (what's called and why) rather than diving into LaBGAScore's own internals.

`DEPENDENCIES.md` in THIS folder (not the repo root — it documents this folder, so it lives here) is the **generated**, authoritative version of the above, produced by `LaBGAScore_dep_report`. It covers the 23 scripts in README.md's Script reference (4 Group 1 + 19 Group 2, `c2i_dice_conjunction` added 2026-12-16, `prep_3d`/`c2b` 2026-12-22) plus the six `mvpa_reg_cov_*` helpers, `plugin_resample_mask_to_data` and `plugin_searchlight_correlation` (both added 2026-12-18), the six `svm_contrasts_*` helpers (added 2026-12-19, prep_3c/c2 v9.0; `svm_contrasts_searchlight` with v9.1) and the five between-person / shared SVM helpers (`svm_betweenperson_get_data`, `_predictive_model`, `_searchlight`, `svm_linear_path_gram`, `svm_residualize_map`; added 2026-12-22) the single-trial engine `mvpa_st_predictive_model` (added 2026-12-23, with the prep_3f/c2f/c2g/c2h renames) and the three signature plugins shared by `d` and `h` (`plugin_signature_family_correct`, `plugin_signature_family_violin`, `plugin_signature_onesample_test`; added 2026-12-23 with d v2.0), so 46 files in all, not all ~113 in this folder. Regenerate with the file list from that table; do not hand-edit it, `dependencies.tsv` or `dependencies.yml`.

**Regeneration recipe** (last run 2026-12-23, after d v2.0 and the signature plugins; before that the same day, after the single-trial/mediation install; before that 2026-12-19, after prep_3c/c2 v9.1 and `svm_contrasts_searchlight`). Run headless (`matlab -nodisplay -r ... < /dev/null`, detached with `setsid`; the index rebuild takes a few minutes). `setsid` returns at once while MATLAB keeps running: wait for it to exit before starting another run, because two runs at once collide on the index cache (`LaBGAScore/clean/.dep_index_*.mat`) and fail in `save` with an HDF5 error (happened 2026-12-15):

```matlab
% path: SPM12 first, LaBGAScore on, no extra osprey/ExploreASL, canlab_single_trials LAST
p = strsplit(path, pathsep);
bad = p(contains(p,'ExploreASL') | contains(p,'osprey_2_9_0'));
if ~isempty(bad), rmpath(strjoin(bad,pathsep)); end
addpath('/opt/KUL_apps/spm12','-begin');
addpath(genpath('/data/master_github_repos/LaBGAScore'),'-end');
p = strsplit(path, pathsep); st = p(contains(p,'/canlab_single_trials'));
if ~isempty(st), rmpath(strjoin(st,pathsep)); addpath(strjoin(st,pathsep),'-end'); end

IDX = LaBGAScore_dep_build_index('excluderoots', {'ExploreASL','osprey_2_9_0'}, 'rebuild', true);
repo  = '/data/master_github_repos/CANlab_help_examples';
files = fullfile(repo, <the `path:` entries of the current dependencies.yml>);
LaBGAScore_dep_report(repo, 'index', IDX, 'files', files, ...
    'outdir', fullfile(repo,'Second_level_analysis_template_scripts'), ...
    'reponame', 'CANlab_help_examples (LaBGAS fork)');
```

- Before regenerating, run LaBGAScore's `clean/checker_positive_controls/run_dep_map_control.m` (same path setup); it must print `DEP_MAP CONTROL OK`. It guards the variable detection fixed in dep_map v1.1 (2026-12-10), where a variable assigned after `;` or `,` was reported as a call.
- Take the file list from the current `dependencies.yml` (`path:` fields), plus any script newly added to README.md's Script reference.
- **Diff the new `.tsv` against the old one on (Caller, Callee, Repo)** before committing. A lost edge needs an explanation (a script change); the traps that remove edges silently are a second clone of a dependency (`osprey_2_9_0`) and path order (`canlab_single_trials` before CanlabCore drops `get_wh_image`). See "Dependency documentation" in LaBGAScore's `clean/README_provenance.md`.
- Known false-positive edges: `svm_contrasts_get_data`/`prep_3c`/`c2h` -> `group` (Spider `@group`) and `c2_SVM_contrasts_masked` -> `size` (matlab_bgl `@inplace`, from 2026-12-19); a `size(...)`/`group` call is matched to a class method. Harmless; do not chase.
- Expected noise: `NCandidates`/`Confidence` changes when CanlabCore gains a same-named method in another class (2026-12-10: `@fmri_surface_data`, `@image_vector/addblobs` gave 20 extra `ambiguous_within_repo` rows, no repository change).
- Then refresh the website: `python3 scripts/refresh_dependencies.py` in `labgas.github.io`, validate, commit `_data/dependencies.yml`, push.

Provenance — which commit of CanlabCore et al. produced a given result — is recorded by LaBGAScore's `clean/LaBGAScore_prov_*` tooling, not by anything here. See `clean/README_provenance.md` in LaBGAScore.

**Adapting these templates is where studies actually go wrong**, and the catalogue of how
lives in LaBGAScore too: *"Ten traps when adapting a template"* in
`LaBGAS_fMRI_analysis_workflow.md`. Every entry is a real wrong-but-clean run. Two of them
are now automated by checkers in LaBGAScore's `clean/`, which should be run on a study's
model script directory before any long chain:

- `use_before_def.py` — an option read ABOVE the line that defines it (the script dies
  late, after the expensive work, having saved nothing).
- `set_after_use.py` — an option set BELOW the line that already consumed it (nothing
  errors; the default silently wins). Advisory, not a gate.

`checkcode` reports zero messages on either checker's positive control, which is why they
exist alongside it. Three traps are specific to scripts in THIS folder and worth knowing
before you edit one:

- **`covs2use` also gates `roi_means_table`** in `prep_3a_...`, not just the design. A
  `prep_3a` run that exists only to generate features for the PLS-DA / Elastic Net pipeline
  must therefore name the covariates those pipelines residualise, or they fail with
  *"covariate_names not found in roi_stats table"*.
- **A constant column in a `custom` design** is read as a manual intercept: `prep_3a`
  prints *"Skipping this contrast"*, saves EMPTY results and exits 0. This bites whenever a
  subject filter makes a site dummy constant.
- **Region-table peaks are clipped at 7.0345 unless the vendored table is used.** CanlabCore's
  `@region/table` ends `get_signed_max` with `maxZ = norminv(1 - 1E-12)` and clips every value
  above it, not only the infinities its own comment describes. `c2a` passes a table function
  handle to `LaBGAScore_region_table_safe`; until v8.5 the FDR, uncorrected and Bayesian
  branches passed `@table` and only the TFCE branches passed `@LaBGAScore_region_table`. The
  giveaway is a column of identical `7.0345` values. Inference is never affected - it is the
  printed peak only - but the column is worthless above the ceiling, which t-maps and
  especially Bayes factor maps (stored as `2*ln(BF)`) do exceed. **For BF maps the two
  defects compound:** a 7.0345 ceiling on a `2*ln` scale caps reported evidence at
  BF10 = exp(3.517) ~ 34, so a real peak of BF10 = 39591 printed as 7.03.
- **The Bayes column was also MISLABELLED until 2026-09-25.** `estimateBayesFactor` sets
  `.type = 'BF'`, and the table builds its header as `['max' Z_descrip]`, so the column read
  `maxBF` while holding `2*ln(BF10)` - a printed 15.05 is a Bayes factor of **1854**, not 15.
  `LaBGAScore_region_table` now emits `max_2lnBF` plus `maxBF10 = exp(max_2lnBF/2)`.
  **Convert with `exp(v/2)`, never `exp(v)`:** the wrong conversion overstates evidence FOR
  THE NULL, turning model_2c_IOM's true "83% moderate, median BF10 0.16" into a spurious
  "82% strong, median 0.027". The thresholds themselves were always right - `c2a` uses
  `2*log(BF_threshold_glm)` and `prep_3a` hardcodes `2.1972`, which is `2*ln(3)` (labelled
  "|BF| > 3") and NOT ln(9), the misreading that caused this.
- **The JZS Bayes factor has a sample-size floor.** `t1smpbf(0, n)` bounds attainable
  evidence for H0: n=70 floors at BF10 = 0.131 (7.6:1), n=93 at 0.115, n=158 at 0.089. Below
  roughly n=100, **BF10 < 1/10 is unreachable no matter how null the data are**, so "0% strong
  evidence for the null" in a small sample is a design ceiling, not a weak result. Say so when
  reporting it.
- **`prep_2` and `prep_1b` must agree on whose sample the design describes.** `prep_2`
  subsets `DAT.BETWEENPERSON.group` itself but never touches
  `.conditions{}`/`.contrasts{}`. Since v2.6 it decides by length and errors with both
  counts named; before that, a model whose sample was itself a subset (patients only, one
  site only) either crashed inside `prep_2` or mis-aligned silently.

## The MVPA paths and `@predictive_model` (done for prep_3a/c2a, Sept 2026)

`fmri_data.predict` returns **no inferential quantity at all** for a continuous
outcome - `pred_outcome_r`, `mse`, `rmse`, `meanabserr`, `cverr`, and nothing
else. `prep_3a` supplied the missing pieces itself (`cv_seed_mvpa_reg_cov`,
`cv_strata_mvpa_reg_cov`, `nperm_mvpa_reg_cov`, `numcomponents_mvpa_reg_cov`).
That stopgap is now backed by a real migration for the `domvpa_reg_cov` path.
`prep_3c`/`c2` were migrated on 2026-12-18 (v9.0): see [The SVM path](#the-svm-path-prep_3cc2-v90-dec-2026).

### `mvpa_engine` - three engines, and why the choice matters

| value | fit | inner CV that tunes the hyperparameter |
|---|---|---|
| `'legacy'` | `fmri_data.predict` | `estimateparams`: round-robin over ROW INDEX |
| `'predictive_model'` | `@predictive_model` via `mvpa_reg_cov_predictive_model` | `estimateparam`: the same round-robin |
| `'tuned_nested'` (**default** since 2026-10-05) | `mvpa_reg_cov_tuned_nested` | inner folds REBUILT from the training subset's strata, per outer fold - the pattern CanlabCore's own tutorials teach |

`'legacy'` was the default until 2026-10-05, so **a null MVPA result from an
earlier run may be the engine, not the data.** The default now comes as a
coupled SET (lassopcr + the `lasso_num` grid + `'strata'` + two distinct seeds),
documented in `prep_3a`'s header under *THE RECOMMENDED CONFIGURATION* and
shipped in `a2`; `cv_strata_mvpa_reg_cov` is the one member a study must supply,
and `tuned_nested` errors rather than fitting untuned without it.

**Which algorithms `tuned_nested` accepts** (added to `README.md` and `prep_3a`'s
header by `27b0e01`; the grid's *field name* must be a hyperparameter that
algorithm accepts, under exactly that name):

| `algorithm_mvpa_reg_cov` | `grid_mvpa_reg_cov` field | |
|---|---|---|
| `'cv_lassopcr'` | `lasso_num` | **default**, the only one exercised on real data |
| `'cv_pcr'` | `numcomponents` | works |
| `'linear_svr'`, `'lasso'`, `'ridge'` | `Lambda` | works (`fitrlinear`) |
| `'svr'` | `BoxConstraint`, `Epsilon` or `KernelScale` | works, **linear kernel only** |

**Refused up front:** `tree_regressor`, `rf_regressor`, `nnet_regressor`, `gp` —
none exposes one coefficient per voxel, so there is no weight map to build and
nothing for `c2a` to bootstrap. Measured on 40 × 200 synthetic data the first
three return a `[0 0]` weight vector; `gp` returns `[1 1]`, because
`RegressionGP`'s `Beta` holds the explicit-basis coefficient rather than
per-feature weights — its map would be **wrong rather than missing**, which is the
more dangerous failure. Only the first field of the grid is tuned, so pairing
`cv_pcr` with a `lasso_num` grid is refused too.

**This is not a stylistic choice.** Measured on proj_discoverie model_2k
immune_PC1, identical data, identical outer folds, 149154 grey-matter voxels:

| engine | r |
|---|---|
| `tuned_nested` | **+0.1812** |
| ooFmriDataObjML (reference cross-check) | +0.1186 |
| legacy / `estimateparams` | +0.0158 |
| `predictive_model` / `estimateparam` | +0.0158 |

Engines that rebuild the inner splitter under the outer folds' structural
constraints find signal; those tuning by a round-robin over row index, blind to
that structure, find essentially none. The two `estimateparam` rows agree to four
decimals because they are one engine behind two front-ends. Do NOT rank +0.1186
against +0.1812 - inner-fold seed alone moves the estimate by ~0.06.

### Two traps that cost real time here

**MASK THE FEATURES.** `prep_3a` built the MVPA design from the UNMASKED
`cat_obj`. The univariate branch masks the STATISTIC IMAGE after fitting, which
is correct there because each voxel's test is independent; it is wrong for MVPA,
where the decomposition runs over every included voxel. 235807 voxels against
149154 in grey matter - 36% white matter, CSF and edge. Now behind
`domask_mvpa_reg_cov` (default true). The TFCE branch already did this correctly,
so the template encoded the principle; `mvpa_reg_cov` was the one path that missed it.

**ONE SEED CANNOT DRIVE TWO PARTITIONS.** `cv_seed_mvpa_reg_cov` seeded both the
outer CV partition and `tuned_nested`'s inner folds, so a run that used different
values for each could not be reproduced from the options. Now
`tuned_seed_mvpa_reg_cov`, defaulting to `cv_seed_mvpa_reg_cov`. The symptom was
quiet: the fit still ran and looked reasonable, landing on a different modal
hyperparameter and r = +0.1998 instead of +0.1812.

### Pattern inference lives in c2a, not prep_3a

`prep_3a` answers *is the model better than chance* (permutation test). Only if
that is significant is *which voxels does it lean on* worth paying for, so
bootstrap and stability selection are in `c2a`, opt-in, behind
`dobootstrap_mvpa_reg_cov`. `mvpa_engine` there selects which bootstrap runs -
the two are EXCLUSIVE, never both.

c2a prefers the object `prep_3a` saved as `mvpa_stats.pm` and bootstraps THAT,
rather than refitting and possibly landing on a different penalty. A legacy fit
has no `.pm` and is rebuilt from the same algorithm and folds, which the report
states. Folds are recovered from `teIdx`, a CELL of `nfolds` logical `[n x 1]`
masks - not a matrix, so it cannot be collapsed by multiplication.

**Bootstrap p can collapse.** On a strongly regularised model the weights are
near-identical across resamples, the empirical p floors at `2/(nboot+1)` for
every voxel, and the FDR mask becomes meaningless. c2a counts voxels at the floor
and says so. Stability selection is the recommended inference there, and since
v9.2 the only case in which it runs by default (`dostabilityselection_mvpa_reg_cov =
'auto'`, see the SVM section). `nstab_mvpa_reg_cov` is read by c2a as a column cap
only (empty or <= 0 = all): the a2 template sets it to 0 for `prep_3a`, and passed
through as a count it made `mvpa_reg_cov_stability_from_boot` error. NOTE this
claim is taken from the `@predictive_model` class docs, not measured here, and
identical resamples are also what the seeding defect below produced.

**Seeded resampling needs CanlabCore `b531ca83` (2026-12-01).** Before it, `fit()`
re-seeded the global stream with `random_state` and bootstrap /
permutation_test / stability_selection drew from that stream, so a SEEDED object
gave identical resamples after the first (after each parfor worker's first).
Measured 2026-12-15 on model_2k (n = 93, p = 149154, 24 boots, 12 workers): 13 of
24 distinct seeded; and an UNSEEDED bootstrap run in the same pool right after gave
2 of 24, because the seeded fits had re-seeded every worker to the same state (a
fresh pool gave 24 of 24). Since the fix: 24 of 24, rerun identical, serial =
parallel to 2.3e-16. The fix also made `parfor` conditional on `use_parallel`,
which objects saved by prep_3a carry as `[]` - so c2a v8.7 sets it, and seeds with
`boot_seed_mvpa_reg_cov` (a2, 20261215). `mvpa_reg_cov_require_resampling_fix`
errors when a seed is about to be used on an older CanlabCore; c2a,
`mvpa_reg_cov_tuned_nested` and `mvpa_reg_cov_predictive_model` call it. No
reported LaBGAS run was seeded (every MVPA-on-covariate run used `tuned_nested`,
whose `pm_full` had no `random_state`), so none was hit directly; the only exposure
would be an unseeded bootstrap in a pool previously re-seeded by a seeded one.

**Stability selection: k and the threshold are coupled.** Meinshausen & Buhlmann
(2010) bound `E(V) <= k^2/((2*pi-1)*p)`, valid only for `pi > 0.5`, and `k` enters
SQUARED where `p` enters linearly. The class default `k = 2000, pi = 0.6` controls
nothing at brain scale - at `p = 149154` it bounds E(V) at 134, and no valid `pi`
rescues `k = 2000`. c2a inverts the formula instead,
`k = sqrt((2*pi-1)*p*E(V))`, giving **k = 345 at pi = 0.9, E(V) = 1**. Options:
`stab_threshold_mvpa_reg_cov` (0.9), `stab_EV_mvpa_reg_cov` (1),
`stab_k_mvpa_reg_cov` (empty = derive). The implied E(V) is always printed.
Caveat: the theorem assumes SUBSAMPLING at n/2; `stability_selection` resamples
WITH REPLACEMENT (Shah & Samworth 2013 give that case), so the number is the right
order, not an exact guarantee.

**Speed.** `stability_selection` refits per resample in a SERIAL loop; `bootstrap`
does the same resampling and RETAINS every weight vector in `pm.weights.boot_w`.
So stability is one sort per column of a matrix already in memory -
`stab_reuse_boot`, default true. At 1.02 s per fit on 93 x 149154 that is seconds
instead of ~85 min at `nstab = 5000`.

### The helper functions that ship alongside

Five files in `core_scripts_to_run_without_modifying/`, called BY `prep_3a` and
`c2a` rather than run directly, so they are not in the script table:

| file | role |
|---|---|
| `mvpa_reg_cov_predictive_model.m` | `mvpa_engine = 'predictive_model'`. Wraps crossval / permutation_test / bootstrap / weight_map_object. Returns `[pm, stab]` - stability comes back as a SECOND OUTPUT, not attached to `pm`, because `pm`'s diagnostics property is protected |
| `mvpa_reg_cov_tuned_nested.m` | `mvpa_engine = 'tuned_nested'`. Inner grid search rebuilt from the training subset's strata per outer fold. Also carries its own permutation test, which permutes the WHOLE nested procedure because the tuning is part of what is being tested |
| `mvpa_reg_cov_stability_from_boot.m` | Derives stability selection from `pm.weights.boot_w` instead of refitting. Returns a struct |
| `mvpa_reg_cov_oofmri.m` | ooFmriDataObjML engine, kept as a reference cross-check rather than a default - that package is UNMAINTAINED (last commit 2024-08-23) |
| `mvpa_reg_cov_benchmark_algorithms.m` | Compares algorithms under identical folds |

Two traps in `mvpa_reg_cov_oofmri` worth not rediscovering. `get_r` returns
**1 - r**, a LOSS for `gridSearchCV` to minimise, not a correlation - reading
`cvGS.scores` as r gives impossible values above 1. And `crossValScore` AVERAGES
per-fold scores while the other engines POOL all held-out predictions; those are
different statistics, because correlation is not an additive loss the way MSE is.
The wrapper now reports the pooled r, with per-fold values as a diagnostic and a
Fisher-z weighted mean as the defensible average. CanlabCore's `@pipeline` also
SHADOWS ooFmriDataObjML's, so that package must be added to the path LAST.

### predictive_model's fitted state is PROTECTED

`diagnostics`, `weights`, `fitted_values` and most other fitted state sit under
`properties (SetAccess = protected)`. Only class methods may write them; an
external function assigning `pm.diagnostics.stability_selection` fails at RUNTIME
with *"Unable to set the 'diagnostics' property ... because it is read-only"* -
`checkcode` passes, so nothing catches it until a job is hours in. The helpers
here therefore RETURN structs rather than mutating `pm`, and build frequency maps
by copying `pm.weights.weight_obj` and swapping its `.dat`.

### FDR: voxel and parcel level use BH, deliberately

`threshold(obj, q, 'fdr')` calls CanlabCore's `FDR.m`, which is plain
**Benjamini-Hochberg** (`pID`, the independence/PRDS form) with no pi0 estimation.
Every spatial threshold - voxelwise, parcelwise, TFCE, Bayes, MVPA weight maps -
flows through it, so they are already uniform. Storey appears ONLY in the
small-`m` tabular contexts (8 ROIs, 30 neurotransmitter maps) via
`LaBGAScore_Storey_FDR`. There, q_Storey with the chosen pi0 estimator (default
`decreaseslope`) is the reported correction. The tables still carry a BH column,
but do not report BH alongside Storey (decision 2026-12-02).

**TFCE direction (2026-12-17).** A two-sided TFCE value has no sign. Never read the
direction of a TFCE cluster from TFCE output saved before 2026-12-17 or from c2a < v9.0
tables: they list every cluster under "Positive Effects". Take it from the t-map (or from
`tfce_info.t_real`, new results). prep_3a v9.8 / c2a v9.0 sign the display maps; c2a v9.0
signs older results itself from the GLM t-map and prints that it did.

**Empty thresholded objects (2026-12-21).** `thresholded_fmri_data_from_statistic_image`
returns `[]` when no voxel survives. Any display code that feeds its output to
`apply_mask`/`montage` must check `isempty` first (c2a does; prep_3a's TFCE montage did not
until v9.11 and killed a 50-min proj_eBPT_Yoni run before the save). `doTFCE` is read
unconditionally by prep_3a and c2a and is guarded since v9.11 / v9.3: older study a2 files lack it.
Parcelwise `t_obj`/`BF` carry one `dfe` per voxel, which CanlabCore `resample_space` does not
resample; `table_of_atlas_regions_covered` (resample_space + replace_empty) then dies on a size
mismatch. c2a v9.4 clears `dfe` on load (it never reads it).

Do not "upgrade" the spatial path to Storey. The binding constraint at voxel
scale is DEPENDENCE, not m: BH controls FDR under positive regression dependency,
which is the standard justification for smooth neuroimaging data, whereas
Storey's pFDR assumes independence. A well-identified pi0 buys nothing if the
control it feeds is not valid under the dependence actually present.

### Still open

`prep_3c`/`c2` moved to `@predictive_model` in v9.0 (see [The SVM path](#the-svm-path-prep_3cc2-v90-dec-2026)).
Their legacy engines still run on `fmri_data.predict` and the unmaintained Spider copy
vendored in `CanlabCore/External/spider`, and are kept only to reproduce older results.

### The cv_pls trap (fixed, do not re-introduce)

`predict()`'s `cv_pls` calls `plsregress(X,Y)` with no `ncomp` when
`'numcomponents'` is absent, and MATLAB then uses the **maximum**,
`min(n-1, p)`. For PLS the component count *is* the regularisation, so the
default is no regularisation: the model interpolates the training fold and
generalises at chance. Measured on synthetic data with the signal in the leading
component, n = 60, 5-fold:

```
numcomponents   1     2     3     5    10    20   default(max)
r            0.70  0.72  0.73  0.73  0.73  0.73        -0.12
cv_pcr reference r = 0.73
```

Regularised PLS equals PCR from 3 components up; the default is worse than
chance. `prep_3a` now refuses `cv_pls` unless `numcomponents_mvpa_reg_cov` is
set. LaBGAScore's own ROI PLSR pipeline was checked and is clean - it always
passes an explicit `lv`, bounded by `capLV.m` and chosen by nested inner-fold CV.

A second finding from the same testing, worth keeping: at n = 60-90, when the
predictive direction is orthogonal to the dominant variance components, **no**
algorithm recovers it - `cv_pcr` r = 0.13, `cv_pls` -0.12, `cv_svr` 0.16, none
significant. A null from voxel-wise MVPA at these sample sizes therefore does not
license "no diffuse association exists".

## The SVM path (prep_3c/c2 v9.0, Dec 2026)

Overhauled 2026-12-18/19 and validated on proj_eBPT_Yoni model_1 (study copies `s8e`
and `s9d`). Usage is in the README's "Within-person SVM" section, benchmark and reference numbers in
`VALIDATION.md`; this section is what not to break.

**Why the old engines disagreed**: three engine defects, not the data.
- `'pmobj'` (WIP, removed): `cv_splitter.repeated_kfold` ignores groups, so a subject's
  two images fall in different folds (pair leakage), giving deflated, even below-chance,
  accuracy.
- `'predict'` with `'EstimateParams'` picks C = eps, the class-mean-difference
  classifier: 9-10 points worse.
- `searchlight_disti_Lukas` passes `'cv_assign'`, which `predict()` ignores (ungrouped
  folds), and uses C = eps.

**Files.** `svm_contrasts_get_data` (one contrast to paired `fmri_data`; mask via
`plugin_resample_mask_to_data`, scaling after masking, strata),
`svm_contrasts_predictive_model` (grouped stratified folds; nested C on the fitclinear
Lambda path, C = 1/(Lambda*n); permutation of the whole procedure; full-data refit plus
`weight_map_object`), `svm_contrasts_cross_classify` (`c2`'s two-choice ROC and
cross-classification from the saved fold models), `svm_contrasts_benchmark` and
`svm_contrasts_benchmark_C` (the benchmark; not called by the templates),
`svm_contrasts_searchlight` (v9.1: ridge on paired differences per sphere, closed-form
leave one subject out, sign-flip permutations as one product `H * F` per sphere, TFCE
and max-statistic FWE).

**Traps found while validating; keep them fixed.**
- **`options_needed` lists only options every study's `a2` has.** A missing one makes
  `plugin_get_options_for_analysis_script` run the GENERIC fork `a2_set_default_options`,
  which resets every option. v9.0 first listed its nine new options there. On eBPT,
  `prep_3c` then silently ran with the generic `myscaling_svm = 'raw'` instead of the
  study's `'zscoreimages'`, and `c2`, which kept the study value, looked for the wrong
  results file and skipped every contrast while exiting OK. New options get guarded
  `if ~exist` defaults after the plugin call, as in `prep_3a`.
- **`c2` infers the engine from the results** (`.metrics` and `.pm_full`:
  `predictive_model`; `.cvGS`: `oofmridataobj`; else `predict`), not from
  `ml_method_svm`. When `prep_3c` and `c2` run in one MATLAB session, as the headless
  runner does, `c2` reuses `svm_stats_results` from the workspace without loading the
  file, and `s0` has reset `ml_method_svm` to the study's `a2` value by then.
- **Do not call `weight_map_object` on the bootstrapped model.** CanlabCore's
  `@predictive_model` appends `.history` as a column in `fit`/`bootstrap` but as a row
  in `weight_map_object`; the 1x2 history `prep_3c` saves becomes 2x2 in `bootstrap`,
  and the next `weight_map_object` errors ("ambiguous dimension"). `.history` is
  SetAccess-protected. `c2` reuses the cached `weights.weight_obj` (bootstrap leaves
  `weights.w` unchanged; checked identical) and attaches `weights.p`/`fdr_sig`. The
  upstream fix, `history{end+1, 1}` in `weight_map_object.m`, is canlab/CanlabCore#96.
- **Forced-choice p uses `binocdf(k - 1, n, .5, 'upper')`**, not `1 - binocdf(...)`,
  which underflows to 0 at 91.8% of 195.

**Stability selection is conditional (v9.2).** `dostabilityselection_svm` (and
`dostabilityselection_mvpa_reg_cov` in `c2a`) is `'auto'` by default: run only when the
bootstrap collapses, i.e. more than 50% of voxels sit at the p floor `2/(nboot+1)`,
the same test that prints the collapse warning; `true`/`false` force it. Why: on
eBPT model_1 (5000 boots) 1.4-3.4% of voxels were at the floor, the FDR map held
4108/1232/1547 voxels and stability selection at the defaults (pi 0.9, E(V) 1, k 223)
46/0/13, all inside the FDR set. The defaults are an FWE-type budget on a dense L2
map, so they are kept, documented (README, c2/c2a headers), and used where FDR cannot
work. Keep these right:
- a char `'auto'` is TRUE in an `if` and errors in `||`; it is mapped to
  'auto'/'always'/'never' once (`local_stab_mode_c2`, inline in c2a), never tested as
  a logical. `prep_3c`'s legacy-engine stability selection runs only for an explicit
  `true`;
- the decision and its reason are printed, and stored on `bootstrap_svm_stats{c}`
  (`.collapsed`, `.stab_mode`, `.stab_decision`; c2a: `mvpa_bs_stats{j}`).

**Searchlight (v9.1).** Ridge, not the SVM, on purpose: permutation inference refits
every sphere per permutation, which only a closed form makes affordable. It was
validated before it went in (`VALIDATION.md` table): agreement with a per-sphere SVM within CV
noise, and familywise error 4-7% on 100 sign-flipped null datasets. Keep it that way:
- the held-out prediction formula `(f .* (H * f) - h) ./ (1 - h)` with
  `H = I - lambda * inv(K + lambda I)` was checked against brute-force refits (max
  difference 1e-15); a change to the model (intercept, centering, per-image rows instead
  of paired differences) breaks it and the sign-flip null with it;
- the k-fold option (v9.5, `'folds'`) uses `pred_T = 1 - F_T (I - H_TT) \ (F_T - (HF)_T)`,
  exact (5.8e-14 vs refits) and identical to the formula above for one subject per
  fold; folds must be constant within subject. Leave one subject out stays the default
  (faster, no fold-split randomness);
- `c2` shows both the TFCE and the voxel-level FWE map: with a widespread effect
  (eBPT model_1) TFCE merges into one cluster over most of the mask, so it alone does
  not localise;
- `table()` on regions from these maps prints a meaningless constant in its value
  column; `c2` adds `max_forced_choice`.

**Still open.** The legacy searchlight needs `searchlight_disti_Lukas`, which
canlab/CanlabCore#95 removes; `prep_3c` skips it with a warning once it is gone. Its
`voxel_size` `[2 2 2]` hardcode goes with it.

**v9.3-v9.4 (2026-12-21/22), shared with the between-person engine.** Keep:
- **`svm_linear_path_gram` is the fitting core of BOTH engines.** It fits every model in
  the span of the training rows from one Gram matrix (exact for the L2 SVM: the solution
  lies in that span). Validated against direct fitclinear fits on eBPT (`val_gram`,
  scores and weights to solver tolerance). It runs fitclinear to the optimum
  (`BetaTolerance` 0, `DeltaGradientTolerance` 1e-8, `IterationLimit` 1e6) and fixes the
  RNG per fit, restoring the caller's state, so two runs give identical scores and nulls.
  The defaults stopped at ~8x the minimum objective; do not drop the tolerances to save
  time.
- **The all-image / all-subject model (`pm_full`) uses the same tolerances**
  (`local_tight_options` in both engines). `c2`/`c2b` bootstrap that object, and
  `@predictive_model/bootstrap` copies its `modeloptions`, so the bootstrap inherits them.
- **C_best is the median log10 C over the outer folds**, snapped to the grid. `mode()`
  returned the LOWEST C whenever all folds chose differently (eBPT s10: [1.5 2 3 2.5 -3]
  -> -3, a far more regularised weight map than any fold used).
- **`tune 'auto'`**: C is tuned only in outer folds whose training rows are not separable
  at C = 1. Whole-brain data are usually separable, where C barely matters and tuning
  costs ~18x. Repeated CV (`repeats`, template default 10) and the permutation test
  repeat the WHOLE repeated procedure; the statistic is computed on the repeat-averaged
  decision values.
- **Update mode** `refit_from_saved_svm` (prep_3c) is for bringing old results up to
  date once; it never goes in `a2`.

## The between-person SVM path (prep_3d/c2b v9.x, Dec 2026)

Rewritten 2026-12-21/22 and validated on proj_eBPT_Yoni model_1 (HC vs CLBP, study copies
`s10`/`s11`); benchmark against LaBGAScore's TDT script and reference numbers in
`VALIDATION.md`, usage in the README's "Between-person SVM" section. `prep_3e` (the same on condition images) is
retired into `mygroupnamefield_svm_between = 'conditions'`.

**Files.** `svm_betweenperson_get_data` (one image per subject, group and nuisance
columns from `DAT.BETWEENPERSON`, mask via `plugin_resample_mask_to_data`, scaling incl.
`'zscorevoxels'`), `svm_betweenperson_predictive_model` (stratified repeated folds, C
`'auto'`, class weighting, AUC with DeLong CI, whole-procedure permutation, nuisance
benchmark, `pm_full`), `svm_betweenperson_searchlight` (ridge, closed-form CV on the same
folds, label permutations within folds, TFCE / max-statistic FWE, TFCE FDR),
`svm_residualize_map` (in-fold residualisation as a linear map), `svm_linear_path_gram`
(shared core).

**Keep these right.**
- **In-fold residualisation is a linear map R of all subjects' images** built from the
  TRAINING subjects' coefficients (`residualizeFold` rules: covariates centred on the
  training mean, intercept absorbed, columns constant within the fold dropped). The Gram
  core then works on R G R', so permutations stay cheap: the covariates do not depend on
  the labels. Residualising on all subjects before CV, as the TDT script does, lets the
  test subjects inform the nuisance fit; do not reintroduce it. The searchlight applies
  the same R per sphere.
- **Within-subject covariates are not offered on purpose**: a subject-level covariate is
  identical for both images of a subject and cancels in forced choice.
- **`c2b` reads the nuisance variables `prep_3d` used from its results**, not from `a2`,
  and with covariates bootstraps images residualised on all subjects, matching `pm_full`.
- **AUC is primary.** With class weighting the decision threshold is still not
  calibrated (eBPT: sensitivity 84, specificity 38), so balanced accuracy at 0 is
  descriptive only.
- **Name length.** MATLAB allows 63 characters for a script name; a study prefix like
  `ebptyoni_secondlevel_m1_s10_` plus `prep_3d_run_SVM_betweenperson_contrasts` is 67.
  Study copies drop `run_` (`..._s10_prep_3d_SVM_betweenperson_contrasts.m`).
- **TDT script (LaBGAScore `decoding_toolbox`) is legacy**: kept for DISCOVERIE/CFS
  reproducibility; new between-person decoding uses `prep_3d`.

## The single-trial path and mediation (prep_3f v4.x, c2f v7.x, c2g v3.x, c2h v1.2; Dec 2026)

Evidence in `VALIDATION.md` (Single-trial regression, Multivariate mediation). Do not break:

- **prep_3f matches, never sorts.** Each trial = the SPM design column its con image
  isolates (weight exactly 1); vif by regressor name; outcome by run + condition + onset
  (± `onset_tolerance_dat_st`). Exactly one match at every step for every trial, else
  list all problems and stop without saving. v3.4 sorted con names against rows in
  their own order, and its checks looped over the last row only.
- **The engine (`mvpa_st_predictive_model`) computes in trial space**: weights and
  predictions equal `@predictive_model` with `fit_lassopcr`/`fit_pcr` to ~1e-13
  (`test_mvpa_st_predictive_model.m`, T1–T6; set `test_object_file` first). Folds are
  grouped by subject at both levels; each fold's decomposition is computed once and reused
  across permutations (PCA does not see Y). Keep T1–T6 passing after any engine edit.
- **Only `'lassopcr'` and `'pcr'`**, by decision (benchmark in VALIDATION.md).
- **Subjects without a within-subject r are left out** of the within mean and of the
  within/two_level nulls (v1.1); never clip a NaN r (MATLAB `min`/`max` skip NaN).
- **c2f and c2g always reload `fmri_dat`** (c2f v7.1, c2g v3.1): both change it in place
  (outcome column, group subset, mask, scaling, z-scored Y). Do not restore the
  `if ~exist('fmri_dat','var')` guard.
- **c2f passes subject IDs to the engine**, which sorts them; folds equal the index
  version only because prep_3f writes the trial table sorted by subject. Keep it sorted.
- **c2g's X comes only from `contrasts_pdm`** or the signs of two-condition
  `DAT.contrasts` rows, with exact condition matching. Never recode X inside a
  condition's block of trials (the v2.1 defect: X constant).
- **c2h's options never share names with c2g's** (`*_pdm_bp` vs `*_pdm`); a2's c2g block
  once switched c2h's bootstrap off. PDM runs are seeded (`seed_pdm_bp`).
- Study copies of c2f before v7.0, prep_3f before v4.0 and c2g before v3.0 are not
  updated by this repo; their results need the VALIDATION.md warnings.

## Figures and signature families (Dec 2026)

Evidence in `VALIDATION.md` (Figures; Signature responses). Do not break:

- **A `figure;` before every montage that is not `'regioncenters'` or `'multirow'`.**
  The default `'compact'` montage (`canlab_results_fmridisplay`) draws into the
  CURRENT figure, so without it a weight map lands on the permutation histogram, the
  ROC curve or the previous regioncenters figure. Interactive and headless runs alike:
  not a display artefact. `'regioncenters'` opens its own tagged figure; adding a
  `figure;` there leaves a blank one. Fixed 2026-12-23 in prep_3c v9.5, c2 v9.4,
  prep_3d v9.3, c2b v9.3, c2f v7.2, c2g v3.2.
- **`d` and `h` correct and plot through the same two plugins**
  (`plugin_signature_family_correct`, `plugin_signature_family_violin`; d's test is
  `plugin_signature_onesample_test`). Change the
  correction set or the marks there, not in one script. The violin data must come in
  the table's order (h v1.1 mixed sorted labels with unsorted data).
- **h v1.2's tables equal v1.1's** (eBPT model_1, 6 csv + mat identical); rerun that
  comparison after any refactor of either plugin.
- **No script-local functions called from a cell that prints or snaps.** In R2021a,
  `publish()` moves the output of such a cell to the end of the report, under the
  last heading (reproduced 2026-12-23 with a three-cell test script; d v2.0's first
  run showed every table and figure under "LOCAL FUNCTIONS"). Put the helper in its
  own file (`plugin_signature_onesample_test`). h's local functions happen not to
  trigger it; do not rely on that.
- **Plots of a heavy-tailed diagnostic go on a log axis** (prep_3f v4.1 vifs: one vif
  of 70572 put the 2858 others on the zero line of a linear axis).
- **c2f passes `'exclude_low_range_X'` to `line_plot_multisubject`.** Its slope test
  averages raw per-subject slopes and was swamped by one subject with near-constant
  ratings (eBPT s5: b = 0.41, p = .38, median slope 0.05). The primary within-subject
  test is c2f's own mean Fisher z.

## Mask resampling: do not re-introduce `mask.dat(mask.dat < 1) = 0`

Fixed 2026-12-18 (prep_3a v9.10, c2a v9.1, c2h v1.1, c2i v1.3; prep_3c/c2_SVM v9.0) by routing every mask through
`plugin_resample_mask_to_data`. Two defects, both measured:

- **Erosion.** `resample_space` interpolates linearly, so a resampled binary mask holds
  fractions wherever a data voxel straddles the mask edge; keeping only values of exactly 1
  strips a one-voxel shell off every surface. The 2 mm CANlab2023 GM mask on proj_eBPT_Yoni's
  2.68 mm data: 62,664 -> 38,271 voxels (-39%), mostly thin cortex. Re-binarizing at >= 0.5
  keeps the volume.
- **Missed grid offsets.** The scripts resampled only when the VOXEL SIZE differed. A 2 mm
  mask on the FSL/MNI 91x109x91 grid (voxel centres on even mm) and fmriprep's 2 mm
  97x115x97 grid (centres on odd half-mm) have the same voxel size, so nothing was resampled
  here and `apply_mask` resampled internally, keeping every non-zero voxel: DILATION
  (`stress_neurosyn_mask.nii` 7,317 -> 15,547). Had it been resampled here, `< 1 -> 0` would
  have kept 2,342. `compare_space` (dimensions and affine) now decides; >= 0.5 gives 6,871.
  c2a's old check compared a voxel-size vector with the image OBJECT and so always resampled.

`e1_corr_patterns` (v1.3) had the dilating variant (bare `resample_space`, then `apply_mask`) and now uses the helper too.

Studies on fmriprep 2 mm data with the CANlab 2 mm masks were unaffected (identical grid,
`resample_space` returns exact 0/1 - verified bit-identical). Affected: data at another
resolution (proj_eBPT_Yoni), and masks on another grid (DISCOVERIE models 2a-2g nsmask runs,
unreported).

## Searchlight correlation: do not go back to CanlabCore's `searchlight_correlation`

Found 2026-12-18 while fixing `e1_corr_patterns`'s mask; `e1` v1.3 calls the fork helper
`plugin_searchlight_correlation` instead. CanlabCore's function (as of that date) has two
defects, both measured on proj_eBPT_Yoni:

- `dat1.dat(searchlight_indx)` indexes a voxels x images matrix with a one-image-long logical
  vector, which MATLAB applies to the FIRST COLUMN: with several images per object (e1 passed
  all subjects) every map was subject 1's (max |dr| = 0 against subject 1 alone).
- `volInfo.xyzlist` is `uint16`, so `xyz - seed` saturates at 0 below the seed: the "sphere"
  took in every voxel at lower x, y and z at any distance (sphere sizes 77-135 voxels instead
  of 27-82 in a 555-voxel test region, radius 4).

The helper matches a brute-force `corr` per sphere to 1e-14 (Pearson, Spearman, Kendall;
group and within level, t and p of the within-level test too). Pearson uses sparse sphere sums
(A' * X) for all subjects at once: 195 subjects x 62,664 voxels in 3 s (group) / 12 s
(within), 97,112 voxels within in 22 s; Spearman within ~11 min per pair (ranks per sphere), Kendall group 20 s. e1 results from v1.2 and earlier (proj_erythritol
4a/4b `*_corr_patterns_*`) are not interpretable. Reported upstream in canlab/CanlabCore#95 (2026-12-18), which also removes `searchlight_disti_Lukas`.

## Conventions for editing these templates

Recorded 2026-10-08 from an agent memory store that is not version-controlled, so
it survives the move to the team plan.

- **The `a2` boilerplate note goes inline under `*OPTIONS*`**, not in its own
  `*NOTES*` section. The note is the recurring "defaults are specified in
  `a2_set_default_options` for any given model, but if you want to run the same
  model with different options, make a copy of this script with a letter index
  (e.g. `_s6a_`) and change the default below". Eleven already-approved scripts
  (`prep_2`, `prep_3`, `prep_3a`, `c2a`, `prep_3c`, `c2_SVM_contrasts_masked`,
  `prep_3f`, `prep_3g`, `c2f`, `c2g`, `prep_4`) inline it; match that. A script's
  own `*NOTES*` section is for genuinely different content — caveats, known bugs,
  WIP status, non-obvious runtime behaviour.
- **A script's `options_needed` lists only options every study's `a2` defines.**
  Options added later get guarded defaults in the script
  (`if ~exist('x','var') || isempty(x), x = ...; end`) and an entry in the fork's `a2`
  template. See [The SVM path](#the-svm-path-prep_3cc2-v90-dec-2026) for what happens otherwise.
- **`README.md` describes intended usage, not known defects.** Quirks, naming
  mismatches and bugs belong in a fix backlog, not baked into the reference doc as
  if they were permanent behaviour.
- **Behaviour-changing edits to a Group 2 core script go into a `test_`-prefixed
  copy first** (e.g. `test_figs_prep_3a_...`), leaving the canonical script
  untouched until the change has been validated against real project data. Pure
  header/documentation edits go directly into the canonical file. The risk
  categories are different: a doc edit cannot change what a run produces.
- **Live Scripts / `.mlx` / `export()` have been investigated and rejected** — do
  not re-research from scratch. The Live Editor's inline figure capture is not more
  DPI-independent than `publish()` + `snapnow`; `export()`'s `FigureResolution`
  applies only to PDF/LaTeX/Markdown/Jupyter output and only accepts Live
  Scripts as input, so it does nothing for the HTML workflow; and the git-diffable
  plain-text Live Script format needs R2025a while this server runs **R2021a**, so
  any Live Script here would have to be a binary `.mlx` — against this repo's whole
  plain-text, copy-and-edit model. Worth a fresh look only if a **PDF** deliverable
  becomes a real requirement.

## Where to look for more detail

`a0_begin_here_readme.m` and `list_of_scripts_and_workflow.m` cover the full generic CANlab toolbox (all ~80 scripts, out of scope for the current documentation effort) — useful background on conventions, but don't duplicate their content wholesale.

## Start from the repo, not from a sibling study

**Always build a study's scripts from the most recent version in the repo.** Use
an older study's copies only as an *example* of which study-specific adaptations
to make, never as the thing you copy and rename.

**Why:** study copies are frozen when they are made and then drift. Measured on
2026-10-01, `proj_bitter-reward`'s second-level copies were behind the current
templates by 66 lines (`a_set_up_paths`), 144 (`a2_set_default_options`), 460
(`prep_2`) and 628 (`prep_3`) - and the last two are
`core_scripts_to_run_without_modifying`, so more than half the current script was
simply missing. Two fixes already upstream were absent, including the
`scriptsdir`/`modelname_2nd` correction that sends a variant model's scripts dir
at the wrong model.

**How to apply:** copy the template, then port only the genuinely
study-specific values from the old copy. Distinguish those from stale defaults by
checking the template's own history - `git log -L '/^<option> /,+1:<file>'`. On
that same date, of five option differences in `a2_set_default_options`, two
(`atlasname_glm = 'canlab2023_fine_2mm'`, `similarity_metric_sigs = 'dotproduct'`)
were former template defaults rather than study choices, and only three
(`doroi_analysis`, `keyword_sigs`, `subjs2exclude_data`) were real.
