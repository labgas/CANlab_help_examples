# CANlab_help_examples (LaBGAS fork) — dependency overview

> **Generated file — do not edit.** Regenerate with
> `LaBGAScore_dep_report('/data/master_github_repos/CANlab_help_examples', 'files', <the 46 files documented here>, 'outdir', '/data/master_github_repos/CANlab_help_examples/Second_level_analysis_template_scripts')`
> (see `clean/LaBGAScore_dep_report.m` in LaBGAScore).
> Generated 2026-12-23 by MATLAB 2021a.

This document records which **external** functions each file calls and which
repository those live in. Calls that resolve back into this repository, and
MathWorks' own functions, are omitted.

Direct calls only (depth 1). The transitive closure of a second-level
script runs to thousands of files and reduces to "CanlabCore and SPM";
it is what the provenance tooling uses, for a different purpose.

## How to read this

Resolution is static, and MATLAB makes some of it genuinely undecidable.
Every edge carries a confidence, and the uncertain ones are reported rather
than guessed:

| Confidence | Meaning |
|---|---|
| `resolved` | exactly one definition exists for this name |
| `ambiguous` | several classes define it — e.g. `threshold` exists in `@atlas`, `@glm_map`, `@image_vector` and `@statistic_image`. Deciding which one runs needs type inference these workspace-chained scripts do not support. All candidates are listed. |
| `dotcall` | called as `obj.name(...)`, matched to a class method by name. Could also be a struct field. |
| `dynamic` | the file uses `feval`/`eval`/`str2func`, so its real call set cannot be recovered statically |
| `unparseable` | the file has a syntax error and could not be walked |

## Summary

| Script | Domain | Depends on | Direct calls | Caveats |
|---|---|---|---:|---:|
| `a2_set_default_options` | Second_level_analysis_template_scripts | — | 0 | 0 |
| `a_set_up_paths_always_run_first` | Second_level_analysis_template_scripts | LaBGAScore | 2 | 0 |
| `c2_SVM_contrasts_masked` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore | 14 | 3 |
| `c2a_second_level_regression` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore | 21 | 3 |
| `c2b_SVM_betweenperson_contrasts` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore | 8 | 3 |
| `c2f_run_MVPA_regression_st` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore, ooFmriDataObjML | 25 | 22 |
| `c2g_run_mediation_st` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore, MediationToolbox | 12 | 5 |
| `c2h_run_mediation_betweenperson` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore, MediationToolbox | 8 | 1 |
| `c2i_dice_conjunction` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore | 16 | 6 |
| `d10_signature_riverplots` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore | 4 | 0 |
| `d_signature_responses_generic` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore | 7 | 3 |
| `e1_corr_patterns` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore | 9 | 0 |
| `h_signature_responses_group_diff` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore | 8 | 1 |
| `mvpa_reg_cov_benchmark_algorithms` | Second_level_analysis_template_scripts | CanlabCore | 5 | 2 |
| `mvpa_reg_cov_oofmri` | Second_level_analysis_template_scripts | CanlabCore, ooFmriDataObjML | 7 | 2 |
| `mvpa_reg_cov_predictive_model` | Second_level_analysis_template_scripts | CanlabCore | 8 | 2 |
| `mvpa_reg_cov_require_resampling_fix` | Second_level_analysis_template_scripts | — | 0 | 0 |
| `mvpa_reg_cov_stability_from_boot` | Second_level_analysis_template_scripts | CanlabCore | 2 | 0 |
| `mvpa_reg_cov_tuned_nested` | Second_level_analysis_template_scripts | CanlabCore | 6 | 4 |
| `mvpa_st_predictive_model` | Second_level_analysis_template_scripts | CanlabCore | 4 | 1 |
| `plugin_resample_mask_to_data` | Second_level_analysis_template_scripts | CanlabCore | 2 | 0 |
| `plugin_searchlight_correlation` | Second_level_analysis_template_scripts | CanlabCore | 2 | 0 |
| `plugin_signature_family_correct` | Second_level_analysis_template_scripts | LaBGAScore | 1 | 0 |
| `plugin_signature_family_violin` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore | 4 | 0 |
| `plugin_signature_onesample_test` | Second_level_analysis_template_scripts | — | 0 | 0 |
| `prep_1_set_conditions_contrasts_colors` | Second_level_analysis_template_scripts | CanlabCore | 2 | 0 |
| `prep_1b_prep_behavioral_data` | Second_level_analysis_template_scripts | — | 0 | 0 |
| `prep_2_load_image_data_and_save` | Second_level_analysis_template_scripts | CanlabCore, ComBatHarmonization, LaBGAScore, canlab_single_trials, spm12 | 11 | 1 |
| `prep_3_calc_univariate_contrast_maps_and_save` | Second_level_analysis_template_scripts | CanlabCore, ComBatHarmonization, LaBGAScore | 6 | 0 |
| `prep_3a_run_second_level_regression_and_save` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore | 36 | 4 |
| `prep_3c_run_SVMs_on_contrasts_masked` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore, ooFmriDataObjML | 22 | 5 |
| `prep_3d_run_SVM_betweenperson_contrasts` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore | 6 | 1 |
| `prep_3f_create_st_object` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore, canlab_single_trials | 4 | 2 |
| `prep_3g_create_fmri_data_runwise_contrast_object` | Second_level_analysis_template_scripts | CanlabCore, canlab_single_trials | 2 | 1 |
| `prep_4_apply_signatures_and_save` | Second_level_analysis_template_scripts | CanlabCore, MasksPrivate, Neuroimaging_Pattern_Masks | 3 | 0 |
| `svm_betweenperson_get_data` | Second_level_analysis_template_scripts | CanlabCore | 5 | 2 |
| `svm_betweenperson_predictive_model` | Second_level_analysis_template_scripts | CanlabCore | 4 | 2 |
| `svm_betweenperson_searchlight` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore | 2 | 0 |
| `svm_contrasts_benchmark` | Second_level_analysis_template_scripts | CanlabCore | 4 | 2 |
| `svm_contrasts_benchmark_C` | Second_level_analysis_template_scripts | CanlabCore | 5 | 2 |
| `svm_contrasts_cross_classify` | Second_level_analysis_template_scripts | — | 0 | 0 |
| `svm_contrasts_get_data` | Second_level_analysis_template_scripts | CanlabCore | 4 | 1 |
| `svm_contrasts_predictive_model` | Second_level_analysis_template_scripts | CanlabCore | 3 | 1 |
| `svm_contrasts_searchlight` | Second_level_analysis_template_scripts | CanlabCore, LaBGAScore | 2 | 0 |
| `svm_linear_path_gram` | Second_level_analysis_template_scripts | — | 0 | 0 |
| `svm_residualize_map` | Second_level_analysis_template_scripts | — | 0 | 0 |

## Dependencies by repository

| Repository | Call edges | Distinct functions |
|---|---:|---:|
| CanlabCore | 293 | 75 |
| LaBGAScore | 44 | 15 |
| ooFmriDataObjML | 22 | 14 |
| canlab_single_trials | 4 | 2 |
| MediationToolbox | 3 | 2 |
| spm12 | 3 | 2 |
| ComBatHarmonization | 2 | 1 |
| MasksPrivate | 1 | 1 |
| Neuroimaging_Pattern_Masks | 1 | 1 |

## Per-script detail

### `a2_set_default_options`

`Second_level_analysis_template_scripts/b_copy_to_local_scripts_dir_and_modify/a2_set_default_options.m`

No external dependencies.

### `a_set_up_paths_always_run_first`

`Second_level_analysis_template_scripts/b_copy_to_local_scripts_dir_and_modify/a_set_up_paths_always_run_first.m`

**LaBGAScore**

- `LaBGAScore_firstlevel_s1_options_dsgn_struct`
- `LaBGAScore_prep_s0_define_directories`

### `c2_SVM_contrasts_masked`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/c2_SVM_contrasts_masked.m`

**CanlabCore**

- `barplot_columns`
- `colormap_tor`
- `create_figure`
- `fmri_mask_image` *(@fmri_mask_image)*
- `load_atlas`
- `montage` *(@region)* — `ambiguous`
- `print_matrix`
- `region` *(@region)*
- `roc_plot`
- `size` *(@inplace)* — `dotcall`
- `threshold` *(@atlas)* — `ambiguous_within_repo`, 5 candidates
- `title_montage` *(@fmridisplay)*

**LaBGAScore**

- `plugin_set_figure_size`
- `thresholded_fmri_data_from_statistic_image`

### `c2a_second_level_regression`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/c2a_second_level_regression.m`

**CanlabCore**

- `addblobs` *(@fmridisplay)* — `ambiguous_within_repo`, 2 candidates
- `algorithm` *(@algorithm)* — `dotcall`
- `apply_mask` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `atlas2region` *(@atlas)*
- `canlab_results_fmridisplay`
- `downsample_parcellation` *(@atlas)* — `dotcall`
- `fmri_mask_image` *(@fmri_mask_image)*
- `get_wh_image` *(@image_vector)*
- `load_atlas`
- `montage` *(@region)* — `ambiguous`
- `region` *(@region)*
- `replace_empty` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `resample_space` *(@image_vector)* — `ambiguous_within_repo`, 2 candidates
- `table_of_atlas_regions_covered` *(@image_vector)* — `ambiguous_within_repo`, 2 candidates
- `threshold` *(@atlas)* — `ambiguous_within_repo`, 5 candidates
- `title_montage` *(@fmridisplay)*

**LaBGAScore**

- `LaBGAScore_region_table`
- `LaBGAScore_region_table_safe`
- `LaBGAScore_smart_parallel_pool_setup`
- `plugin_set_figure_size`
- `tfce_fwe_from_null`

### `c2b_SVM_betweenperson_contrasts`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/c2b_SVM_betweenperson_contrasts.m`

**CanlabCore**

- `fmri_mask_image` *(@fmri_mask_image)*
- `load_atlas`
- `montage` *(@region)* — `ambiguous`
- `region` *(@region)*
- `size` *(@inplace)* — `dotcall`
- `threshold` *(@atlas)* — `ambiguous_within_repo`, 5 candidates
- `title_montage` *(@fmridisplay)*

**LaBGAScore**

- `plugin_set_figure_size`

### `c2f_run_MVPA_regression_st`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/c2f_run_MVPA_regression_st.m`

**CanlabCore**

- `addblobs` *(@fmridisplay)* — `ambiguous_within_repo`, 2 candidates
- `apply_mask` *(@fmri_surface_data)* — `dotcall`, 2 candidates
- `canlab_results_fmridisplay`
- `fit` *(@glm_map)* — `dotcall`, 2 candidates
- `fmri_mask_image` *(@fmri_mask_image)*
- `get_wh_image` *(@image_vector)*
- `line_plot_multisubject`
- `load_atlas`
- `montage` *(@region)* — `ambiguous`
- `pipeline` *(@pipeline)* — `ambiguous`
- `plot` *(@fmri_data)* — `dotcall`, 12 candidates
- `region` *(@region)*
- `rescale` *(@fmri_data)* — `dotcall`
- `statistic_image` *(@statistic_image)*
- `test` *(@algorithm)* — `dotcall`
- `threshold` *(@atlas)* — `ambiguous_within_repo`, 5 candidates
- `title_montage` *(@fmridisplay)*

**LaBGAScore**

- `LaBGAScore_smart_parallel_pool_setup`
- `plugin_set_figure_size`

**ooFmriDataObjML**

- `bayesOptCV`
- `crossValScore`
- `cvpartition2`
- `fmri2VxlFeatTransformer`
- `get_mse`
- `mlpcrRegressor`
- `pipeline` — `ambiguous`

### `c2g_run_mediation_st`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/c2g_run_mediation_st.m`

**CanlabCore**

- `apply_mask` *(@fmri_surface_data)* — `dotcall`, 2 candidates
- `autolabel_regions_using_atlas` *(@region)*
- `fmri_mask_image` *(@fmri_mask_image)*
- `get_wh_image` *(@image_vector)*
- `history` *(@image_vector)* — `dotcall`
- `load_atlas`
- `montage` *(@region)* — `ambiguous`
- `region` *(@region)*
- `rescale` *(@fmri_data)* — `dotcall`
- `title_montage` *(@fmridisplay)*

**LaBGAScore**

- `plugin_set_figure_size`

**MediationToolbox**

- `multivariateMediation`

### `c2h_run_mediation_betweenperson`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/c2h_run_mediation_betweenperson.m`

**CanlabCore**

- `apply_mask` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `fmri_mask_image` *(@fmri_mask_image)*
- `get_wh_image` *(@image_vector)*
- `group` *(@group)* — `dotcall`
- `load_atlas`

**LaBGAScore**

- `LaBGAScore_pdm_report`

**MediationToolbox**

- `multivariateMediation`
- `plotPDM`

### `c2i_dice_conjunction`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/c2i_dice_conjunction.m`

**CanlabCore**

- `addblobs` *(@fmridisplay)* — `ambiguous_within_repo`, 2 candidates
- `apply_mask` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `canlab_results_fmridisplay`
- `downsample_parcellation` *(@atlas)* — `dotcall`
- `fmri_mask_image` *(@fmri_mask_image)*
- `get_wh_image` *(@image_vector)*
- `load_atlas`
- `region` *(@region)*
- `threshold` *(@atlas)* — `dotcall`, 5 candidates
- `title_montage` *(@fmridisplay)*

**LaBGAScore**

- `LaBGAScore_dice_conjunction`
- `LaBGAScore_region_table`
- `LaBGAScore_region_table_safe`
- `LaBGAScore_smart_parallel_pool_setup`
- `group_tfce_from_subject_maps`
- `plugin_set_figure_size`

### `d10_signature_riverplots`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/d10_signature_riverplots.m`

**CanlabCore**

- `load_image_set`
- `riverplot` *(@fmri_data)* — `ambiguous_within_repo`, 2 candidates
- `seaborn_colors`

**LaBGAScore**

- `plugin_set_figure_size`

### `d_signature_responses_generic`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/d_signature_responses_generic.m`

**CanlabCore**

- `barplot_columns`
- `create_figure`
- `format_strings_for_legend`
- `mean` *(@fmri_surface_data)* — `dotcall`, 2 candidates
- `region` *(@region)* — `dotcall`

**LaBGAScore**

- `LaBGAScore_Storey_FDR`
- `plugin_set_figure_size`

### `e1_corr_patterns`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/e1_corr_patterns.m`

**CanlabCore**

- `addblobs` *(@fmridisplay)* — `ambiguous_within_repo`, 2 candidates
- `apply_mask` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `canlab_results_fmridisplay`
- `fmri_mask_image` *(@fmri_mask_image)*
- `load_atlas`
- `region` *(@region)*
- `threshold` *(@atlas)* — `ambiguous_within_repo`, 5 candidates
- `title_montage` *(@fmridisplay)*

**LaBGAScore**

- `plugin_set_figure_size`

### `h_signature_responses_group_diff`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/h_signature_responses_group_diff.m`

**CanlabCore**

- `barplot_columns`
- `create_figure`
- `mediansplit`
- `region` *(@region)* — `dotcall`
- `seaborn_colors`
- `ttest2_printout`

**LaBGAScore**

- `LaBGAScore_Storey_FDR`
- `plugin_set_figure_size`

### `mvpa_reg_cov_benchmark_algorithms`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/mvpa_reg_cov_benchmark_algorithms.m`

**CanlabCore**

- `algorithm` *(@algorithm)* — `dotcall`
- `crossval` *(@predictive_model)* — `ambiguous`
- `cv_scorer` *(@cv_scorer)*
- `cv_splitter` *(@cv_splitter)*
- `predictive_model` *(@predictive_model)*

### `mvpa_reg_cov_oofmri`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/mvpa_reg_cov_oofmri.m`

**CanlabCore**

- `pipeline` *(@pipeline)* — `ambiguous`

**ooFmriDataObjML**

- `crossValPredict`
- `cvpartition2`
- `fmri2VxlFeatTransformer`
- `get_r`
- `gridSearchCV`
- `pcrRegressor`
- `pipeline` — `ambiguous`

### `mvpa_reg_cov_predictive_model`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/mvpa_reg_cov_predictive_model.m`

**CanlabCore**

- `algorithm` *(@algorithm)* — `dotcall`
- `bootstrap` *(@predictive_model)*
- `crossval` *(@predictive_model)* — `ambiguous`
- `cv_scorer` *(@cv_scorer)*
- `cv_splitter` *(@cv_splitter)*
- `permutation_test` *(@predictive_model)*
- `predictive_model` *(@predictive_model)*
- `weight_map_object` *(@predictive_model)*

### `mvpa_reg_cov_require_resampling_fix`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/mvpa_reg_cov_require_resampling_fix.m`

No external dependencies.

### `mvpa_reg_cov_stability_from_boot`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/mvpa_reg_cov_stability_from_boot.m`

**CanlabCore**

- `stability_selection` *(@predictive_model)*
- `weight_map_object` *(@predictive_model)*

### `mvpa_reg_cov_tuned_nested`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/mvpa_reg_cov_tuned_nested.m`

**CanlabCore**

- `algorithm` *(@algorithm)* — `dotcall`
- `fit` *(@predictive_model)* — `ambiguous`
- `predict` *(@predictive_model)* — `ambiguous`
- `predictive_model` *(@predictive_model)*
- `rmse` *(@loss)* — `dotcall`
- `weight_map_object` *(@predictive_model)*

### `mvpa_st_predictive_model`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/mvpa_st_predictive_model.m`

**CanlabCore**

- `FDR`
- `fit` *(@predictive_model)* — `ambiguous`
- `get_wh_image` *(@image_vector)*
- `predictive_model` *(@predictive_model)*

### `plugin_resample_mask_to_data`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/plugin_resample_mask_to_data.m`

**CanlabCore**

- `compare_space` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `resample_space` *(@image_vector)* — `ambiguous_within_repo`, 2 candidates

### `plugin_searchlight_correlation`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/plugin_searchlight_correlation.m`

**CanlabCore**

- `replace_empty` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `statistic_image` *(@statistic_image)*

### `plugin_signature_family_correct`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/plugin_signature_family_correct.m`

**LaBGAScore**

- `LaBGAScore_Storey_FDR`

### `plugin_signature_family_violin`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/plugin_signature_family_violin.m`

**CanlabCore**

- `create_figure`
- `seaborn_colors`
- `violinplot`

**LaBGAScore**

- `plugin_set_figure_size`

### `plugin_signature_onesample_test`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/plugin_signature_onesample_test.m`

No external dependencies.

### `prep_1_set_conditions_contrasts_colors`

`Second_level_analysis_template_scripts/b_copy_to_local_scripts_dir_and_modify/prep_1_set_conditions_contrasts_colors.m`

**CanlabCore**

- `colorcube_colors`
- `format_strings_for_legend`

### `prep_1b_prep_behavioral_data`

`Second_level_analysis_template_scripts/b_copy_to_local_scripts_dir_and_modify/prep_1b_prep_behavioral_data.m`

No external dependencies.

### `prep_2_load_image_data_and_save`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_2_load_image_data_and_save.m`

**CanlabCore**

- `check_valid_imagename`
- `create_figure`
- `enforce_variable_types` *(@image_vector)*
- `fmri_data` *(@fmri_data)*
- `fmri_mask_image` *(@fmri_mask_image)*
- `qc_metrics_second_level` *(@image_vector)*

**ComBatHarmonization**

- `combat`

**LaBGAScore**

- `plugin_set_figure_size`

**canlab_single_trials**

- `fmri_data_st` *(@fmri_data_st)*

**spm12**

- `conditions` *(@meeg)* — `dotcall`
- `spm_select` — `ambiguous_within_repo`, 2 candidates

### `prep_3_calc_univariate_contrast_maps_and_save`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_3_calc_univariate_contrast_maps_and_save.m`

**CanlabCore**

- `create_figure`
- `enforce_variable_types` *(@image_vector)*
- `qc_metrics_second_level` *(@image_vector)*
- `replace_empty` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates

**ComBatHarmonization**

- `combat`

**LaBGAScore**

- `plugin_set_figure_size`

### `prep_3a_run_second_level_regression_and_save`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_3a_run_second_level_regression_and_save.m`

**CanlabCore**

- `addblobs` *(@fmridisplay)* — `ambiguous_within_repo`, 2 candidates
- `apply_mask` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `apply_parcellation` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `atlas2region` *(@atlas)*
- `barplot_columns`
- `canlab_results_fmridisplay`
- `compare_space` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `create_figure`
- `downsample_parcellation` *(@atlas)* — `dotcall`
- `fmri_mask_image` *(@fmri_mask_image)*
- `get_wh_image` *(@image_vector)*
- `getvif`
- `hansen_neurotransmitter_maps` *(@image_vector)*
- `intercept`
- `load_atlas`
- `merge_atlases` *(@atlas)*
- `montage` *(@region)* — `ambiguous`
- `plot_correlation_matrix`
- `plot_vertical_line`
- `region` *(@region)*
- `resample_space` *(@image_vector)* — `ambiguous_within_repo`, 2 candidates
- `robfit_parcelwise` *(@fmri_data)*
- `run_diagnostics` *(@glm_map)*
- `scn_standard_colors`
- `ste`
- `test` *(@algorithm)* — `dotcall`
- `threshold` *(@atlas)* — `ambiguous_within_repo`, 5 candidates
- `title_montage` *(@fmridisplay)*
- `validate_object` *(@fmri_data)* — `ambiguous_within_repo`, 2 candidates

**LaBGAScore**

- `LaBGAScore_Storey_FDR`
- `LaBGAScore_bf_regression`
- `LaBGAScore_dummy_code`
- `LaBGAScore_smart_parallel_pool_setup`
- `group_tfce_from_subject_maps`
- `plugin_set_figure_size`
- `thresholded_fmri_data_from_statistic_image`

### `prep_3c_run_SVMs_on_contrasts_masked`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_3c_run_SVMs_on_contrasts_masked.m`

**CanlabCore**

- `apply_mask` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `enforce_variable_types` *(@image_vector)*
- `fit` *(@glm_map)* — `dotcall`, 2 candidates
- `fmri_mask_image` *(@fmri_mask_image)*
- `group` *(@group)*
- `montage` *(@region)* — `ambiguous`
- `pipeline` *(@pipeline)* — `ambiguous`
- `region` *(@region)*
- `searchlight_disti_Lukas`
- `sec2hms`
- `stability_selection` *(@predictive_model)*
- `title_montage` *(@fmridisplay)*
- `trim_mask` *(@image_vector)*

**LaBGAScore**

- `LaBGAScore_smart_parallel_pool_setup`
- `plugin_set_figure_size`

**ooFmriDataObjML**

- `bayesOptCV`
- `crossValScore`
- `cvpartition2`
- `fmri2VxlFeatTransformer`
- `get_f1_macro`
- `get_hinge_loss`
- `linearSvmClf`
- `pipeline` — `ambiguous`

### `prep_3d_run_SVM_betweenperson_contrasts`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_3d_run_SVM_betweenperson_contrasts.m`

**CanlabCore**

- `fmri_mask_image` *(@fmri_mask_image)*
- `montage` *(@region)* — `ambiguous`
- `region` *(@region)*
- `title_montage` *(@fmridisplay)*

**LaBGAScore**

- `LaBGAScore_smart_parallel_pool_setup`
- `plugin_set_figure_size`

### `prep_3f_create_st_object`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_3f_create_st_object.m`

**CanlabCore**

- `get_wh_image` *(@image_vector)* — `ambiguous`
- `remove_empty` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates

**LaBGAScore**

- `plugin_set_figure_size`

**canlab_single_trials**

- `fmri_data_st` *(@fmri_data_st)*
- `get_wh_image` *(@fmri_data_st)* — `ambiguous`

### `prep_3g_create_fmri_data_runwise_contrast_object`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_3g_create_fmri_data_runwise_contrast_object.m`

**CanlabCore**

- `image_math` *(@image_vector)*

**canlab_single_trials**

- `fmri_data_st` *(@fmri_data_st)*

### `prep_4_apply_signatures_and_save`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_4_apply_signatures_and_save.m`

**CanlabCore**

- `ste`

**MasksPrivate**

- `apply_nps`

**Neuroimaging_Pattern_Masks**

- `apply_all_signatures`

### `svm_betweenperson_get_data`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/svm_betweenperson_get_data.m`

**CanlabCore**

- `apply_mask` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `group` *(@group)* — `dotcall`
- `remove_empty` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `replace_empty` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `rescale` *(@fmri_data)* — `dotcall`

### `svm_betweenperson_predictive_model`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/svm_betweenperson_predictive_model.m`

**CanlabCore**

- `fit` *(@predictive_model)* — `ambiguous`
- `predict` *(@predictive_model)* — `ambiguous`
- `predictive_model` *(@predictive_model)*
- `weight_map_object` *(@predictive_model)*

### `svm_betweenperson_searchlight`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/svm_betweenperson_searchlight.m`

**CanlabCore**

- `statistic_image` *(@statistic_image)*

**LaBGAScore**

- `tfce_volume`

### `svm_contrasts_benchmark`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/svm_contrasts_benchmark.m`

**CanlabCore**

- `fit` *(@predictive_model)* — `ambiguous`
- `fmri_mask_image` *(@fmri_mask_image)*
- `predict` *(@predictive_model)* — `ambiguous`
- `predictive_model` *(@predictive_model)*

### `svm_contrasts_benchmark_C`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/svm_contrasts_benchmark_C.m`

**CanlabCore**

- `fit` *(@predictive_model)* — `ambiguous`
- `fmri_mask_image` *(@fmri_mask_image)*
- `predict` *(@predictive_model)* — `ambiguous`
- `predictive_model` *(@predictive_model)*
- `voxel2mm`

### `svm_contrasts_cross_classify`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/svm_contrasts_cross_classify.m`

No external dependencies.

### `svm_contrasts_get_data`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/svm_contrasts_get_data.m`

**CanlabCore**

- `apply_mask` *(@fmri_surface_data)* — `ambiguous_within_repo`, 2 candidates
- `enforce_variable_types` *(@image_vector)*
- `group` *(@group)* — `dotcall`
- `trim_mask` *(@image_vector)*

### `svm_contrasts_predictive_model`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/svm_contrasts_predictive_model.m`

**CanlabCore**

- `fit` *(@predictive_model)* — `ambiguous`
- `predictive_model` *(@predictive_model)*
- `weight_map_object` *(@predictive_model)*

### `svm_contrasts_searchlight`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/svm_contrasts_searchlight.m`

**CanlabCore**

- `statistic_image` *(@statistic_image)*

**LaBGAScore**

- `tfce_volume`

### `svm_linear_path_gram`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/svm_linear_path_gram.m`

No external dependencies.

### `svm_residualize_map`

`Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/svm_residualize_map.m`

No external dependencies.

