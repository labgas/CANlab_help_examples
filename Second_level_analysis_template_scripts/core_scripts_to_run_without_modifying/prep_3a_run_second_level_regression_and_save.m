%% prep_3a_run_second_level_regression_and_save.m
%
%
% *USAGE*
%
% This script
%
% 1. Runs second-level (i.e. across subjects) regression analyses
%   for each within-subject CONTRAST or CONDITION registered in the DAT
%   structure, either
%
%       * voxel-wise, calling CANlab's regress() function under the hood,
%       including its robust regression option if specified
%
%       * parcel-wise, calling CANlab's robfit_parcelwise() function under the
%       hood, which is robust by default
%
% 2. The option to convert t-maps into BayesFactor maps is built in, using
%   LaBGAScore_bf_regression() since v9.6 (JZS Bayes factor per regressor, from
%   its effective n in the design; CANlab's estimateBayesFactor() before) - see walkthrough 
%   https://canlab.github.io/_pages/EmoReg_BayesFactor_walkthrough/EmoReg_BayesFactor_walkthrough.html
%
% 3. Runs cross-validated MVPA regression models predicting continuous
%   covariates if desired using CANlab's predict() function
%
% 4. Saves the results using standard naming and location
% 
% Run this script headless from the Linux command line (the default), which
% publishes the html report and fails loudly if the script errors:
%
%   /data/master_github_repos/LaBGAScore/clean/labgascore_run_headless.sh -d /data/proj_xxx \
%       -s <proj>_secondlevel_m<M>_s0_a_set_up_paths_always_run_first \
%       <proj>_secondlevel_m<M>_s<N>_prep_3a_run_second_level_regression_and_save
%
% Or, interactively from the Matlab terminal (use this when you want
% higher-resolution figures, or are debugging):
%
%   LaBGAScore_prov_publish('prep_3a_run_second_level_regression_and_save', htmlsavedir)
%
% WITH doTFCE = true, PREFER HEADLESS. Measured on moodbugs wp2 model_3 on
% 2026-10-02, one run each on the same data:
%
%   headless     completed in 48.1 min
%   interactive  still running after 3 h, making no progress, and was killed
%
% The stuck interactive run had a parallel pool of 21 workers all idle (~16 s CPU
% each), the parent sleeping on futex_wait_queue_me with no thread in R state, and
% 23 s of CPU accumulated over 11 min of wall clock. So it was blocked on the
% pool, not merely slow. The TFCE block below calls
% LaBGAScore_smart_parallel_pool_setup, which sizes a pool to ~60%% of cores, and
% that session was also rendering figures to a visible desktop on a machine
% already running four other MATLAB jobs.
%
% The cause was NOT isolated - pool sizing under contention and interactive
% figure capture are both candidates, and one observation cannot separate them.
% What is established is that the headless route completed and the interactive one
% did not. Note also that ps %%CPU is a LIFETIME average: the stuck run showed
% ~140%% there while accumulating almost no new CPU. Compare the TIME column
% against ELAPSED to tell a slow run from a hung one.
%
% NOTE: publish() catches a script error into the html and returns normally, so
% a crashed run looks exactly like a successful one. Prefer the routes above,
% which read the report back and check for a caught error, over a bare
% publish('prep_3a_run_second_level_regression_and_save','outputDir',htmlsavedir).
%
% To get results reports after thresholding, publish
% c2a_second_level_regression
%
%
%
% *SETTING results_suffix FROM A CALLING SCRIPT - READ THIS FIRST*
%
% This script re-declares results_suffix = '' in its own option block below.
% An override placed BEFORE that point - for instance in the study's
% a_set_up_paths or a2_set_default_options - is therefore silently wiped, and
% the results are saved with an empty suffix, overwriting whatever a previous
% model wrote to the same filename. Set results_suffix AFTER the script's own
% default, not before it. Learned the hard way in proj_cfs model_2a.
%
% *OPTIONS*
%
% * NOTE 
%       defaults are specified in a2_set_default_options for any given model,
%       but if you want to run the same model with different options (for example
%       voxel- and parcelwise regression), you can make a copy of this script with
%       a letter index (e.g. _s6a_) and change the default option here
%
% * dorobust                    robust regression or OLS (true/false)
%
% * dorobfit_parcelwise         voxel- or parcelwise regression (true/false)
%                              NOTE ON TFCE: the TFCE block sits inside
%                              "if ~dorobfit_parcelwise" BY DESIGN. TFCE is a voxel-level method -
%                              it integrates over cluster-forming thresholds using spatial
%                              contiguity between neighbouring voxels - and a parcelwise fit has
%                              discrete parcels rather than a spatial field, so there is no cluster
%                              extent for it to operate on. doTFCE is therefore ignored in a
%                              parcelwise run, correctly. Set it false explicitly anyway, so the
%                              option block states what actually happens.
%
%       * csf_wm_covs               true adds global wm & csf regressors at second level
%       * remove_outliers           true removes outlier images/subjects based on mahalanobis distance
%
% * myscaling_glm               'raw', 'scaled', or 'scaled_contrasts' (defined in a2_set_..., image scaling done in prep_2_... and prep_3_... data load)
%
% * maskname_glm
%
%       * default use of sparse gray matter mask
%       * model-specific maskdir defined in a_set_up_paths_always_run_first script
%       * if you do not want to mask, change to []
%       * if you want to use a custom mask, put it in maskdir and change name here
%       * only used for visualization of uncorrected results in this script
%
% * atlasname_glm               atlas object used for 
%                                   1. defining parcels and masking in parcelwise analysis
%                                       in this case make sure it is an atlas object corresponding to the binary mask defined in maskname_glm
%                                   2. labeling regions in both voxelwise and parcelwise analyses
%
%                                   option a - atlas name from load_atlas.m for different atlas than
%                                       default canlab_2018 (used if you do not specify this option)
%                                   option b - which('xxx.mat') name of .mat file in maskdir, generated by
%                                       https://github.com/labgas/LaBGAScore/blob/main/atlas_mask_tools/LaBGAScore_atlas_binary_mask_from_atlas.m
%                                       this file should contain a 'combined_atlas' var containing an atlas object
%                                       USAGE: use option b if you want to restrict the parcels to the
%                                               ones included in maskname_glm, or any atlas or a subset thereof
%
%       * atlas_granularity         level of granularity of canlab2023 atlas for 
%                                       1. defining parcels in parcelwise analysis
%                                       2. labeling regions in both voxel- and parcelwise analysis
%
%                                       options: 1 = fine (595 parcels), 2 = intermediate (525 parcels), 3 = coarse (264 parcels)
%
% * design_matrix_type
%
%       1. 'group' 
%           Assuming that groups are concatenated in contrast image lists, and
%           regressor values of 1 or -1 will specify the group identity for each image. 
%           Requires DAT.BETWEENPERSON.group or DAT.BETWEENPERSON.(mygroupnamefield){c}.groupfield specifying group membership for
%           each image.
%
%       2. 'custom'
%           Uses all columns of table object DAT.BETWEENPERSON.(mygroupnamefield){c}
%           NOTE: you can flexibly use one or more of these columns as
%                                       covariates by specifying the covs2use option below
%           Can enter a multi-column design matrix for each contrast
%           Design matrix can be different for each contrast
%
%       3. 'onesample' option:
%           Only adds intercept, hence performs a one-sample t-test on contrast
%           images across all subjects, similarly to c_univariate_contrast_maps_
%           scripts, but with more flexible options including scaling and robustfit
%
%       NOTE: To set up group and custom variables, see prep_1b_prep_behavioral_data
%
% * doBayes                     convert t-maps into Bayes Factors 
%
% * doTFCE                      calculate TFCE maps from fmri_data_object
%
%       _TFCE analysis options_
%
%         TFCE here is classic threshold-free cluster enhancement (Smith &
%         Nichols 2009), computed by LaBGAScore's group_tfce_from_subject_maps
%         with a sign-flip (one-sample), label-exchange (two-sample) or
%         residual-permutation (continuous regressor) null. Height and extent exponents and connectivity are
%         left at their defaults (H = 2, E = 0.5, conn = 26); pass them through
%         group_tfce_from_subject_maps directly if you need to change them.
%     cons2tfce:
%         vector of contrast indices to run TFCE on, if you only want it for a
%         subset. Empty (default) runs TFCE on every contrast. TFCE is by far
%         the most expensive step in this script - perm_n_tfce permutations per
%         contrast - so restricting it to the contrast(s) of interest is often
%         the difference between an overnight job and a coffee break.
%
%         NOTE: results produced before the 2026 TFCE overhaul of LaBGAScore
%         are not comparable. That work replaced a mis-parameterised pTFCE call
%         and repaired both permutation schemes; the two-sample null had been
%         degenerate, and one-sample with covariates could never reject.
%
%         'custom' designs with an empty DAT.BETWEENPERSON.group: TFCE tests
%         the slope of each non-nuisance column in turn (continuous since
%         v9.5, binary too since v9.7), with all other columns as
%         Freedman-Lane covariates, so a three-group design dummy-coded
%         against a reference group gets one TFCE map per group. With
%         several effects of interest tfce_regression_stats_results{c} is a
%         struct array, one element per column, named in .regressor.
%         A GROUP with nuisance_covs is tested by the OLS t of the group
%         adjusted for the covariates since LaBGAScore's 2026-12-16 fix of
%         group_tfce_from_subject_maps; before, the observed TFCE map was the
%         unadjusted two-sample t. Rerun such models.
%         Note the TFCE statistic is the OLS t, so beside a robust GLM
%         (dorobust) its map differs slightly from regression_stats.t.
%
%
%         * perm_n_tfce         number of permutations for TFCE-based stats
%         * tfce_sidedness      'one' versus 'two'-tailed test for TFCE-based stats
%         * tfce_tail           'pos' or 'neg' if tfce_sidedness = 'one'
%         * tfce_seed           base RNG seed for the permutation null. Optional:
%                               if unset a seed is drawn and printed, and is also
%                               returned in tfce_info.seed. Set it to reproduce a
%                               previous run exactly.
%
% * doroi_analysis              extract roi averages from condition (beta) or contrast (con) images using atlas objects created by LaBGAScore_atlas_binary_mask_from_atlas.m and written in secondlevel/modeldir/masks as input
%
%       PREREQUISITE: the roi masks must already exist. They are NOT created
%       here. Generate them first with LaBGAScore_atlas_rois_from_atlas.m
%       (LaBGAScore atlas_mask_tools/), run from the root of your superdataset,
%       which writes them into the model's maskdir as
%
%           <maskdir>/<roi_modelname>_rois_<roi_set_name>.mat
%
%       This script loads exactly that path. A missing file used to surface as a
%       bare "Unable to read file" from load(), partway through a long run; it
%       is now checked before the regression starts.
%
%       NOTE roi_modelname is only a FILENAME PREFIX. The file is loaded from
%       the maskdir of the model you are running now, whatever roi_modelname
%       says. To reuse an roi set generated for another model, COPY its .mat
%       into this model's maskdir - pointing roi_modelname at that model is not
%       enough, and is an easy way to hit the error above.
%
%       _roi analysis options_
%
%         * roi_names            cell array of names corresponding to roiname variables in LaBGAScore_atlas_rois_from_atlas.m which writes atlas objects for each roi in secondlevel/modeldir/masks
%         * roi_modelname        from same script; also the prefix of the .mat filename
%         * roi_set_name         from same script; also part of the .mat filename
%
%                               Inference on the roi averages is part of this option:
%                               an omnibus MANOVA across the roi set followed by a GLM per
%                               roi. The former doroi_glm switch is retired - extracting
%                               the means and testing nothing was almost never wanted.
%         * (retired) doroi_glm  kept only so an old a2 setting it does not error; ignored
%                                the earlier behaviour, where barplot_columns plots covariate-
%                                adjusted roi means but no test is run, so an roi effect could
%                                not be called significant without refitting by hand.
%
%                                Which covariates are of interest and which are nuisance comes
%                                from nuisance_covs - NOT from a new option, and NOT from
%                                covs2use, which SUBSETS the design matrix (dropping every
%                                covariate not listed) rather than labelling its columns.
%                                Everything in the design that nuisance_covs does not name is an
%                                effect of interest.
%
%                                Two levels are reported, in this order:
%
%                                  1. MANOVA across the whole roi set (roi_manova_stats), one
%                                     omnibus test per effect of interest. Wilks' Lambda from the
%                                     full model against a reduced model without that effect, so
%                                     nuisance covariates are adjusted for, converted to Rao's F.
%                                     manova1 cannot do this: it is one-way and takes no
%                                     covariates. Skipped with a message if there are fewer than
%                                     2 rois, or if the error df do not exceed the number of rois
%                                     (the residual covariance would be singular).
%                                  2. A GLM per roi (roi_glm_stats): one model per roi holding
%                                     every covariate in the design, no interaction,
%                                         roi_mean ~ effect(s) of interest + nuisance...
%                                     Each effect is reported separately with BOTH q_BH and
%                                     q_Storey. q_Storey, with the pi0 estimator chosen in
%                                     LaBGAScore_Storey_FDR, is the reported correction; q_BH is
%                                     for reference. Only when pi0 is not identifiable for the roi
%                                     set does Storey fall back to BH, and the two columns then
%                                     agree. Effect size is Cohen's d for a two-level
%                                     effect, otherwise the partial correlation, and 'estimate'
%                                     for a two-level effect is the DIFFERENCE between levels,
%                                     not the raw beta.
%
%                                Both tables are printed into the published report and saved in
%                                roi_stats_*.mat. Read them together: individual rois surviving
%                                FDR under a null omnibus test should be treated cautiously.
%                                When design_matrix_type is 'onesample' there are no covariates and
%                                the effect tested is the 'intercept', i.e. whether the roi means
%                                differ from ZERO: the MANOVA is then Hotelling's T2, and the GLM per
%                                roi a one-sample t-test with the mean as 'estimate' and Cohen's d
%                                (mean/SD) as effect size.
%
% * doneurotransmitter_maps     calculate spatial similarity with neurotransmitter maps from Hansen et al Nat Neurosci 2022 for each contrast/condition
%
%       _neurotransmitter map options_
%
%         * neurotransmitter_maps_metric      'correlation' (default) or 'cosine_similarity'
%
% * domvpa_reg_cov              run an MVPA regression model predicting a CONTINUOUS
%                               covariate from (between-subject) brain data
%
%       NOTE: ONLY APPLIES WHEN design_matrix_type = 'custom', since otherwise there
%         is no continuous covariate to predict. TO CLASSIFY GROUPS WITH MVPA, USE
%         THE SVM SCRIPTS prep_3c AND c2 INSTEAD.
%
%     _THREE ENGINES, AND WHICH OPTIONS EACH ONE READS_
%
%       mvpa_engine selects how the model is fitted. The three are NOT variants of
%       one procedure - they differ in how, and whether, hyperparameters are tuned,
%       and that difference dominates the result. Measured on proj_discoverie
%       model_2k immune_PC1, GM-masked, SAME outer folds:
%
%           legacy            pred_outcome_r = +0.0158
%           predictive_model  pred_outcome_r = +0.0158
%           tuned_nested      pred_outcome_r = +0.1812
%
%       The gap is the inner-CV design, not the algorithm. Each engine SILENTLY
%       IGNORES the options belonging to the others, so setting the wrong ones looks
%       like it worked and changes nothing - the lists below are worth checking
%       against the engine you actually chose.
%
%       * mvpa_engine     'tuned_nested' (DEFAULT) | 'predictive_model' | 'legacy'
%
%     _THE RECOMMENDED CONFIGURATION_
%
%       This is the configuration a2_set_default_options now DEFAULTS to, and the
%       one to start from unless a study has a reason not to. It is the
%       proj_discoverie model_2k setup (s6c1t), the best-performing of the three
%       engines on that model:
%
%           mvpa_engine                     = 'tuned_nested';
%           algorithm_mvpa_reg_cov          = 'cv_lassopcr';
%           grid_mvpa_reg_cov               = struct('lasso_num', 1:12);
%           inner_k_mvpa_reg_cov            = 4;
%           holdout_set_method_mvpa_reg_cov = 'strata';
%           cv_strata_mvpa_reg_cov          = {'<your design column>'};   % STUDY-SPECIFIC
%           cv_seed_mvpa_reg_cov            = 20260923;
%           tuned_seed_mvpa_reg_cov         = 20260925;
%           nperm_mvpa_reg_cov              = 0;      % see the caveat below
%
%       The pieces are not independent, which is why it is given as a set:
%
%       * lassopcr WITH the lasso_num grid. The two travel together: lasso_num is
%         the L1 path step, which exists only for lassopcr. Under 'cv_pcr' that
%         grid tunes NOTHING AND SAYS NOTHING - see the trap below.
%       * 'strata' WITH cv_strata_mvpa_reg_cov. tuned_nested rebuilds the inner
%         splitter from the training subset of the strata, so the strata are what
%         make the nesting mean anything; it ERRORS if they are empty.
%       * TWO SEEDS, kept distinct, so outer and inner partitions can both be
%         reproduced. Defaulting them to fixed integers rather than [] is
%         deliberate: unseeded, pred_outcome_r changes on every run.
%       * nperm = 0 IS NOT A REPORTABLE STATE, and is the one value in this set
%         that is a starting point rather than a recommendation. With no null,
%         predict() returns pred_outcome_r, mse, rmse, meanabserr and cverr - none
%         of which is inferential - so the correlation cannot be tested. Before
%         reporting, either set it > 0 here (it re-runs the whole CV per
%         permutation, so check the printed time estimate first) or get the null
%         elsewhere, as proj_discoverie does in its s7c. It stays 0 in the
%         defaults because the cost is large and the choice should be deliberate.
%
%       The ONE value a study must supply itself is cv_strata_mvpa_reg_cov - which
%       column carries the design's structure (site, cohort, batch) is a study
%       decision with no generic answer. Everything else above is a sensible
%       default rather than a study-specific choice, and the seeds are arbitrary
%       fixed values - change them deliberately, not by accident.
%
%     _OPTIONS READ BY ALL THREE ENGINES_
%
%       * domask_mvpa_reg_cov       mask the features with maskname_glm before
%                                   fitting. Default true. Unlike the univariate
%                                   path, masking is NOT cosmetic here: the feature
%                                   set defines the model.
%       * algorithm_mvpa_reg_cov    'cv_pcr', 'cv_lassopcr', ... For the two newer
%                                   engines the 'cv_' prefix is stripped and the
%                                   name is passed to @predictive_model, which
%                                   also offers lasso / ridge / linear_svr / svr.
%                                   NOT EVERY REGRESSOR CAN BE USED - see WHICH
%                                   ALGORITHMS WORK WITH tuned_nested below.
%       * nfolds_mvpa_reg_cov       number of OUTER cross-validation folds.
%       * holdout_set_method_mvpa_reg_cov
%                                   'no_group'  leave whole subject out
%                                   'group'     balance folds over
%                                               DAT.BETWEENPERSON.group
%                                   'strata'    balance folds on the design columns
%                                               named in cv_strata_mvpa_reg_cov.
%                                               The only one that works for a
%                                               CONTINUOUS outcome with structure,
%                                               e.g. scanning site.
%       * cv_strata_mvpa_reg_cov    column name(s) in
%                                   DAT.BETWEENPERSON.(mygroupnamefield){c} used by
%                                   'strata'. REQUIRED by tuned_nested, which errors
%                                   without it - see below.
%       * cv_seed_mvpa_reg_cov      seed for the OUTER partition. Empty = unseeded,
%                                   so the folds and pred_outcome_r change on every
%                                   run. Set it for anything you intend to report.
%       * zscore_outcome_mvpa_reg_cov   z-score the outcome before fitting.
%       * nperm_mvpa_reg_cov        permutations for the null. 0 = NO significance
%                                   test: predict() returns pred_outcome_r, mse,
%                                   rmse, meanabserr and cverr, none of which is
%                                   inferential, so without this the correlation
%                                   cannot be tested.
%
%     _tuned_nested ONLY_ (the default engine)
%
%       Runs the nesting CanlabCore's own tutorials teach: per outer fold, an inner
%       grid search on the TRAINING rows only, with the inner splitter rebuilt from
%       the training subset of the strata. That is why it needs the strata, and why
%       it beats the other two on a structured design.
%
%       * grid_mvpa_reg_cov         struct of hyperparameter vectors. Default
%                                   struct('lasso_num', 1:12) - the PATH STEP, which
%                                   is what the tutorials tune.
%       * inner_k_mvpa_reg_cov      inner fold count, default 4. Chosen INDEPENDENTLY
%                                   of nfolds on purpose.
%       * tuned_seed_mvpa_reg_cov   seed for the INNER folds, defaulting to
%                                   cv_seed_mvpa_reg_cov. Keep the two DISTINCT if
%                                   you need to reproduce a run that used separate
%                                   values: one seed driving both cannot.
%
%       REQUIRES cv_strata_mvpa_reg_cov. With it empty the script ERRORS rather than
%       quietly falling back, because an inner splitter that ignores the design's
%       structure selects the hyperparameter under a different sampling model than
%       the one being estimated. This is the one option a study must supply itself:
%       there is no sensible generic default for which column carries the structure.
%
%     _WHICH ALGORITHMS WORK WITH tuned_nested_
%
%       lassopcr is the default and the only one exercised on real data so far,
%       but it is not the only one that works. Two requirements decide, and the
%       grid field name must change with the algorithm:
%
%         algorithm_mvpa_reg_cov    grid_mvpa_reg_cov field    status
%         ------------------------  -------------------------  ----------------
%         'cv_lassopcr'             lasso_num                  DEFAULT
%         'cv_pcr'                  numcomponents              works
%         'linear_svr'              Lambda                     works
%         'lasso'                   Lambda                     works
%         'ridge'                   Lambda                     works
%         'svr'                     BoxConstraint / Epsilon    works, linear
%                                   / KernelScale              kernel only
%
%       REFUSED, up front, with a message naming these: tree_regressor,
%       rf_regressor, nnet_regressor, gp. None exposes one coefficient per voxel,
%       so there is no weight map to build and nothing for c2a to bootstrap.
%       Measured on 40 x 200 synthetic data: the first three return a [0 0] weight
%       vector, while gp returns [1 1] - RegressionGP's Beta is the explicit-basis
%       coefficient, not per-feature weights, so its map would be WRONG rather
%       than missing. Classification algorithms are not candidates either: the
%       task is hardcoded to regression, and this block predicts a CONTINUOUS
%       covariate. Use prep_3c / c2 to classify groups.
%
%       THE TRAP, now guarded. fit_pcr and fit_lassopcr read their option BY NAME
%       and IGNORE anything else, so 'cv_pcr' with the default lasso_num grid
%       fitted the IDENTICAL model at all twelve grid points - verified, weights
%       identical to 0.000e+00 - scored them identically, and reported
%       lasso_num = 1 as "chosen", with no error and no tuning whatsoever.
%       mvpa_reg_cov_tuned_nested now refuses that pairing before fitting. The
%       registry algorithms were never exposed to it, because MATLAB's fit*()
%       functions reject an unknown parameter name outright.
%
%       ONLY THE FIRST FIELD OF grid_mvpa_reg_cov IS TUNED. A two-field grid
%       silently tunes one of them; a warning now fires.
%
%     _predictive_model ONLY_
%
%       Delegates fit, null and weight map to CanlabCore's @predictive_model. Tunes
%       via 'estimateparam', a round-robin over ROW INDEX that is blind to the outer
%       folds - which is why it scores like legacy rather than like tuned_nested.
%
%       * nboot_mvpa_reg_cov        bootstrap samples for the weight map, 0 = skip.
%                                   Answers "is this voxel's weight reliably
%                                   non-zero?"
%       * nstab_mvpa_reg_cov        resamples for STABILITY SELECTION, 0 = skip.
%                                   Answers "is this voxel reliably among the top-k
%                                   |weights|?" - an ALTERNATIVE to the bootstrap
%                                   z/p, not a duplicate of it.
%       * numcomponents_mvpa_reg_cov    component cap passed through to the fit.
%
%       This engine hardcodes use_parallel = true, so parallel_perm_mvpa_reg_cov
%       does not apply to it.
%
%     _legacy ONLY_
%
%       fmri_data/predict plus the hand-rolled permutation loop in this script. Kept
%       so existing results stay reproducible; not recommended for new analyses.
%
%       * numcomponents_mvpa_reg_cov    forwarded to predict(). OPTIONAL for cv_pcr,
%                                   MANDATORY for cv_pls - which is REFUSED without
%                                   it, because predict()'s default uses the maximum
%                                   number of components, i.e. no regularisation at
%                                   all: r = -0.12 where cv_pcr gives 0.73.
%       * parallel_perm_mvpa_reg_cov    run the permutations over a parfor. Default
%                                   true; turn off to debug.
%
%       The display-time bootstrap (dobootstrap_mvpa_reg_cov, boot_n_mvpa_reg_cov,
%       parallelstr_mvpa_reg_cov, cons2boot_mvpa_reg_cov, q_threshold_mvpa_reg_cov,
%       k_threshold_mvpa_reg_cov) belongs to this path and to c2a, and is a different
%       thing from nboot_mvpa_reg_cov above.
%
%
% *MANDATORY OPTIONS TO BE SPECIFIED IN THIS SCRIPT*
%
% * mygroupnamefield            'contrasts' or 'conditions'
%
% * results_suffix              name to add to results file to specify in case of multiple versions of model, e.g. 'covariate_rating'
%
% 
% *OPTIONS TO BE SPECIFIED IN THIS SCRIPT IF DESIGN_MATRIX_TYPE = CUSTOM*
%
% * covs2use                    variable name(s) in DAT.BETWEENPERSON.(mygroupnamefield){:} to be used as covariates in GLM and, if domvpa_reg_cov = true, outcome in MVPA regression
% * nuisance_covs               variable name(s) in DAT.BETWEENPERSON.(mygroupnamefield){:} to be used as nuisance covariate rather than covariate of interest in GLM
%
%       NOTE: only use the first option if you don't want to use all variables in the above table as covariate, otherwise delete or comment out below
%
%
% *OPTIONS TO BE SPECIFIED IN THIS SCRIPT IF DESIGN_MATRIX_TYPE = GROUP*
%
% * group_id                    name of group identifier variable in same table
%
%       NOTE: not needed if DAT.BETWEENPERSON.group contains group identifier, in that case delete or comment out
%
%
% -------------------------------------------------------------------------
%
% revamped by: Lukas Van Oudenhove
%
% date:   Dartmouth, May, 2022
%
% -------------------------------------------------------------------------
%
% prep_3a_run_second_level_regression_and_save.m         v9.11
%
% last modified: 2026/12/21
%
% v9.11 A contrast with no voxel surviving TFCE p < .05 uncorrected no longer
%       crashes the run: the empty thresholded object went into apply_mask and
%       montage, and the error came before the results were saved. The montage
%       is skipped with a message; tfce_dat_thr_unc_05 is stored empty.
%       doTFCE gets a guarded default (false, as in a2), for a study a2 that
%       predates it.
% v9.10 Masks are brought into the data space by plugin_resample_mask_to_data:
%       resampled whenever compare_space says the GRIDS differ (before: only when
%       the voxel size differed, which missed a mask on a grid offset by half a
%       voxel; apply_mask then dilated it) and re-binarized at >= 0.5 (before:
%       < 1 -> 0, which stripped a one-voxel shell off the mask: the 2 mm GM mask
%       lost 39% of its voxels on 2.68 mm data). Same for the TFCE input mask
%       and the parcelwise atlas check. Data on the mask's own grid (fmriprep
%       2 mm with the CANlab 2 mm masks) give identical results.
% v9.9  ROI inference for 'onesample' designs, which was skipped before: the roi
%       means are tested against zero, with Hotelling's T2 across the roi set and
%       a one-sample t-test per roi, in the same tables (effect 'intercept').
%       Also errors when the merged roi atlas has missing labels. That happens
%       when one roi is nested in another, and it put the roi means under the
%       wrong names (see LaBGAScore_atlas_rois_from_atlas v1.7).
%
% v9.8  The TFCE montage is SIGNED: LaBGAScore's group_tfce_from_subject_maps
%       stores tfce_dat as sign(t) .* TFCE since 2026-12-17 (two-sided TFCE
%       is otherwise >= 0, so every blob looked positive), and the montage
%       uses LaBGAScore_brain_figure's TFCE colours (positive dark red ->
%       yellow, negative dark blue -> cyan). tfce_regression_stats(r).tfce_info
%       gains t_real. Inference is unchanged.
%
% v9.7  TFCE for EVERY effect of interest of a 'custom' design without a
%       grouping factor, each in turn with the other columns as Freedman-Lane
%       covariates, binary columns included (a group against a reference in a
%       dummy-coded multi-group design). Before, only a single continuous
%       effect of interest got TFCE. tfce_regression_stats_results{c} is a
%       struct array with a .regressor field (empty for the single map of
%       the other designs); c2a v8.9 reports each element. Group designs with
%       nuisance_covs: see the LaBGAScore fix of group_tfce_from_subject_maps
%       (2026-12-16) - no code change here, but results need a rerun.
% v9.6  Bayes factor maps (doBayes) from LaBGAScore_bf_regression instead of
%       CanlabCore's estimateBayesFactor(t, 't'). The latter applies the
%       ONE-SAMPLE JZS t-test with all N observations to every regressor's
%       t-map. For the intercept that is right; for a between-subject
%       regressor it is not: a group effect with n1 vs n2 carries the
%       information of n1*n2/N, so the old maps overstated the evidence for H0
%       (proj_cfs model_2c_IOM, 23 vs 47: floor BF10 0.131, correct 0.259;
%       moderate-H0 voxels 83% -> 55%) and slightly understated evidence for H1.
%       The new function takes the regressor's effective n from the design
%       (residualised on the other columns; prior on Cohen's d for a binary
%       regressor, on the standardised slope for a continuous one), so a
%       covariate correlated with group also lowers it. Same output format
%       (2*ln(BF10) statistic_image per regressor); thresholds unchanged.
%
% v9.5  TFCE for a CONTINUOUS regressor. The 'custom' branch used to print
%       "TFCE stats not implemented yet for continuous regressors" and then
%       die on an undefined tfce_dat a few lines later. It now calls
%       group_tfce_from_subject_maps with design 'regression' (LaBGAScore),
%       taking the predictor and the nuisance columns from cat_obj.X, so they
%       carry the same missing-value row drop as the data. Contrasts where
%       TFCE cannot run are skipped cleanly via tfce_done_c.
%
% v9.4  MVPA-on-covariate: three engines, and tuned_nested as the default.
%
%       mvpa_engine selects between 'legacy' (fmri_data/predict plus the
%       permutation loop in this script), 'predictive_model' (CanlabCore's
%       @predictive_model) and 'tuned_nested' (an inner grid search rebuilt from
%       the training subset's strata, per outer fold). The default moved from
%       'legacy' to 'tuned_nested'.
%
%       Every option, and which engine reads it, is documented under
%       domvpa_reg_cov in *OPTIONS* above - NOT here. This entry records that the
%       change happened; the option reference lives with the options. The previous
%       version of this changelog doubled as the only description of the newer
%       options, which meant the *OPTIONS* section described four options while
%       the script read nineteen.
%
%       Behaviour change worth knowing: tuned_nested requires
%       cv_strata_mvpa_reg_cov, so enabling domvpa_reg_cov without naming the
%       structural column now errors instead of silently fitting untuned.
%
% v9.3  Two changes, both for CONTINUOUS covariates.
%
%       1. domvpa_reg_cov gains inference and reproducibility: nperm, cv_seed,
%          cv_strata with a new 'strata' holdout method, and numcomponents. See
%          *OPTIONS* for what each does.
%
%       2. The neurotransmitter group comparison is gated on the regressor
%          being CATEGORICAL, not merely present. The old test was
%          ~isempty(DAT.BETWEENPERSON.group), which a continuous covariate
%          passes; compareGroups then ran a one-way ANOVA with one group per
%          subject and multcompare threw "Cannot compare means with 0 degrees
%          of freedom for error", killing the script after the GLM and before
%          anything was saved. Affects BOTH metric branches, correlation and
%          cosine_similarity. The similarity profile is still computed; only
%          the between-group test is skipped, with a printed note.
%
%
%% GET AND SET OPTIONS
% -------------------------------------------------------------------------

% GET MODEL-SPECIFIC PATHS AND OPTIONS
% Remember where the study's own setup put the results, so the call below can be
% checked against it (see the guard immediately after).
resultsdir_before_setup = '';
if exist('resultsdir','var'), resultsdir_before_setup = resultsdir; end


a_set_up_paths_always_run_first;


% GUARD: did the path setup just move the output directory?
%
% This line is meant to be replaced, in a study's copy, by that study's own
% s0 (e.g. mystudy_secondlevel_m2a_s0_a_set_up_paths_always_run_first). Left
% as the generic call, it RE-DERIVES resultsdir - typically from the
% FIRST-LEVEL model name - and silently overwrites whatever the study's setup
% had already set. Every result then lands in a different model's directory
% while the published report still goes to the right one, so the split is easy
% to miss. This has happened three times: proj_discoverie's SVM wrote into
% secondlevel/model_2_basic, proj_moodbugs wrote into secondlevel/model_3_basic,
% and all seven core scripts of a new discoverie model were about to do the same.
if ~isempty(resultsdir_before_setup) && ~strcmp(resultsdir_before_setup, resultsdir)
    error(['\nPATH SETUP MOVED THE RESULTS DIRECTORY.\n\n' ...
           '  before: %s\n  after : %s\n\n' ...
           'The generic a_set_up_paths_always_run_first re-derived resultsdir and\n' ...
           'discarded the one your study setup had set. In your copy of this script,\n' ...
           'replace that call with your study''s own s0 path script.\n'], ...
           resultsdir_before_setup, resultsdir);
end

% NOTES 
%   1. CHANGE THIS TO THE MODEL-SPECIFIC VERSION OF THIS SCRIPT
%   2. THIS WILL ALSO AUTOMATICALLY CALL A2_SET_DEFAULT_OPTIONS

% s0 MUST RUN BEFORE THE OPTION BLOCK BELOW. It calls a2_set_default_options,
% so every option a2 defines is (re)assigned at this point - anything set above
% this line is silently discarded. Placing it first means the script-specific
% options below reliably override the a2 defaults. c2a already orders it this
% way; prep_3a did not, which silently reverted dorobfit_parcelwise in the
% parcelwise variants and made them run voxelwise.

% SET MANDATORY OPTIONS

mygroupnamefield = 'contrasts'; 
results_suffix = ''; % adds a suffix of your choice to .mat file with results that will be saved

% Guarded defaults: a2 normally sets both, but a study copy of a2 that omits
% them would otherwise fail with an undefined variable, and only on the branch
% that actually uses covariates - so the script would appear to work until the
% first model that needs one.
if ~exist('nuisance_covs','var'),    nuisance_covs = {};    end
if ~exist('categorical_covs','var'), categorical_covs = {}; end
% MASK THE MVPA FEATURES, default true. See the block that builds
% mvpa_data_objects for why this is not the same question as masking the GLM.
if ~exist('domask_mvpa_reg_cov','var'), domask_mvpa_reg_cov = true; end
% doTFCE predates some study copies of a2 (proj_eBPT_Yoni's, 2026-12-21); the
% read is unconditional, so without this a parcelwise run dies at once.
if ~exist('doTFCE','var') || isempty(doTFCE), doTFCE = false; end


% NOTES 
%   1. do NOT delete the latter option, leave empty if not needed
%   2. do NOT use to add a suffix specifying the regressors, scaling or masking option, this will be added automatically


% OPTIONS IF DESIGN_MATRIX_TYPE = CUSTOM

% covs2use = {'delta_wanting'};      % needs to correspond to variable name(s) in DAT.BETWEENPERSON.(mygroupnamefield){:} AND THE ORDER IN WHICH THEY APPEAR THERE
% nuisance_covs = {'center'};

% NOTE: if you want to use all variables in DAT.BETWEENPERSON.(mygroupnamefield){:} as covariates, comment this option out


% OPTIONS IF DESIGN_MATRIX_TYPE = GROUP

% group_id = {'group'};             % needs to correspond to variable name(s) in DAT.BETWEENPERSON.(mygroupnamefield){:} AND THE ORDER IN WHICH THEY APPEAR THERE

% NOTE: if DAT.BETWEENPERSON.group contains group identifier, you can comment this option out


% GET DEFAULT OPTIONS IF NOT SET IN A2_SET_DEFAULT_OPTIONS

options_needed = {'dorobust', 'dorobfit_parcelwise', 'myscaling_glm', 'design_matrix_type', 'maskname_glm'};
options_exist = cellfun(@exist, options_needed); 

option_default_values = {false, false, 'raw', 'onesample', which('gm_mask_canlab2023_coarse_fmriprep20_0_20.nii')};

plugin_get_options_for_analysis_script;


% SET CUSTOM OPTIONS

% NOTE
%   only specify if you want to run multiple versions of your model with different options
%   than the defaults you set in your model-specific version of a2_set_default_options.m

% maskname_glm = 'mask_name';
% atlasname_glm = 'atlas_name';
%   atlas_granularity = 1/2/3;
% dorobust = true/false;
% dorobfit_parcelwise = true/false;
%   csf_wm_covs = true/false;
%   remove_outliers = true/false;
% myscaling_glm = 'raw'/'scaled'/'scaled_contrasts';
% design_matrix_type = 'custom';
% doBayes = true/false;
% doTFCE = true/false;
%     perm_n_tfce = [number];                                                    
%     tfce_sidedness = 'two'/'one';                                                
%     tfce_tail = 'pos/neg';
%     tfce_seed = [integer];                                               
%     cons2tfce = [con_indices];                                % empty = all contrasts
% doroi_analysis = true/false;
%   roi_names = {'x','y','z'};
%   roi_modelname = 'modelname';
%   roi_set_name = 'setname';
% doneurotransmitter_maps = true/false;
%   neurotransmitter_maps_metric = 'cosine_similarity'/'correlation';
% domvpa_reg_cov = true/false;
%   mvpa_engine = 'tuned_nested'/'predictive_model'/'legacy';
%   algorithm_mvpa_reg_cov = 'cv_lassopcr';
%   grid_mvpa_reg_cov = struct('lasso_num', 1:12);          % tuned_nested
%   inner_k_mvpa_reg_cov = [integer];                       % tuned_nested
%   holdout_set_method_mvpa_reg_cov = 'strata'/'no_group'/'group';
%   cv_strata_mvpa_reg_cov = {'colname'};                   % required by 'strata'
%   nfolds_mvpa_reg_cov = x;
%   cv_seed_mvpa_reg_cov = [integer];                       % outer folds
%   tuned_seed_mvpa_reg_cov = [integer];                    % inner folds
%   zscore_outcome_mvpa_reg_cov = true/false;
%   nperm_mvpa_reg_cov = [integer];                         % 0 = no significance test
%   nboot_mvpa_reg_cov = [integer];                         % predictive_model
%   nstab_mvpa_reg_cov = [integer];                         % predictive_model
%   numcomponents_mvpa_reg_cov = [integer];
%   parallel_perm_mvpa_reg_cov = true/false;                % legacy
%     the values above are the RECOMMENDED CONFIGURATION, documented in full in
%     the header under domvpa_reg_cov; a2_set_default_options defaults to them.


% SANITY CHECK

if ~strcmpi(design_matrix_type,'custom') && domvpa_reg_cov
    error('\noption "%s" defined in design_matrix_type not compatible with do_mvpa_reg_cov, change design_matrix_type to "custom" or turn off do_mvpa_reg_cov\n', design_matrix_type);
end
    


%% LOAD NECESSARY VARIABLES IF NEEDED
% -------------------------------------------------------------------------

if ~exist('DSGN','var') || ~exist('DAT','var')
    
% contrast_objects_tag lets one model hold more than one set of contrast objects,
% which is what a second, differently-harmonised path needs: prep_3 can be run twice
% over the same conditions with different combat_mod and the two results no longer
% collide on one filename. Empty (the default) reproduces the original behaviour
% exactly, so every existing study is unaffected.
if ~exist('contrast_objects_tag','var') || isempty(contrast_objects_tag)
    contrast_objects_tag = '';
end
    load(fullfile(resultsdir,'image_names_and_setup.mat'));
    
end

if ~exist('DATA_OBJ','var') || ~exist('DATA_OBJsc','var')
    
    load(fullfile(resultsdir,'data_objects.mat'));
    load(fullfile(resultsdir,'data_objects_scaled.mat'));
    
end

if ~exist('DATA_OBJ_CON','var') || ~exist('DATA_OBJ_CONsc','var') || ~exist('DATA_OBJ_CONscc','var')
    
    load(fullfile(resultsdir,['contrast_data_objects' contrast_objects_tag '.mat']));
    
end


%% RESTRICT THE SAMPLE (OPTIONAL)
% -------------------------------------------------------------------------
%
% subject_filter subsets the analysis to a subgroup, so a study can run the
% same model on nested samples - "tiers" - without building a separate model
% directory for each. It is the GLM counterpart of the option of the same name
% in LaBGAScore_decoding_SVM_between_subjects, so the two analyses can be run
% on identical samples and compared.
%
% Format: a cell of {column, values-to-keep} pairs, ANDed, naming columns of
% DAT.BETWEENPERSON.(mygroupnamefield){:}:
%
%   subject_filter = { {'center_UM', 0}, {'center_UGOT', 0} };   % KUL only
%   subject_filter = { {'center_UM', 0} };                       % drop UM
%
% Everything is subset together - the image objects, the covariate tables and
% the group vector - so the design cannot fall out of step with the data.
% ALWAYS set results_suffix as well: without it each tier overwrites the last.
if exist('subject_filter','var') && ~isempty(subject_filter)

    % ALWAYS reload from disk before filtering.
    %
    % publish() runs a batch of scripts in ONE workspace, so objects left by an
    % earlier script are still resident. prep_3a's loader is guarded by
    % "if ~exist('DATA_OBJ_CON','var')", which means a second filtered run in
    % the same batch would inherit the FIRST run's already-subset data and
    % filter it again - "keeping 101 of 101" instead of 124 of 158, with no
    % error and a plausible-looking report. Reloading makes each filtered run
    % independent of whatever ran before it.
    clear DATA_OBJ_CON DATA_OBJ_CONsc DATA_OBJ_CONscc DATA_OBJ DATA_OBJsc
    load(fullfile(resultsdir,['contrast_data_objects' contrast_objects_tag '.mat']));
    tmp_sf_dat = load(fullfile(resultsdir,'image_names_and_setup.mat'),'DAT');
    DAT = tmp_sf_dat.DAT; clear tmp_sf_dat
    fprintf('\nreloaded unfiltered data and DAT before applying subject_filter\n');

    keep_sf = [];
    for sf = 1:numel(subject_filter)
        col = subject_filter{sf}{1};
        val = subject_filter{sf}{2};
        tbl_sf = DAT.BETWEENPERSON.(mygroupnamefield){1};
        if ~ismember(col, tbl_sf.Properties.VariableNames)
            error(['\nsubject_filter names ''%s'', which is not a column of ' ...
                   'DAT.BETWEENPERSON.%s{1}.\nAvailable: %s\n'], ...
                   col, mygroupnamefield, strjoin(tbl_sf.Properties.VariableNames, ', '));
        end
        k = ismember(double(tbl_sf.(col)), val);
        if isempty(keep_sf), keep_sf = k; else, keep_sf = keep_sf & k; end
    end

    if ~any(keep_sf)
        error('\nsubject_filter left 0 subjects.\n');
    end

    fprintf('\n=== SUBJECT FILTER: keeping %d of %d subjects ===\n', sum(keep_sf), numel(keep_sf));
    for sf = 1:numel(subject_filter)
        fprintf('    %s in %s\n', subject_filter{sf}{1}, mat2str(subject_filter{sf}{2}));
    end

    idx_sf = find(keep_sf);

    for cc_sf = 1:numel(DAT.BETWEENPERSON.conditions)
        if ~isempty(DAT.BETWEENPERSON.conditions{cc_sf})
            DAT.BETWEENPERSON.conditions{cc_sf} = DAT.BETWEENPERSON.conditions{cc_sf}(keep_sf,:);
        end
    end
    for cc_sf = 1:numel(DAT.BETWEENPERSON.contrasts)
        if ~isempty(DAT.BETWEENPERSON.contrasts{cc_sf})
            DAT.BETWEENPERSON.contrasts{cc_sf} = DAT.BETWEENPERSON.contrasts{cc_sf}(keep_sf,:);
        end
    end
    if isfield(DAT.BETWEENPERSON,'group') && ~isempty(DAT.BETWEENPERSON.group)
        DAT.BETWEENPERSON.group = DAT.BETWEENPERSON.group(keep_sf);
    end

    for objname_sf = {'DATA_OBJ_CON','DATA_OBJ_CONsc','DATA_OBJ_CONscc','DATA_OBJ','DATA_OBJsc'}
        if exist(objname_sf{1},'var')
            tmp_sf = eval(objname_sf{1});
            if iscell(tmp_sf)
                for cc_sf = 1:numel(tmp_sf)
                    if ~isempty(tmp_sf{cc_sf})
                        tmp_sf{cc_sf} = get_wh_image(tmp_sf{cc_sf}, idx_sf);
                    end
                end
                eval([objname_sf{1} ' = tmp_sf;']);
            end
        end
    end
    clear tmp_sf idx_sf keep_sf k col val tbl_sf cc_sf sf objname_sf

    fprintf('    image objects, covariate tables and group vector all subset together\n\n');

end


%% CHECK REQUIRED DAT FIELDS
% -------------------------------------------------------------------------

% List required fields in DAT, in cell array

if ~strcmpi(design_matrix_type,'onesample')
    
    required_fields = {'BETWEENPERSON', 'contrastnames', 'contrasts' 'contrastcolors', 'conditions', 'colors'};

    ok_to_run = plugin_check_required_fields(DAT, required_fields); % Checks and prints warnings
    if ~ok_to_run
        return
    end
    
else
    
    required_fields = {'contrastnames', 'contrasts' 'contrastcolors', 'conditions', 'colors'};

    ok_to_run = plugin_check_required_fields(DAT, required_fields); % Checks and prints warnings
    if ~ok_to_run
        return
    end
    
end


%% MASKING
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('MASKING IMAGES IF REQUESTED IN OPTIONS');
fprintf('\n\n');

if ~dorobfit_parcelwise

    if exist('maskname_glm', 'var') && ~isempty(maskname_glm) && exist(maskname_glm, 'file')
        
        [~,maskname_short] = fileparts(maskname_glm);
            if contains(maskname_short,'nii')
                [~,maskname_short] = fileparts(maskname_short);
            end
        mask_string = sprintf('masked with %s', maskname_short);
        glmmask = fmri_mask_image(maskname_glm, 'noverbose'); 
           
             if any(unique(glmmask.dat) ~= 1)
                glmmask.dat(glmmask.dat > 0) = 1; % binarize mask if needed
             end
            
        fprintf('\nMasking voxelwise results visualization with %s\n\n', maskname_short);
        
        % MONTAGE OF MASK
        
        % canlab_results_fmridisplay's 'compact' layout only calls axes('Position',...);
        % unlike 'multirow' it never opens a figure of its own, so it draws into whatever
        % figure is current - the previous block's montage, or the last figure left open by
        % the previous script in the same session. Open a fresh one. ('multirow' does
        % create its own figure, so those call sites are deliberately left alone: adding
        % figure; there would leave an empty figure behind for every montage.)
        figure;
        o2 = canlab_results_fmridisplay([], 'compact');
        o2 = addblobs(o2, glmmask,'onecolor','color',[0.4 0.2 0.6],'trans','transvalue',0.50);
        o2 = title_montage(o2, 5, ['voxel-wise analysis masked with: ' maskname_short]);
        plugin_set_figure_size;
        drawnow,snapnow;
        
        clear o2
        
    else
        
        mask_string = sprintf('without masking');
        fprintf('\nShowing voxelwise results without masking\n\n');
        
    end 

end
    
if exist('atlasname_glm','var') && ~isempty(atlasname_glm)

    if contains(atlasname_glm,'.mat')
        
        load(atlasname_glm);
        [~,atlasname_short] = fileparts(atlasname_glm);
        clear mask
        
        if logical(exist('atlas_granularity','var')) && atlas_granularity ~= 1
            combined_atlas = combined_atlas.downsample_parcellation(['labels_' num2str(atlas_granularity)]);
        end
        
        if dorobfit_parcelwise
            
            maskname_short = atlasname_short;
            mask_string = sprintf('masked with %s', maskname_short);
            fprintf('\nRunning parcelwise analysis in custom-made atlas %s at granularity level labels_%d\n\n', atlasname_short, atlas_granularity);
            
        end
        
        fprintf('\nLabeling regions using custom-made atlas %s at granularity level labels_%d\n\n', atlasname_short, atlas_granularity);
        
        % MONTAGE OF ATLAS
        
        cmap = colormap('colorcube');
        close gcf;
                
        figure;
        o2 = canlab_results_fmridisplay([], 'compact');
        o2 = addblobs(o2, atlas2region(combined_atlas),'indexmap',cmap,'interp','nearest');
        if dorobfit_parcelwise
            o2 = title_montage(o2, 5, ['parcel-wise analysis in atlas: ' atlasname_short ' at granularity level labels_' num2str(atlas_granularity)]);
        else
            o2 = title_montage(o2, 5, ['voxel-wise analysis labeled with atlas: ' atlasname_short ' at granularity level labels_' num2str(atlas_granularity)]);
        end
        plugin_set_figure_size;
        drawnow,snapnow;
        
        clear o2

    elseif ischar(atlasname_glm)

        combined_atlas = load_atlas(atlasname_glm);
        
        if logical(exist('atlas_granularity','var')) && atlas_granularity ~= 1
            combined_atlas = combined_atlas.downsample_parcellation(['labels_' num2str(atlas_granularity)]);
        end
        
        if contains(atlasname_glm,'canlab2023') || contains(atlasname_glm,'canlab2024')
            combined_atlas = combined_atlas.threshold(0.20); % only keep probability values > 0.20 in probabistic canlab2023/4 atlas
        end
        
        if dorobfit_parcelwise
            mask_string = sprintf('in atlas %s',atlasname_glm);
            
            fprintf('\nRunning parcelwise analysis in custom-made atlas %s at granularity level labels_%d\n\n', atlasname_glm, atlas_granularity);
            
        end
        
        fprintf('\nLabeling regions using custom-made atlas %s at granularity level labels_%d\n\n', atlasname_glm, atlas_granularity);
        
        
        % MONTAGE OF ATLAS
        
        cmap = colormap('colorcube');
        close gcf;
        
        figure;
        o2 = canlab_results_fmridisplay([], 'compact');
        o2 = addblobs(o2, atlas2region(combined_atlas),'indexmap',cmap,'interp','nearest');
        if dorobfit_parcelwise
            o2 = title_montage(o2, 5, ['parcel-wise analysis in atlas: ' atlasname_glm ' at granularity level labels_' num2str(atlas_granularity)]);
        else
            o2 = title_montage(o2, 5, ['voxel-wise analysis labeled with atlas: ' atlasname_glm ' at granularity level labels_' num2str(atlas_granularity)]);
        end
        plugin_set_figure_size;
        drawnow,snapnow;
        
        clear o2
        
    else

         error('\ninvalid option "%s" defined in atlasname_glm variable, should be a keyword for load_atlas.m or a .mat file containing an atlas object, check docs"\n\n',atlasname_glm)

    end
    
else

    if dorobfit_parcelwise
        mask_string = sprintf('without masking');
        
        fprintf('\nShowing parcelwise results without masking in 489 parcels of canlab_2018 atlas, which is now deprecated\n\n');
        
    end

end

brainmask = fmri_mask_image(maskname_brain,'noverbose');


%% MERGE ROI ATLAS OBJECTS
% -------------------------------------------------------------------------

if doroi_analysis
    
    % Fail with something actionable rather than a bare load() error. These
    % masks are generated by LaBGAScore_atlas_rois_from_atlas, not here, so a
    % model whose maskdir was never populated otherwise dies partway through a
    % long run on "Unable to read file".
    roifile = fullfile(maskdir,[roi_modelname '_rois_' roi_set_name '.mat']);
    if exist(roifile,'file') ~= 2
        error(['\nroi analysis requested (doroi_analysis = true) but the roi masks are missing:\n  %s\n\n' ...
               'Generate them with LaBGAScore_atlas_rois_from_atlas.m (LaBGAScore atlas_mask_tools/),\n' ...
               'run from the root of your superdataset with the SAME roi_modelname (''%s'') and\n' ...
               'roi_set_name (''%s''), which writes them to this model''s maskdir.\n\n' ...
               'If the set already exists for another model, COPY the .mat into\n  %s\n' ...
               'roi_modelname is only a filename prefix - the file is always loaded from the\n' ...
               'maskdir of the model being run.\n'], ...
               roifile, roi_modelname, roi_set_name, maskdir);
    end
    load(roifile);
    
    if logical(exist('roi_names','var')) && ~isempty(roi_names)
        
        all_rois = false;
    
        roi_idx = zeros(1,size(roi_atlases_flat,2));
        roi_idx = logical(roi_idx);

        for r = 1:size(roi_atlases_flat,2)

            roi_idx(r) = contains(roi_atlases_flat{r}.atlas_name,roi_names);

        end

        clear r

        % GUARD: roi_names must actually match something.
        %
        % a2 ships EXAMPLE roi_names (the bit_rew reward set). A study that turns
        % doroi_analysis on without replacing them selects nothing here, and
        % roi_atlases_flat silently becomes empty - the roi analysis then either
        % dies much later with an opaque error or quietly produces nothing. Fail
        % here instead, naming what is actually available.
        if ~any(roi_idx)
            avail = cellfun(@(x) x.atlas_name, roi_atlases_flat, 'UniformOutput', false);
            error(['\nNone of the roi_names matched the roi set in this model''s maskdir.\n\n' ...
                   '  roi_names  : %s\n  available  : %s\n\n' ...
                   'a2_set_default_options ships EXAMPLE roi_names - replace them with the\n' ...
                   'rois of the set you generated for this model.\n'], ...
                   strjoin(roi_names, ', '), strjoin(avail, ', '));
        end
        if sum(roi_idx) < numel(roi_names)
            avail = cellfun(@(x) x.atlas_name, roi_atlases_flat, 'UniformOutput', false);
            warning('CANlab:prep_3a:roiNamesPartial', ...
                ['only %d of %d roi_names matched. Unmatched names are ignored, so the roi\n' ...
                 'analysis will silently cover fewer rois than intended.\n  available: %s'], ...
                 sum(roi_idx), numel(roi_names), strjoin(avail, ', '));
        end

        roi_atlases_flat = roi_atlases_flat(roi_idx);
        
    else
        
        all_rois = true;
        
        roi_names = cell(1,size(roi_atlases_flat,2));
        
    end
        
    roi_atlas = roi_atlases_flat{1};
    roi_atlas.atlas_name = 'combined_roi_atlas';
    roi_atlas.labels{1} = roi_atlases_flat{1}.atlas_name;
    
    if all_rois
        
        roi_names{1} = roi_atlases_flat{1}.atlas_name;
        
    end
    
    roi = 2;
    
    while roi < (size(roi_atlases_flat,2) + 1)
        
        roi_atlas = merge_atlases(roi_atlas, roi_atlases_flat{roi},'noreplace');
%           LVO: whether or not 'noreplace' option is chosen or not should
%           not matter if all regions are from same atlas

        roi_atlas.labels{roi} = roi_atlases_flat{roi}.atlas_name;

            if all_rois

                roi_names{roi} = roi_atlases_flat{roi}.atlas_name;

            end
        
        roi = roi+1;
        
    end
    
    clear roi
    
    % apply_parcellation renumbers labels without gaps, so an roi emptied in the
    % merge would put every later roi mean under the wrong name
    missing_rois = setdiff(1:size(roi_atlases_flat,2), double(unique(roi_atlas.dat(roi_atlas.dat > 0))));
    if ~isempty(missing_rois)
        error(['\nroi(s) without voxels in the merged roi atlas: %s\n' ...
               'They overlap completely with another roi, or are empty. Regenerate the roi set with\n' ...
               'LaBGAScore_atlas_rois_from_atlas.m v1.7 or later.\n'], ...
               strjoin(cellfun(@(x) x.atlas_name, roi_atlases_flat(missing_rois), 'UniformOutput', false), ', '));
    end

    for roi = 1:size(roi_atlases_flat,2)
        roi_atlas.labels{roi} = roi_atlases_flat{roi}.atlas_name;
    end
    
    % MONTAGE OF ROI ATLAS OBJECT
        
        cmap2cell = scn_standard_colors(size(roi_atlas.labels,2));
        cmap2 = zeros(size(roi_atlas.labels,2),3);
        
        for color = 1:size(cmap2cell,2)
            cmap2(color,:) = cmap2cell{color};
        end
    
        figure;
        o2 = canlab_results_fmridisplay([], 'compact');
        o2 = addblobs(o2, atlas2region(roi_atlas),'indexmap',cmap2,'interp','nearest');
        o2 = title_montage(o2, 5, 'atlas used for extraction of roi averages');
        plugin_set_figure_size;
        drawnow,snapnow;
        
        clear o2
end


%% RUN SECOND LEVEL REGRESSION FOR EACH CONTRAST
% -------------------------------------------------------------------------

switch mygroupnamefield
    
    case 'contrasts'

        kc = size(DAT.contrasts, 1);
       
        fprintf('\nRUNNING SECOND LEVEL REGRESSIONS ON FIRST LEVEL CONTRASTS\n\n');
        
    case 'conditions'
        
        kc = size(DAT.conditions, 2);
       
        fprintf('\nRUNNING SECOND LEVEL REGRESSIONS ON FIRST LEVEL CONDITIONS\n\n');
        
    otherwise
        
        error('\ninvalid option "%s" defined in mygroupnamefield variable, choose between "contrasts" and "conditions"\n\n',mygroupnamefield)

end

if ~dorobfit_parcelwise
    
    regression_stats_results = cell(1, kc);
    
    if doBayes
        bayesian_regression_stats_results = cell(1, kc);
    end
    
    if doTFCE
        tfce_regression_stats_results = cell(1, kc);
    end
    
else
    
    parcelwise_stats_results = cell(1,kc);
    
end

if doroi_analysis
    
    roi_means = cell(1,kc);
    roi_means_table = cell(1,kc);
    roi_adjusted_means = cell(1,kc);
    roi_glm_stats = cell(1,kc);       % per-roi GLM, filled whenever doroi_analysis is true
    roi_manova_stats = cell(1,kc);    % omnibus MANOVA across the roi set, same condition
    
end

if doneurotransmitter_maps
    
    % CAN WE COMPARE GROUPS ON THE NEUROTRANSMITTER PROFILES?
    %
    % The old gate was ~isempty(DAT.BETWEENPERSON.group), which tests whether a
    % regressor is PRESENT, not whether it is CATEGORICAL. A continuous covariate
    % in that field passes it; compareGroups is then handed one "group" per
    % subject and image_similarity_plot runs a one-way ANOVA with n groups over n
    % observations - zero error df, and multcompare throws
    %     "Cannot compare means with 0 degrees of freedom for error."
    % killing prep_3a after the GLM but before anything is saved. Found in
    % discoverie model_2j (continuous comorbidity score, 91 distinct values).
    %
    % This is the same distinction the ROI block already makes correctly a few
    % hundred lines above, where numel(unique(...)) == 2 chooses between
    % cohens_d and partial_r. The similarity PROFILE is computed either way;
    % only the between-group comparison is conditional.
    do_nt_groupcompare = false;
    if isequal(design_matrix_type,'group') || ...
            (isequal(design_matrix_type,'custom') && ~isempty(DAT.BETWEENPERSON.group))
        gvals = DAT.BETWEENPERSON.group;
        if isnumeric(gvals)
            glev = unique(gvals(~isnan(gvals)));
        else
            glev = unique(gvals);
        end
        do_nt_groupcompare = numel(glev) == 2;
        if ~do_nt_groupcompare
            fprintf(['\nneurotransmitter GROUP COMPARISON SKIPPED: DAT.BETWEENPERSON.group has ' ...
                     '%d distinct value(s),\nso it is not a 2-level factor and a between-group ' ...
                     'test is not defined. The similarity\nprofile itself is still computed and ' ...
                     'saved; only the comparison is skipped.\n'], numel(glev));
        end
    end

    neurotransmitter_stats = cell(1,kc);
    
    if do_nt_groupcompare
        
        neurotransmitter_group_stats = cell(1,kc);
        neurotransmitter_group_tables = cell(1,kc);
        neurotransmitter_multcomp_group = cell(1,kc);
        
    end
    
end


for c = 1:kc
    
    %%
    % *PREP WORK*
    
    % GET DESIGN MATRIX FOR THIS CONTRAST OR CONDITION
    % ------------------------------------------------
    
    switch mygroupnamefield
        
        case 'contrasts'
            fprintf('\n\n');
            printhdr(['CONTRAST #', num2str(c), ': ', upper(DAT.contrastnames{c})]);
            fprintf('\n\n');
            
        case 'conditions'
            fprintf('\n\n');
            printhdr(['CONDITION #', num2str(c), ': ', upper(DAT.conditions{c})]);
            fprintf('\n\n');
    
    end
      
    fprintf('\n\n');
    printhdr('BUILDING DESIGN MATRIX');
    fprintf('\n\n');
    
    groupnames_string = 'intercept';
    
    switch design_matrix_type
        
        case 'custom'
            
            % Define design matrix X "design_matrix"
            % Use custom matrix for each condition/contrast
            table_obj = DAT.BETWEENPERSON.(mygroupnamefield){c};
            groupnames = table_obj.Properties.VariableNames;
            
                if exist('covs2use','var')
            
                    idx_covar = ismember(groupnames,covs2use);

                        if sum(idx_covar) == 0
                            error('\nOne or more covariates defined in covs2use not present in DAT.BETWEENPERSON.%s{%d}, please correct before proceeding\n',mygroupnamefield,c);
                        end

                    table_obj = table_obj(:,idx_covar);
                    groupnames = groupnames(idx_covar);

                end
                
                % An EMPTY nuisance_covs is legitimate: a single-site tier, or any
                % model with no nuisance regressor at all, has nothing to name here.
                % The old guard fired on empty as well as on unmatched, so a model
                % with nuisance_covs = {} could not run. The message also said
                % covs2use while testing nuisance_covs, which sent debugging the
                % wrong way.
                if exist('nuisance_covs','var') && ~isempty(nuisance_covs)
                    idx_nuisance = ismember(groupnames,nuisance_covs);

                        if sum(idx_nuisance) == 0
                            error(['\nOne or more covariates named in NUISANCE_COVS are not present in ' ...
                                   'DAT.BETWEENPERSON.%s{%d}.\n  nuisance_covs: %s\n  available    : %s\n'], ...
                                   mygroupnamefield, c, strjoin(nuisance_covs, ', '), strjoin(groupnames, ', '));
                        end

                end

            % DUMMY-CODE UNORDERED FACTORS
            %
            % A k-level factor needs k-1 columns. Squeezing one into a single
            % numeric column treats its levels as ordered and spends one degree
            % of freedom where k-1 are needed, so it removes only part of the
            % between-level variance. proj_discoverie's model_3a did exactly
            % this: three centres (UGOT, KUL, UM) in one -1/0/1 column, which
            % both imposes UGOT < KUL < UM and under-adjusts for site.
            %
            % Name such columns in categorical_covs and they are expanded here,
            % before X is built, with the nuisance index expanded to match so a
            % dummy-coded nuisance stays nuisance in regression_stats.
            if exist('categorical_covs','var') && ~isempty(categorical_covs)

                cat_here = categorical_covs(ismember(categorical_covs, groupnames));
                if isempty(cat_here)
                    error(['\ncategorical_covs names none of the columns of ' ...
                           'DAT.BETWEENPERSON.%s{%d}.\nAvailable: %s\n'], ...
                           mygroupnamefield, c, strjoin(groupnames, ', '));
                end

                new_tbl = table();
                new_names = {};
                new_nuis = false(1,0);
                for gi = 1:numel(groupnames)
                    gn = groupnames{gi};
                    is_nuis_gi = exist('idx_nuisance','var') && idx_nuisance(gi);
                    if ismember(gn, cat_here)
                        [Xd, lev] = LaBGAScore_dummy_code(table_obj.(gn));
                        for di = 1:size(Xd,2)
                            dn = matlab.lang.makeValidName(sprintf('%s_%s', gn, lev{di+1}));
                            new_tbl.(dn) = Xd(:,di);
                            new_names{end+1} = dn; %#ok<AGROW>
                            new_nuis(end+1) = is_nuis_gi; %#ok<AGROW>
                        end
                        fprintf('\ndummy-coded ''%s'': %d levels (%s) -> %d column(s), reference ''%s''\n', ...
                            gn, numel(lev), strjoin(lev', ', '), size(Xd,2), lev{1});
                    else
                        new_tbl.(gn) = table_obj.(gn);
                        new_names{end+1} = gn; %#ok<AGROW>
                        new_nuis(end+1) = is_nuis_gi; %#ok<AGROW>
                    end
                end
                table_obj  = new_tbl;
                groupnames = new_names;
                if exist('idx_nuisance','var'), idx_nuisance = new_nuis; end

            end

            X = table2array(table_obj);
            idx_nan = ~isnan(X);
            idx_nan = ~(sum(idx_nan,2) < size(idx_nan,2)); % at least one column of X contains NaN
            imgs_nan = 1:size(X,1);
            imgs_nan = imgs_nan(idx_nan');
            X = X(idx_nan,:);
            
                for name = 1:size(groupnames,2)
                    groupnames_string = [groupnames_string, ' ', groupnames{name}];
                end
            
        case 'group'
            
            % Use 'groups' single regressor
            if ~isempty(DAT.BETWEENPERSON.group)
                group = DAT.BETWEENPERSON.group;
            elseif ismember(DAT.BETWEENPERSON.(mygroupnamefield){c}.Properties.VariableNames,group_id{1})
                group = DAT.BETWEENPERSON.(mygroupnamefield){c}.(group_id{1});
            else
                error('\nGroup not defined in DAT.BETWEENPERSON.group nor DAT.BETWEENPERSON.%s.{%d}, which is required for option "%s" defined in design_matrix_type\n', mygroupnamefield,c,design_matrix_type);
            end
            
            groupnames = {'group'};
                X = group;
                imgs_nan = [];
                groupnames_string = [groupnames_string, ' ', groupnames{1}];

        case 'onesample'
            
                % Use intercept only
                switch mygroupnamefield
                    case 'conditions'
                        X = ones((size(DAT.imgs{c},1)),1);
                    case 'contrasts'
                        X = ones((size(DAT.gray_white_csf_contrasts{c},1)),1);
                end
                groupnames = {'intercept'};
                imgs_nan = [];
            
        otherwise
            
            error('\ninvalid option "%s" defined in design_matrix_type variable, choose between "group", "custom", or "onesample"\n\n', design_matrix_type);
            
    end
    
    fprintf('\nREGRESSOR(S): %s\n\n', groupnames_string);
    
    % SELECT DATA FOR THIS CONTRAST/CONDITION
    % ---------------------------------------
    
    fprintf('\n\n');
    printhdr('SCALING DATA IF REQUESTED IN OPTIONS');
    fprintf('\n\n');
    
    switch mygroupnamefield
        
        case 'contrasts'
            
            switch myscaling_glm

                case 'raw'
                    fprintf('\nContrast calculated on raw (unscaled) condition images used in second-level GLM\n\n');
                    scaling_string = 'no_scaling';
                    cat_obj = DATA_OBJ_CON{c};
                    if imgs_nan
                        cat_obj = cat_obj.get_wh_image(imgs_nan);
                    end

                case 'scaled'
                    fprintf('\nContrast calculated on z-scored condition images used in second-level GLM\n\n');
                    scaling_string = 'scaling_z_score_conditions';
                    cat_obj = DATA_OBJ_CONsc{c};
                    if imgs_nan
                        cat_obj = cat_obj.get_wh_image(imgs_nan);
                    end

                case 'scaled_contrasts'
                    fprintf('\nl2norm scaled contrast images used in second-level GLM\n\n');
                    scaling_string = 'scaling_l2norm_contrasts';
                    cat_obj = DATA_OBJ_CONscc{c};
                    if imgs_nan
                        cat_obj = cat_obj.get_wh_image(imgs_nan);
                    end

                otherwise
                    error('\nInvalid option "%s" defined in myscaling_glm variable in a2_set_default_options script, choose between "raw", "scaled", or "scaled_constrast" given option "%s" defined in mygroupnamefield variable\n\n', myscaling_glm, mygroupnamefield);

            end
            
        case 'conditions'
            
            switch myscaling_glm

                case 'raw'
                    fprintf('\nRaw (unscaled) condition images used in second-level GLM\n\n');
                    scaling_string = 'no_scaling';
                    cat_obj = DATA_OBJ{c};
                    if imgs_nan
                        cat_obj = cat_obj.get_wh_image(imgs_nan);
                    end

                case 'scaled'
                    fprintf('\nZ-scored condition images used in second-level GLM\n\n');
                    scaling_string = 'scaling_z_score_conditions';
                    cat_obj = DATA_OBJsc{c};
                    if imgs_nan
                        cat_obj = cat_obj.get_wh_image(imgs_nan);
                    end

                case 'scaled_contrasts'
                    error('\nInvalid combination of option "%s" defined in myscaling_glm_variable in a2_set_default_options script and option "%s" defined in mygroupnamefield variable, choose between "raw" and "scaled" options\n\n',myscaling_glm,mygroupnamefield);

                otherwise
                    error('\nInvalid option "%s" defined in myscaling_glm variable in a2_set_default_options script, choose between "raw",  and "scaled", given option "%s" defined in mygroupnamefield variable\n\n', myscaling_glm, mygroupnamefield);

            end
            
    end % switch mygroupnamefield - contrasts or conditions
    
    % RESAMPLE MASK SPACE TO IMAGE SPACE
    % ----------------------------------
    
    voxelsize_cat_obj = abs(diag(cat_obj.volInfo.mat(1:3, 1:3)))';
    
    if ~dorobfit_parcelwise
        
        if exist('maskname_short','var')
            % v9.10: compare_space (grid, not voxel size) decides, and the mask is
            % re-binarized at >= 0.5 instead of < 1 -> 0, which eroded it by a voxel
            [glmmask, glmmask_resampled] = plugin_resample_mask_to_data(glmmask, cat_obj, maskname_short);
            if glmmask_resampled
                
                if c == 1
                
                    % MONTAGE OF RESAMPLED MASK

                    figure;
                    o2 = canlab_results_fmridisplay([], 'compact');
                    o2 = addblobs(o2, glmmask);
                    o2 = title_montage(o2, 5, ['resampled ' maskname_short]);
                    plugin_set_figure_size;
                    drawnow,snapnow;

                    clear o2
                    
                end
                
            end
            
        end
        
    else 
        
        if exist('combined_atlas','var')
            
            if any(compare_space(combined_atlas, cat_obj) == [1 2])   % v9.10: grid, not voxel size
                combined_atlas = resample_space(combined_atlas,cat_obj);
                
                if c == 1
                
                    % MONTAGE OF RESAMPLED ATLAS

                    figure;
                    o2 = canlab_results_fmridisplay([], 'compact');
                    o2 = addblobs(o2, atlas2region(combined_atlas),'indexmap',cmap,'interp','nearest');
                    if exist('atlasname_short','var')
                        o2 = title_montage(o2, 5, ['resampled ' atlasname_short]);
                    else
                        o2 = title_montage(o2, 5, ['resampled ' atlasname_glm]);
                    end
                    plugin_set_figure_size;
                    drawnow,snapnow;

                    clear o2
                    
                end
                
            end
            
            if doneurotransmitter_maps
                    
                glmmask = fmri_mask_image(combined_atlas);
                glmmask = plugin_resample_mask_to_data(glmmask, cat_obj, 'atlas mask');   % v9.10
                    
            end
  
        end
        
    end
    
    % FORMAT AND ATTACH DESIGN MATRIX
    % -------------------------------
    
    fprintf('\n\n');
    printhdr('CHECKING DESIGN MATRIX');
    fprintf('\n\n');
    
    if ~strcmpi(design_matrix_type,'onesample')
        
        % Confirm design_matrix is 1, -1, or mean-centered
        meancentered = ~(abs(mean(X)) > 1000 * eps);
        effectscoded = all(X == 1 | X == -1 | X == 0, 1);
        isconstant = all(X == mean(X, 1), 1);
        vifs = getvif(X);

        if any(isconstant)
            
            fprintf('\n');
            warning('An intercept appears to be added manually. Do not include an intercept - it will be added automatically.');
            warning('Skipping this contrast.');
            fprintf('\n');
            
            continue
        end

        % Report
        design_table = table;
        design_table.Mean = mean(X)';
        design_table.Var = var(X)';
        design_table.EffectsCode = effectscoded';
        design_table.VIF = vifs';
        design_table.Properties.RowNames = groupnames';
        disp(design_table)
        disp(' ');

        if any(~meancentered & ~effectscoded)
            fprintf('\n');
            warning('Some columns are not mean-centered or effects coded. Intercept may not be interpretable');
            fprintf('\nColumns: ')
            fprintf('%d \n', find(~meancentered & ~effectscoded));
        else
            fprintf('\nChecked OK: All columns mean-centered or are effects-coded [1 -1 0]\n\n');
        end

        if any(vifs > 2)
            fprintf('\n');
            warning('Some regressors have high variance inflation factors. Parameters might be poorly estimated or uninterpretable.');
            fprintf('\n');
        else
            fprintf('\nChecked OK: VIFs for all columns are < 2\n\n');
        end
    
    else
        design_table = table;
        design_table.Mean = mean(X)';
        design_table.Var = var(X)';
        disp(design_table)
        disp(' ');
        
    end % if loop design_matrix_type
    
    cat_obj.X = X;
    
    % SANITY CHECK ON REGRESSORS, SKIP CONTRAST IF NEEDED
    % ---------------------------------------------------
    
    if ~strcmpi(design_matrix_type,'onesample')
        
        for col = 1:size(cat_obj.X,2)
    
            if all(cat_obj.X(:,col) > 0) || all(cat_obj.X(:, col) < 0)
                % Only positive or negative weights - nothing to compare

                fprintf('\n');
                warning('Only positive or negative regressor values - bad design, please check');
                fprintf('\n');

                continue
            end
            
        end
        
    end
    
    % ADD COVARIATE TO .Y FIELD OF CAT_OBJ FOR MVPA IF REQUESTED
    % ----------------------------------------------------------
    
    if domvpa_reg_cov
        
        % MASK THE FEATURES BEFORE THEY BECOME THE MVPA DESIGN.
        %
        % cat_obj is UNMASKED here - the univariate branch applies glmmask to the
        % STATISTIC IMAGE after fitting (see "t = apply_mask(t,glmmask)" below),
        % which is correct and sufficient there, because each voxel's test is
        % independent: restricting the map afterwards leaves every surviving
        % statistic identical.
        %
        % THAT REASONING DOES NOT CARRY TO MVPA. lasso-PCR (and every other
        % multivariate algorithm here) runs its decomposition over ALL included
        % voxels, so out-of-mask voxels shape the components, the weights and the
        % cross-validated prediction. Masking afterwards cannot undo it. Measured
        % on proj_discoverie model_2k: 235807 voxels unmasked against 149154 in
        % the canlab2023 grey-matter mask, i.e. 36.7% of the features were white
        % matter, CSF and edge.
        %
        % Set domask_mvpa_reg_cov = false to restore the old unmasked behaviour.
        mvpa_cat_obj = cat_obj;
        if domask_mvpa_reg_cov && exist('glmmask','var') && ~isempty(glmmask)
            nvox_before  = size(mvpa_cat_obj.dat,1);
            mvpa_cat_obj = apply_mask(mvpa_cat_obj, glmmask);
            fprintf('\nmvpa_reg_cov features masked with %s: %d -> %d voxels (%.1f%% retained)\n', ...
                    mask_string, nvox_before, size(mvpa_cat_obj.dat,1), ...
                    100*size(mvpa_cat_obj.dat,1)/nvox_before);
        elseif domask_mvpa_reg_cov
            warning(['domask_mvpa_reg_cov is true but no glmmask exists (maskname_glm ' ...
                     'unset), so the MVPA runs on ALL voxels including non-brain.']);
        end
        
        mvpa_data_objects = cell(size(mvpa_cat_obj.X,2),1);
        
        for covar = 1:size(mvpa_cat_obj.X,2)
            
            mvpa_data_objects{covar} = mvpa_cat_obj;
            mvpa_data_objects{covar}.Y = mvpa_cat_obj.X(:,covar);
            mvpa_data_objects{covar}.Y_names = groupnames{covar};
            
        end
        
        clear mvpa_cat_obj nvox_before
        
    end
    
    
    %%
    % *EXTRACT ROI AVERAGES*
    
    if doroi_analysis
            
        roi_means{c} = apply_parcellation(cat_obj,roi_atlas);
        roi_means_table{c} = array2table(roi_means{c},'VariableNames',roi_names');
        roi_colors = mat2cell(cmap2,ones(1,size(roi_atlas.labels,2)));
            
        switch mygroupnamefield
        
            case 'contrasts'
                
                fprintf('\n\n');
                printhdr(['CONTRAST #', num2str(c), ': ', upper(DAT.contrastnames{c})]);
                fprintf('\n\n');

                switch design_matrix_type

                    case 'custom'
                        roi_means_table{c} = [roi_means_table{c} table_obj];
                        [~, roi_adjusted_means{c}, ~] = barplot_columns(roi_means_table{c}(:,1:end-size(table_obj,2)),'covs',table2array(table_obj),'title',['ROI means, EFFECT: ' DAT.contrastnames{c} ', COVARIATE(S): ' groupnames{:}],'color',roi_colors');
                        plugin_set_figure_size;
                        drawnow,snapnow;

                    case 'group'
                        group_table = array2table(group,'VariableNames',groupnames);
                        roi_means_table{c} = [roi_means_table{c} group_table];
                        [~, roi_adjusted_means{c}, ~] = barplot_columns(roi_means_table{c}(:,1:end-size(group_table,2)),'covs',table2array(group_table),'title',['ROI means, EFFECT: ' DAT.contrastnames{c} ', COVARIATE(S): ' groupnames{:}],'color',roi_colors');
                        plugin_set_figure_size;
                        drawnow,snapnow;

                    case 'onesample'
                        [~, roi_adjusted_means{c}, ~] = barplot_columns(roi_means_table{c},'title',['ROI means, EFFECT: ' DAT.contrastnames{c}],'color',roi_colors');
                        plugin_set_figure_size;
                        drawnow,snapnow;

                end
        
            case 'conditions'
                
                fprintf('\n\n');
                printhdr(['CONDITION #', num2str(c), ': ', upper(DAT.conditions{c})]);
                fprintf('\n\n');
                
                switch design_matrix_type

                    case 'custom'
                        roi_means_table{c} = [roi_means_table{c} table_obj];
                        [~, roi_adjusted_means{c}, ~] = barplot_columns(roi_means_table{c}(:,1:end-size(table_obj,2)),'covs',table2array(table_obj),'title',['ROI means, EFFECT: ' DAT.conditions{c} ', COVARIATE(S): ' groupnames{:}],'color',roi_colors');
                        plugin_set_figure_size;
                        drawnow,snapnow;

                    case 'group'
                        group_table = array2table(group,'VariableNames',groupnames);
                        roi_means_table{c} = [roi_means_table{c} group_table];
                        [~, roi_adjusted_means{c}, ~] = barplot_columns(roi_means_table{c}(:,1:end-size(group_table,2)),'covs',table2array(group_table),'title',['ROI means, EFFECT: ' DAT.conditions{c} ', COVARIATE(S): ' groupnames{:}],'color',roi_colors');
                        plugin_set_figure_size;
                        drawnow,snapnow;

                    case 'onesample'
                        [~, roi_adjusted_means{c}, ~] = barplot_columns(roi_means_table{c},'title',['ROI means, EFFECT: ' DAT.conditions{c}],'color',roi_colors');
                        plugin_set_figure_size;
                        drawnow,snapnow;

                end
    
        end
               

        %%
        % *GLM ON ROI MEANS*
        %
        % Formal inference on the roi averages. Until this existed the roi
        % analysis produced a picture and no statistics: barplot_columns above
        % adjusts the plotted means for covariates but reports no per-roi test,
        % so an roi effect could not be called significant without refitting
        % the model by hand.
        %
        % The split between effects of interest and nuisance is NOT a new
        % option: it reuses nuisance_covs, the same variable the voxelwise GLM
        % uses to set regression_stats.nuisance_columns and to build the
        % Freedman-Lane permutations in the TFCE branch. Anything in the design
        % that is not named there is an effect of interest. Note this is
        % deliberately NOT covs2use, which SUBSETS the design matrix (dropping
        % every covariate not listed) rather than labelling its columns.
        %
        % Two levels of inference are reported:
        %
        %   1. MANOVA across the whole roi set, adjusted for nuisance. One
        %      omnibus test of whether the roi profile differs, which does not
        %      spend multiple comparisons and is the univariate analogue of a
        %      multivariate classifier trained on the same rois.
        %   2. A GLM per roi, FDR-corrected across the set.
        %
        % Reported in that order deliberately: if the omnibus test is null,
        % individual rois surviving FDR should be read with that in mind.

        % Inference is part of the roi analysis, not a separate switch. Extracting
        % roi averages and testing nothing was almost never what was wanted, and a
        % study whose a2 predated the old doroi_glm option silently got the means
        % with no tests. doroi_glm is retired; doroi_analysis now covers both. The
        % condition below is the enclosing one, kept so the block structure and its
        % end are untouched.
        if doroi_analysis

            is_onesample_glm = isequal(design_matrix_type,'onesample');

            if is_onesample_glm

                % intercept-only model: are the roi means different from zero?
                roinames_glm  = roi_means_table{c}.Properties.VariableNames;
                nuis_glm      = {};
                eoi_glm       = {'intercept'};
                Yglm          = double(table2array(roi_means_table{c}));
                Xglm          = ones(size(Yglm,1),1);
                intercept_glm = zeros(size(Yglm,1),0);   % Xglm is the intercept, do not add a second one

            else

                switch design_matrix_type
                    case 'custom'
                        cov_tbl_glm = table_obj;
                    case 'group'
                        cov_tbl_glm = group_table;
                end

                covnames_glm = cov_tbl_glm.Properties.VariableNames;
                roinames_glm = roi_means_table{c}.Properties.VariableNames;
                roinames_glm = roinames_glm(~ismember(roinames_glm, covnames_glm));

                % nuisance from the same option the voxelwise GLM uses
                if exist('nuisance_covs','var') && ~isempty(nuisance_covs)
                    nuis_glm = covnames_glm(ismember(covnames_glm, nuisance_covs));
                else
                    nuis_glm = {};
                end
                eoi_glm = covnames_glm(~ismember(covnames_glm, nuis_glm));

                if isempty(eoi_glm)
                    error(['\nroi GLM: every covariate in the design is named in nuisance_covs, ' ...
                           'so there is no effect of interest left to test.\n']);
                end

                Xglm = table2array(cov_tbl_glm(:, [eoi_glm nuis_glm]));
                if ~isnumeric(Xglm)
                    error('\nroi GLM predictors must be numeric; %s are not.\n', ...
                        strjoin([eoi_glm nuis_glm], ', '));
                end
                Yglm = table2array(roi_means_table{c}(:, roinames_glm));
                intercept_glm = ones(size(Xglm,1),1);

            end % onesample check

            nroi_glm = numel(roinames_glm);
            ncov_glm = numel(eoi_glm);
            nnui_glm = numel(nuis_glm);

            fprintf('\n\n');
            if isempty(nuis_glm)
                printhdr(['GLM ON ROI MEANS: ' upper(strjoin(eoi_glm, ', '))]);
            else
                printhdr(['GLM ON ROI MEANS: ' upper(strjoin(eoi_glm, ', ')) ...
                          ' controlling for ' upper(strjoin(nuis_glm, ', '))]);
            end
            fprintf('\nmodel: roi_mean ~ %s\n', strjoin([eoi_glm nuis_glm], ' + '));
            if is_onesample_glm
                fprintf('one-sample design: testing whether the roi means differ from zero\n');
            end
            fprintf('n = %d, %d roi(s)\n', size(Xglm,1), nroi_glm);


            %%
            % *MANOVA ACROSS ROIS*
            %
            % Wilks' Lambda from the full model against a reduced model
            % without the effect being tested, so nuisance covariates are
            % adjusted for rather than ignored. manova1 cannot do this - it
            % is one-way and takes no covariates - so the SSCP matrices are
            % formed directly and converted to Rao's F.
            roi_manova_stats{c} = table();

            if nroi_glm < 2

                fprintf('\nMANOVA skipped: needs 2 or more rois, %d present.\n', nroi_glm);

            else

                Xfull_man = [intercept_glm Xglm];
                dfe_man   = size(Xfull_man,1) - rank(Xfull_man);

                if dfe_man <= nroi_glm
                    fprintf(['\nMANOVA skipped: %d roi(s) but only %d error df. ' ...
                             'The residual covariance is singular, so Wilks'' Lambda is undefined.\n'], ...
                             nroi_glm, dfe_man);
                else

                    Rfull_man = Yglm - Xfull_man*(Xfull_man\Yglm);
                    E_man     = Rfull_man' * Rfull_man;

                    man_eff = {}; man_lam = []; man_F = []; man_df1 = []; man_df2 = []; man_p = [];

                    for ee = 1:ncov_glm
                        % reduced model: drop just this effect, keep the rest
                        keep_man = true(1, size(Xglm,2));
                        keep_man(ee) = false;
                        Xred_man = [intercept_glm Xglm(:,keep_man)];
                        Rred_man = Yglm - Xred_man*(Xred_man\Yglm);
                        E0_man   = Rred_man' * Rred_man;

                        lambda_man = det(E_man) / det(E0_man);   % = det(E)/det(E+H)

                        pp_man = nroi_glm;                        % dependent variables
                        vh_man = 1;                               % hypothesis df (one column)
                        ve_man = dfe_man;

                        denom_man = pp_man^2 + vh_man^2 - 5;
                        if denom_man > 0
                            t_man = sqrt((pp_man^2*vh_man^2 - 4) / denom_man);
                        else
                            t_man = 1;
                        end
                        df1_man = pp_man * vh_man;
                        df2_man = t_man*(ve_man - (pp_man - vh_man + 1)/2) - (pp_man*vh_man - 2)/2;
                        lam_t   = lambda_man^(1/t_man);
                        F_man   = ((1 - lam_t)/lam_t) * (df2_man/df1_man);
                        p_man   = 1 - fcdf(F_man, df1_man, df2_man);

                        man_eff{end+1,1} = eoi_glm{ee};
                        man_lam(end+1,1) = lambda_man;
                        man_F(end+1,1)   = F_man;
                        man_df1(end+1,1) = df1_man;
                        man_df2(end+1,1) = df2_man;
                        man_p(end+1,1)   = p_man;
                    end

                    roi_manova_stats{c} = table(man_eff, man_lam, man_F, man_df1, man_df2, man_p, ...
                        'VariableNames', {'effect','wilks_lambda','F','df1','df2','p'});

                    fprintf('\n');
                    printhdr(['MANOVA ACROSS ' num2str(nroi_glm) ' ROIS (Wilks'' Lambda, Rao''s F)']);
                    fprintf('\n');
                    if nnui_glm > 0
                        fprintf('each effect tested against a reduced model, adjusted for %s\n\n', ...
                            strjoin(nuis_glm, ', '));
                    else
                        fprintf('each effect tested against a reduced model (no nuisance covariates)\n\n');
                    end
                    disp(roi_manova_stats{c});

                    if is_onesample_glm
                        from_zero = ' from zero';
                    else
                        from_zero = '';
                    end

                    for ee = 1:height(roi_manova_stats{c})
                        if roi_manova_stats{c}.p(ee) < 0.05
                            fprintf('%s: roi profile DIFFERS%s, F(%.0f,%.1f) = %.3f, p = %.4f\n', ...
                                roi_manova_stats{c}.effect{ee}, from_zero, roi_manova_stats{c}.df1(ee), ...
                                roi_manova_stats{c}.df2(ee), roi_manova_stats{c}.F(ee), ...
                                roi_manova_stats{c}.p(ee));
                        else
                            fprintf('%s: no omnibus difference%s across rois, F(%.0f,%.1f) = %.3f, p = %.4f\n', ...
                                roi_manova_stats{c}.effect{ee}, from_zero, roi_manova_stats{c}.df1(ee), ...
                                roi_manova_stats{c}.df2(ee), roi_manova_stats{c}.F(ee), ...
                                roi_manova_stats{c}.p(ee));
                        end
                    end

                end % enough df

            end % enough rois


            %%
            % *GLM PER ROI*

            B = nan(nroi_glm, ncov_glm); SE = B; TT = B; PP = B; DF = B; ES = B;

            for rr = 1:nroi_glm
                y_glm = double(roi_means_table{c}.(roinames_glm{rr}));
                mdl_glm = fitlm(Xglm, y_glm, 'Intercept', ~is_onesample_glm, 'VarNames', ...
                    [eoi_glm nuis_glm {roinames_glm{rr}}]);
                for ee = 1:ncov_glm
                    k = ee + ~is_onesample_glm;   % +1 for the intercept
                    B(rr,ee)  = mdl_glm.Coefficients.Estimate(k);
                    SE(rr,ee) = mdl_glm.Coefficients.SE(k);
                    TT(rr,ee) = mdl_glm.Coefficients.tStat(k);
                    PP(rr,ee) = mdl_glm.Coefficients.pValue(k);
                    DF(rr,ee) = mdl_glm.DFE;
                    lv = unique(Xglm(~isnan(Xglm(:,ee)), ee));
                    if is_onesample_glm
                        ES(rr,ee) = B(rr,ee) / mdl_glm.RMSE;        % mean / SD
                    elseif numel(lv) == 2
                        ES(rr,ee) = B(rr,ee) * diff(lv) / mdl_glm.RMSE;
                    else
                        ES(rr,ee) = sign(TT(rr,ee)) * ...
                            sqrt(TT(rr,ee)^2 / (TT(rr,ee)^2 + mdl_glm.DFE));
                    end
                end
            end

            eff_col = {}; roi_col = {}; est_col = []; se_col = []; t_col = [];
            df_col = []; p_col = []; qbh_col = []; qst_col = []; qaf_col = []; es_col = []; esname_col = {};
            strel_col = []; pi0_col = [];   % Storey reliability verdict and pi0, per effect

            for ee = 1:ncov_glm
                p_ee   = PP(:,ee);
                % FDR through the lab's canonical implementation, so prep_3a and the
                % decoding scripts cannot drift apart. No 'method' is passed, so this
                % follows the function's default - DECREASESLOPE SINCE 2026-10-01,
                % previously the SAS spline. DECREASESLOPE reads pi0 off the slope of
                % the ordered p-values rather than fitting a spline, which is what fails
                % when the p-value set is small; measured, the spline realises FDR 0.178
                % against a nominal 0.05 at m = 8, DECREASESLOPE 0.065. The function
                % still estimates pi0, judges whether pi0 is identifiable at all, and
                % returns Benjamini-Hochberg when it is not, printing its own
                % diagnostics into the report.
                %
                % Consequence for the tables below: storey_reliable is now true far more
                % often (0.3% of random panels fire the warning under DECREASESLOPE
                % against 78.5% under the spline), so q_Storey is kept where this
                % script used to fall back to q_BH. THE BENCHMARK CHECK IS NOT RETIRED
                % BY THAT - a quieter flag is not a correct pi0, so read pi0 against
                % #{p>0.05}/0.95 in the printout. See stats_tools/README.md.
                %
                % This replaced an inline copy that took mafdr's spline pi0 and guarded
                % only aprioriprob > 0.99. That catches the conservative failure but not
                % pi0 -> 0: on these very 8 roi p-values the spline returned pi0 = 0.012,
                % every q fell below its own p, and the q >= p floor turned the column
                % back into the RAW p-values under the heading q_Storey.
                %
                % Note roi means from the same subjects are strongly correlated, which
                % violates Storey's independence assumption; BH holds under positive
                % regression dependency. When the verdict is unreliable, q_Storey below
                % simply equals q_BH.
                fprintf('\n  %s:', eoi_glm{ee});
                [qst_ee, pi0_ee, storey_info_ee] = LaBGAScore_Storey_FDR(p_ee);

                % Adaptive FDR (two-stage BH), computed independently of Storey.
                % WHY IT IS STILL HERE after the default changed: at these m the
                % spline pi0 collapsed to the floor more than once, leaving q_Storey
                % identical to p while still flagged reliable, and that is what this
                % column was added to catch. DECREASESLOPE makes it rarer, not
                % impossible: on the 8 NPSpos subregions of proj_discoverie model_2h
                % (the signature script, same function, same m) it estimated m0 = 2.00
                % where the #{p>0.05}/0.95 benchmark says 5.26 - so it was MORE
                % permissive than BH, 3 significant against BH's 1, and NO warning
                % fired. adaptiveFDR estimates pi0 differently, so it remains a second
                % adaptive column to weigh against q_BH.
                qaf_ee = LaBGAScore_Storey_FDR(p_ee, 'method', 'adaptivefdr', ...
                                               'verbose', false);
                qaf_ee = qaf_ee(:);

                qbh_ee             = storey_info_ee.q_BH(:);
                storey_reliable_ee = storey_info_ee.reliable;
                qst_ee             = qst_ee(:);

                lv = unique(Xglm(~isnan(Xglm(:,ee)), ee));
                if is_onesample_glm
                    est_ee = B(:,ee);                 % mean
                    esn = 'cohens_d';
                elseif numel(lv) == 2
                    est_ee = B(:,ee) * diff(lv);      % difference between the two levels
                    esn = 'cohens_d';
                else
                    est_ee = B(:,ee);                 % slope
                    esn = 'partial_r';
                end
                eff_col    = [eff_col;    repmat(eoi_glm(ee), nroi_glm, 1)];
                roi_col    = [roi_col;    roinames_glm'];
                est_col    = [est_col;    est_ee];
                se_col     = [se_col;     SE(:,ee)];
                t_col      = [t_col;      TT(:,ee)];
                df_col     = [df_col;     DF(:,ee)];
                p_col      = [p_col;      p_ee];
                qbh_col    = [qbh_col;    qbh_ee];
                qst_col    = [qst_col;    qst_ee];
                qaf_col    = [qaf_col;    qaf_ee];
                es_col     = [es_col;     ES(:,ee)];
                esname_col = [esname_col; repmat({esn}, nroi_glm, 1)];
                strel_col  = [strel_col;  repmat(storey_reliable_ee, nroi_glm, 1)];
                pi0_col    = [pi0_col;    repmat(pi0_ee, nroi_glm, 1)];
            end

            roi_glm_stats{c} = table(eff_col, roi_col, est_col, se_col, t_col, ...
                df_col, p_col, qbh_col, qst_col, qaf_col, logical(strel_col), pi0_col, ...
                es_col, esname_col, 'VariableNames', ...
                {'effect','roi','estimate','se','t','df','p','q_BH','q_Storey', ...
                 'q_adaptiveFDR','storey_reliable','pi0','effect_size','effect_size_type'});

            fprintf('\n');
            printhdr(['GLM PER ROI, FDR ACROSS ' num2str(nroi_glm) ' ROIS']);
            fprintf('\n');
            disp(roi_glm_stats{c});

            for ee = 1:ncov_glm
                lv  = unique(Xglm(~isnan(Xglm(:,ee)), ee));
                sel = strcmp(roi_glm_stats{c}.effect, eoi_glm{ee});
                qb  = roi_glm_stats{c}.q_BH(sel);
                qs  = roi_glm_stats{c}.q_Storey(sel);
                if numel(lv) == 2
                    fprintf(['\n%s: ''estimate'' is the difference between %s = %g and %s = %g ' ...
                             '(positive = higher at %g).\n'], ...
                        eoi_glm{ee}, eoi_glm{ee}, lv(2), eoi_glm{ee}, lv(1), lv(2));
                end
                if any(qb < 0.05)
                    fprintf('%s: %d/%d roi(s) at q_BH < .05: %s\n', eoi_glm{ee}, ...
                        sum(qb < 0.05), nroi_glm, strjoin(roinames_glm(qb < 0.05), ', '));
                else
                    fprintf('%s: no roi at q_BH < .05 (smallest q_BH = %.4f)\n', ...
                        eoi_glm{ee}, min(qb));
                end
                rel_ee = roi_glm_stats{c}.storey_reliable(find(sel,1));
                if any(qs < 0.05)
                    fprintf('%s: %d/%d roi(s) at q_Storey < .05: %s\n', eoi_glm{ee}, ...
                        sum(qs < 0.05), nroi_glm, strjoin(roinames_glm(qs < 0.05), ', '));
                else
                    fprintf('%s: no roi at q_Storey < .05 (smallest q_Storey = %.4f)\n', ...
                        eoi_glm{ee}, min(qs));
                end
                if ~rel_ee
                    fprintf(['%s: the q_Storey column above is reported for completeness only - ' ...
                             'its pi0 is not trustworthy for this set, so read q_BH.\n'], eoi_glm{ee});
                end

                % adaptive FDR, reported alongside: a second adaptive estimate
                % that does not share Storey's spline pi0, which has collapsed to
                % the floor at these m more than once.
                qa = roi_glm_stats{c}.q_adaptiveFDR(sel);
                if any(qa < 0.05)
                    fprintf('%s: %d/%d roi(s) at q_adaptiveFDR < .05: %s\n', eoi_glm{ee}, ...
                        sum(qa < 0.05), numel(qa), ...
                        strjoin(roi_glm_stats{c}.roi(sel & [roi_glm_stats{c}.q_adaptiveFDR] < 0.05)', ', '));
                else
                    fprintf('%s: no roi at q_adaptiveFDR < .05 (smallest = %.4f)\n', ...
                        eoi_glm{ee}, min(qa));
                end
            end

        end % if roi glm requested

    end % if loop roi analysis
    
    
    %%
    % *CALCULATE SIMILARITY WITH NEUROTRANSMITTER MAPS*
    
    if doneurotransmitter_maps
            
        switch mygroupnamefield
        
            case 'contrasts'
                
                fprintf('\n\n');
                printhdr(['CONTRAST #', num2str(c), ': ', upper(DAT.contrastnames{c})]);
                fprintf('\n\n');
                
                switch neurotransmitter_maps_metric
                    
                    case 'correlation'
                        
                        if exist('glmmask','var')               
                            neurotransmitter_stats{c} = hansen_neurotransmitter_maps(cat_obj,'doAverage','mask',glmmask);
                        else
                            neurotransmitter_stats{c} = hansen_neurotransmitter_maps(cat_obj,'doAverage');
                        end
                            
                        title(DAT.contrastnames{c},'Interpreter','none');
                        plugin_set_figure_size;
                        drawnow,snapnow;

                        if do_nt_groupcompare
                            
                            if exist('glmmask','var')
                                [neurotransmitter_group_stats{c},~,~,~,neurotransmitter_group_tables{c},neurotransmitter_multcomp_group{c}] = hansen_neurotransmitter_maps(cat_obj,'doAverage','compareGroups',DAT.BETWEENPERSON.group, 'mask',glmmask);
                            else
                                [neurotransmitter_group_stats{c},~,~,~,neurotransmitter_group_tables{c},neurotransmitter_multcomp_group{c}] = hansen_neurotransmitter_maps(cat_obj,'doAverage','compareGroups',DAT.BETWEENPERSON.group);
                            end
                            
                            title(DAT.contrastnames{c},'Interpreter','none');
                            plugin_set_figure_size;
                            drawnow,snapnow;

                        end
                        
                    case 'cosine_similarity'
                        
                        if exist('glmmask','var') 
                            neurotransmitter_stats{c} = hansen_neurotransmitter_maps(cat_obj,'cosine_similarity','doAverage','mask',glmmask);
                        else
                            neurotransmitter_stats{c} = hansen_neurotransmitter_maps(cat_obj,'cosine_similarity','doAverage');
                        end
                        
                        title(DAT.contrastnames{c},'Interpreter','none');
                        plugin_set_figure_size;
                        drawnow,snapnow;

                        if do_nt_groupcompare
                            
                            if exist('glmmask','var')
                                [neurotransmitter_group_stats{c},~,~,~,neurotransmitter_group_tables{c},neurotransmitter_multcomp_group{c}] = hansen_neurotransmitter_maps(cat_obj,'cosine_similarity','doAverage','compareGroups',DAT.BETWEENPERSON.group, 'mask', glmmask);
                            else
                                [neurotransmitter_group_stats{c},~,~,~,neurotransmitter_group_tables{c},neurotransmitter_multcomp_group{c}] = hansen_neurotransmitter_maps(cat_obj,'cosine_similarity','doAverage','compareGroups',DAT.BETWEENPERSON.group);
                            end
                            
                            title(DAT.contrastnames{c} ,'Interpreter','none');
                            plugin_set_figure_size;
                            drawnow,snapnow;

                        end
                        
                end  % switch similarity metric
        
            case 'conditions'
                
                fprintf('\n\n');
                printhdr(['CONDITION #', num2str(c), ': ', upper(DAT.conditions{c})]);
                fprintf('\n\n');
                
                switch neurotransmitter_maps_metric
                    
                    case 'correlation'
                        
                        if exist('glmmask','var')               
                            neurotransmitter_stats{c} = hansen_neurotransmitter_maps(cat_obj,'doAverage','mask',glmmask);
                        else
                            neurotransmitter_stats{c} = hansen_neurotransmitter_maps(cat_obj,'doAverage');
                        end

                        title(DAT.conditions{c},'Interpreter','none');
                        plugin_set_figure_size;
                        drawnow,snapnow;

                        if do_nt_groupcompare

                            if exist('glmmask','var')
                                [neurotransmitter_group_stats{c},~,~,~,neurotransmitter_group_tables{c},neurotransmitter_multcomp_group{c}] = hansen_neurotransmitter_maps(cat_obj,'doAverage','compareGroups',DAT.BETWEENPERSON.group, 'mask',glmmask);
                            else
                                [neurotransmitter_group_stats{c},~,~,~,neurotransmitter_group_tables{c},neurotransmitter_multcomp_group{c}] = hansen_neurotransmitter_maps(cat_obj,'doAverage','compareGroups',DAT.BETWEENPERSON.group);
                            end
                            
                            title(DAT.conditions{c} ,'Interpreter','none');
                            plugin_set_figure_size;
                            drawnow,snapnow;

                        end
                        
                    case 'cosine_similarity'
                        
                        if exist('glmmask','var') 
                            neurotransmitter_stats{c} = hansen_neurotransmitter_maps(cat_obj,'cosine_similarity','doAverage','mask',glmmask);
                        else
                            neurotransmitter_stats{c} = hansen_neurotransmitter_maps(cat_obj,'cosine_similarity','doAverage');
                        end
                        
                        title(DAT.conditions{c},'Interpreter','none');
                        plugin_set_figure_size;
                        drawnow,snapnow;

                        if do_nt_groupcompare

                            if exist('glmmask','var')
                                [neurotransmitter_group_stats{c},~,~,~,neurotransmitter_group_tables{c},neurotransmitter_multcomp_group{c}] = hansen_neurotransmitter_maps(cat_obj,'cosine_similarity','doAverage','compareGroups',DAT.BETWEENPERSON.group, 'mask', glmmask);
                            else
                                [neurotransmitter_group_stats{c},~,~,~,neurotransmitter_group_tables{c},neurotransmitter_multcomp_group{c}] = hansen_neurotransmitter_maps(cat_obj,'cosine_similarity','doAverage','compareGroups',DAT.BETWEENPERSON.group);
                            end
                            
                            title(DAT.conditions{c} ,'Interpreter','none');
                            plugin_set_figure_size;
                            drawnow,snapnow;

                        end
                        
                end % switch similarity metric
    
        end % switch conditions or contrasts
               
    end % if loop neurotransmitter maps
    
   
    %%
    % *RUN GLM MODEL*
    
    % VOXEL-WISE
    % ----------
    
    switch mygroupnamefield
        
        case 'contrasts'
            fprintf('\n\n');
            printhdr(['CONTRAST #', num2str(c), ': ', upper(DAT.contrastnames{c})]);
            fprintf('\n\n');
            
        case 'conditions'
            fprintf('\n\n');
            printhdr(['CONDITION #', num2str(c), ': ', upper(DAT.conditions{c})]);
            fprintf('\n\n');
    
    end
    
    if ~dorobfit_parcelwise
        
        if dorobust
            robuststring = 'robust';
            regresstime = tic;
        else
            robuststring = 'norobust';
        end
        
        fprintf('\n\n');
        printhdr(['RUNNING VOXEL-WISE ', upper(robuststring) ' REGRESSION']);
        fprintf('\n\n');

        if ~strcmpi(design_matrix_type,'onesample')
            % regression_stats.t has t maps for all regressors, intercept is last
            switch mygroupnamefield
                case 'contrasts'
                    regression_stats = regress(cat_obj, 1, 'unc', robuststring, 'analysis_name', DAT.contrastnames{c}, 'variable_names', groupnames, 'nodisplay','residual'); % trick to get unthresholded maps
                case 'conditions'
                    regression_stats = regress(cat_obj, 1, 'unc', robuststring, 'analysis_name', DAT.conditions{c}, 'variable_names', groupnames, 'nodisplay','residual');
            end
        else
            % regression_stats.t has t maps for intercept only
            switch mygroupnamefield
                case 'contrasts'
                    regression_stats = regress(cat_obj, 1, 'unc', robuststring, 'analysis_name', DAT.contrastnames{c}, 'variable_names', groupnames, 'nointercept', 'nodisplay','residual');
                case 'conditions'
                    regression_stats = regress(cat_obj, 1, 'unc', robuststring, 'analysis_name', DAT.conditions{c}, 'variable_names', groupnames, 'nointercept', 'nodisplay','residual');
            end
        end

        
        % RUN DIAGNOSTICS ON FITTED MODEL AND SUMMARIZE
        
        % idx_nuisance is only created inside "if exist('nuisance_covs','var')"
        % further up, so a design with no nuisance covariates - the common case
        % for a plain group comparison - reaches here with it undefined and the
        % whole script dies AFTER the regression has been computed but BEFORE
        % anything is saved. Default it to "no nuisance columns" instead.
        if ~exist('idx_nuisance','var')
            idx_nuisance = false(size(groupnames));
        end
        
        regression_stats.nuisance_columns = find(idx_nuisance);
        
        regression_stats = validate_object(regression_stats);
        regression_stats = run_diagnostics(regression_stats);
        summary(regression_stats);
        
        
        if doBayes
            
            % CALCULATE BAYES FACTORS FROM T-MAPS AND SAVE TO SEPARATE
            % RESULTS STRUCT
            
            fprintf('\n\n');
            printhdr('Calculating voxel-wise Bayes Factor maps');
            fprintf('\n\n');
            
            N = single(sum(~(isnan(cat_obj.dat') | cat_obj.dat' == 0) , 1)); % observations per voxel, as fmri_data.ttest
            
            % v9.6: JZS Bayes factor per regressor from its information in the
            % design (LaBGAScore_bf_regression), not estimateBayesFactor(t,'t'),
            % which treats every t as a one-sample test on all N observations
            % and so overstates the evidence for H0 of a between-subject
            % regressor (e.g. a group effect).
            bf2ln = LaBGAScore_bf_regression(double(regression_stats.t.dat), regression_stats.X, 'N', double(N'));
            
            for reg = 1:size(regression_stats.t.dat,2)
                
                BF_reg = get_wh_image(regression_stats.t, reg);
                BF_reg.N = N';
                BF_reg.dat = single(bf2ln(:, reg));   % 2*ln(BF10), as estimateBayesFactor
                BF_reg.type = 'BF';
                BF_reg.p = [];
                bayesian_regression_stats.BF(reg) = BF_reg;
            
            end
            
        end
        
        LaBGAScore_smart_parallel_pool_setup;      
        
        % TFCE can be restricted to a subset of contrasts: it is the dominant cost
        % of this script, and most designs have one contrast of interest.
        if ~exist('cons2tfce','var')
            cons2tfce = [];
        end
        
        % tfce_done_c is false when TFCE was requested for this contrast but cannot
        % run on its design (see the 'custom' case below); plotting and saving
        % then skip it instead of dying on an undefined tfce_dat.
        tfce_done_c = doTFCE && (isempty(cons2tfce) || ismember(c,cons2tfce));
        
        if tfce_done_c
            
            % CALCULATE TFCE STATS FROM DATA OBJECT
            
            % Resolve ONE seed for this run and pass it to every call below, so the
            % permutation null is reproducible. group_tfce_from_subject_maps permutes
            % inside a parfor, whose workers a client-side rng() never reaches, so
            % without this the TFCE maps differ from run to run - which matters most
            % where it is least visible, near threshold and at the p floor.
            % Set tfce_seed in a2_set_default_options to fix it across runs; left
            % unset, a seed is drawn here and reported, so the run stays random but
            % can be reproduced exactly afterwards.
            if ~exist('tfce_seed','var') || isempty(tfce_seed)
                tfce_seed = randi(2^31-1);
            end
            fprintf('\nTFCE permutation seed for this run: %d\n', tfce_seed);
            
            % MASK THE TFCE INPUT
            % -------------------------------------------------------------
            % TFCE is the one statistic prep_3a produces that is already
            % CORRECTED: group_tfce_from_subject_maps builds its own
            % max-statistic permutation null and returns FWE p-values. Every
            % other map here is uncorrected, with masking and correction left
            % to c2a - so TFCE is the exception, and its correction has to see
            % the mask, or it is computed over the whole image extent while the
            % FDR beside it is computed within grey matter.
            %
            % That is not a small difference. The null is a MAXIMUM over
            % voxels, so including non-grey-matter and edge voxels inflates it,
            % and every in-mask voxel is then judged against competitors that
            % are not part of the analysis.
            %
            % Only a COPY is masked. cat_obj itself stays whole-brain, so the
            % regression, its t-map and its p-values remain uncorrected and
            % unmasked exactly as before, and c2a keeps full freedom to mask
            % them at reporting time.
            %
            % Set mask_tfce_input = false to reproduce the previous behaviour.
            if ~exist('mask_tfce_input','var') || isempty(mask_tfce_input)
                mask_tfce_input = true;
            end
            cat_obj_tfce = cat_obj;
            if mask_tfce_input && exist('glmmask','var') && ~isempty(glmmask)
                glmmask_tfce = plugin_resample_mask_to_data(glmmask, cat_obj, maskname_short, 'noverbose');   % v9.10
                n_before_tfce = size(cat_obj_tfce.dat,1);
                cat_obj_tfce = apply_mask(cat_obj_tfce, glmmask_tfce);
                fprintf(['\nTFCE input masked with %s: %d of %d voxels (%.1f%%).\n' ...
                         'The permutation null is therefore a maximum over the MASKED volume,\n' ...
                         'matching the FDR that c2a computes after masking. cat_obj itself is\n' ...
                         'untouched, so the regression stays whole-brain and uncorrected.\n\n'], ...
                         maskname_short, size(cat_obj_tfce.dat,1), n_before_tfce, ...
                         100*size(cat_obj_tfce.dat,1)/n_before_tfce);
            elseif mask_tfce_input
                fprintf('\nmask_tfce_input is true but no glmmask exists; TFCE runs on the full extent\n\n');
            end

            fprintf('\n\n');
            printhdr('Calculating voxel-wise TFCE maps');
            fprintf('\n\n');
            
            % tfce_runs holds one element per TFCE map: one, except for a 'custom'
            % design without grouping factor and several effects of interest (v9.7)
            tfce_runs = struct('regressor', {}, 'tfce_dat', {}, 'tfce_stat_img', {}, 'tfce_info', {});
            
            switch design_matrix_type
                
                case 'onesample'
                    
                    switch tfce_sidedness
                        
                        case 'two'
                            
                            [tfce_dat,tfce_stat_img,tfce_info] = group_tfce_from_subject_maps(cat_obj_tfce,'onesample',[],[],perm_n_tfce,'seed',tfce_seed,'sidedness',tfce_sidedness);
                        
                        case 'one'
                            
                            [tfce_dat,tfce_stat_img,tfce_info] = group_tfce_from_subject_maps(cat_obj_tfce,'onesample',[],[],perm_n_tfce,'seed',tfce_seed,'sidedness',tfce_sidedness,'tail',tfce_tail);
                            
                    end
                    
                case 'group'
                    
                    switch tfce_sidedness
                        
                        case 'two'
                            
                            [tfce_dat,tfce_stat_img,tfce_info] = group_tfce_from_subject_maps(cat_obj_tfce,'twosample',DAT.BETWEENPERSON.group,[],perm_n_tfce,'seed',tfce_seed,'sidedness',tfce_sidedness);
                        
                        case 'one'
                            
                            [tfce_dat,tfce_stat_img,tfce_info] = group_tfce_from_subject_maps(cat_obj_tfce,'twosample',DAT.BETWEENPERSON.group,[],perm_n_tfce,'seed',tfce_seed,'sidedness',tfce_sidedness,'tail',tfce_tail);
                            
                    end
                    
                case 'custom'
                    
                    if ~isempty(DAT.BETWEENPERSON.group)
                              
                           
                       if exist('nuisance_covs','var') && ~isempty(nuisance_covs)
                           
                           % With covariates, group_tfce_from_subject_maps runs
                           % 'twosample' as 'regression' (LaBGAScore, 2026-12-16):
                           % the OLS t of the group adjusted for the covariates,
                           % Freedman-Lane. Before, the observed TFCE map was the
                           % UNADJUSTED two-sample t. Results of models with a
                           % group and nuisance_covs made before that date need a
                           % rerun. The sign convention (lower group code minus
                           % higher) is unchanged; two-sided TFCE is unsigned.
                               
                           switch tfce_sidedness

                                case 'two'

                                    [tfce_dat,tfce_stat_img,tfce_info] = group_tfce_from_subject_maps(cat_obj_tfce,'twosample',DAT.BETWEENPERSON.group,regression_stats.X(:,regression_stats.wh_nuisance),perm_n_tfce,'seed',tfce_seed,'sidedness',tfce_sidedness);

                                case 'one'

                                    [tfce_dat,tfce_stat_img,tfce_info] = group_tfce_from_subject_maps(cat_obj_tfce,'twosample',DAT.BETWEENPERSON.group,regression_stats.X(:,regression_stats.wh_nuisance),perm_n_tfce,'seed',tfce_seed,'sidedness',tfce_sidedness,'tail',tfce_tail);
                                    
                           end
                           
                       else
                           
                           switch tfce_sidedness
                        
                                case 'two'

                                    [tfce_dat,tfce_stat_img,tfce_info] = group_tfce_from_subject_maps(cat_obj_tfce,'twosample',DAT.BETWEENPERSON.group,[],perm_n_tfce,'seed',tfce_seed,'sidedness',tfce_sidedness);

                                case 'one'

                                    [tfce_dat,tfce_stat_img,tfce_info] = group_tfce_from_subject_maps(cat_obj_tfce,'twosample',DAT.BETWEENPERSON.group,[],perm_n_tfce,'seed',tfce_seed,'sidedness',tfce_sidedness,'tail',tfce_tail);
                            
                            end

                       end
                       
                    else
                        
                        % NO GROUPING FACTOR: DAT.BETWEENPERSON.group is empty. TFCE
                        % tests the slope of each non-nuisance column in turn (design
                        % 'regression'), with every OTHER column - the nuisance
                        % covariates and the other effects of interest - as
                        % Freedman-Lane covariates. That is the OLS t of each column
                        % in the full design. Since v9.7 the column may be binary, so
                        % one group against a reference in a three-group design
                        % (dummy-coded, reference = intercept) gets its own TFCE map;
                        % before, only ONE continuous effect of interest was supported
                        % and any other design was skipped. Columns come from
                        % cat_obj.X, whose rows are exactly the images in
                        % cat_obj_tfce (subjects with a missing value were dropped
                        % above, via imgs_nan), so the design cannot misalign.
                        wh_int_tfce = find(~idx_nuisance);
                        
                        if isempty(wh_int_tfce)
                            
                            fprintf('\nTFCE SKIPPED for this contrast: every column of the design is a nuisance covariate.\n\n');
                            tfce_done_c = false;
                            
                        else
                            
                            if numel(wh_int_tfce) > 1
                                fprintf('\nTFCE for each of %d effects of interest in turn: %s\n', numel(wh_int_tfce), strjoin(groupnames(wh_int_tfce), ', '));
                            end
                            
                            for r_tfce = 1:numel(wh_int_tfce)
                                
                                x_tfce = double(cat_obj.X(:, wh_int_tfce(r_tfce)));
                                idx_cov_tfce = idx_nuisance;
                                idx_cov_tfce(wh_int_tfce) = true;
                                idx_cov_tfce(wh_int_tfce(r_tfce)) = false;
                                covs_tfce = double(cat_obj.X(:, idx_cov_tfce));
                                fprintf('\nTFCE design ''regression'': slope of %s (n = %d, %s), %d covariate(s)%s\n', ...
                                    groupnames{wh_int_tfce(r_tfce)}, numel(x_tfce), ...
                                    repmat('binary', 1, numel(unique(x_tfce)) == 2), size(covs_tfce,2), ...
                                    repmat([': ' strjoin(groupnames(idx_cov_tfce), ', ')], 1, size(covs_tfce,2) > 0));
                                
                                tfce_args = {'seed', tfce_seed, 'sidedness', tfce_sidedness};
                                if strcmp(tfce_sidedness, 'one'), tfce_args = [tfce_args {'tail', tfce_tail}]; end %#ok<AGROW>
                                [tfce_dat, tfce_stat_img, tfce_info] = group_tfce_from_subject_maps(cat_obj_tfce, 'regression', x_tfce, covs_tfce, perm_n_tfce, tfce_args{:});
                                tfce_runs(r_tfce) = struct('regressor', groupnames{wh_int_tfce(r_tfce)}, ...
                                    'tfce_dat', tfce_dat, 'tfce_stat_img', tfce_stat_img, 'tfce_info', tfce_info);
                                
                            end
                            
                        end
                        
                        clear wh_int_tfce x_tfce covs_tfce idx_cov_tfce r_tfce tfce_args
                        
                    end
                    
            end % switch design_matrix_type
            
            if tfce_done_c
                
                % one TFCE map from the other branches: regressor '' means the
                % effect(s) of interest of the design, as before v9.7
                if isempty(tfce_runs)
                    tfce_runs = struct('regressor', '', 'tfce_dat', tfce_dat, 'tfce_stat_img', tfce_stat_img, 'tfce_info', tfce_info);
                end
                
                % a struct ARRAY when there are several effects of interest; c2a
                % and c2i read element r and its .regressor
                tfce_regression_stats = tfce_runs;
                
                for r_tfce = 1:numel(tfce_runs)
                    if ~isempty(tfce_runs(r_tfce).regressor)
                        fprintf('\nTFCE, %s:', tfce_runs(r_tfce).regressor);
                    end
                    fprintf('\nMaximum real TFCE = %g\n',tfce_runs(r_tfce).tfce_info.TFCE_real_max);
                    fprintf('\nMaximum null TFCE = %g\n',max(tfce_runs(r_tfce).tfce_info.TFCE_null_max));
                    fprintf('\nGlobal TFCE p-value = %g\n',tfce_runs(r_tfce).tfce_info.p_TFCE_global);
                end
                clear r_tfce tfce_runs
            
            end
                    
            
        end % if doTFCE

        
        % PLOT MONTAGE (MASKED IF SPECIFIED IN MASKNAME_GLM)

        fprintf('\n\n');
        printhdr('Plotting voxel-wise GLM results');
        fprintf('\n\n');
        
        t = regression_stats.t;
        
        t = apply_mask(t,brainmask); % re-apply brainmask just to be sure
        
        if exist('maskname_short','var')
            t = apply_mask(t,glmmask);
        end
        
        t = threshold(t,.05,'unc');
        
        fprintf ('\nMONTAGE VOXELWISE GLM RESULTS AT UNCORRECTED p < 0.05, EFFECT: %s, REGRESSOR(S): %s, MASK: %s, SCALING: %s\n\n', regression_stats.analysis_name, groupnames_string, mask_string, scaling_string);
                
        num_effects = size(t.dat, 2); % number of regressors
        o2 = canlab_results_fmridisplay([], 'multirow', num_effects);

        for j = 1:num_effects

            tj = get_wh_image(t, j);
            tj = threshold(tj, .05, 'unc'); 
            
            datsig = tj.dat(logical(tj.sig));
            datsigneg = datsig(datsig<0);
            datsigpos = datsig(datsig>0);

                if isempty(datsigneg) && ~isempty(datsigpos)

                    o2 = addblobs(o2, region(tj), 'wh_montages', (2*j)-1:2*j, 'mincolor',[.9 .4 0], 'maxcolor', [1 1 0]);%, 'cmaprange', [min(datsigpos) max(datsigpos)]);

                elseif isempty(datsigpos) && ~isempty(datsigneg)

                    o2 = addblobs(o2, region(tj), 'wh_montages', (2*j)-1:2*j, 'mincolor',[.1 .8 .8], 'maxcolor', [.1 .1 .8]);%, 'cmaprange', [min(datsigneg) max(datsigneg)]);

                else

                    o2 = addblobs(o2, region(tj), 'wh_montages', (2*j)-1:2*j, 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});%, 'cmaprange', [min(datsigneg) max(datsigneg) min(datsigpos) max(datsigpos)]);

                end
                
                if num_effects < 4
                    o2 = legend(o2);
                end
            
            o2 = title_montage(o2, 2*j, [regression_stats.analysis_name ' ' regression_stats.variable_names{j} ' ' mask_string ' ' scaling_string]);

        end

        figtitle = sprintf('%s_05_unc_montage_%s_%s_%s', regression_stats.analysis_name, groupnames_string, mask_string, scaling_string);
        set(gcf, 'Tag', figtitle); plugin_set_figure_size;
        drawnow, snapnow;
            if save_figures_glm
                plugin_save_figure;
            end
        clear o2, clear figtitle, clear j, clear tj
        
        if doBayes
            
            fprintf('\n\n');
            printhdr('Plotting voxel-wise Bayesian GLM results');
            fprintf('\n\n');
            
            BF = bayesian_regression_stats.BF;
            
            fprintf ('\nMONTAGE VOXELWISE BAYESIAN GLM RESULTS AT |BF| > 3, EFFECT: %s, REGRESSOR(S): %s, MASK: %s, SCALING: %s\n\n', regression_stats.analysis_name, groupnames_string, mask_string, scaling_string);
            
            o2 = canlab_results_fmridisplay([], 'multirow', num_effects);
            
            for img = 1:size(BF,2)
                
                BF(img) = apply_mask(BF(img),brainmask);
                
                    if exist('maskname_short','var')
                        BF(img) = apply_mask(BF(img),glmmask);
                    end
                
                BF(img) = threshold(BF(img),[-2.1972 2.1972],'raw-outside');
                    
                datsig = BF(img).dat(logical(BF(img).sig));
                datsigneg = datsig(datsig<0);
                datsigpos = datsig(datsig>0);
                
                    if isempty(datsigneg) && ~isempty(datsigpos)

                        o2 = addblobs(o2, region(BF(img)), 'wh_montages', (2*img)-1:2*img, 'mincolor',[0 0.25 0], 'maxcolor', [0 1 0]);%, 'cmaprange', [min(datsigpos) max(datsigpos)]);

                    elseif isempty(datsigpos) && ~isempty(datsigneg)

                        o2 = addblobs(o2, region(BF(img)), 'wh_montages', (2*img)-1:2*img, 'mincolor',[.25 0 0], 'maxcolor', [1 0 0]);%, 'cmaprange', [min(datsigneg) max(datsigneg)]);

                    else

                        o2 = addblobs(o2, region(BF(img)), 'wh_montages', (2*img)-1:2*img, 'splitcolor',{[.25 0 0] [1 0 0] [0 0.25 0] [0 1 0]});%, 'cmaprange', [min(datsigneg) max(datsigneg) min(datsigpos) max(datsigpos)]); % red in favor of H0, green in favor of H1 for BF maps

                    end

                    if size(BF,2) < 4
                        o2 = legend(o2);
                    end
                
                o2 = title_montage(o2, 2*img, [regression_stats.analysis_name ' ' regression_stats.variable_names{img} ' ' mask_string ' ' scaling_string]);
            
            end

            figtitle = sprintf('%s_BF_3_montage_%s_%s_%s', regression_stats.analysis_name, groupnames_string, mask_string, scaling_string);
            set(gcf, 'Tag', figtitle); plugin_set_figure_size;
            drawnow, snapnow;
                if save_figures_glm
                    plugin_save_figure;
                end
            clear o2, clear figtitle, clear img, clear BF
            
        end
        
        if tfce_done_c
          
          for r_tfce = 1:numel(tfce_regression_stats)   % v9.7: one map per effect of interest
            
            tfce_stat_img = tfce_regression_stats(r_tfce).tfce_stat_img;
            tfce_dat = tfce_regression_stats(r_tfce).tfce_dat;
            tfce_reg_label = tfce_regression_stats(r_tfce).regressor;
            if isempty(tfce_reg_label)
                tfce_reg_label = strjoin(cellstr(regression_stats.variable_names(regression_stats.wh_interest)), ', ');
            end
            
            fprintf('\n\n');
            printhdr('Plotting voxel-wise TFCE GLM results');
            fprintf('\n\n');
            
            tfce_stat_img_thr_unc_05 = threshold(tfce_stat_img,0.05,'unc');
            tfce_dat_thr_unc_05 = thresholded_fmri_data_from_statistic_image(tfce_stat_img_thr_unc_05,tfce_dat.dat,combined_atlas,0.05,'tfce','unc',0);
            
            tfce_regression_stats(r_tfce).tfce_stat_img_thr_unc_05 = tfce_stat_img_thr_unc_05;
            tfce_regression_stats(r_tfce).tfce_dat_thr_unc_05 = tfce_dat_thr_unc_05;

            % v9.11: thresholded_fmri_data_from_statistic_image returns [] when no
            % voxel survives (an empty object after the k threshold), and
            % apply_mask/montage then error - which killed the run before the
            % results were saved (proj_eBPT_Yoni, 2026-12-18). Skip the montage.
            if isempty(tfce_dat_thr_unc_05)
                fprintf('\nNO VOXELS SURVIVE TFCE p < 0.05 UNCORRECTED, EFFECT: %s, REGRESSOR: %s - no montage\n\n', regression_stats.analysis_name, tfce_reg_label);
                continue
            end

                if exist('maskname_short','var')
                    tfce_dat_thr_unc_05 = apply_mask(tfce_dat_thr_unc_05, glmmask);
                    if isempty(tfce_dat_thr_unc_05)   % image_vector/isempty: no data or all zero
                        fprintf('\nNO VOXELS SURVIVE TFCE p < 0.05 UNCORRECTED WITHIN %s, EFFECT: %s, REGRESSOR: %s - no montage\n\n', maskname_short, regression_stats.analysis_name, tfce_reg_label);
                        continue
                    end
                end

                switch design_matrix_type
                    
                    case 'onesample'
            
                        fprintf ('\nMONTAGE VOXELWISE TFCE GLM RESULTS AT UNCORRECTED p < 0.05, EFFECT: %s, REGRESSOR: %s, MASK: %s, SCALING: %s\n\n', regression_stats.analysis_name, groupnames_string, mask_string, scaling_string);
                        figtitle = sprintf('%s_TFCE_05_unc_montage_%s_%s_%s', regression_stats.analysis_name, groupnames_string, mask_string, scaling_string);
                        
                    case 'group'
                        
                        fprintf ('\nMONTAGE VOXELWISE TFCE GLM RESULTS AT UNCORRECTED p < 0.05, EFFECT: %s, REGRESSOR: %s, MASK: %s, SCALING: %s\n\n', regression_stats.analysis_name, strjoin(cellstr(regression_stats.variable_names(regression_stats.wh_interest)), ', '), mask_string, scaling_string);
                        figtitle = sprintf('%s_TFCE_05_unc_montage_%s_%s_%s', regression_stats.analysis_name, strjoin(cellstr(regression_stats.variable_names(regression_stats.wh_interest)), '_'), mask_string, scaling_string);
                        
                    case 'custom'
                        
                        if exist('nuisance_covs','var') && ~isempty(nuisance_covs)
                            
                            fprintf ('\nMONTAGE VOXELWISE TFCE GLM RESULTS AT UNCORRECTED p < 0.05, EFFECT: %s, REGRESSOR: %s, NUISANCE COVARIATE(S): %s, MASK: %s, SCALING: %s\n\n', regression_stats.analysis_name, tfce_reg_label, strjoin(cellstr(regression_stats.variable_names(regression_stats.wh_nuisance)), ', '), mask_string, scaling_string);
                            figtitle = sprintf('%s_TFCE_05_unc_montage_%s_nuisance_%s_%s_%s', regression_stats.analysis_name, strrep(tfce_reg_label, ', ', '_'), strjoin(cellstr(regression_stats.variable_names(regression_stats.wh_nuisance)), '_'), mask_string, scaling_string);
                            
                        else
                        
                            fprintf ('\nMONTAGE VOXELWISE TFCE GLM RESULTS AT UNCORRECTED p < 0.05, EFFECT: %s, REGRESSOR: %s, MASK: %s, SCALING: %s\n\n', regression_stats.analysis_name, tfce_reg_label, mask_string, scaling_string);
                            figtitle = sprintf('%s_TFCE_05_unc_montage_%s_%s_%s', regression_stats.analysis_name, strrep(tfce_reg_label, ', ', '_'), mask_string, scaling_string);
                            
                        end
                        
                end
            
            % montage() on a DATA object routes through canlab_results_fmridisplay WITHOUT
            % create_figure, so it draws into whatever figure is current - which is the
            % previous block's montage. Verified: after canlab_results_fmridisplay the
            % figure count stays 1 and the axes accumulate, so the TFCE blobs landed on top
            % of the Bayes montage and both were captured in one snapnow. Open a fresh
            % figure first. (region montages are fine - they go through create_figure.)
            figure;

            % signed TFCE (v9.8): LaBGAScore_brain_figure's TFCE colours, negative cyan -> dark blue, positive dark red -> yellow
            o2 = montage(tfce_dat_thr_unc_05,'splitcolor', {[0 1 1] [0 0 .55] [.55 0 0] [1 1 0]});
            o2 = title_montage(o2, 5, ['tfce ' regression_stats.analysis_name ' ' tfce_reg_label ' ' mask_string ' ' scaling_string]);
            set(gcf, 'Tag', figtitle); plugin_set_figure_size;
            drawnow, snapnow;
                if save_figures_glm
                    plugin_save_figure;
                end
            clear o2, clear figtitle
            
          end % for r_tfce
          clear r_tfce tfce_reg_label
            
        end

        % KEEP RESULTS OBJECTS IN CELL ARRAY FOR SAVING

        regression_stats_results{c} = regression_stats;
        
        if doBayes
            bayesian_regression_stats_results{c} = bayesian_regression_stats;
        end
        
        if tfce_done_c
            tfce_regression_stats_results{c} = tfce_regression_stats;
        end

        
    % PARCEL-WISE
    % -----------
        
    else
        
        fprintf('\n\n');
        printhdr('RUNNING PARCEL-WISE ROBUST REGRESSION');
        fprintf('\n\n');
        
        if exist('combined_atlas','var')
        
            if csf_wm_covs && remove_outliers
                parcelwise_stats = robfit_parcelwise(cat_obj,'names', groupnames,'csf_wm_covs',true,'remove_outliers',true,'doplot',false,'mask',combined_atlas);
            elseif csf_wm_covs && ~remove_outliers
                parcelwise_stats = robfit_parcelwise(cat_obj,'names', groupnames,'csf_wm_covs',true,'remove_outliers',false,'doplot',false,'mask',combined_atlas);
            elseif ~csf_wm_covs && remove_outliers
                parcelwise_stats = robfit_parcelwise(cat_obj,'names', groupnames,'csf_wm_covs',false,'remove_outliers',true,'doplot',false,'mask',combined_atlas);
            else
                parcelwise_stats = robfit_parcelwise(cat_obj,'names', groupnames,'doplot',false,'mask',combined_atlas);
            end
            
        else
            
            if csf_wm_covs && remove_outliers
                parcelwise_stats = robfit_parcelwise(cat_obj,'names', groupnames,'csf_wm_covs',true,'remove_outliers',true,'doplot',false);
            elseif csf_wm_covs && ~remove_outliers
                parcelwise_stats = robfit_parcelwise(cat_obj,'names', groupnames,'csf_wm_covs',true,'remove_outliers',false,'doplot',false);
            elseif ~csf_wm_covs && remove_outliers
                parcelwise_stats = robfit_parcelwise(cat_obj,'names', groupnames,'csf_wm_covs',false,'remove_outliers',true,'doplot',false);
            else
                parcelwise_stats = robfit_parcelwise(cat_obj,'names', groupnames,'doplot',false);
            end
            
        end
        
        if doBayes
            
            % CALCULATE BAYES FACTORS FROM T-MAPS AND ADD TO RESULTS
            
            fprintf('\n\n');
            printhdr('Calculating parcel-wise Bayes Factor maps');
            fprintf('\n\n');
           
            % v9.6: LaBGAScore_bf_regression, as in the voxel-wise branch. The
            % design is rebuilt as robfit_parcelwise builds it (intercept last,
            % global WM/CSF before it if csf_wm_covs, outlier images removed if
            % remove_outliers); it does not return its design matrix.
            X_bf = intercept(double(cat_obj.X), 'end');
            if csf_wm_covs
                gwc = parcelwise_stats.global_gm_wm_csf_values;   % already without outliers
                if remove_outliers, X_bf(parcelwise_stats.outliers_uncorr, :) = []; end
                X_bf = [X_bf(:, 1:end-1) gwc(:, 2:3) X_bf(:, end)];
            elseif remove_outliers
                X_bf(parcelwise_stats.outliers_uncorr, :) = [];
            end
            assert(size(X_bf, 2) == size(parcelwise_stats.t_obj.dat, 2) && size(X_bf, 1) == size(parcelwise_stats.weights, 2), ...
                'prep_3a:bf_design', 'Rebuilt parcel-wise design (%d x %d) does not match robfit_parcelwise (%d obs, %d t-maps).', ...
                size(X_bf, 1), size(X_bf, 2), size(parcelwise_stats.weights, 2), size(parcelwise_stats.t_obj.dat, 2));
            
            N = single(size(X_bf, 1) .* ones(size(parcelwise_stats.t_obj.dat, 1), 1));
            if isfield(parcelwise_stats, 'nsubjects_obj') && size(parcelwise_stats.nsubjects_obj.dat, 1) == numel(N)
                N = single(parcelwise_stats.nsubjects_obj.dat(:));   % observations per parcel, mapped to voxels
            end
            N(N > size(X_bf, 1)) = size(X_bf, 1);
            
            bf2ln = LaBGAScore_bf_regression(double(parcelwise_stats.t_obj.dat), X_bf, 'N', double(N));
            
            for reg = 1:size(parcelwise_stats.t_obj.dat,2)
                
                BF_reg = get_wh_image(parcelwise_stats.t_obj, reg);
                BF_reg.N = N;
                BF_reg.dat = single(bf2ln(:, reg));   % 2*ln(BF10), as estimateBayesFactor
                BF_reg.type = 'BF';
                BF_reg.p = [];
                parcelwise_stats.BF(reg) = BF_reg;
            
            end
            
        end
        
        % ADD DESIGN TABLE
        
        parcelwise_stats.design_table = design_table;

        % ADD CONTRASTNAMES, REGRESSORS, AND OTHER METADATA
        
        switch mygroupnamefield
            case 'contrasts'
                parcelwise_stats.contrastname = DAT.contrastnames{c};
                parcelwise_stats.contrast = DAT.contrasts(c, :);
            case 'conditions'
                parcelwise_stats.contrastname = DAT.conditions{c};
                parcelwise_stats.contrast = 1;
        end

        % ADD VARIABLE NAMES
        
        if ~strcmpi(design_matrix_type,'onesample')
            parcelwise_stats.variable_names = [groupnames {'Intercept'}];
        else
            parcelwise_stats.variable_names = groupnames;
        end
        
        % PLOT PARCELWISE SPECIFIC WEIGHTS AND DIAGNOSTICS
        
        fprintf('\n\n');
        printhdr('Plotting parcel-wise weights and diagnostics');
        fprintf('\n\n');
        
        create_figure('parcelwise weights and metrics', 2, 2);
        plugin_set_figure_size;
        xlabel('Image'); ylabel('Weights');
        errorbar(mean(parcelwise_stats.weights), std(parcelwise_stats.weights), 'bo', 'MarkerFaceColor', [0 0 .5])
        title('Mean weights across parcels (s.d. error bars) per image');
        axis tight; 

        subplot(2, 2, 2);
        imagesc(parcelwise_stats.weights);
        xlabel('Image'); ylabel('Parcel');
        title('Weights by parcel');
        colorbar;
        axis tight; set(gca, 'YDir', 'Reverse');

        subplot(2, 2, 3);
        xlabel('Image'); ylabel('Z(Weights)');
        errorbar(zscore(mean(parcelwise_stats.weights)), ste(parcelwise_stats.weights), 'bo-', 'MarkerFaceColor', [0 0 .5], 'LineWidth', 2)
        title('Mean weights (s.e. error bars) and quality metrics');
        plot(zscore(parcelwise_stats.individual_metrics.gm_L1norm), 'LineWidth', 2);
        plot(zscore(parcelwise_stats.individual_metrics.csf_L1norm), 'LineWidth', 2);
        plot(zscore(parcelwise_stats.ind_quality_dat.Mahal_corr), 'LineWidth', 2);
        plot(zscore(parcelwise_stats.ind_quality_dat.Mahal_cov), 'LineWidth', 2);
        legend({'Z(Weights)' 'Z(GM L1 norm)' 'Z(CSF L1 norm)' 'Mahal corr dist' 'Mahal cov dist'});
        axis tight; 

        % mark off who are outliers
        wh_out = find(parcelwise_stats.outliers_uncorr);
            for i = 1:length(wh_out)

                hh = plot_vertical_line(wh_out(i));
                set(hh, 'Color', 'r', 'LineStyle', '--');

                if i == 1
                        legend({'Z(Weights)' 'Z(GM L1 norm)' 'Z(CSF L1 norm)' 'Mahal corr dist' 'Mahal cov dist' 'Mah. outliers p<.05 uncor'});
                end
            end

        subplot(2, 2, 4)
        plot_correlation_matrix(parcelwise_stats.datmatrix, 'dofigure', false);
        title('inter-parcel correlations across images');
        drawnow, snapnow;
        
        % PLOT MONTAGE (MASKING ALREADY DONE AS PART OF ROBFIT_PARCELWISE RUN)
        
        fprintf('\n\n');
        printhdr('Plotting parcel-wise GLM results');
        fprintf('\n\n');
        
        fprintf ('\nMONTAGE PARCELWISE GLM RESULTS AT UNCORRECTED p < 0.05, EFFECT: %s, REGRESSOR(S): %s, MASK: %s, SCALING: %s\n\n', parcelwise_stats.contrastname, groupnames_string, mask_string, scaling_string);
        
        num_effects = size(parcelwise_stats.t_obj.dat, 2); % number of regressors
        o2 = canlab_results_fmridisplay([], 'multirow', num_effects);

        for j = 1:num_effects

            tj = get_wh_image(parcelwise_stats.t_obj, j);
            tj = threshold(tj, .05, 'unc'); 

            datsig = tj.dat(logical(tj.sig));
            datsigneg = datsig(datsig<0);
            datsigpos = datsig(datsig>0);

                if isempty(datsigneg) && ~isempty(datsigpos)

                    o2 = addblobs(o2, region(tj), 'wh_montages', (2*j)-1:2*j, 'mincolor',[.9 .4 0], 'maxcolor', [1 1 0]);%, 'cmaprange', [min(datsigpos) max(datsigpos)]);

                elseif isempty(datsigpos) && ~isempty(datsigneg)

                    o2 = addblobs(o2, region(tj), 'wh_montages', (2*j)-1:2*j, 'mincolor',[.1 .8 .8], 'maxcolor', [.1 .1 .8]);%, 'cmaprange', [min(datsigneg) max(datsigneg)]);

                else

                    o2 = addblobs(o2, region(tj), 'wh_montages', (2*j)-1:2*j, 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});%, 'cmaprange', [min(datsigneg) max(datsigneg) min(datsigpos) max(datsigpos)]);

                end
                
            if num_effects < 4 % if too many rows, legend gets messy
                o2 = legend(o2);
            end 
            
            o2 = title_montage(o2, 2*j, [parcelwise_stats.contrastname ' ' parcelwise_stats.variable_names{j} ' ' mask_string ' ' scaling_string]);

        end

        figtitle = sprintf('%s_05_unc_montage_%s_%s_%s', parcelwise_stats.contrastname, groupnames_string, mask_string, scaling_string);
        set(gcf, 'Tag', figtitle); plugin_set_figure_size;
        drawnow, snapnow;
            if save_figures_glm
                plugin_save_figure;
            end
        clear o2, clear figtitle, clear j, clear tj
        
        if doBayes
            
            fprintf('\n\n');
            printhdr('Plotting parcel-wise Bayesian GLM results');
            fprintf('\n\n');
           
            fprintf ('\nMONTAGE BAYESIAN PARCELWISE GLM RESULTS AT |BF| > 3, EFFECT: %s, REGRESSOR(S): %s, MASK: %s, SCALING: %s\n\n', parcelwise_stats.contrastname, groupnames_string, mask_string, scaling_string);
        
            o2 = canlab_results_fmridisplay([], 'multirow', num_effects);
            
            for img = 1:size(parcelwise_stats.BF,2)
                
                BF = threshold(parcelwise_stats.BF(1,img),[-2.1972 2.1972],'raw-outside');
                    
                datsig = BF.dat(logical(BF.sig));
                datsigneg = datsig(datsig<0);
                datsigpos = datsig(datsig>0);
                
                    if isempty(datsigneg) && ~isempty(datsigpos)

                        o2 = addblobs(o2, region(BF), 'wh_montages', (2*img)-1:2*img, 'mincolor',[0 0.25 0], 'maxcolor', [0 1 0]);%, 'cmaprange', [min(datsigpos) max(datsigpos)]);

                    elseif isempty(datsigpos) && ~isempty(datsigneg)

                        o2 = addblobs(o2, region(BF), 'wh_montages', (2*img)-1:2*img, 'mincolor',[.25 0 0], 'maxcolor', [1 0 0]);%, 'cmaprange', [min(datsigneg) max(datsigneg)]);

                    else

                        o2 = addblobs(o2, region(BF), 'wh_montages', (2*img)-1:2*img, 'splitcolor',{[.25 0 0] [1 0 0] [0 0.25 0] [0 1 0]});%, 'cmaprange', [min(datsigneg) max(datsigneg) min(datsigpos) max(datsigpos)]); % red in favor of H0, green in favor of H1 for BF maps

                    end

                    if size(BF,2) < 4
                        o2 = legend(o2);
                    end
                
                o2 = title_montage(o2, 2*img, [parcelwise_stats.contrastname ' ' parcelwise_stats.variable_names{img} ' ' mask_string ' ' scaling_string]);
            
            end

            figtitle = sprintf('%s_BF_3_montage_%s_%s_%s', parcelwise_stats.contrastname, groupnames_string, mask_string, scaling_string);
            set(gcf, 'Tag', figtitle); plugin_set_figure_size;
            drawnow, snapnow;
                if save_figures_glm
                    plugin_save_figure;
                end
            clear o2, clear figtitle, clear img, clear BF
            
        end

        % KEEP RESULTS OBJECTS IN CELL ARRAY FOR SAVING

        % robfit_parcelwise takes no analysis_name, so it leaves the CANlab default
        % 'Regression analysis' on every contrast - which is what the parcelwise c2a
        % report then prints as its heading for all of them. The voxelwise branch
        % passes DAT.contrastnames{c} to regress(); do the same here.
        switch mygroupnamefield
            case 'contrasts'
                parcelwise_stats.analysis_name = DAT.contrastnames{c};
            case 'conditions'
                parcelwise_stats.analysis_name = DAT.conditions{c};
        end

        parcelwise_stats_results{c} = parcelwise_stats;

        
    end % if loop voxel- versus parcelwise
    
    
    %%
    % *RUN MVPA MODEL IF REQUESTED IN OPTIONS*
    
    if domvpa_reg_cov
        
        switch mygroupnamefield

            case 'contrasts'
                fprintf('\n\n');
                printhdr(['CONTRAST #', num2str(c), ': ', upper(DAT.contrastnames{c})]);
                fprintf('\n\n');

            case 'conditions'
                fprintf('\n\n');
                printhdr(['CONDITION #', num2str(c), ': ', upper(DAT.conditions{c})]);
                fprintf('\n\n');

        end
        
        fprintf('\n\n');
        printhdr('RUNNING VOXEL-WISE MVPA REGRESSION ANALYSIS');
        fprintf('\n\n');
        
        mvpa_stats_results = cell(kc,size(mvpa_data_objects,2));
        mvpa_dats = cell(kc,size(mvpa_data_objects,2));
        
        for covar = 1:size(mvpa_data_objects,2)
            
            mvpa_dat = mvpa_data_objects{covar};
            
            fprintf('\n\n');
            printhdr(['COVARIATE #', num2str(covar), ': ', upper(mvpa_dat.Y_names)]);
            fprintf('\n\n');
            
            % DATA VISUALIZATION
            % ------------------
            
            fprintf('\n\n');
            printhdr('Plotting X (brain) and Y (behavioural outcome) data');
            fprintf('\n\n');

                % CON IMAGES

                h1=figure;

                    for subj = 1:size(mvpa_dat.dat,2)
                        this_subj_dat = mvpa_dat.dat(:,subj);
                        q(subj,:) = quantile(this_subj_dat(:),[0.025,0.5,0.975]);
                        mu = mean(mean(this_subj_dat(:)));
                        sd = std(this_subj_dat(:));
                        h1 = plot([mu-sd, mu+sd],[subj,subj],'-');
                        hold on;
                        h2 = plot(mu,subj,'o');
                        h2.Color = h1.Color;
                    end

                box off
                title(['Distribution of con weights for ' groupnames{covar}]);
                xlabel('\beta');
                ylabel('Subject');
                hold off

                p = get(gcf,'Position');
                plugin_set_figure_size('width', 6, 'height', 12);   % portrait, was 1024x2048 px
                drawnow, snapnow;

                clear subj

                % BEHAVIORAL OUTCOME

                b1=figure;

                hold off;
                b1=histogram(mvpa_dat.Y);
                box off
                title(['Histogram of ' groupnames{covar}]);
                xlabel(groupnames{covar});
                ylabel('n(observations)');
                plugin_set_figure_size;
                drawnow, snapnow;
            
            % RUN MODEL
            % ---------
            
                % CROSS-VALIDATION FOLD SELECTION
                
                fprintf('\n\n');
                printhdr('Cross-validation fold selection');
                fprintf('\n\n');

                % Guarded defaults, so a study a2 that predates these options still runs.
                % ENGINE: 'legacy' uses fmri_data/predict plus the hand-rolled
                % permutation loop below; 'predictive_model' delegates the whole
                % fit, null and weight map to CanlabCore's @predictive_model via
                % mvpa_reg_cov_predictive_model. DEFAULT IS 'tuned_nested' since
                % 2026-10-05: on the one head-to-head comparison available it is the
                % only engine that recovers signal on a structured design
                % (+0.1812 against +0.0158 for both others, same outer folds), and a
                % default that scores like no tuning at all is the wrong thing to
                % hand someone who has not read this far. 'legacy' remains available
                % and unchanged for reproducing existing results.
                %
                % CONSEQUENCE OF THAT DEFAULT: tuned_nested REQUIRES
                % cv_strata_mvpa_reg_cov, so a study that enables domvpa_reg_cov
                % without naming the structural column now gets an error instead of a
                % silently untuned fit. That is intended - the column is a study
                % decision with no generic default - but it is a behaviour change for
                % any a2 that sets neither option.
                % 'tuned_nested' is the third option: mvpa_reg_cov_tuned_nested,
                % which implements the nesting CanlabCore's own tutorials teach -
                % an inner grid search rebuilt from the TRAINING subset's strata,
                % per outer fold. It is not a variant of 'predictive_model': that
                % one tunes via @predictive_model's 'estimateparam', a round-robin
                % over ROW INDEX that is blind to the outer folds' structure.
                % Measured on proj_discoverie model_2k immune_PC1, GM-masked, same
                % folds: legacy +0.0158, predictive_model +0.0158, ooFmri +0.1186,
                % tuned_nested +0.1812. The split is by inner-CV design.
                if ~exist('mvpa_engine','var') || isempty(mvpa_engine), mvpa_engine = 'tuned_nested'; end
                if ~ismember(lower(mvpa_engine), {'legacy','predictive_model','tuned_nested'})
                    error(['mvpa_engine must be ''legacy'', ''predictive_model'' or ' ...
                           '''tuned_nested'', not ''%s''.'], mvpa_engine);
                end
                if ~exist('grid_mvpa_reg_cov','var') || isempty(grid_mvpa_reg_cov)
                    grid_mvpa_reg_cov = struct('lasso_num', 1:12);   % what the tutorials tune
                end
                if ~exist('inner_k_mvpa_reg_cov','var') || isempty(inner_k_mvpa_reg_cov)
                    inner_k_mvpa_reg_cov = 4;
                end
                % THESE TWO GUARDS MUST STAY ABOVE THE tuned_seed BLOCK BELOW,
                % which defaults tuned_seed FROM cv_seed and so reads it. Guarded
                % after it, a model script that never sets cv_seed_mvpa_reg_cov
                % died there on "Unrecognized function or variable" - masked only
                % because a2_set_default_options always sets it.
                if ~exist('cv_seed_mvpa_reg_cov','var'),       cv_seed_mvpa_reg_cov = []; end
                if ~exist('cv_strata_mvpa_reg_cov','var'),     cv_strata_mvpa_reg_cov = {}; end
                % SEPARATE SEED FOR THE INNER FOLDS, defaulting to cv_seed so
                % nothing changes unless it is set. cv_seed_mvpa_reg_cov seeds the
                % OUTER partition (the rng call further down); passing it on to
                % tuned_nested makes one value drive both, which cannot reproduce
                % a run that used different ones. That is not hypothetical: the
                % 2000-draw null for model_2k immune_PC1 was produced with outer
                % folds at 20260923 and tuned_nested at 20260925, and reusing it
                % needs exactly that pair. Inner-fold randomness moves the point
                % estimate by ~0.06 here, so the distinction is not cosmetic.
                if ~exist('tuned_seed_mvpa_reg_cov','var') || isempty(tuned_seed_mvpa_reg_cov)
                    tuned_seed_mvpa_reg_cov = cv_seed_mvpa_reg_cov;
                end
                if ~exist('nboot_mvpa_reg_cov','var'),         nboot_mvpa_reg_cov = 0; end
                if ~exist('nstab_mvpa_reg_cov','var'),         nstab_mvpa_reg_cov = 0; end
                if ~exist('nperm_mvpa_reg_cov','var') || isempty(nperm_mvpa_reg_cov), nperm_mvpa_reg_cov = 0; end
                if ~exist('parallel_perm_mvpa_reg_cov','var'), parallel_perm_mvpa_reg_cov = true; end
                if ~exist('numcomponents_mvpa_reg_cov','var'),  numcomponents_mvpa_reg_cov = []; end

                % GUARD: cv_pls is unusable at its default.
                % predict()'s cv_pls calls plsregress(X,Y) with no ncomp when
                % 'numcomponents' is absent, and MATLAB then uses the MAXIMUM,
                % min(n-1, p). For PLS the component count IS the regularisation,
                % so "max possible" means none: the model interpolates the training
                % fold and generalises at chance. Measured on synthetic data whose
                % signal sits in the leading component, n = 60, 5-fold:
                %
                %   numcomponents   1     2     3     5    10    20   default(max)
                %   r            0.70  0.72  0.73  0.73  0.73  0.73        -0.12
                %   cv_pcr reference r = 0.73
                %
                % Regularised PLS matches PCR exactly; the default returns worse
                % than chance. Refuse it rather than let it look like a null result.
                if strcmpi(algorithm_mvpa_reg_cov, 'cv_pls') && isempty(numcomponents_mvpa_reg_cov)
                    error(['\nalgorithm_mvpa_reg_cov = ''cv_pls'' requires ' ...
                           'numcomponents_mvpa_reg_cov to be set.\n\n' ...
                           'predict()''s cv_pls defaults to the MAXIMUM number of ' ...
                           'components, which removes all regularisation and gives\n' ...
                           'chance performance. Set a small number (1-10 is usually ' ...
                           'plenty; it matched cv_pcr at 3 in testing), or use\n' ...
                           'cv_pcr, which needs no such choice.\n']);
                end

                % SEED THE PARTITION.
                % cvpartition draws from the global stream, so without this the fold
                % split - and therefore pred_outcome_r - differs on every run and the
                % result is not reproducible. Unseeded runs are still allowed, but they
                % say so, because a number nobody can reproduce should not be quiet.
                if ~isempty(cv_seed_mvpa_reg_cov)
                    rng(cv_seed_mvpa_reg_cov, 'twister');
                    fprintf('\nCV partition seeded with %d\n', cv_seed_mvpa_reg_cov);
                else
                    fprintf(['\nWARNING: cv_seed_mvpa_reg_cov is empty, so the fold split is NOT\n' ...
                             '         reproducible and pred_outcome_r will differ between runs.\n' ...
                             '         Set it before reporting anything from this analysis.\n']);
                end

                switch holdout_set_method_mvpa_reg_cov

                    case 'no_group'

                        if ~isempty(DAT.BETWEENPERSON.group)
                            fprintf('\n');
                            warning('DAT.BETWEENPERSON.group defines a grouping factor, please change holdout_set_method_mvpa_reg_cov to "group" for correctly stratified CV fold selection.');
                            fprintf('\n');
                        end

                        cv = cvpartition(size(mvpa_dat.dat,2),'KFold',nfolds_mvpa_reg_cov);
                        fold_labels = zeros(size(mvpa_dat.dat,2),1);
                            for subj = 1:cv.NumTestSets
                                fold_labels(cv.test(subj)) = subj;
                            end
                        clear subj

                    case 'strata'

                        % BALANCE THE FOLDS ON NAMED PHENOTYPE COLUMNS.
                        % 'no_group' stratifies on nothing and 'group' stratifies on a
                        % grouping FACTOR, so neither can balance a continuous-outcome
                        % analysis on site - which is what a multi-centre study needs.
                        % This mirrors cv_strata_vars in the decoding scripts: build one
                        % composite key from the named columns and hand that to
                        % cvpartition, which stratifies on it.
                        if isempty(cv_strata_mvpa_reg_cov)
                            error(['\nholdout_set_method_mvpa_reg_cov = ''strata'' requires ' ...
                                   'cv_strata_mvpa_reg_cov to name at least one column.\n']);
                        end
                        Tstrat = DAT.BETWEENPERSON.(mygroupnamefield){c};
                        if ~istable(Tstrat)
                            error('\nDAT.BETWEENPERSON.%s{%d} is not a table, so strata cannot be read.\n', ...
                                  mygroupnamefield, c);
                        end
                        missingstrat = cv_strata_mvpa_reg_cov(~ismember(cv_strata_mvpa_reg_cov, ...
                                          Tstrat.Properties.VariableNames));
                        if ~isempty(missingstrat)
                            % Name what IS there. Without it this error costs a full
                            % re-run to discover that the column is called num_center
                            % and not center. Note Tstrat is the UNFILTERED table, so
                            % a column omitted from covs2use is still available here.
                            error(['\ncv_strata_mvpa_reg_cov names column(s) not in the design: %s\n' ...
                                   'available columns are: %s\n'], ...
                                  strjoin(missingstrat, ', '), ...
                                  strjoin(Tstrat.Properties.VariableNames, ', '));
                        end
                        strat_key = strings(height(Tstrat), 1);
                        for v = 1:numel(cv_strata_mvpa_reg_cov)
                            col = Tstrat.(cv_strata_mvpa_reg_cov{v});
                            strat_key = strat_key + "|" + string(col(:));
                        end
                        if numel(strat_key) ~= size(mvpa_dat.dat,2)
                            error(['\nstrata has %d entries but the mvpa object has %d image(s); ' ...
                                   'the design and the data disagree.\n'], ...
                                   numel(strat_key), size(mvpa_dat.dat,2));
                        end
                        cv = cvpartition(strat_key, 'KFold', nfolds_mvpa_reg_cov);
                        fold_labels = zeros(size(mvpa_dat.dat,2),1);
                            for subj = 1:cv.NumTestSets
                                fold_labels(cv.test(subj)) = subj;
                            end
                        clear subj
                        fprintf('\nfolds stratified on: %s\n', strjoin(cv_strata_mvpa_reg_cov, ', '));
                        uk = unique(strat_key);
                        fprintf('  %d stratum/strata, sizes: %s\n', numel(uk), ...
                            strjoin(arrayfun(@(u) sprintf('%d', sum(strat_key==u)), uk, ...
                            'UniformOutput', false)', ', '));

                    case 'group'
                        
                        if ~isempty(DAT.BETWEENPERSON.group)
                            group = DAT.BETWEENPERSON.group;
                        elseif ismember(DAT.BETWEENPERSON.(mygroupnamefield){c}.Properties.VariableNames,group_id{1})
                            group = DAT.BETWEENPERSON.(mygroupnamefield){c}.(group_id{1});
                        else
                            error('\nGroup not defined in DAT.BETWEENPERSON.group, which is required for option "%s" chosen in holdout_set_method_mvpa_reg_cov\n', holdout_set_method_mvpa_reg_cov);
                        end

                        cv = cvpartition(group, 'KFold',nfolds_mvpa_reg_cov);
                            fold_labels = zeros(size(mvpa_dat.dat,2),1);
                            for subj = 1:cv.NumTestSets
                                fold_labels(cv.test(subj)) = subj;
                            end
                        clear subj

                end % switch holdout set method

                % FIT MODEL
                
                fprintf('\n\n');
                printhdr('Fit MVPA regression model');
                fprintf('\n\n');

                t0 = tic;

                if isequal(lower(mvpa_engine),'tuned_nested')

                % ---- tuned_nested ENGINE ----------------------------------------
                % Needs the STRATA as well as the fold labels: the inner splitter is
                % rebuilt from the training subset of them, which is the whole point
                % of this engine. cv_strata_mvpa_reg_cov names the column(s); the
                % composite key is built the same way the fold construction above
                % builds it, so inner and outer folds respect the same structure.
                if isempty(cv_strata_mvpa_reg_cov)
                    error(['mvpa_engine = ''tuned_nested'' needs cv_strata_mvpa_reg_cov ' ...
                           'to name the column(s) the inner folds must respect.']);
                end
                Tstrat_tn = DAT.BETWEENPERSON.(mygroupnamefield){c};
                strat_tn  = strings(height(Tstrat_tn), 1);
                for v_tn = 1:numel(cv_strata_mvpa_reg_cov)
                    col_tn   = Tstrat_tn.(cv_strata_mvpa_reg_cov{v_tn});
                    strat_tn = strat_tn + "|" + string(col_tn(:));
                end
                [~, ~, strat_tn] = unique(strat_tn);    % tuned_nested wants numeric

                o_tn = mvpa_reg_cov_tuned_nested(mvpa_dat, fold_labels, strat_tn, ...
                            'algorithm', regexprep(lower(algorithm_mvpa_reg_cov),'^cv_',''), ...
                            'grid',      grid_mvpa_reg_cov, ...
                            'inner_k',   inner_k_mvpa_reg_cov, ...
                            'nperm',     nperm_mvpa_reg_cov, ...
                            'seed',      tuned_seed_mvpa_reg_cov);

                % ---- adapt -> legacy mvpa_stats ---------------------------------
                % .pm is the FULL-DATA refit at the MODAL tuned hyperparameter, which
                % is what the weight map represents and therefore what c2a should
                % bootstrap. The per-fold tuned values are kept on .tuned_chosen so a
                % reader can see how stable the tuning was.
                mvpa_stats                = struct();
                mvpa_stats.yfit           = o_tn.yfit(:);
                mvpa_stats.weight_obj     = o_tn.pm_full.weights.weight_obj;
                mvpa_stats.pred_outcome_r = o_tn.r;
                mvpa_stats.pm             = o_tn.pm_full;
                mvpa_stats.engine         = 'tuned_nested';
                mvpa_stats.tuned_chosen   = o_tn.chosen(:)';
                mvpa_stats.tuned_best     = o_tn.best_overall;
                mvpa_stats.tuned_grid     = grid_mvpa_reg_cov;
                mvpa_stats.Y              = mvpa_dat.Y(:);
                mvpa_stats.teIdx          = arrayfun(@(k) fold_labels(:) == k, ...
                                                unique(fold_labels(:))', 'UniformOutput', false);
                mvpa_stats.algorithm_name = algorithm_mvpa_reg_cov;
                mvpa_stats.function_call  = sprintf('tuned_nested:%s grid %s inner_k %d', ...
                                            regexprep(lower(algorithm_mvpa_reg_cov),'^cv_',''), ...
                                            strjoin(fieldnames(grid_mvpa_reg_cov)', ','), ...
                                            inner_k_mvpa_reg_cov);
                if isstruct(o_tn.perm) && ~isnan(o_tn.perm.p)
                    mvpa_stats.perm = struct('n', o_tn.perm.n, 'p', o_tn.perm.p, ...
                                             'null_r', o_tn.perm.null_r(:));
                end
                fprintf(['\ntuned_nested: r = %+.4f, tuned %s per fold %s (modal %g), ' ...
                         'perm p = %s\n'], o_tn.r, strjoin(fieldnames(grid_mvpa_reg_cov)', ','), ...
                         mat2str(o_tn.chosen(:)'), o_tn.best_overall, ...
                         num2str(o_tn.perm.p));

                elseif isequal(lower(mvpa_engine),'predictive_model')

                % ---- @predictive_model ENGINE -----------------------------------
                % Delegates fit, permutation null, optional bootstrap and stability
                % selection. The result is adapted back into the legacy mvpa_stats
                % shape below, so EVERY downstream consumer - the plotting block,
                % the save, and c2a - works unchanged. The full object is kept on
                % mvpa_stats.pm for anything that wants the richer API.
                %
                % Algorithm names differ between engines: the legacy path uses
                % predict()'s 'cv_pcr'/'cv_lassopcr', the class uses 'pcr'/'lassopcr'.
                % Map here rather than making the caller know which engine it is on.
                alg_pm = regexprep(lower(algorithm_mvpa_reg_cov), '^cv_', '');
                mo_pm  = {};
                if isequal(alg_pm,'lassopcr')
                    % default cv_lassopcr reduces to PCR unless asked to shrink;
                    % 'estimateparam' selects the penalty by nested CV.
                    mo_pm = {'estimateparam'};
                end

                pm = mvpa_reg_cov_predictive_model(mvpa_dat, fold_labels, ...
                        'algorithm',     alg_pm, ...
                        'modeloptions',  mo_pm, ...
                        'numcomponents', numcomponents_mvpa_reg_cov, ...
                        'nperm',         nperm_mvpa_reg_cov, ...
                        'nboot',         nboot_mvpa_reg_cov, ...
                        'nstab',         nstab_mvpa_reg_cov, ...
                        'seed',          cv_seed_mvpa_reg_cov, ...
                        'use_parallel',  true);

                % ---- adapt pm -> legacy mvpa_stats -------------------------------
                mvpa_stats            = struct();
                mvpa_stats.yfit       = pm.fitted_values.yfit(:);
                mvpa_stats.weight_obj = pm.weights.weight_obj;
                mvpa_stats.pred_outcome_r = corr(mvpa_stats.yfit, mvpa_dat.Y(:));
                mvpa_stats.pm         = pm;
                mvpa_stats.engine     = 'predictive_model';

                % .perm carries the same fields the legacy block writes, so any
                % reader can treat the two engines identically.
                % isstruct FIRST: permutation_results is empty (not a struct) when
                % nperm = 0, and isfield() on a non-struct errors rather than
                % returning false.
                if isstruct(pm.permutation_results) && isfield(pm.permutation_results,'p_value') ...
                        && ~isempty(pm.permutation_results.p_value)
                    nullv = pm.permutation_results.null_scores(:);
                    mvpa_stats.perm = struct('n', numel(nullv), ...
                        'p', pm.permutation_results.p_value, 'null_r', nullv, ...
                        'seed', cv_seed_mvpa_reg_cov, ...
                        'observed_r', pm.permutation_results.observed, 'n_failed', 0);
                else
                    mvpa_stats.perm = struct('n', 0, 'p', NaN, 'null_r', [], ...
                        'seed', cv_seed_mvpa_reg_cov);
                end

                mvpa_cverr  = NaN;    % predict()-specific, not produced by the class
                mvpa_optout = {};

                else

                switch algorithm_mvpa_reg_cov
                    
                    case 'cv_lassopcr'

                        [mvpa_cverr, mvpa_stats, mvpa_optout, pm] = predict(mvpa_dat, 'algorithm_name', algorithm_mvpa_reg_cov, ...
                            'nfolds', fold_labels, 'error_type', 'mse', 'estimateparams', 'parallel', 'verbose', 0, 'newapi');
                        
                    case 'cv_lassopcrmatlab'

                        [mvpa_cverr, mvpa_stats, mvpa_optout] = predict(mvpa_dat, 'algorithm_name', algorithm_mvpa_reg_cov, ...
                            'nfolds', fold_labels, 'error_type', 'mse', 'EstimateParams', 'parallel', 'verbose', 0);
                                
                    otherwise

                        % numcomponents is forwarded when set: cv_pls REQUIRES it
                        % (see the guard above) and cv_pcr / cv_lassopcr accept it
                        % as a component cap.
                        extra_mvpa_args = {};
                        if ~isempty(numcomponents_mvpa_reg_cov)
                            extra_mvpa_args = {'numcomponents', numcomponents_mvpa_reg_cov};
                        end

                        [mvpa_cverr, mvpa_stats, mvpa_optout] = predict(mvpa_dat, 'algorithm_name', algorithm_mvpa_reg_cov, ...
                            'nfolds', fold_labels, 'error_type', 'mse', 'parallel', 'verbose', 0, extra_mvpa_args{:});
                        
                end

                end   % if mvpa_engine

                t_end = toc(t0); 
                
                mvpa_stats.Y_names = mvpa_dat.Y_names;
                mvpa_stats.contrastname = cat_obj.image_names{c};

                % ---- PERMUTATION TEST ON THE CROSS-VALIDATED PREDICTION --------
                % predict() returns pred_outcome_r, mse, rmse, meanabserr and cverr,
                % and NOTHING inferential - there is no p-value anywhere in its output
                % struct. Without this block the option yields a correlation that
                % cannot be tested, which is how it stood until 2026/09/23.
                %
                % The null permutes the OUTCOME and re-runs the WHOLE cross-validation
                % each time. Permuting the predictions instead, or reusing the fitted
                % model, would leave the training-set structure intact and give an
                % anti-conservative null.
                %
                % Fold labels are held FIXED across permutations: the question is
                % whether the brain predicts THIS outcome better than a random one
                % through the same CV structure. Redrawing folds would mix the fold
                % draw into the null and answer a different question.
                % Engines that build their OWN null must not be touched here.
                % tuned_nested permutes the whole nested procedure (re-tuning inside
                % every draw) and predictive_model runs permutation_test; both have
                % already populated mvpa_stats.perm above. Until 2026-10-23 this
                % block reset mvpa_stats.perm for every engine and then, for
                % tuned_nested, refilled it from a second null built with an UNTUNED
                % predict() - the wrong estimator for the statistic being tested,
                % and ~40 min of wasted compute. Found in proj_discoverie model_2j,
                % where the report printed p = .484 (tuned) but the saved .mat held
                % p = .540 (untuned).
                engine_has_own_null = ismember(lower(mvpa_engine), {'tuned_nested','predictive_model'});
                if ~engine_has_own_null || ~isfield(mvpa_stats,'perm')   % keep the field present when nperm = 0
                    mvpa_stats.perm = struct('n', 0, 'p', NaN, 'null_r', [], ...
                                             'seed', cv_seed_mvpa_reg_cov);
                end

                if nperm_mvpa_reg_cov > 0 && ~engine_has_own_null

                    fprintf('\n\n');
                    printhdr('PERMUTATION TEST ON pred_outcome_r');
                    fprintf('\n\n');

                    obs_r = corr(mvpa_stats.yfit, mvpa_dat.Y);
                    fprintf('observed pred_outcome_r = %+.4f\n', obs_r);
                    fprintf('running %d permutation(s), one full CV each (~%.1f s per fit)\n', ...
                        nperm_mvpa_reg_cov, t_end);
                    fprintf('ESTIMATED SERIAL TIME: %.1f min\n\n', nperm_mvpa_reg_cov * t_end / 60);

                    Yobs  = mvpa_dat.Y;
                    nsub  = numel(Yobs);
                    algo  = algorithm_mvpa_reg_cov;
                    flabs = fold_labels;

                    % Draw every permutation UP FRONT from the seeded stream, so the
                    % null is reproducible and independent of parfor scheduling - a
                    % client-side rng() never reaches the workers.
                    permidx = zeros(nsub, nperm_mvpa_reg_cov);
                    for pp = 1:nperm_mvpa_reg_cov
                        permidx(:,pp) = randperm(nsub)';
                    end

                    null_r = nan(nperm_mvpa_reg_cov, 1);
                    tperm  = tic;

                    % Branch on a COMPUTED condition, not on the option alone. Two
                    % reasons: spinning up a parfor for a single permutation costs more
                    % than it saves, and a bare `if option` whose only visible assignment
                    % is `= true` lets the Code Analyzer constant-fold the test and
                    % report the serial branch as unreachable.
                    use_par_perm = parallel_perm_mvpa_reg_cov && nperm_mvpa_reg_cov > 1;

                    if use_par_perm
                        parfor pp = 1:nperm_mvpa_reg_cov
                            dperm = mvpa_dat;
                            dperm.Y = Yobs(permidx(:,pp));
                            try
                                [~, sperm] = predict(dperm, 'algorithm_name', algo, ...
                                    'nfolds', flabs, 'error_type', 'mse', 'verbose', 0);
                                null_r(pp) = corr(sperm.yfit, dperm.Y);
                            catch
                                null_r(pp) = NaN;   % a failed fit must not count as 0
                            end
                        end
                    else
                        % NOTE: a different loop variable from the parfor above. A parfor
                        % index is a temporary variable, and reusing the same name in the
                        % sibling serial loop makes the Code Analyzer report the whole
                        % else-branch as unreachable.
                        for qq = 1:nperm_mvpa_reg_cov
                            dperm = mvpa_dat;
                            dperm.Y = Yobs(permidx(:,qq));
                            try
                                [~, sperm] = predict(dperm, 'algorithm_name', algo, ...
                                    'nfolds', flabs, 'error_type', 'mse', 'verbose', 0);
                                null_r(qq) = corr(sperm.yfit, dperm.Y);
                            catch
                                null_r(qq) = NaN;
                            end
                        end
                    end

                    nfail = sum(isnan(null_r));
                    if nfail > 0
                        fprintf('WARNING: %d of %d permutation(s) failed and are excluded\n', ...
                            nfail, nperm_mvpa_reg_cov);
                    end
                    nullv = null_r(~isnan(null_r));

                    % One-tailed: the hypothesis is that the brain predicts the outcome
                    % BETTER than chance. The +1 correction keeps p strictly positive -
                    % p = 0 is not attainable from a finite permutation set.
                    p_perm = (sum(nullv >= obs_r) + 1) / (numel(nullv) + 1);

                    mvpa_stats.perm = struct('n', numel(nullv), 'p', p_perm, ...
                                             'null_r', nullv, 'seed', cv_seed_mvpa_reg_cov, ...
                                             'observed_r', obs_r, 'n_failed', nfail);

                    fprintf('\npermutation null: n = %d, mean %+.4f, sd %.4f\n', ...
                        numel(nullv), mean(nullv), std(nullv));
                    fprintf('observed r sits at percentile %.2f of the null\n', ...
                        100*mean(nullv < obs_r));
                    fprintf('\npred_outcome_r = %+.4f, permutation p = %.4f (one-tailed, %d perms)\n', ...
                        obs_r, p_perm, numel(nullv));
                    if abs(mean(nullv)) > 0.10
                        fprintf(['\nWARNING: the null is not centred near zero (mean %+.4f).\n' ...
                                 '         A permuted outcome should not be predictable;\n' ...
                                 '         check the fold structure before trusting this p.\n'], ...
                                 mean(nullv));
                    end
                    fprintf('\npermutations took %.1f min\n', toc(tperm)/60);

                end
            
            % VISUALIZE UNTHRESHOLDED RESULTS
            % -------------------------------
            
            fprintf('\n\n');
            printhdr('Plotting MVPA regression results');
            fprintf('\n\n');

                % PLOT OBSERVED VERSUS PREDICTED

                fprintf('\nPLOTTING OBSERVED VERSUS PREDICTED\n');

                fprintf('\n%s r = %0.3f\n\n', algorithm_mvpa_reg_cov, corr(mvpa_stats.yfit, mvpa_dat.Y));
                
                observed = mvpa_dat.Y;
                predicted = mvpa_stats.yfit;
                tbl = table(observed, predicted);
                mdl = fitlm(tbl,'predicted ~ observed','RobustOpts','on');
                
                figure
                
                plot(mdl);
                xlabel({['Observed ' groupnames{covar}]}); ylabel({['Estimated ' groupnames{covar}],'(cross validated)'})

                plugin_set_figure_size;
                drawnow, snapnow;

                % PLOT MONTAGE OF UNTHRESHOLDED WEIGHTS

                fprintf('\nPLOTTTING UNTHRESHOLDED WEIGHT MAPS\n');

                whmontage = 5;

                fprintf ('\nSHOWING UNTHRESHOLDED %s RESULTS, EFFECT: %s, MASK: %s, SCALING: %s\n\n', upper(algorithm_mvpa_reg_cov), mvpa_stats.Y_names, mask_string, myscaling_glm);

                figure

                % canlab_results_fmridisplay's 'compact' layout only calls axes('Position',...);
                % unlike 'multirow' it never opens a figure of its own, so it draws into whatever
                % figure is current - the previous block's montage, or the last figure left open by
                % the previous script in the same session. Open a fresh one. ('multirow' does
                % create its own figure, so those call sites are deliberately left alone: adding
                % figure; there would leave an empty figure behind for every montage.)
                figure;
                o2 = canlab_results_fmridisplay([], 'compact');
                w = mvpa_stats.weight_obj;
                
                w = apply_mask(w,brainmask);
                
                    if exist('maskname_short','var')
                        w = apply_mask(w,glmmask);
                    end
                    
                w = region(w);
                
                o2 = addblobs(o2, w, 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
                o2 = legend(o2);
                o2 = title_montage(o2, whmontage, [algorithm_mvpa_reg_cov ' unthresholded ' mvpa_stats.Y_names ' ' mask_string ' ' myscaling_glm]);

                figtitle = sprintf('%s_unthresholded_montage_%s_%s', algorithm_mvpa_reg_cov, myscaling_glm, mask_string);
                set(gcf, 'Tag', figtitle); plugin_set_figure_size;
                drawnow, snapnow;

                clear w, clear o2, clear figtitle
                    
            % KEEP RESULTS IN CELL ARRAY FOR SAVING

            mvpa_stats_results{c,covar} = mvpa_stats;
            mvpa_dats{c,covar} = mvpa_dat;

        end % for loop over covariates

    end % if loop mvpa option

end  % for loop over contrasts or conditions


%% SAVE RESULTS
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('SAVING GLM RESULTS');
fprintf('\n\n');

if ~dorobfit_parcelwise
        savefilenamedata = fullfile(resultsdir, ['regression_stats_and_maps_', mygroupnamefield, '_', scaling_string, '_', results_suffix, '.mat']);
        save(savefilenamedata, 'regression_stats_results', '-v7.3');
        if doBayes
            save(savefilenamedata, 'bayesian_regression_stats_results', '-append');
        end
        if doTFCE
            save(savefilenamedata, 'tfce_regression_stats_results', '-append');
        end
        fprintf('\nSaved regression_stats_results for %s\n', mygroupnamefield);

else
        savefilenamedata = fullfile(resultsdir, ['parcelwise_stats_and_maps_', mygroupnamefield, '_', scaling_string, '_', results_suffix, '.mat']);
        save(savefilenamedata, 'parcelwise_stats_results', '-v7.3');
        % Record the parcellation these results were fitted in. c2a rebuilds the
        % parcellation to label and display them and otherwise has no way to know
        % which one to rebuild - see the granularity check near the top of c2a.
        if exist('atlas_granularity','var')
            save(savefilenamedata, 'atlas_granularity', '-append');
        end

        % The parcelwise branch computes Bayes Factors too (see the doBayes block
        % above, which assigns bayesian_regression_stats_results), but this save
        % used to write only parcelwise_stats_results - so the Bayes maps were
        % computed and then silently discarded, and c2a's parcelwise report had no
        % Bayesian section at all. Append them, as the voxelwise save does.
        if doBayes && exist('bayesian_regression_stats_results','var')
            save(savefilenamedata, 'bayesian_regression_stats_results', '-append');
        end

        fprintf('\nSaved parcelwise_stats_results for %s\n', mygroupnamefield);
end

fprintf('\nFilename: %s\n', savefilenamedata);


if doroi_analysis
    
    fprintf('\n\n');
    printhdr('SAVING ROI RESULTS');
    fprintf('\n\n');
    
    savefilenamedata_roi = fullfile(resultsdir, ['roi_stats_', mygroupnamefield, '_', scaling_string, '_', results_suffix, '.mat']);
    save(savefilenamedata_roi, 'roi_means_table', 'roi_adjusted_means', 'roi_glm_stats', 'roi_manova_stats', '-v7.3');
    fprintf('\nSaved roi_stats for %s\n', mygroupnamefield);
    fprintf('\nFilename: %s\n', savefilenamedata_roi);
    
end


if doneurotransmitter_maps
    
    fprintf('\n\n');
    printhdr('SAVING NEUROTRANSMITTER MAP RESULTS');
    fprintf('\n\n');
    
    % FDR ACROSS NEUROTRANSMITTER MAPS
    % ---------------------------------------------------------------------
    % hansen_neurotransmitter_maps tests each map separately and returns one
    % ANOVA table per map. There are ~30 of them, so reading those p-values
    % uncorrected treats thirty chances as one. Correct within contrast,
    % across maps, with the same LaBGAScore_Storey_FDR used by the roi GLM
    % above and by the decoding scripts.
    %
    % Unlike the roi set (8 tests), ~30 maps is enough that Storey can
    % sometimes estimate pi0; when it cannot it falls back to pi0 = 1 and
    % q_Storey equals q_BH, and the verdict below says so.
    %
    % The p-value sits at {2,6} of each ANOVA cell (row 'Groups', column
    % 'Prob>F'); a map whose table is missing or malformed yields NaN and is
    % excluded rather than silently scored.
    % The initialisation belongs INSIDE the guard, not above it: with a
    % continuous regressor do_nt_groupcompare is false, the group branch never
    % runs, and neurotransmitter_group_tables is never assigned - so reading it
    % on the line above the exist() check died on 'Unrecognized function or
    % variable'. Classic use-before-def; clean/use_before_def.py catches it.
    % Nothing downstream needs the variable in that case: the save below is
    % already gated on do_nt_groupcompare.
    if exist('neurotransmitter_group_tables','var') && ~all(cellfun(@isempty, neurotransmitter_group_tables))
        neurotransmitter_group_fdr = cell(1, numel(neurotransmitter_group_tables));
        fprintf('\n\n');
        printhdr('FDR CORRECTION ACROSS NEUROTRANSMITTER MAPS');
        fprintf('\n\n');
        for cnt = 1:numel(neurotransmitter_group_tables)
            Tnt = neurotransmitter_group_tables{cnt};
            if isempty(Tnt), continue, end
            pnt = nan(1, numel(Tnt));
            for mm_i = 1:numel(Tnt)
                x = Tnt{mm_i};
                if iscell(x) && size(x,1) >= 2 && size(x,2) >= 6 && isnumeric(x{2,6}) && isscalar(x{2,6})
                    pnt(mm_i) = x{2,6};
                end
            end
            ok_nt = ~isnan(pnt);
            if ~any(ok_nt)
                fprintf('contrast %d: no usable p-values from the neurotransmitter tables\n', cnt);
                continue
            end
            [q_st_nt, pi0_nt, info_nt] = LaBGAScore_Storey_FDR(pnt(ok_nt));
            q_bh_nt = info_nt.q_BH(:)';
            nmz = {};
            if ~isempty(neurotransmitter_stats) && numel(neurotransmitter_stats) >= cnt && ~isempty(neurotransmitter_stats{cnt})
                if isfield(neurotransmitter_stats{cnt},'networknames') && ~isempty(neurotransmitter_stats{cnt}.networknames)
                    nmz = neurotransmitter_stats{cnt}.networknames;
                end
            end
            idx_nt = find(ok_nt);
            neurotransmitter_group_fdr{cnt} = struct('map_index',idx_nt,'p',pnt(ok_nt), ...
                'q_BH',q_bh_nt,'q_Storey',q_st_nt,'pi0',pi0_nt,'storey_reliable',info_nt.reliable);
            [~, ord_nt] = sort(pnt(ok_nt));
            fprintf('\n%s: %d map(s) tested\n', mygroupnamefield, numel(idx_nt));
            fprintf('  %-24s %10s %9s %10s\n','map','p','q_BH','q_Storey');
            for jj = 1:min(10, numel(ord_nt))
                k = ord_nt(jj); lbl = sprintf('map %d', idx_nt(k));
                if numel(nmz) >= idx_nt(k), lbl = strtrim(char(string(nmz{idx_nt(k)}))); end
                fprintf('  %-24s %10.4f %9.4f %10.4f\n', lbl, pnt(idx_nt(k)), q_bh_nt(k), q_st_nt(k));
            end
            fprintf('\n  %d/%d at q_BH < .05, %d at q_Storey < .05 (pi0 = %.3f)\n', ...
                sum(q_bh_nt < .05), numel(q_bh_nt), sum(q_st_nt < .05), pi0_nt);
            if ~info_nt.reliable
                fprintf('  pi0 not identifiable for this set, so q_Storey equals q_BH - read q_BH\n');
            end
        end
    end

    % FDR ACROSS MAPS FOR THE NON-GROUP (SIMILARITY PROFILE) BRANCH
    % ---------------------------------------------------------------------
    % The block above corrects the GROUP COMPARISON tables, so it runs only
    % when do_nt_groupcompare is true. A continuous regressor skips the group
    % comparison entirely, which left the similarity profile - a family of ~30
    % one-sample t-tests, one per PET map - reported with no multiplicity
    % control at all.
    %
    % It is not enough to rely on the q column image_similarity_plot prints.
    % That column applies Storey and then clamps q >= p; when pi0 is estimated
    % low the clamp binds on EVERY map and the column collapses to the raw
    % p-values, so a table headed 'q_Storey' is in fact uncorrected. Observed
    % directly in model_2j s6, where q equalled p to four decimals in all rows.
    %
    % Note what these tests are: for each PET map, a one-sample t-test across
    % SUBJECTS of the spatial similarity between that subject's contrast image
    % and the map. They describe the CONTRAST, not any covariate - the design
    % matrix never enters here - so they must not be read as an association
    % with the regressor of interest.
    neurotransmitter_fdr = {};
    if ~do_nt_groupcompare && exist('neurotransmitter_stats','var')
        fprintf('\n\n');
        printhdr('FDR ACROSS NEUROTRANSMITTER MAPS (SIMILARITY PROFILE)');
        fprintf('\n\n');
        neurotransmitter_fdr = cell(1, numel(neurotransmitter_stats));
        for cnt = 1:numel(neurotransmitter_stats)
            Snt = neurotransmitter_stats{cnt};
            if isempty(Snt) || ~isfield(Snt,'p'), continue, end
            pv = Snt(1).p(:);
            ok = ~isnan(pv);
            if ~any(ok)
                fprintf('contrast %d: no usable p-values\n', cnt);
                continue
            end
            [q_st, pi0, info_st] = LaBGAScore_Storey_FDR(pv(ok));
            q_bh = info_st.q_BH(:);
            nm = {};
            if isfield(Snt(1),'networknames'), nm = Snt(1).networknames; end
            neurotransmitter_fdr{cnt} = struct('p',pv(ok),'q_BH',q_bh,'q_Storey',q_st(:), ...
                'pi0',pi0,'storey_reliable',info_st.reliable,'names',{nm});
            fprintf('\ncontrast %d: %d map(s)\n', cnt, sum(ok));
            fprintf('  %d at q_BH < .05, %d at q_Storey < .05 (pi0 = %.3f)\n', ...
                sum(q_bh < .05), sum(q_st < .05), pi0);
            if ~info_st.reliable
                fprintf('  pi0 not identifiable at this m, so q_Storey tracks q_BH - read q_BH\n');
            end
        end
    end

    savefilenamedata_nt = fullfile(resultsdir, ['neurotransmitter_stats_', mygroupnamefield, '_', scaling_string, '_', results_suffix, '.mat']);
    
    if do_nt_groupcompare
        save(savefilenamedata_nt, 'neurotransmitter_stats', 'neurotransmitter_group_stats', 'neurotransmitter_group_tables', 'neurotransmitter_multcomp_group', 'neurotransmitter_group_fdr', '-v7.3');
    else
        save(savefilenamedata_nt, 'neurotransmitter_stats', 'neurotransmitter_fdr', '-v7.3');
    end
        
    fprintf('\nSaved neurotransmitter_stats for %s\n', mygroupnamefield);
    fprintf('\nFilename: %s\n', savefilenamedata_nt);
    
end


if domvpa_reg_cov

    fprintf('\n\n');
    printhdr('SAVING MVPA RESULTS');
    fprintf('\n\n');

    savefilenamedata_mvpa = fullfile(resultsdir, ['mvpa_stats_and_maps_', mygroupnamefield, '_', scaling_string, '_', results_suffix, '.mat']);
    save(savefilenamedata_mvpa, 'mvpa_stats_results', 'mvpa_dats','-v7.3');
    fprintf('\nSaved mvpa_stats_results for %s\n', mygroupnamefield);

    fprintf('\nFilename: %s\n', savefilenamedata_mvpa);
    
end