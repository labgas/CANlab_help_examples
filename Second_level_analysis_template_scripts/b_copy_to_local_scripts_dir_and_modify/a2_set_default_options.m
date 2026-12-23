%% a2_set_default_options.m
%
%
% *USAGE*
%
% * Sets default options used by the core secondlevel scripts included in
%   CANlab_help_examples (LaBGAS fork), organized into one section per
%   script (see below)
% * Automatically called by many other scripts, including
%   a_set_up_paths_always_run_first, so it does not often need to be run
%   standalone
%
%
% *STRUCTURE*
%
% * Each %% section below corresponds to one (or occasionally two) core
%   secondlevel script(s); sections sharing a script pair (e.g.
%   PREP_2_LOAD_IMAGE_DATA_AND_SAVE & PREP_3_CALC_UNIVARIATE_CONTRAST_MAPS_AND_SAVE)
%   indicate that both scripts consume the same set of default options
% * If a section title is capitalized, that script and its options have
%   already been revamped/brought up to date by @lukasvo76; lowercase
%   section titles (z_batch_publish_everything/z_batch_publish_analyses)
%   have not
% * See the corresponding script's own header for what each option does -
%   this file only sets the defaults, it does not document them individually
%
%
% *NOTES*
%
% * Always make a study-specific copy of this script in your code
%   subdataset - do NOT edit the checked-in repo copy!
% * The options below are LaBGAS defaults, but the right choice for any
%   given option will often be study- or model-specific
%
% -------------------------------------------------------------------------
%
% modified by: Lukas Van Oudenhove
%
% date:   Dartmouth, May, 2022
%
% -------------------------------------------------------------------------
%
% a2_set_default_options.m         v7.4
%
% last modified: 2026/12/16
%
%
%% PREP_2_LOAD_IMAGE_DATA_AND_SAVE & PREP_3_CALC_UNIVARIATE_CONTRAST_MAPS_AND_SAVE
% --------------------------------------------------------------------------------

dofullplot = true;                                                  % default true      Can set to false to save time
omit_histograms = false;                                            % default false     Histograms not useful for large samples 
dozipimages = false;                                                % default false     To avoid load on data upload/download when re-running often, true is useful to save space when running final analyses; lukasvo76: changed from original CANlab default
maskname_brain = which('brain_mask_fmriprep20_template_1000.nii');  % default use of brain mask based on fmriprep template 
subjs2exclude_data = {};                                            % default empty     Subjects to be excluded from data objects, for example because of missing session not allowing all contrasts to be calculated, example {'sub-010' 'sub-018'}
docombat = false;                                                   % default false     Run ComBat harmonization on the RAW condition images, before scaling and before contrasts are formed
combat_batch = '';                                                  % default empty     Batch/site labels: name of a column in DAT.BETWEENPERSON.conditions{i} (e.g. 'center'), or an n x 1 vector; required if docombat is true
combat_mod = {};                                                    % default empty     Column names in DAT.BETWEENPERSON.conditions{i} whose effects are PRESERVED, e.g. {'group'}; do NOT include a variable you will subsequently decode - that leaks labels into the features
combat_parametric = true;                                           % default true      Parametric (true) or non-parametric (false) empirical Bayes adjustment
combat_ref_batch = '';                                              % default empty     Batch label to harmonize towards; empty harmonizes to the grand mean rather than to any one site's distribution
docombat_contrasts = false;                                         % default false     Run ComBat on the CONTRAST images in prep_3, after contrasts are formed.
docombat_conditions = false;                                        % default false     Run ComBat on the CONDITION images in prep_3, i.e. on DATA_OBJ/DATA_OBJsc AFTER scaling but BEFORE contrasts are formed. Distinct from docombat, which harmonizes the raw images before scaling, and from docombat_contrasts, which harmonizes the difference. Harmonizing conditions gives ComBat twice the observations and a simpler signal than harmonizing a contrast, where the two halves' site effects have already partly cancelled.
                                                                    %                   Independent of docombat: a model may harmonize conditions, contrasts, both or neither.
                                                                    %                   Harmonizing conditions does NOT harmonize contrasts - contrast variance depends on
                                                                    %                   the between-condition covariance, which condition-level ComBat does not touch.


%% PREP_3A_RUN_SECOND_LEVEL_REGRESSION_AND_SAVE
% -------------------------------------------------------------------------

maskname_glm = which('gm_mask_canlab2023_coarse_fmriprep20_0_20.nii');  % default use of gray matter mask based on canlab 2023 atlas
                                                                        % model-specific maskdir defined in a_set_up_paths_always_run_first script
                                                                        % if you do not want to mask, change to []
                                                                        % if you want to use a custom mask, put it in maskdir and change name here
                                                                        % used in this script only for visualization of unthresholded results
atlasname_glm = 'canlab2024_fine_2mm';                                  % default use of new canlab2024 atlas - leaving blank will use legacy canlab2018 atlas, which is not recommended anymore
                                                                            % if specified, atlas object used for 
                                                                            % 1. defining parcels in parcelwise analysis
                                                                            % 2. labeling regions in both voxelwise and parcelwise analyses
                                                                                %   Two options:
                                                                                %       1. atlas name from load_atlas.m for different atlas than
                                                                                %           canlab_2018 (used if you do not specify this option)
                                                                                %       2. which('xxx.mat') name of .mat file in maskdir, generated by
                                                                                %           https://github.com/labgas/LaBGAScore/blob/main/atlas_mask_tools/LaBGAScore_atlas_binary_mask_from_atlas.m
                                                                                %           this file should contain a 'combined_atlas' var containing
                                                                                %           an atlas object
                                                                                %           USAGE: use this if you want to restrict the parcels to the
                                                                                %               ones included in maskname_glm, or any atlas or a subset thereof  
    % atlas options
    atlas_granularity = 2;                                              % level of granularity of canlab2023 atlas for 
                                                                                % 1. defining parcels in parcelwise analysis
                                                                                % 2. labeling regions in both voxel- and parcelwise analysis
                                                                            % options: 1 = fine (595 parcels), 2 = intermediate (525 parcels), 3 = coarse (264 parcels)
myscaling_glm = 'raw';                                                  % 'raw', 'scaled', or 'scaledcontrasts'; 
                                                                            % 'scaled': use z-scored condition images prior to computing contrasts
                                                                            % 'scaled_contrasts': l2norm contrasts after computing them
design_matrix_type = 'onesample';                                       % 'group', 'custom', or 'onesample'
nuisance_covs = {};                                                     % default empty     Names of DAT.BETWEENPERSON columns to treat as NUISANCE in the second-level design, e.g. {'center_UGOT','center_UM'} for a three-site study with KUL as the reference level. Read by the voxelwise GLM and by the roi GLM. An UNORDERED factor must be dummy-coded here, one column per non-reference level - squeezing k levels into a single numeric column treats them as ordered and spends one df where k-1 are needed.
                                                                            % 'group': use DAT.BETWEENPERSON.group or 
                                                                                % DAT.BETWEENPERSON.contrasts{c}.group;
                                                                                % @lukasvo76: compare groups without controlling for covariates
                                                                            % 'custom': use all columns of table object 
                                                                                % DAT.BETWEENPERSON.contrasts{c};
                                                                                % @lukasvo76: covariates to control for in addition to a group factor
                                                                            % 'onesample': use intercept only
                                                                                % @lukasvo76: no group factor, no covariates -
                                                                                % one sample t-test with robust option
                                                                                % (contrary to c_univariate_contrast_maps.m, which is being deprecated)
dorobust = true;                                                        % robust statistics for voxel-based GLM [true, false] -- default true
dorobfit_parcelwise = false;                                            % true runs robust parcelwise regression (CANlab's robfit_parcelwise() function) rather than voxel-based GLM (CANlab's regress() function)
    % robfit_parcelwise options
    csf_wm_covs = false;                                                    % true adds global wm & csf regressors at second level
    remove_outliers = false;                                                % true removes outlier images/subjects based on mahalanobis distance 
doBayes = true;                                                         % converts t-maps into Bayes Factor maps -- default true
doTFCE = false;                                                         % calculate TFCE maps from fmri_data_object - default false, permutations take a lot of time
    % TFCE analysis options
    % Classic TFCE (Smith & Nichols 2009) via LaBGAScore's
    % group_tfce_from_subject_maps, with a sign-flip (one-sample) or
    % label-exchange (two-sample) permutation null. H, E and connectivity stay
    % at their defaults (2, 0.5, 26); change them by calling that function
    % directly. Results predating the 2026 TFCE overhaul are not comparable.
    perm_n_tfce = 1000;                                                     % number of permutations for TFCE-based stats
    tfce_seed = [];                                                         % default empty (unseeded). Set an integer to PIN the TFCE null so it is reproducible across runs; without it the permutation null differs run to run and reported p-values move.
    tfce_sidedness = 'two';                                                 % 'one' versus 'two'-tailed test for TFCE-based stats
    tfce_tail = 'pos';                                                      % 'pos' or 'neg' if tfce_sidedness = 'one'
    cons2tfce = [];                                                     % vector of contrast indices to run TFCE on, e.g. [5], if you only want it for a
                                                                            % subset. Empty runs TFCE on every contrast. TFCE is the dominant cost of
                                                                            % prep_3a - perm_n_tfce permutations per contrast - so restricting it to the
                                                                            % contrast(s) of interest is often the difference between an overnight job and
                                                                            % a coffee break. c2a skips TFCE reporting for contrasts not in this list.
doroi_analysis = false;                                                 % extract roi averages from condition (beta) or contrast (con) images using atlas objects made by LaBGAScore_atlas_rois_from_atlas.m, AND run inference on them: an omnibus MANOVA across the roi set (Wilks' Lambda -> Rao's F, adjusted for nuisance), then a GLM per roi reported with both q_BH and q_Storey. Extraction and inference are one option: the former doroi_glm switch is retired.
    % roi_analysis options
    % roi_names is COMMENTED OUT on purpose: left active it selects an EXAMPLE
    % set of reward regions that exists in no study's maskdir, so prep_3a's guard
    % rejects it and doroi_analysis cannot run. Commented out, prep_3a uses every
    % roi the model's roi script generated, which is the sensible default. Uncomment
    % and edit ONLY to analyse a subset, and then the names must match the set in
    % this model's maskdir exactly.
%    roi_names = {'amINS_L','amINS_R','ventral_striatum_L','ventral_striatum_R','caudate_L','caudate_R','putamen_L','putamen_R','vmPFC_L','vmPFC_R','hypothalamus','VTA','lOFC_L','lOFC_R','mOFC_L','mOFC_R'}; 
                                                                            % names AND ORDER need to correspond to roiname variables (WITH L AND R ADDED FOR THE BILATERAL ONES) in LaBGAScore_atlas_rois_from_atlas.m which saves atlas objects for each roi in a cell array in secondlevel/modeldir/masks
                                                                            % comment out if you want to use all rois created by the roi script
                                                                            % PREREQUISITE: the roi masks must already exist in THIS model's maskdir
                                                                            % as <roi_modelname>_rois_<roi_set_name>.mat. prep_3a does not create
                                                                            % them - generate them first with LaBGAScore_atlas_rois_from_atlas.m
                                                                            % (LaBGAScore atlas_mask_tools/), run from the root of your
                                                                            % superdataset, using the SAME two names below. roi_modelname is only a
                                                                            % filename prefix: the file is loaded from the maskdir of the model you
                                                                            % are running, so to reuse a set made for another model, copy its .mat
                                                                            % into this model's maskdir.
    roi_modelname = 'bit_rew_m1';
    roi_set_name = 'reward_regions';
    % doroi_glm is RETIRED. Inference on the roi averages (omnibus MANOVA across
    % the set, then a GLM per roi with q_BH and q_Storey) now runs whenever
    % doroi_analysis is true. Setting doroi_glm in a study a2 has no effect.

categorical_covs = {};                                                      % variable name(s) in DAT.BETWEENPERSON.(mygroupnamefield){:} that are
                                                                            % UNORDERED FACTORS and must be dummy-coded into k-1 columns before
                                                                            % entering the design, e.g. {'center'} for a 3-site study. Leaving a
                                                                            % k-level factor in one numeric column treats its levels as ordered
                                                                            % and spends one df where k-1 are needed, so it under-adjusts: this
                                                                            % is what proj_discoverie's model_3a did, with three centres in a
                                                                            % single -1/0/1 column. A dummy-coded column named in nuisance_covs
                                                                            % stays nuisance - the nuisance index is expanded with the columns.
                                                                            % need to correspond to varnames in LaBGAScore_atlas_binary_mask_from_atlas.m, do not comment out
doneurotransmitter_maps = true;                                         % calculate similarity metric with neurotransmitter maps from Hansen et al Nat Neurosci 2022 for each contrast/condition
    % neurotransmitter map options
    neurotransmitter_maps_metric = 'cosine_similarity';                     % 'cosine_similarity', or 'correlation'
domvpa_reg_cov = false;                                                 % run MVPA regression model to predict covariate levels from (between-subject) brain data using CANlab's predict() function
    % mvpa_reg_covariate options
    %
    % THE DEFAULTS BELOW ARE A RECOMMENDED SET, NOT INDEPENDENT KNOBS. They are
    % proj_discoverie model_2k's tuned_nested configuration (s6c1t), the
    % best-performing of the three engines on that model, and prep_3a's header
    % documents the set under 'THE RECOMMENDED CONFIGURATION'. Three couplings are
    % worth knowing before changing one value: lassopcr goes WITH the lasso_num
    % grid (cv_pcr has nothing for it to tune), 'strata' goes WITH
    % cv_strata_mvpa_reg_cov (tuned_nested errors without it), and the two seeds
    % are deliberately DISTINCT. Start here; deviate on purpose.
    %
    % ENGINE FIRST. mvpa_engine decides which of the options below are actually
    % READ: each engine silently ignores the others' options, so a wrong one looks
    % like it worked and changes nothing. Everything down to nperm_mvpa_reg_cov is
    % shared, grid/inner_k/tuned_seed belong to tuned_nested, and nboot/nstab
    % belong to predictive_model.
    %
    % THE ONE VALUE YOU MUST SUPPLY is cv_strata_mvpa_reg_cov further down: which
    % design column carries the structure is a study decision with no generic
    % default, and tuned_nested errors rather than guessing.
    mvpa_engine = 'tuned_nested';                                           % 'tuned_nested' (default), 'predictive_model' or 'legacy'.
                                                                            % tuned_nested runs an inner grid search on the TRAINING rows
                                                                            % only, with the inner splitter rebuilt from the training
                                                                            % subset of the strata - the nesting CanlabCore's tutorials
                                                                            % teach. Measured on proj_discoverie model_2k immune_PC1,
                                                                            % same outer folds: tuned_nested +0.1812, predictive_model
                                                                            % +0.0158, legacy +0.0158. The gap is the inner-CV design,
                                                                            % not the algorithm. 'legacy' is kept for reproducing
                                                                            % existing results.
                                                                            % READ BY c2a TOO, which must bootstrap the weight map of
                                                                            % whichever engine prep_3a fitted. tuned_nested and
                                                                            % predictive_model share c2a's path there: both bootstrap the
                                                                            % object prep_3a saved on mvpa_stats.pm. Set it ONCE, here.
                                                                            % NOTE tuned_nested REQUIRES cv_strata_mvpa_reg_cov below;
                                                                            % with it empty the script errors rather than fitting
                                                                            % untuned. That column is a study decision - there is no
                                                                            % generic default for which one carries the structure.
    grid_mvpa_reg_cov = struct('lasso_num', 1:12);                          % tuned_nested only. Hyperparameter grid; the default is the
                                                                            % PATH STEP, which is what the tutorials tune (NOT
                                                                            % 'estimateparam'). THE FIELD NAME MUST MATCH
                                                                            % algorithm_mvpa_reg_cov - see the list there. ONE FIELD ONLY:
                                                                            % with two, only the first is tuned and a warning fires.
    inner_k_mvpa_reg_cov = 4;                                               % tuned_nested only. Inner fold count, chosen INDEPENDENTLY
                                                                            % of nfolds_mvpa_reg_cov on purpose.
    tuned_seed_mvpa_reg_cov = 20260925;                                     % INNER folds (tuned_nested only). DISTINCT from cv_seed on
                                                                            % purpose: one value driving both cannot reproduce a run that
                                                                            % used two. Empty falls back to cv_seed_mvpa_reg_cov.
    nboot_mvpa_reg_cov = 0;                                                 % predictive_model only. Bootstrap samples for the weight
                                                                            % map, 0 = skip. Answers "is this voxel's weight reliably
                                                                            % non-zero?". DIFFERENT from dobootstrap_mvpa_reg_cov further
                                                                            % down, which is the legacy display-time bootstrap.
    nstab_mvpa_reg_cov = 0;                                                 % predictive_model only. prep_3a: resamples for STABILITY SELECTION (c2a: bootstrap columns used, 0 = all; on/off there is dostabilityselection_mvpa_reg_cov),
                                                                            % 0 = skip. Answers "is this voxel reliably among the top-k
                                                                            % |weights|?" - an ALTERNATIVE to the bootstrap z/p, not a
                                                                            % duplicate of it.
    domask_mvpa_reg_cov = true;                                             % default true. MASK THE FEATURES with maskname_glm before fitting.
                                                                            % prep_3a builds the MVPA design from the UNMASKED cat_obj; the univariate
                                                                            % branch masks only the STATISTIC IMAGE, after fitting, which is correct
                                                                            % there because each voxel's test is independent - restricting the map
                                                                            % afterwards leaves every surviving statistic identical. MVPA IS DIFFERENT:
                                                                            % lasso-PCR and friends decompose over every included voxel, so out-of-mask
                                                                            % voxels shape the components, the weights and the cross-validated
                                                                            % prediction, and no post-hoc mask undoes that. Measured on proj_discoverie
                                                                            % model_2k: 235807 voxels unmasked vs 149154 in the canlab2023 grey-matter
                                                                            % mask, i.e. 36.7%% of the features were white matter, CSF and edge.
                                                                            % Set false only to reproduce a result predating this option.
    algorithm_mvpa_reg_cov = 'cv_lassopcr';                                 % default cv_lassopcr, matching the reference configuration, and the
                                                                            % only algorithm exercised on real data so far.
                                                                            % CHANGE THIS AND YOU MUST CHANGE grid_mvpa_reg_cov WITH IT - the
                                                                            % grid's field name has to be a hyperparameter that algorithm
                                                                            % accepts, under exactly that name:
                                                                            %     'cv_lassopcr' -> lasso_num          (default)
                                                                            %     'cv_pcr'      -> numcomponents
                                                                            %     'linear_svr' / 'lasso' / 'ridge' -> Lambda
                                                                            %     'svr'         -> BoxConstraint / Epsilon / KernelScale,
                                                                            %                      linear kernel only
                                                                            % REFUSED by tuned_nested, up front: tree_regressor,
                                                                            % rf_regressor, nnet_regressor, gp - none gives one weight per
                                                                            % voxel, so there is no map to build or bootstrap.
                                                                            % 'legacy' is different: it takes any predict() algorithm and
                                                                            % reads none of the grid options.
                                                                            % prep_3a's header has the measurements and the pcr/lasso_num trap.
    holdout_set_method_mvpa_reg_cov = 'strata';                             % default 'strata', matching the reference configuration. The
                                                                            % other two ('no_group', 'group') cannot balance folds on a
                                                                            % design column, which is what a CONTINUOUS outcome with
                                                                            % structure (scanning site, cohort) needs. REQUIRES
                                                                            % cv_strata_mvpa_reg_cov below.
                                                                                % 'group': use DAT.BETWEENPERSON.group or 
                                                                                    % DAT.BETWEENPERSON.contrasts{c}.group;
                                                                                    % @lukasvo76: balances holdout sets over groups
                                                                                % 'no_group'
                                                                                    % @lukasvo76: no group factor, stratifies by
                                                                                    % subject (i.e.leave whole subject out) since data is purely between-subject
    nfolds_mvpa_reg_cov = 5;                                                % default 5; number of cross-validation folds for kfold
    zscore_outcome_mvpa_reg_cov = false;                                    % default false; zscores behavioral outcome variable (fmri_dat.Y) prior to fitting models
    cv_seed_mvpa_reg_cov = 20260923;                                        % OUTER folds. A FIXED default, not empty: unseeded, the fold
                                                                            % split and therefore pred_outcome_r change on every run, which
                                                                            % is the wrong default for anything reportable. The value is
                                                                            % arbitrary - it is the reference configuration's - so change it
                                                                            % deliberately rather than by accident.
    cv_strata_mvpa_reg_cov = {};                                            % default empty. Names of columns in DAT.BETWEENPERSON.(mygroupnamefield){c} to
                                                                            % balance the CV folds on, e.g. {'center'}. Used when
                                                                            % holdout_set_method_mvpa_reg_cov = 'strata'. The other two methods stratify on
                                                                            % nothing ('no_group') or on a grouping factor ('group'); neither can balance a
                                                                            % continuous-outcome analysis on site.
    nperm_mvpa_reg_cov = 0;                                                 % default 0 = NO significance test. predict() returns pred_outcome_r, mse, rmse and
                                                                            % meanabserr and NOTHING inferential - there is no p-value anywhere in its output.
                                                                            % Set >0 (1000 for screening, 5000+ to report) to permute the outcome and rebuild
                                                                            % the null by re-running the whole CV loop each time. EXPENSIVE: cost is
                                                                            % nperm x one full cross-validation.
    parallel_perm_mvpa_reg_cov = true;                                      % default true; run the permutations over a parfor. Turn off to debug.
    numcomponents_mvpa_reg_cov = [];                                        % default empty. Component cap forwarded to predict(). OPTIONAL for cv_pcr and
                                                                            % cv_lassopcr; MANDATORY for cv_pls, which prep_3a refuses to run without it.
                                                                            % predict()'s cv_pls calls plsregress with no ncomp and MATLAB then uses the
                                                                            % maximum, min(n-1,p) - no regularisation at all, and chance performance.
                                                                            % Measured: regularised PLS matches cv_pcr from 3 components up (r = 0.73),
                                                                            % the unregularised default gives r = -0.12 on the same data.

    
%% C2A_SECOND_LEVEL_REGRESSION
% -------------------------------------------------------------------------

% NOTE: the first option also applies to c_univariate_contrast_maps_ scripts, but the
% use of c2a_second_level_regression is preferred since it has more
% flexible options for scaling, design specification, and regression method

% GLM OPTIONS
% -----------
save_figures_glm = false;                                       % true saves .svg files of all figures generated by c2a_second_level_regression.m (slow, takes up space) % added by @lukasvo76 May 2022
q_threshold_glm = .05;                                          % threshold for FDR-corrected display items
                                                                % NOTE: only .05 implemented for parcelwise analysis, will be checked in script, warning about switching to default will be shown
p_threshold_glm = .005;                                         % threshold for uncorrected display items
k_threshold_glm = 50;                                           % extent threshold for both corrected and uncorrected display items
k_threshold_tfce = 0;                                           % extent threshold for the TFCE display items. Deliberately NOT k_threshold_glm:
                                                                    % TFCE already integrates cluster extent into the statistic, so a further extent
                                                                    % filter counts extent twice, and max-statistic FWE already controls familywise
                                                                    % error across the whole volume - which is what an extent threshold is usually
                                                                    % brought in to approximate. 0 = no extent filter.
tfce_correction = 'fwe';                                        % 'fwe' (default) or 'fdr': which multiple-comparisons correction to report for
                                                                    % the TFCE maps. Both thresholded maps are saved either way; only the reported
                                                                    % one gets montages and region tables.
p_threshold_fwe = .05;                                          % threshold for the FWE-corrected TFCE p-values. These are already corrected, so
                                                                    % the threshold is applied uncorrected - running FDR on top of max-statistic
                                                                    % FWE p-values would correct twice.
dotables_tfce_unc = false;                                      % true also prints region tables for the UNCORRECTED TFCE map. Off by default:
                                                                    % the uncorrected TFCE map is shown for context, and tabling it invites
                                                                    % reporting results that did not survive correction.
max_regioncenters_montage = 21;                                 % show 'regioncenters' montages only when a result has FEWER than this many regions.
                                                                    % These montages put one titled panel per region on a single figure, so they stop
                                                                    % being readable - and stop being quick to render - once there are many. Shared by
                                                                    % c2a_second_level_regression, c2_SVM_contrasts_masked and
                                                                    % c2g_run_multivariate_mediation_single_trial, each of which also defaults it to 21
                                                                    % if it is not set here.
BF_threshold_glm = 10;                                          % threshold for Bayes Factor maps, |BF| > 10 indicates strong evidence in favour of H1 (positive value) or H0 (negative value) - maps are 2*ln(BF10) from LaBGAScore_bf_regression (prep_3a v9.6+), see its help

% MVPA OPTIONS
% ------------
dobootstrap_mvpa_reg_cov = false;                                % default false                bootstrapping; takes a lot of time, hence only use true for final analysis, since this takes a lot of time, especially if boot_n is set to 10k samples
    % mvpa bootstrapping options
    boot_n_mvpa_reg_cov = 5000;                                      % default 5000                 number of bootstrap samples, reduce number for quick results, increase to 10k for publication
    boot_seed_mvpa_reg_cov = 20261215;                               % default 20261215             'tuned_nested'/'predictive_model' engines: seed of the c2a bootstrap and stability resamples, set on the saved object (overrides its random_state); [] = keep the object's own (unseeded = different on every run). Needs CanlabCore b531ca83+, checked in c2a
    dostabilityselection_mvpa_reg_cov = 'auto';                      % default 'auto'               'tuned_nested'/'predictive_model' engines: stability selection from the c2a bootstrap weights only when the bootstrap COLLAPSES (> 50% of voxels at the p floor 2/(nboot+1)); true = always, false = never
    parallelstr_mvpa_reg_cov = 'noparallel';                         % default 'noparallel'         'parallel', use parallel processing for bootstrapping, which is faster, but sometimes fails due to memory issues
    cons2boot_mvpa_reg_cov = [];                                     % default empty                bootstrap all conditions/contrasts in DAT.contrasts/conditions; specify indices for contrasts or conditions to bootstrap if you want to bootstrap a subset
    % mvpa thresholding options
    q_threshold_mvpa_reg_cov = .05;                                  % default .05                  threshold for FDR-corrected display items
    k_threshold_mvpa_reg_cov = 50;                                   % default 50                   extent threshold for FDR-corrected display items


%% C2I_DICE_CONJUNCTION
% -------------------------------------------------------------------------
% Signed Dice and conjunction of two voxel-wise t-maps over a range of thresholds
% (LaBGAScore_dice_conjunction). Also uses myscaling_glm, maskname_glm, dorobust,
% doTFCE, perm_n_tfce, tfce_seed, tfce_sidedness from the prep_3a section above.

dc_mode = 'within_groups';                                      % 'within_groups': the contrast within each of two groups of THIS model, from one
                                                                    % cell-means GLM with dc_covs centred at the whole-sample mean (TFCE per group if doTFCE);
                                                                    % 'vs_reference': two groups each against dc_ref_level (shared reference group), conjunction only
                                                                    % 'two_results': image dc_image_idx(k) of regression_stats_results{c}.t in dc_results_files{k}
dc_cons = [];                                                   % contrast indices to run; [] = all
dc_group_var = 'group';                                         % within_groups: column of DAT.BETWEENPERSON.contrasts{c} with the group code
dc_group_levels = [1 -1];                                       % within_groups: the two group codes
dc_group_labels = {'group +1','group -1'};                      % within_groups: their names
dc_ref_level = [];                                              % vs_reference: code of the reference group in dc_group_var (e.g. 0 for HC)
dc_ref_label = 'reference';                                     % vs_reference: its name
dc_covs = {};                                                   % within_groups / vs_reference: covariates, centred at the WHOLE-SAMPLE mean so both group maps share one reference point; usually = nuisance_covs
dc_results_files = {};                                          % two_results: {file1, file2}, full paths of prep_3a results files
dc_image_idx = [1 1];                                           % two_results: image index in regression_stats_results{c}.t of each file
dc_labels = {'map 1','map 2'};                                  % two_results: names of the two maps
dc_p_unc = [.05 .01 .005 .001];                                 % uncorrected p thresholds (two-sided p of the t-maps, strict <)
dc_q_fdr = .05;                                                 % FDR q levels (Benjamini-Hochberg over the masked voxels, per map)
dc_p_fwe = [.05 .01];                                           % TFCE p_FWE thresholds, used when TFCE is available
dc_prop = [.01 .05 .10];                                        % proportional thresholds: top fraction of voxels by |t| in EACH map. Same voxel count in both,
                                                                    % so Dice does not depend on the maps' power (e.g. unequal group sizes)
dc_report = {'fdr', .05; 'fwe', .05};                           % thresholds that get conjunction montages, region tables and NIfTIs
dc_suffix = '';                                                 % added to the output names
dc_outdir = '';                                                 % where outputs go; '' = resultsdir


%% PREP_3C_RUN_SVMs_ON_CONTRASTS_MASKED
% -------------------------------------------------------------------------

ml_method_svm = 'predictive_model';                                             % 'predictive_model' (default since prep_3c v9.0), 'oofmridataobj', or 'predict'
                                                                                    % 'predictive_model':
                                                                                        % within-subject linear SVM (svm_contrasts_predictive_model.m):
                                                                                        % subject-grouped folds, forced-choice accuracy, permutation test
                                                                                        % of the whole procedure; bootstrap and stability selection run in c2
                                                                                        % benchmarked on proj_eBPT_Yoni model_1 (2026-12-18), see the fork README
                                                                                    % legacy engines, kept for reproducing older results:
                                                                                    % 'oofmridataobj':
                                                                                        % use @bogpetre's object-oriented method
                                                                                        % https://github.com/canlab/ooFmriDataObjML
                                                                                    % 'predict'
                                                                                        % use CANlab's predict function
                                                                                        % https://github.com/canlab/CanlabCore/blob/master/CanlabCore/%40fmri_data/predict.m
holdout_set_method_svm = 'onesample';                                           % 'group', or 'onesample'
                                                                                    % 'group': use DAT.BETWEENPERSON.group or 
                                                                                        % DAT.BETWEENPERSON.contrasts{c}.group;
                                                                                        % @lukasvo76: balances holdout sets over groups
                                                                                    % 'onesample': use subject id only
                                                                                        % @lukasvo76: no group factor, stratifies by
                                                                                        % subject (i.e. leave whole subject out)
holdout_set_type_svm = 'kfold';                                                 % 'kfold', 'leave_one_subject_out'      holdout set for cross-validation - the latter is not recommended
    nfolds_svm = 5;                                                                 % default 5                             number of cross-validation folds for kfold
    inner_k_svm = 4;                                                                % default 4                             predictive_model: inner folds for nested C tuning
tune_C_svm = 'auto';                                                            % default 'auto'                        predictive_model: C = 1 in outer folds whose training images are separable at C = 1 (whole brain: always), else nested CV; true always tunes; false fixes C = 1
                                                                                    % no difference with whole-brain masks (separable images), +2 points on average
                                                                                    % with 500-2000 voxel masks, at ~11x the cost of one fit
repeat_folds_svm = 10;                                                          % default 10                            predictive_model: outer CV repeats with different fold seeds; decision values averaged, permutation test of the whole repeated procedure
cv_seed_svm = 20261218;                                                         % integer                               predictive_model: seed for folds and permutations
nperm_svm = 1000;                                                               % default 1000, 5000 for publication    predictive_model: permutations (within-subject label swaps); 0 skips the test
maskname_svm = which('gm_mask_canlab2023_coarse_fmriprep20_0_20.nii');          % default use of gray matter mask based on canlab 2023 atlas
                                                                                    % model-specific maskdir defined in a_set_up_paths_always_run_first script
                                                                                    % if you do not want to mask, change to []
                                                                                    % if you want to use a custom mask, put it in maskdir and change name here
                                                                                    % used in this script only for visualization of unthresholded results
myscaling_svm = 'raw';                                                          % 'raw','subjectnorm','imagenorm','zscoreimages','zscorevoxels'
                                                                                    % subjectnorm: normalize_each_subject_by_l2norm; normalizes images for each subject by L2 norm of Condition 1 image; can help with numerical scaling and inter-subject scaling diffs
                                                                                    % imagenorm: normalize_images_by_l2norm; normalizes each image separately, not each subject/pair
                                                                                    % zscoreimages: Z-score each input image, removing image mean and forcing std to 1. Removes overall effects of image intensity and scale. Can be useful across studies but also removes information. Use judiciously. lukasvo76: corresponds to 'scaled' in myscaling_glm option in prep_3a
                                                                                    % zscorevoxels: Z-score each voxel across images
dosavesvmstats = true;                                                          % default true                          save statistics and weight map objects for SVM contrasts
save_figures_svm_unthresh = false;                                              % default false                         saves .svg files of all figures generated by script, set to true if you do not publish this script (recommended when you bootstrap and/or run searchlight analysis)
dobootstrap_svm = false;                                                        % predictive_model: bootstrap runs in c2 on the model prep_3c saved; legacy engines: in prep_3c
                                                                                % default false                         only use true for final analysis, since this takes a lot of time, especially if boot_n is set to the default 5k samples
    boot_n_svm = 5000;                                                              % default 5000                          number of bootstrap samples, reduce number for quick results
    cons2boot_svm = [];                                                             % default empty                         bootstrap all contrasts in DAT.contrasts; specify indices for contrasts to bootstrap if you want to bootstrap a subset
dostabilityselection_svm = 'auto';                                               % predictive_model: from the bootstrap weights in c2 (options stab_* below); legacy engines: options below
                                                                                 % default 'auto'                       predictive_model: run only when the bootstrap COLLAPSES (> 50% of voxels at the p floor 2/(boot_n_svm+1)), where the FDR map cannot rank voxels; true = always, false = never
                                                                                 %                                      legacy engines: only for true, and only for the final analysis, since this may take a lot of time
   boot_n_ss_svm = 500;                                                             % default 500                           should be enough for determining top weights % across bootstrap samples
   cons2ss_svm = [];                                                                % default empty                         stability selection on all contrasts in DAT.contrasts; specify contrast indices if you want to restrict to a subset
   k_ss_svm = 2000;                                                                 % default 2000                          top-k voxels by |w| per bootstrap
   threshold_ss_svm = 0.6;                                                          % default 0.6                           "stable" if selected in >= x% of boots
parallelstr_svm = 'parallel';                                                   % default 'parallel'; predictive_model: parallel permutations
                                                                                % legacy engines:                  'parallel', use parallel processing for bootstrapping, which is faster, but sometimes fails due to memory issues
dosearchlight_svm = false;                                                          % default false                     perform searchlight analysis; predictive_model engine: svm_contrasts_searchlight (ridge on paired differences, leave one subject out, nperm_svm sign-flip permutations, TFCE and voxel-level FWE), < 1 min per contrast on 32 workers
    searchlight_radius_svm = 3;                                                     % default 3                             radius for searchlight sphere, in voxels
    cons2searchlight_svm = [];                                                      % default empty                         run searchlight on all contrasts in DAT.contrasts; specify indices for contrasts to perform a searchlight analysis on if you only want to do this in a subset
    searchlight_alpha_svm = 1;                                                      % default 1                             predictive_model engine: ridge penalty, lambda = alpha * mean squared norm of the paired differences in the sphere
    searchlight_cv_svm = 'loso';                                                    % 'loso' (default) or 'kfold'          predictive_model engine: leave one subject out, or the whole-brain model's folds (repeat 1); exact either way, k-fold ~4x slower


%% C2_SVM_CONTRASTS_MASKED
% -------------------------------------------------------------------------

save_figures_svm = false;                                       % default false                         true saves .svg files of all figures generated by this script (slow, takes up space, typically not needed if you publish this script)
q_threshold_svm = .05;                                          % threshold for FDR-corrected display items
p_threshold_svm = .005;                                         % threshold for uncorrected display items
k_threshold_svm = 50;                                           % extent threshold for both corrected and uncorrected display items
tfce_correction_svm = 'fwe';                                    % 'fwe' (default) or 'fdr': correction of the searchlight TFCE map that c2 reports (predictive_model engine), as tfce_correction for c2a; FWE is primary
boot_seed_svm = [];                                             % predictive_model: bootstrap seed, empty = cv_seed_svm
stab_threshold_svm = 0.9;                                       % predictive_model: selection frequency for "stable" (> 0.5)
stab_EV_svm = 1;                                                % predictive_model: target expected number of false selections E(V); 1 is a familywise-type budget, far stricter than FDR q < .05 on a dense SVM map (eBPT model_1: 46/0/13 stable vs 4108/1232/1547 FDR voxels), see the README
stab_k_svm = [];                                                % predictive_model: top-k voxels by |w| per resample; empty derives k from the two above
                                                                    % (Meinshausen & Buhlmann 2010: k = sqrt((2*pi - 1) * p * E(V)))
atlasname_svm = {};                                             % atlas object used for labeling regions
                                                                    %   Two options
                                                                    %       1. atlas name from load_atlas.m for different atlas than
                                                                    %           default canlab_2018 (used if you do not specify this option)
                                                                    %       2. which('xxx.mat') name of .mat file in maskdir, generated by
                                                                    %           https://github.com/labgas/LaBGAScore/blob/main/atlas_mask_tools/LaBGAScore_atlas_binary_mask_from_atlas.m
                                                                    %           this file should contain a 'combined_atlas' var containing
                                                                    %           an atlas object, typically corresponding to your mask


%% PREP_3D_RUN_SVM_BETWEENPERSON_CONTRASTS & C2B_SVM_BETWEENPERSON_CONTRASTS
% -------------------------------------------------------------------------
% between-person SVM (group +1 vs -1 from DAT.BETWEENPERSON), v9.0 (2026-12-21);
% see the headers of both scripts and svm_betweenperson_predictive_model

mygroupnamefield_svm_between = 'contrasts';                        % 'contrasts' (DATA_OBJ_CON*) or 'conditions' (DATA_OBJ/DATA_OBJsc; replaces prep_3e)
cons2svm_between = [];                                              % indices of contrasts/conditions to classify, [] = all
groupvar_svm_between = 'group';                                    % column of DAT.BETWEENPERSON.(field){c}; falls back to DAT.BETWEENPERSON.group
myscaling_svm_between = 'raw';                                     % 'raw', 'scaled' (z-scored conditions), 'scaled_contrasts' (l2norm, contrasts only) or 'zscorevoxels' (voxels z-scored across subjects, label-blind)
maskname_svm_between = maskname_svm;                               % mask for the features
tune_C_svm_between = 'auto';                                       % C = 1 in outer folds whose training subjects are separable at C = 1, else nested C (inner criterion AUC); true = always nested; false = C 1
    inner_k_svm_between = 4;
nfolds_svm_between = 5;                                            % outer folds, stratified on group
repeat_folds_svm_between = 10;                                     % outer CV repeats: decision values averaged over fold splits, permutation test of the whole repeated procedure
cv_seed_svm_between = 20261221;
balance_svm_between = true;                                        % classes weighted equally in the SVM loss ('Prior','uniform')
nperm_svm_between = 1000;                                          % whole-procedure permutations within folds; 1000 for exploring, 5000 for publication
cv_strata_svm_between = {};                                        % columns of DAT.BETWEENPERSON.(field){c} to balance across folds in addition to group, e.g. {'site'}
covs_svm_between = {};                                             % columns regressed out of the images IN-FOLD (training subjects only); text/categorical columns are factors
folds_var_svm_between = '';                                        % column defining the outer folds (leave-one-site-out); sets repeat_folds_svm_between to 1
parallelstr_svm_between = 'parallel';
dosearchlight_svm_between = false;                                  % ridge searchlight, closed-form CV on the same folds, TFCE + FWE
    searchlight_radius_svm_between = 3;                            % voxels
    searchlight_alpha_svm_between = 1;
dosave_svm_between = true;
save_figures_svm_between = false;
dobootstrap_svm_between = true;                                    % c2b: bootstrap of the full-data weight map
    boot_n_svm_between = 5000;
dostabilityselection_svm_between = 'auto';                         % c2b: only when the bootstrap collapses (> 50% of voxels at the p floor); true/false
    stab_threshold_svm_between = 0.9;
    stab_EV_svm_between = 1;
q_threshold_svm_between = .05;                                     % c2b: FDR q, bootstrap map
p_threshold_svm_between = .001;                                    % c2b: uncorrected p, bootstrap map
k_threshold_svm_between = 10;                                      % c2b: extent, all maps
tfce_correction_svm_between = 'fwe';                               % c2b: 'fwe' (default) or 'fdr', searchlight TFCE map, as tfce_correction_svm
atlasname_svm_between = atlasname_svm;                             % c2b: region labels


%% PREP_3F_CREATE_ST_OBJECT (prep_3f v4.0)
% -------------------------------------------------------------------------

cons2exclude_dat_st = {};                                                       % default empty                         include all single-trial conditions; cell array of condition names to exclude
behav_outcome_dat_st = 'rating';                                                % outcome column: in the events.tsv files (ratings_source_dat_st = 'events'), or in DAT.BEHAVIOR.behavioral_st_data_table ('phenotype')
ratings_source_dat_st = 'events';                                               % default 'events'                      'events': BIDS events.tsv per run, trials matched on run + condition + onset; 'phenotype': DAT.BEHAVIOR.behavioral_st_data_table
events_filepattern_dat_st = '*_events.tsv';                                     % default '*_events.tsv'                events files in the subject's func folder(s), one per run
events_rating_row_dat_st = 'same';                                              % default 'same'                        the outcome is on the trial's own events row; see the prep_3f header for the alternatives
baseline_conds_dat_st = {};                                                     % default {}                            conditions not modelled as single trials, e.g. {'baseline'}: adds <outcome>_baseline_mean and <outcome>_minus_baseline per trial
subj_identifier_dat_st = 'participant_id';                                      % subject id column of DAT.BEHAVIOR.behavioral_data_table
cond_identifier_dat_st = 'trial_type';                                          % condition column in events.tsv
% group_identifier_dat_st = 'group';                                            % group column of DAT.BEHAVIOR.behavioral_data_table, added per trial; leave commented out if you don't have groups
vif_threshold_dat_st = 4;                                                       % default 4                             trials with vif >= this are excluded
onset_tolerance_dat_st = 0.05;                                                  % default 0.05                          seconds; onset tolerance when matching a regressor to its events row


%% PREP_3G_CREATE_FMRI_DATA_RUNWISE_CONTRAST_OBJECT
% -------------------------------------------------------------------------

phenofile_dat_rw = 'Phenotype_long.csv';        % name of phenotype file in BIDS subdataset
cons2include_dat_rw = {'stress','control'};     % cell array of (maximum 2) condition names to include (as they appear in DSGN/DAT.conditions as well as SPM.Vbeta.descrip), separated by commas (or blanks)
behav_outcome_dat_rw = 'NA_sum';                % name of outcome variable in phenotype file
subj_identifier_dat_rw = 'PPID';                % name of subject identifier variable in phenotype file
run_included_dat_rw = 'run_included';           % name of index variable in phenotype file identifying runs for which imaging data have been excluded during QC
% group_identifier_dat_rw = 'comorbid';           % name of group identifier variable in phenotype file; leave commented out if you don't have groups


%% C2F_RUN_MVPA_REGRESSION_ST (c2f v7.1)
% -------------------------------------------------------------------------

% GENERAL OPTIONS
%----------------
ml_method_mvpa_reg_st = 'predictive_model';                                     % 'predictive_model' (default, mvpa_st_predictive_model engine) or 'predict' (legacy fmri_data/predict, as v6.2)
algorithm_mvpa_reg_st = 'lassopcr';                                             % engine: 'lassopcr' (default) or 'pcr' (the only two; see VALIDATION.md, Single-trial regression)
holdout_set_method_mvpa_reg_st = 'onesample';                                   % 'onesample': outer folds over subjects; 'group': also balanced over the trial table's group column. A subject's trials are never split
nfolds_mvpa_reg_st = 10;                                                        % default 10            outer folds over subjects
inner_k_mvpa_reg_st = 4;                                                        % default 4             inner folds over the training subjects (tuning)
grid_mvpa_reg_st = [];                                                          % default [] = engine grid of lasso path steps / numbers of components
tune_metric_mvpa_reg_st = 'r';                                                  % default 'r'; or 'mse'
covariates_mvpa_reg_st = {};                                                    % default {}            trial-table columns partialled out inside every fold, e.g. {'condition'} for the stimulus level
covariate_mode_mvpa_reg_st = 'both';                                            % default 'both' (images and outcome) or 'Y' (outcome only)
outcome_column_mvpa_reg_st = '';                                                % default '' (fmri_dat.Y); another numeric trial-table column as outcome, e.g. '<outcome>_minus_baseline'
group_subset_mvpa_reg_st = [];                                                  % default [] (all trials); a value of the group column: keep only that group's trials (use 'onesample' folds)
cv_seed_mvpa_reg_st = 20261222;                                                 % seed of the folds
zscore_outcome_mvpa_reg_st = false;                                             % default false         z-scores the outcome over all trials prior to fitting
maskname_mvpa_reg_st = which('gm_mask_canlab2023_coarse_fmriprep20_0_20.nii');  % default gray matter mask based on canlab 2023 atlas; resampled to the data without erosion
myscaling_mvpa_reg_st = 'raw';                                                  % 'raw', 'centerimages', 'zscoreimages', 'l2normimages', 'zscorevoxels'

% STATISTICS AND RESULTS VISUALIZATION OPTIONS
%---------------------------------------------
doperm_mvpa_reg_st = false;                                                     % default false         permutation test of the whole nested procedure; minutes with the engine
    perm_n_mvpa_reg_st = 5000;                                                  % permutations per scheme; 1000 for a quick look, 5000 for publication
    perm_schemes_mvpa_reg_st = {'two_level','within','between'};                % overall r, within-subject r, between-subject r
    perm_seed_mvpa_reg_st = 20261223;                                           %
dobootstrap_mvpa_reg_st = false;                                                % default false         bootstrap of the voxel weights, resampling subjects; most of the run time
    boot_n_mvpa_reg_st = 5000;                                                  %
    boot_seed_mvpa_reg_st = 20261224;                                           %
    dostabilityselection_mvpa_reg_st = 'auto';                                  % 'auto': shown when > 50% of voxels sit at the bootstrap p floor; true/false force it
dosourcerecon_mvpa_reg_st = false;                                              % source reconstruction / structure coefficients (Haufe et al. 2014)
q_threshold_mvpa_reg_st = .05;                                                  % FDR threshold for display items
p_threshold_mvpa_reg_st = .005;                                                 % uncorrected threshold for display items
k_threshold_mvpa_reg_st = 50;                                                   % extent threshold for display items
save_figures_mvpa_reg_st = false;                                               %
dosavemvparegstats = true;                                                      % save statistics and weight map objects

domultilevel_mvpa_reg_st = false;                                               % legacy multilevel models, 'predict' only - WORK IN PROGRESS


%% C2G_RUN_MEDIATION_ST (c2g v3.1)
% -------------------------------------------------------------------------

% GENERAL OPTIONS
%----------------

save_figures_pdm = false;                                                       % default false                     true saves .svg files of all figures (slow, takes up space)
zscore_outcome_pdm = false;                                                     % default false                     zscores behavioral outcome variable (fmri_dat.Y) prior to fitting models
maskname_pdm = which('gm_mask_canlab2023_coarse_fmriprep20_0_20.nii');          % default use of gray matter mask based on canlab 2023 atlas
myscaling_pdm = 'raw';                                                          % 'raw', 'centerimages', 'zscoreimages', 'l2normimages', 'zscorevoxels'
contrasts_pdm = [];                                                             % default []: two-condition contrasts from DAT.contrasts; or one row per treatment X, {name, {conditions}, [X values]}, e.g.
                                                                                %   {'cond A vs cond B', {'condA','condB'}, [1 -1]; 'A-B-C linear', {'condA','condB','condC'}, [-1 0 1]}

% STATISTICS AND RESULTS VISUALIZATION OPTIONS
%---------------------------------------------
nPDM = 10;                                                                      % default 10                        number of PDMs to retain, chances are very low that meaningful variance is explained by PDM # > 10
dobootstrap_pdm = false;                                                        % default false                     bootstrapping; takes a lot of time, hence only use true for final analysis, since this takes a lot of time, especially if boot_n is set to 10k samples
    boot_n_pdm = 5000;                                                              % default 5000                      number of bootstrap samples, reduce number for quick results, increase to 10k for publication
    k_threshold_pdm = 50;                                                           % default 10                        extent threshold for bootstrapped fdr-corrected results
dosourcerecon_pdm = false;                                                      % default false                     source reconstruction/"structure coefficients", i.e. regressing each voxel's activity onto yhat - see Haufe et al NeuroImage 2014
dosavepdmstats = true;                                                          % see saving options above


%% C2H_RUN_MEDIATION_BETWEENPERSON (c2h v1.2)
% -------------------------------------------------------------------------
% X = group (DAT.BETWEENPERSON.group), M = the subject's contrast image, Y = a between-person outcome.
% Own option names (_pdm_bp), so a study can run c2g and c2h with different settings.

behav_outcome_pdm_bp = '';                                                      % REQUIRED in the study copy: Y, from DAT.BETWEENPERSON.contrasts{c}, DAT.BETWEENPERSON, or BIDS/phenotype.csv (see the c2h header)
myscaling_pdm_bp = 'scaled';                                                    % 'raw', 'scaled' or 'scaled_contrasts'; match myscaling_glm, so the PDM runs on the images the GLM ran on
maskname_pdm_bp = maskname_glm;                                                 % the mediator is masked BEFORE the PDM: the mask defines the feature space
contrasts2include_pdm_bp = [];                                                  % default [] = every contrast in DAT.contrasts
covs_pdm_bp = {};                                                               % DAT.BETWEENPERSON.contrasts{c} columns partialled out of the mediator
resid_outcome_pdm_bp = false;                                                   % also residualize Y on covs_pdm_bp
ncomp_pdm_bp = 20;                                                              % SVD components of the mediator retained; min(20, ncomp) PDMs estimated
npdm_boot_pdm_bp = 3;                                                           % the first PDMs bootstrapped and reported
seed_pdm_bp = 20261222;                                                         % random seed set before each contrast's PDM and bootstrap
dobootstrap_pdm_bp = true;                                                      % bootstrap the PDMs and the joint PDM
    boot_n_pdm_bp = 5000;                                                       % >= 5000 for publication
dosavepdmstats_bp = true;                                                       %


%% PREP_4_APPLY_SIGNATURES_AND_SAVE & H_SIGNATURE_RESPONSES_GROUP_DIFF
% -------------------------------------------------------------------------
myscaling_sigs = 'raw';                                         % default 'raw'                     'raw', or 'scaled', see myscaling_glm above
similarity_metric_sigs = 'cosine_similarity';                   % default 'cosine_similarity'       other options 'cosine_similarity','correlation' - passed into apply_all_signatures
keyword_sigs = {which('PleasureSignature.nii'),'ncs'};          % default 'all'                     cell array of signature images and/or keywords passed into load_image_set, help load_image_set for overview of many options
% NOTE on 'all': it makes load_image_set pull EVERY signature set, and fails with
% an error in check_image_names_get_full_path if any of them is missing from this
% machine's Neuroimaging_Pattern_Masks clone - not all signature sets ship with it.
% prep_4 then dies, and the downstream signature scripts die after it because
% DAT.SIG_contrasts was never written. Name the set you actually want, e.g.
% {'npsplus'}, unless you have verified that 'all' loads here.


%% D_SIGNATURE_RESPONSES_GENERIC & D10_SIGNATURE_RIVERPLOTS
% -------------------------------------------------------------------------
signatures_to_plot = {};                                        % default empty 
                                                                    % empty: include all signatures in DAT.SIG_conditions.(myscaling_sigs).(similarity_metric_sigs).(keyword_sigs).signaturenames
                                                                    % cell array of selected signatures in DAT.SIG_conditions.(myscaling_sigs).(similarity_metric_sigs).(keyword_sigs).signaturenames to plot, separated by commas (or blanks)
                                                                        % NOTE:
                                                                        % d10 script will not work with individual signatures, only with groups defined in load_image_set
% d v2.0 sets its other options (subsets_i_want, adjust_for_group, adjust_for_covs,
% corrections_i_want, sig_results_tag, do_nps_subregions) in the script itself, as h
% does; signatures_to_plot is used there only when subsets_i_want is empty.


%% E1_CORR_PATTERNS
%--------------------------------------------------------------------------

r_threshold_corr = 0.50;                                        % default 0.50                      r threshold for correlation coeffs 
corr_type = 'Pearson';                                          % default 'Pearson'                 'Spearman', or 'Kendall'


%% z_batch_publish_everything, z_batch_publish_analyses options 
% --------------------------------------------------------------------
% Enter string for which analyses to run, in any order
%
% 'contrasts'     : Coverage and univariate condition and contrast maps
% 'signatures'    : Pre-defined brain 'signature' responses from CANlab
% 'svm'           : Cross-validated Support Vector Machine analyses for each contrast
% 'bucknerlab'    : Decomposition of each condition and contrast into loadings on resting-state network maps
% 'meta_analysis' : Tests of "pattern of interest" analyses and ROIs derived from CANlab meta-analyses
%
% Default if you run z_batch_publish_analyses is to run all, in this order.
% Or run a custom set:
% batch_analyses_to_run = {'contrasts' 'signatures' 'svm' 'bucknerlab' 'meta_analysis'};
% z_batch_publish_analyses({'svm' 'bucknerlab'})