%% c2f_run_MVPA_regression_st.m
%
%
% *USAGE*
%
% This script trains and tests a whole-brain regression model that predicts a
% trial-wise outcome Y (e.g. a pain rating) from single-trial images, on the
% fmri_data_st object created by prep_3f_create_st_object.m.
% That script should be run first, or this script will load the saved object
% if it exists. The result is a "signature": a voxel weight map w and an
% intercept, so that intercept + x * w predicts the outcome for a new image x.
%
% Run this script headless from the Linux command line (the default), which
% publishes the html report and fails loudly if the script errors:
%
%   /data/master_github_repos/LaBGAScore/clean/labgascore_run_headless.sh -d /data/proj_xxx \
%       -s <proj>_secondlevel_m<M>_s0_a_set_up_paths_always_run_first \
%       <proj>_secondlevel_m<M>_s<N>_c2f_run_MVPA_regression_st
%
% Or, interactively from the Matlab terminal (use this when you want
% higher-resolution figures, or are debugging):
%
%   LaBGAScore_prov_publish('c2f_run_MVPA_regression_st', htmlsavedir)
%
% NOTE: publish() catches a script error into the html and returns normally, so
% a crashed run looks exactly like a successful one. Prefer the routes above,
% which read the report back and check for a caught error, over a bare
% publish('c2f_run_MVPA_regression_st','outputDir',htmlsavedir).
%
%
% *DOCUMENTATION*
%
% A. mvpa_st_predictive_model ENGINE (default, ml_method_mvpa_reg_st = 'predictive_model')
%
% The single-trial counterpart of prep_3a's tuned_nested mvpa_reg_cov engine.
% See help mvpa_st_predictive_model for the details; in short:
%
% * lasso-PCR (default) or PCR, as CanlabCore's @predictive_model fits them
%   (verified identical weights and predictions, to 1e-13, by
%   test_mvpa_st_predictive_model.m), but computed in trial space, so a fit costs
%   an eigendecomposition of an n_trials x n_trials matrix instead of an SVD of
%   n_trials x 100k voxels
% * NESTED cross-validation: outer folds over SUBJECTS (all trials of a subject
%   in the same fold), balanced over groups if holdout_set_method_mvpa_reg_st =
%   'group'; the hyperparameter (lasso path step / number of components) is tuned
%   in inner folds over the training subjects only
% * performance reported three ways, because single trials mix two sources of
%   variance:
%       overall r       all trials pooled
%       within r        per-subject correlation of predicted and observed
%                       ratings, Fisher z averaged over subjects (t-test across
%                       subjects): does the model track trial-to-trial changes
%                       within a person?
%       between r       correlation of subject means: does it rank people?
% * permutation tests of the WHOLE nested procedure, one scheme per question:
%   'two_level' (overall r), 'within' (within r), 'between' (between r)
% * optional trial-level covariates partialled out INSIDE every fold (e.g. the
%   stimulus level, to model the rating beyond the stimulus)
% * subject-resampling bootstrap of the voxel weights, with stability selection
%   from the same resamples ('auto': only when the bootstrap p collapses, as c2a)
%
% B. CANLAB'S PREDICT FUNCTION (legacy, ml_method_mvpa_reg_st = 'predict')
%
% The classic CANlab method, kept unchanged from v6.2 for reproducibility of
% earlier analyses. Known limitations, which the engine above fixes: the
% algorithm is not tuned (cv_pcr uses all components), the bootstrap resamples
% TRIALS rather than subjects, the permutation test shuffles trials across
% subjects, and only the pooled r is reported. Based on the single-trial
% tutorials by @bogpetre @CANlab:
%
% * https://canlab.github.io/_pages/canlab_single_trials_demo/demo_norming_comparison.html
% * https://canlab.github.io/_pages/mlpcr_demo/mlpcr_demo.html (WiP)
%
% Another highly helpful resource is this Nature Protocols paper by Tor and
% Wani Woo: https://www.nature.com/articles/s41596-019-0289-5
%
% C. BOGDAN'S ooFmriDataObjML ('oofmridataobj') was REMOVED in v7.0. Use v6.2
% from the fork's history if you need to reproduce an analysis that used it.
%
%
% *OPTIONS*
%
% NOTE:
%       defaults are specified in a2_set_default_options for any given model,
%       but if you want to run the same model with different options, you can
%       make a copy of this script with a letter index (e.g. _s6a_) and
%       change the default options below. Options missing from an older a2 get
%       the defaults listed here.
%
% _General options_
%
% * ml_method_mvpa_reg_st        'predictive_model' (default; mvpa_st_predictive_model engine) or 'predict' (legacy)
%
% * algorithm_mvpa_reg_st        engine: 'lassopcr' (default) or 'pcr' (the legacy names 'cv_lassopcr' and 'cv_pcr' are
%                                accepted and mapped); legacy: any fmri_data.predict algorithm, default 'cv_pcr'
%
% * holdout_set_method_mvpa_reg_st     'group' (balance folds over the group column of the trial table) or
%                                'onesample' (folds over subjects only). Subjects are never split over folds.
%
% * nfolds_mvpa_reg_st           outer folds over subjects; engine default 10
%
% * zscore_outcome_mvpa_reg_st   default false; true z-scores the outcome over all trials prior to fitting
%
% * maskname_mvpa_reg_st         default gray matter mask; [] for no mask. The mask is brought into the data space
%                                with plugin_resample_mask_to_data (no erosion; see prep_3a v9.x)
%
% * myscaling_mvpa_reg_st        default 'raw'; 'raw', 'centerimages', 'zscoreimages', 'l2normimages', or 'zscorevoxels'
%                                NOTE 'zscorevoxels' uses all trials, outside the folds (unsupervised, Y is not used)
%
% _Engine options (ml_method_mvpa_reg_st = 'predictive_model')_
%
% * grid_mvpa_reg_st             default [] = engine default [1:10, round(logspace(1, 3, 21))]: lasso path steps
%                                (lassopcr) or numbers of components (pcr) tried in the inner folds
% * inner_k_mvpa_reg_st          default 4; inner folds over the training subjects
% * tune_metric_mvpa_reg_st      default 'r'; or 'mse'
% * covariates_mvpa_reg_st       default {}; cell array of trial-table (fmri_dat.metadata_table) column names to
%                                partial out inside every fold, e.g. {'condition'} for the stimulus level
% * covariate_mode_mvpa_reg_st   default 'both' (images and outcome residualized) or 'Y' (outcome only)
% * outcome_column_mvpa_reg_st   default '' (fmri_dat.Y); another numeric trial-table column to predict instead, e.g.
%                                'vas_rating_minus_baseline' from prep_3f's baseline_conds_dat_st. Replaces
%                                behav_outcome_dat_st in labels and the results file name
% * group_subset_mvpa_reg_st     default [] (all trials); a value of the trial table's group column: keep only the
%                                trials of that group, e.g. patients only. Adds _group_<value> to the results file
%                                name. Use holdout_set_method_mvpa_reg_st = 'onesample' with it (v7.1)
% * cv_seed_mvpa_reg_st          default 20261222; seed of the folds. Permutations and bootstrap use their own seeds
%
% _Statistics and results visualization options_
%
% * doperm_mvpa_reg_st           default false; permutation test of the whole nested procedure
%       * perm_n_mvpa_reg_st           permutations per scheme; 1000 is quick with the engine, 5000 for publication
%       * perm_schemes_mvpa_reg_st     default {'two_level','within','between'} (engine only)
%       * perm_seed_mvpa_reg_st        default 20261223 (engine only)
%       * perm_sidedness               legacy only: 'both', 'smaller', or 'larger'
%
% * dobootstrap_mvpa_reg_st      default false; bootstrap of the voxel weights (engine: resampling subjects)
%       * boot_n_mvpa_reg_st           default 5000
%       * boot_seed_mvpa_reg_st        default 20261224 (engine only)
%       * dostabilityselection_mvpa_reg_st  default 'auto' (engine only): show the stability selection map only
%                                      when > 50% of voxels sit at the bootstrap p floor; true / false force it
%       * stab_k_mvpa_reg_st, stab_threshold_mvpa_reg_st   default [] (= min(2000, voxels)) and 0.9
%       * parallelstr_mvpa_reg_st      legacy only
%
% * dosourcerecon_mvpa_reg_st    default false; source reconstruction / "structure coefficients": the covariance of
%                                each voxel with the model's prediction (Haufe et al. NeuroImage 2014)
%       * dosourcerecon_perm_mvpa_reg_st     legacy only
%
% * q_threshold_mvpa_reg_st      default .05; FDR threshold for display items
% * p_threshold_mvpa_reg_st      default .005; uncorrected threshold for display items (engine only)
% * k_threshold_mvpa_reg_st      extent threshold for display items
% * atlasname_mvpa_reg_st        atlas keyword for load_atlas or .mat file with combined_atlas, used to label regions;
%                                default atlasname_glm if set, else CanlabCore's default canlab_2018
% * save_figures_mvpa_reg_st     default false
%
% * dosavemvparegstats           default true; save statistics and weight map objects
%
% * domultilevel_mvpa_reg_st     default false; legacy multilevel models - WORK IN PROGRESS, 'predict' only
%
%
% *OPTIONS TO COPY FROM CORRESPONDING PREP_3f_ SCRIPT*
%
% _Mandatory option_
%
% * results_suffix               name added to results file by prep_3f script in case of multiple versions of model
%
% _Options to copy if specified in prep_3f script_
%
% * cons2exclude_dat_st          cell array of excluded condition names
% * behav_outcome_dat_st         outcome variable name
% * subj_identifier_dat_st       subject identifier variable name (only for objects from prep_3f < v4.0;
%                                v4.0 writes the column 'subject')
% * group_identifier_dat_st      group identifier variable name
%
%
% *OUTPUT*
%
% single_trial_<scaling>_<mask>_<algorithm>_<outcome>[_partial_<covariates>]_<suffix>_results.mat in resultsdir
% (the _partial_ tag with the engine's covariates_mvpa_reg_st only); with the engine it holds
% mvpa_st_stats (help mvpa_st_predictive_model, .Output) and the statistic_image objects shown in the report.
%
%
% *NOTES*
%
% * a multilevel model separating within- and between-subject components of the
%   signature (cf. CanlabCore mlpcr2 / mlpcr3) is planned for the engine; the
%   multilevel section at the end of this script is the legacy work in progress
%
% -------------------------------------------------------------------------
%
% author: lukas.vanoudenhove@kuleuven.be, bogpetre@gmail.com
%
% date:   April, 2021
%
% -------------------------------------------------------------------------
%
% c2f_run_MVPA_regression_st.m         v7.2
%
% last modified: 2026/12/23
%
% v7.2  A figure is opened before each bootstrap/stability montage: the
%       default 'compact' montage draws into the current figure, so these
%       maps landed on the previous one. The observed-versus-predicted plot
%       passes 'exclude_low_range_X' to line_plot_multisubject, whose raw
%       slope test was dominated by subjects with near-constant ratings.
% v7.1  The object is always reloaded from disk: this script changes fmri_dat
%       in place (outcome column, mask, scaling, group subset), so an object
%       left in the workspace by an earlier run could be reused already
%       modified. Subject IDs, not indices, go to the engine, so excluded
%       subjects print by name. New option group_subset_mvpa_reg_st.
% v7.0  mvpa_st_predictive_model engine (default): nested lasso-PCR / PCR with
%       subject-grouped, group-balanced folds; overall, within- and between-
%       subject performance with matching permutation schemes; in-fold
%       covariates; subject bootstrap with stability selection. Reads the
%       'subject' column of prep_3f v4.0 objects. Mask resampling without
%       erosion. ooFmriDataObjML branch removed. Legacy 'predict' branch kept.
%       Renamed from c2f_run_MVPA_regression_single_trial (36 characters):
%       a study copy's name must stay within MATLAB's 63, and study
%       prefixes run to 33 characters.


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

% NOTE: CHANGE THIS TO THE MODEL-SPECIFIC VERSION OF THIS SCRIPT
% NOTE: THIS WILL ALSO AUTOMATICALLY CALL A2_SET_DEFAULT_OPTIONS

% COPY MANDATORY OPTION FROM CORRESPONDING PREP_3f_ SCRIPT IF

results_suffix = ''; % suffix of your choice added to .mat file with saved results

% COPY OPTIONS FROM CORRESPONDING PREP_3f_ SCRIPT

% cons2exclude_dat_st = {}; % cell array of condition names to exclude, separated by commas (or blanks)
% behav_outcome_dat_st = 'rating'; % name of outcome variable
% subj_identifier_dat_st = 'participant_id'; % name of subject identifier variable (prep_3f < v4.0 objects only)
% group_identifier_dat_st = 'group'; % name of group identifier variable; leave commented out if you don't have groups

% SET CUSTOM OPTIONS FOR CURRENT SCRIPT

% See documentation above and a2_set_default_options.m for list of options

% NOTE: the latter two option categories only need to be specified if you want to run a second version of your model
% with different options than the defaults you set in your model-specific version of a2_set_default_options.m


% DEFAULTS FOR OPTIONS AN OLDER a2_set_default_options MAY NOT DEFINE
% Each is set only if the variable does not exist yet.

st_defaults = { ...
    'ml_method_mvpa_reg_st',            'predictive_model'; ...
    'algorithm_mvpa_reg_st',            'lassopcr'; ...
    'holdout_set_method_mvpa_reg_st',   'onesample'; ...
    'nfolds_mvpa_reg_st',               10; ...
    'zscore_outcome_mvpa_reg_st',       false; ...
    'myscaling_mvpa_reg_st',            'raw'; ...
    'grid_mvpa_reg_st',                 []; ...
    'inner_k_mvpa_reg_st',              4; ...
    'tune_metric_mvpa_reg_st',          'r'; ...
    'covariates_mvpa_reg_st',           {}; ...
    'outcome_column_mvpa_reg_st',       ''; ...
    'group_subset_mvpa_reg_st',         []; ...
    'covariate_mode_mvpa_reg_st',       'both'; ...
    'cv_seed_mvpa_reg_st',              20261222; ...
    'doperm_mvpa_reg_st',               false; ...
    'perm_n_mvpa_reg_st',               1000; ...
    'perm_schemes_mvpa_reg_st',         {'two_level','within','between'}; ...
    'perm_seed_mvpa_reg_st',            20261223; ...
    'perm_sidedness',                   'both'; ...
    'dobootstrap_mvpa_reg_st',          false; ...
    'boot_n_mvpa_reg_st',               5000; ...
    'boot_seed_mvpa_reg_st',            20261224; ...
    'parallelstr_mvpa_reg_st',          'noparallel'; ...
    'dostabilityselection_mvpa_reg_st', 'auto'; ...
    'stab_k_mvpa_reg_st',               []; ...
    'stab_threshold_mvpa_reg_st',       0.9; ...
    'dosourcerecon_mvpa_reg_st',        false; ...
    'dosourcerecon_perm_mvpa_reg_st',   false; ...
    'q_threshold_mvpa_reg_st',          .05; ...
    'p_threshold_mvpa_reg_st',          .005; ...
    'k_threshold_mvpa_reg_st',          50; ...
    'save_figures_mvpa_reg_st',         false; ...
    'dosavemvparegstats',               true; ...
    'domultilevel_mvpa_reg_st',         false; ...
    'cons2exclude_dat_st',              {}; ...
    'group_identifier_dat_st',          ''};

for d = 1:size(st_defaults, 1)
    if ~exist(st_defaults{d, 1}, 'var')
        eval([st_defaults{d, 1} ' = st_defaults{d, 2};']);
    end
end
clear d st_defaults

if ~exist('maskname_mvpa_reg_st', 'var'), maskname_mvpa_reg_st = which('gm_mask_canlab2023_coarse_fmriprep20_0_20.nii'); end
if ~exist('atlasname_mvpa_reg_st', 'var')
    if exist('atlasname_glm', 'var'), atlasname_mvpa_reg_st = atlasname_glm; else, atlasname_mvpa_reg_st = []; end
end
if ~exist('max_regioncenters_montage', 'var') || isempty(max_regioncenters_montage), max_regioncenters_montage = 21; end

switch ml_method_mvpa_reg_st
    case 'predictive_model'
        % accept the legacy algorithm names an older a2 sets
        alg_map = struct('cv_lassopcr', 'lassopcr', 'cv_pcr', 'pcr', 'lassopcr', 'lassopcr', 'pcr', 'pcr');
        if ~isfield(alg_map, algorithm_mvpa_reg_st)
            error('\nalgorithm_mvpa_reg_st = ''%s'' is not available in the predictive_model engine; use ''lassopcr'' or ''pcr''\n', algorithm_mvpa_reg_st);
        end
        if ~strcmp(alg_map.(algorithm_mvpa_reg_st), algorithm_mvpa_reg_st)
            fprintf('\nalgorithm_mvpa_reg_st = ''%s'' (legacy name) -> ''%s'' in the predictive_model engine\n', ...
                algorithm_mvpa_reg_st, alg_map.(algorithm_mvpa_reg_st));
            algorithm_mvpa_reg_st = alg_map.(algorithm_mvpa_reg_st);
        end
        clear alg_map
        if domultilevel_mvpa_reg_st
            error('\ndomultilevel_mvpa_reg_st = true needs ml_method_mvpa_reg_st = ''predict'' (legacy work in progress)\n');
        end
    case 'predict'
        % legacy: unchanged from v6.2
    case 'oofmridataobj'
        error('\nml_method_mvpa_reg_st = ''oofmridataobj'' was removed in c2f v7.0; use ''predictive_model'' (or v6.2 from the fork history)\n');
    otherwise
        error('\ninvalid ml_method_mvpa_reg_st ''%s''; choose ''predictive_model'' or ''predict''\n', ml_method_mvpa_reg_st);
end


%% LOAD FMRI_DATA_ST OBJECT AND OTHER NECESSARY VARIABLES IF NEEDED
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('LOADING DATA');
fprintf('\n\n');

if ~exist('DSGN','var') || ~exist('DAT','var')

    load(fullfile(resultsdir,'image_names_and_setup.mat'));

    if ~isfield(DAT,'BEHAVIOR')
        fprintf('\n');
        error('Behavioral data not yet added to DAT structure - run prep_1b script first');
    end

end

% Always reload (v7.1): the sections below change fmri_dat in place, so an
% object left in the workspace by an earlier run may already be modified.
clear fmri_dat

if ~isempty(cons2exclude_dat_st)
    load(fullfile(resultsdir, ['single_trial_fmri_data_st_object_', behav_outcome_dat_st, '_exclude_cond_', char([cons2exclude_dat_st{:}]), '_', results_suffix, '.mat']), 'fmri_dat');
else
    load(fullfile(resultsdir, ['single_trial_fmri_data_st_object_', behav_outcome_dat_st, '_', results_suffix, '.mat']), 'fmri_dat');
end

% ALTERNATIVE OUTCOME (outcome_column_mvpa_reg_st, v7.0)
% Another numeric column of the trial table as the outcome, e.g. prep_3f's
% <outcome>_minus_baseline. From here on it replaces behav_outcome_dat_st,
% so labels and the results file name carry it.
if ~isempty(outcome_column_mvpa_reg_st)
    if ~ismember(outcome_column_mvpa_reg_st, fmri_dat.metadata_table.Properties.VariableNames)
        error('outcome_column_mvpa_reg_st = ''%s'' is not a column of fmri_dat.metadata_table.', outcome_column_mvpa_reg_st);
    end
    y_alt = fmri_dat.metadata_table.(outcome_column_mvpa_reg_st);
    if ~isnumeric(y_alt) || any(~isfinite(y_alt))
        error(['outcome_column_mvpa_reg_st = ''%s'' must be numeric and finite for every trial ' ...
            '(%d missing); rebuild the object or choose another column.'], outcome_column_mvpa_reg_st, sum(~isfinite(y_alt)));
    end
    fprintf('\nOutcome: trial-table column %s instead of %s (fmri_dat.Y)\n', outcome_column_mvpa_reg_st, behav_outcome_dat_st);
    fmri_dat.Y = double(y_alt(:));
    behav_outcome_dat_st = outcome_column_mvpa_reg_st;
    clear y_alt
end


%% KEEP ONE GROUP ONLY (group_subset_mvpa_reg_st, v7.1)
% -------------------------------------------------------------------------

if ~isempty(group_subset_mvpa_reg_st)
    if ~strcmp(ml_method_mvpa_reg_st, 'predictive_model')
        error('group_subset_mvpa_reg_st needs ml_method_mvpa_reg_st = ''predictive_model''.');
    end
    if ~isempty(group_identifier_dat_st) && ismember(group_identifier_dat_st, fmri_dat.metadata_table.Properties.VariableNames)
        grp_col_st = group_identifier_dat_st;
    elseif ismember('group', fmri_dat.metadata_table.Properties.VariableNames)
        grp_col_st = 'group';   % prep_3f v4.0 names the column 'group'
    else
        error('group_subset_mvpa_reg_st is set, but the trial table has no group column.');
    end
    grp_st = fmri_dat.metadata_table.(grp_col_st);
    if isnumeric(grp_st) || islogical(grp_st)
        keep_st = grp_st == group_subset_mvpa_reg_st;
    else
        keep_st = strcmp(cellstr(string(grp_st)), char(string(group_subset_mvpa_reg_st)));
    end
    if ~any(keep_st)
        error('group_subset_mvpa_reg_st = %s matches no trial of column %s.', char(string(group_subset_mvpa_reg_st)), grp_col_st);
    end
    fprintf('\nKeeping group %s only (column %s): %d of %d trials\n', char(string(group_subset_mvpa_reg_st)), grp_col_st, sum(keep_st), numel(keep_st));
    fmri_dat = get_wh_image(fmri_dat, find(keep_st));   % also subsets Y, metadata_table, removed_images
    clear grp_col_st grp_st keep_st
end


%% DEFINE SUBJECT IDENTIFIERS
% -------------------------------------------------------------------------
% prep_3f v4.0 writes the trial table with a 'subject' column; older objects
% carry the phenotype file's identifier (subj_identifier_dat_st).

if ismember('subject', fmri_dat.metadata_table.Properties.VariableNames)
    subject_col_st = 'subject';
else
    subject_col_st = subj_identifier_dat_st;
end
subject_id = fmri_dat.metadata_table.(subject_col_st);
if iscategorical(subject_id) || isstring(subject_id), subject_id = cellstr(subject_id); end
[uniq_subject_id, ~, subject_id] = unique(subject_id,'stable');
n_subj = size(uniq_subject_id,1);

if ~isempty(group_identifier_dat_st) && ~ismember(group_identifier_dat_st, fmri_dat.metadata_table.Properties.VariableNames) ...
        && ismember('group', fmri_dat.metadata_table.Properties.VariableNames)
    group_identifier_dat_st = 'group';   % prep_3f v4.0 names the column 'group'
end

fprintf('\n%d trials of %d subjects; outcome %s\n', numel(fmri_dat.Y), n_subj, behav_outcome_dat_st);


%% SCALE AND/OR MASK IMAGES AND BEHAVIORAL OUTCOME ACCORDING TO OPTIONS
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('MASKING AND SCALING IMAGES IF REQUESTED IN OPTIONS');
fprintf('\n\n');

% MASKING IMAGES
%---------------
% plugin_resample_mask_to_data keeps the mask binary after resampling; the
% v6.2 resample_space + apply_mask eroded it at the edges (see prep_3a v9.x).

    if exist('maskname_mvpa_reg_st','var') && ~isempty(maskname_mvpa_reg_st) && exist(maskname_mvpa_reg_st, 'file')

        [~,maskname_short] = fileparts(maskname_mvpa_reg_st);
        if contains(maskname_short,'nii'), [~,maskname_short] = fileparts(maskname_short); end
        fprintf('\nMasking data with %s\n',maskname_short);
        mask_string = sprintf('masked with %s', maskname_short);

        mvpamask = fmri_mask_image(maskname_mvpa_reg_st, 'noverbose');
        mvpamask = plugin_resample_mask_to_data(mvpamask, fmri_dat, maskname_short);
        nvox_before_mask = size(fmri_dat.dat, 1);
        fmri_dat = fmri_dat.apply_mask(mvpamask);
        fmri_dat.mask_descrip = maskname_mvpa_reg_st;
        fprintf('%d -> %d voxels\n', nvox_before_mask, size(fmri_dat.dat, 1));
        clear nvox_before_mask

    else

        fprintf('\nNo mask found; using full original image data\n\n');
        mask_string = sprintf('without_masking');

    end % if loop mask


% SCALING IMAGES
%---------------

    switch myscaling_mvpa_reg_st

        case 'raw'

            fprintf('\nNo scaling of input images\n\n');

        case 'centerimages'

            fmri_dat = fmri_dat.rescale('centerimages'); 
            fprintf('\nCentering input images\n\n');

        case 'l2normimages'

            fmri_dat = fmri_dat.rescale('l2norm_images');
            fprintf('\nNormalizing input images by l2norm\n\n');

        case 'zscoreimages'

            fmri_dat = fmri_dat.rescale('zscoreimages');
            fprintf('\nZ-scoring input images\n\n');

        case 'zscorevoxels'

            fmri_dat = fmri_dat.rescale('zscorevoxels');
            fprintf('\nZ-scoring voxels across input images\n\n');

        otherwise 

            error('\ninvalid scaling option %s specified in myscaling_mvpa_reg_st variable defined in a2_set_default_options script, please correct\n\n', myscaling_mvpa_reg_st);

    end % switch scaling
   

% ZSCORE BEHAVIORAL OUTCOME
%--------------------------

% NOTE: useful for more interpretable values of prediction MSE

    if zscore_outcome_mvpa_reg_st

        fmri_dat.Y = zscore(fmri_dat.Y);
        fprintf('\nZ-scoring outcome fmri_dat.Y across subjects\n\n');

    end


%% DATA VISUALISATION PRIOR TO MODEL BUILDING
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('PLOTTING DATA');
fprintf('\n\n');

% BETA IMAGES
%------------

h1=figure;

    for sub = 1:n_subj
        subj_idx = sub == subject_id;
        this_subj_dat = fmri_dat.dat(:,subj_idx);
        q(sub,:) = quantile(this_subj_dat(:),[0.025,0.5,0.975]);
        mu = mean(mean(this_subj_dat(:)));
        sd = std(this_subj_dat(:));
        h1 = plot([mu-sd, mu+sd],[sub,sub],'-');
        hold on;
        h2 = plot(mu,sub,'o');
        h2.Color = h1.Color;
    end

box off
title('Distribution of beta weights');
xlabel('\beta');
ylabel('Subject');
hold off

p = get(gcf,'Position');
plugin_set_figure_size('width', 6, 'height', 12);   % portrait, was 1024x2048 px
drawnow, snapnow;

clear sub

% BEHAVIORAL OUTCOME
%-------------------

% OVER SUBJECTS

b1=figure;

hold off;
b1=histogram(fmri_dat.Y);
box off
title(['Histogram of single trial ' behav_outcome_dat_st]);
xlabel(behav_outcome_dat_st);
ylabel('n(observations)');
plugin_set_figure_size;
drawnow, snapnow;

% PER SUBJECT
% one panel instead of v6.2's grid of per-subject histograms, which is
% unreadable (and slow to render) with ~200 subjects

b2=figure;

    subj_mean_Y = accumarray(subject_id, fmri_dat.Y, [], @mean);
    [~, subj_order] = sort(subj_mean_Y);
    [~, subj_rank] = sort(subj_order);
    scatter(fmri_dat.Y, subj_rank(subject_id), 8, 'filled', 'MarkerFaceAlpha', .4); hold on
    plot(subj_mean_Y(subj_order), 1:n_subj, 'k-', 'LineWidth', 1.5);
    box off
    title(['Single trial ' behav_outcome_dat_st ' per subject (sorted by subject mean)']);
    xlabel(behav_outcome_dat_st);
    ylabel('Subject (rank of mean)');

plugin_set_figure_size;
drawnow, snapnow;

clear subj_mean_Y subj_order subj_rank b2


%% FIT SINGLE-TRIAL MODEL WITH THE mvpa_st_predictive_model ENGINE
% -------------------------------------------------------------------------
% Legacy fmri_data/predict: the else-branch further down, unchanged from v6.2.

if strcmp(ml_method_mvpa_reg_st, 'predictive_model')

    fprintf('\n\n');
    printhdr(['NESTED ', upper(algorithm_mvpa_reg_st), ' ON SINGLE TRIALS (mvpa_st_predictive_model)']);
    fprintf('\n\n');

    md_st = fmri_dat.metadata_table;

    % FOLD STRATA: balance the outer and inner folds over groups
    switch holdout_set_method_mvpa_reg_st
        case 'group'
            if isempty(group_identifier_dat_st) || ~ismember(group_identifier_dat_st, md_st.Properties.VariableNames)
                error('\nholdout_set_method_mvpa_reg_st = ''group'' but the trial table has no group column ''%s''\n', group_identifier_dat_st);
            end
            strata_st = md_st.(group_identifier_dat_st);
            fprintf('Folds over subjects, balanced over %s\n', group_identifier_dat_st);
        case 'onesample'
            strata_st = [];
            fprintf('Folds over subjects\n');
        otherwise
            error('\ninvalid holdout_set_method_mvpa_reg_st ''%s''; choose ''group'' or ''onesample''\n', holdout_set_method_mvpa_reg_st);
    end

    % COVARIATES partialled out inside every fold
    if ~isempty(covariates_mvpa_reg_st)
        covariates_mvpa_reg_st = cellstr(covariates_mvpa_reg_st);
        missing_cov = setdiff(covariates_mvpa_reg_st, md_st.Properties.VariableNames);
        if ~isempty(missing_cov)
            error('\ncovariates_mvpa_reg_st: not in the trial table: %s\n', strjoin(missing_cov, ', '));
        end
        cov_tbl_st = md_st(:, covariates_mvpa_reg_st);
        cov_string = ['partialling out ' strjoin(covariates_mvpa_reg_st, ', ')];
    else
        cov_tbl_st = [];
        cov_string = 'no covariates';
    end

    % PARALLEL POOL: only the permutations and the bootstrap use it
    use_parallel_st = doperm_mvpa_reg_st || dobootstrap_mvpa_reg_st;
    if use_parallel_st
        LaBGAScore_smart_parallel_pool_setup;
    end

    engine_args = {'algorithm', algorithm_mvpa_reg_st, ...
                   'k', nfolds_mvpa_reg_st, 'inner_k', inner_k_mvpa_reg_st, ...
                   'strata', strata_st, ...
                   'covariates', cov_tbl_st, 'covariate_mode', covariate_mode_mvpa_reg_st, ...
                   'tune_metric', tune_metric_mvpa_reg_st, ...
                   'nperm', doperm_mvpa_reg_st * perm_n_mvpa_reg_st, 'perm_schemes', perm_schemes_mvpa_reg_st, ...
                   'nboot', dobootstrap_mvpa_reg_st * boot_n_mvpa_reg_st, ...
                   'stab_k', stab_k_mvpa_reg_st, 'stab_threshold', stab_threshold_mvpa_reg_st, ...
                   'seed', cv_seed_mvpa_reg_st, 'perm_seed', perm_seed_mvpa_reg_st, 'boot_seed', boot_seed_mvpa_reg_st, ...
                   'parallel', use_parallel_st};
    if ~isempty(grid_mvpa_reg_st), engine_args = [engine_args, {'grid', grid_mvpa_reg_st}]; end

    % subject IDs, not indices (v7.1), so the engine names left-out subjects;
    % the folds are unchanged when the trial table is sorted by subject, as
    % prep_3f writes it (the engine sorts the IDs)
    mvpa_st_stats = mvpa_st_predictive_model(fmri_dat, uniq_subject_id(subject_id), engine_args{:});
    if strcmp(algorithm_mvpa_reg_st, 'pcr'), hp_name_st = 'numcomponents'; else, hp_name_st = 'lasso_num'; end
    analysis_string = sprintf('%s %s, %s', algorithm_mvpa_reg_st, behav_outcome_dat_st, cov_string);
    eval_string = behav_outcome_dat_st;
    if ~isempty(covariates_mvpa_reg_st), eval_string = [behav_outcome_dat_st ' (residual)']; end


    % OBSERVED VERSUS PREDICTED
    %--------------------------

    fprintf('\n\n');
    printhdr('Plotting observed versus predicted');
    fprintf('\n\n');

    figure
    colors_cell = mat2cell(distinguishable_colors(n_subj), ones(1, n_subj));
    % 'exclude_low_range_X' (v7.2): line_plot_multisubject's own slope test
    % (printed below the plot) averages raw per-subject slopes of predicted on
    % observed. A subject whose ratings barely vary gets an enormous slope
    % (eBPT s5: 87.9 for a subject with rating SD 0.13; median SD 12.5), which
    % swamped the mean (b = 0.41, t(192) = 0.87, p = .38, against a median
    % slope of 0.05). This drops subjects whose observed range is below the
    % group's 5th percentile from that test only; the plot and every number
    % above it are unchanged.
    [han, ~, ~, slope_stats] = line_plot_multisubject(mvpa_st_stats.Yeval, mvpa_st_stats.yfit, ...
        'subjid', subject_id, 'group_avg_ref_line', 'MarkerTypes', 'o', 'colors', colors_cell, ...
        'exclude_low_range_X');
    fprintf(['\nNOTE: the slope test above (line_plot_multisubject) is in outcome units and\n' ...
             'leaves out subjects whose observed range is below the group''s 5th percentile.\n' ...
             'The primary within-subject test is the mean Fisher z of the per-subject r\n' ...
             'reported under "cross-validated performance", with its permutation p.\n\n']);
    for i = 1:size(han.line_handles, 2)
        han.line_handles(1, i).LineWidth = 1;
        han.point_handles(1, i).MarkerSize = 3;
    end
    han.grpline_handle.LineWidth = 4; han.grpline_handle.Color = 'r';
    xlabel({['Observed ' eval_string], 'single trials'}, 'FontSize', 12);
    ylabel({['Predicted ' eval_string], '(cross-validated)'}, 'FontSize', 12);
    title(sprintf('overall r = %.2f, within r = %.2f, between r = %.2f', mvpa_st_stats.stats.r, ...
        mvpa_st_stats.stats.r_within, mvpa_st_stats.stats.r_between));
    figtitle = sprintf('%s_observed_vs_predicted_%s_%s', algorithm_mvpa_reg_st, myscaling_mvpa_reg_st, mask_string);
    set(gcf, 'Tag', figtitle, 'Color', 'w'); plugin_set_figure_size;
    drawnow, snapnow;
        if save_figures_mvpa_reg_st, plugin_save_figure; end
    clear han i colors_cell figtitle

    % within-subject r per subject, and subject means
    figure
    subplot(1, 2, 1)
    histogram(mvpa_st_stats.stats.r_within_subj, 20, 'FaceColor', [.5 .5 .8]); hold on
    xline(mvpa_st_stats.stats.r_within, 'r', 'LineWidth', 2);
    xlabel('within-subject r (predicted, observed)'); ylabel('subjects'); box off
    title(sprintf('within: mean z -> r = %.2f, t(%d) = %.1f', mvpa_st_stats.stats.r_within, ...
        mvpa_st_stats.stats.n_within - 1, mvpa_st_stats.stats.t_within));
    subplot(1, 2, 2)
    scatter(accumarray(subject_id, mvpa_st_stats.Yeval, [], @mean), accumarray(subject_id, mvpa_st_stats.yfit, [], @mean), 25, 'filled');
    lsline; box off
    xlabel(['observed ' eval_string ', subject mean']); ylabel('predicted, subject mean');
    title(sprintf('between: r = %.2f (%d subjects)', mvpa_st_stats.stats.r_between, n_subj));
    figtitle = sprintf('%s_within_between_%s_%s', algorithm_mvpa_reg_st, myscaling_mvpa_reg_st, mask_string);
    set(gcf, 'Tag', figtitle, 'Color', 'w'); plugin_set_figure_size;
    drawnow, snapnow;
        if save_figures_mvpa_reg_st, plugin_save_figure; end
    clear figtitle


    % PERMUTATION NULLS
    %------------------

    if doperm_mvpa_reg_st

        fprintf('\n\n');
        printhdr('Permutation tests of the whole nested procedure');
        fprintf('\n\n');

        schemes_st = fieldnames(mvpa_st_stats.perm);
        obs_st = [mvpa_st_stats.stats.r, mvpa_st_stats.stats.z_within, mvpa_st_stats.stats.r_between];
        metric_names_st = {'overall r', 'within: mean Fisher z', 'between r'};
        figure
        for s = 1:numel(schemes_st)
            ps = mvpa_st_stats.perm.(schemes_st{s});
            target = find(strcmp(schemes_st{s}, {'two_level', 'within', 'between'}));
            fprintf('%-10s (%d permutations): %s p = %.4f; null mean %+.3f, 95th percentile %+.3f, observed %+.3f\n', ...
                schemes_st{s}, ps.n, ps.metric, ps.p, mean(ps.null(:, target), 'omitnan'), ...
                prctile(ps.null(:, target), 95), obs_st(target));
            subplot(1, numel(schemes_st), s)
            histogram(ps.null(:, target), 40, 'FaceColor', [.6 .6 .6]); hold on
            xline(obs_st(target), 'r', 'LineWidth', 2); box off
            xlabel(metric_names_st{target}); ylabel('permutations');
            title(sprintf('%s: p = %.4f', strrep(schemes_st{s}, '_', ' '), ps.p));
        end
        figtitle = sprintf('%s_permutation_nulls_%s_%s', algorithm_mvpa_reg_st, myscaling_mvpa_reg_st, mask_string);
        set(gcf, 'Tag', figtitle, 'Color', 'w'); plugin_set_figure_size;
        drawnow, snapnow;
            if save_figures_mvpa_reg_st, plugin_save_figure; end
        clear s ps target figtitle

    end


    % WEIGHT MAPS
    %------------

    if exist('atlasname_mvpa_reg_st', 'var') && ~isempty(atlasname_mvpa_reg_st)
        if contains(atlasname_mvpa_reg_st, '.mat')
            load(atlasname_mvpa_reg_st, 'combined_atlas');
        else
            combined_atlas = load_atlas(atlasname_mvpa_reg_st);
        end
        fprintf('\nLabeling regions using atlas %s\n\n', atlasname_mvpa_reg_st);
    else
        fprintf('\nLabeling regions using default canlab_2018 atlas\n\n');
    end

    fprintf('\n\n');
    printhdr('Plotting unthresholded weight map');
    fprintf('\n\n');

    weight_si_st = statistic_image('dat', mvpa_st_stats.weight_obj.dat, 'volInfo', mvpa_st_stats.weight_obj.volInfo);
    weight_si_st.removed_voxels = mvpa_st_stats.weight_obj.removed_voxels;
    weight_si_st.removed_images = false;
    if dobootstrap_mvpa_reg_st
        weight_si_st.p = mvpa_st_stats.boot.p;
        weight_si_st.ste = mvpa_st_stats.boot.w_ste;
        weight_si_st.sig = true(size(weight_si_st.p));
    end

    fprintf('\nSHOWING UNTHRESHOLDED WEIGHTS, %s = %d, %s, %s, SCALING: %s\n\n', ...
        hp_name_st, mvpa_st_stats.best, analysis_string, mask_string, myscaling_mvpa_reg_st);
    figure
    o2 = canlab_results_fmridisplay([], 'compact');
    o2 = addblobs(o2, region(mvpa_st_stats.weight_obj, 'noverbose'), 'splitcolor', {[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
    o2 = title_montage(o2, 5, [analysis_string ' unthresholded ' mask_string]);
    figtitle = sprintf('%s_unthresholded_montage_%s_%s', algorithm_mvpa_reg_st, myscaling_mvpa_reg_st, mask_string);
    set(gcf, 'Tag', figtitle); plugin_set_figure_size;
    drawnow, snapnow;
        if save_figures_mvpa_reg_st, plugin_save_figure; end
    clear o2 figtitle


    % BOOTSTRAPPED WEIGHTS (subjects resampled) AND STABILITY SELECTION
    %------------------------------------------------------------------

    if dobootstrap_mvpa_reg_st

        bs = mvpa_st_stats.boot;
        fprintf('\nbootstrap (%d subject resamples): %d of %d voxels (%.1f%%) at the p floor 2/(nboot+1) = %.5f\n', ...
            bs.nboot, round(bs.frac_at_floor * numel(bs.p)), numel(bs.p), 100 * bs.frac_at_floor, bs.p_floor);

        switch lower(string(dostabilityselection_mvpa_reg_st))
            case {"true", "1", "always"}, show_stab_st = true;  why_stab_st = 'dostabilityselection_mvpa_reg_st = true';
            case {"false", "0", "never"}, show_stab_st = false; why_stab_st = 'dostabilityselection_mvpa_reg_st = false';
            otherwise
                show_stab_st = bs.collapsed;
                if bs.collapsed, cmp_st = '>'; else, cmp_st = '<='; end
                why_stab_st = sprintf('''auto'': %.1f%% of voxels at the p floor (%s 50%%)', 100 * bs.frac_at_floor, cmp_st);
        end
        if show_stab_st, shown_st = 'SHOWN'; else, shown_st = 'NOT SHOWN'; end
        fprintf('stability selection: %s (%s); %d voxels selected in >= %.0f%% of resamples (top %d by |w|)\n', ...
            shown_st, why_stab_st, bs.stability.n_stable, ...
            100 * bs.stability.threshold, bs.stability.k);
        if bs.collapsed
            fprintf(['  MOST VOXELS ARE AT THE FLOOR, so the bootstrap p and the FDR map below are NOT\n' ...
                     '  interpretable - read the stability selection map instead.\n']);
        end

        thr_list_st = {'fdr', q_threshold_mvpa_reg_st, sprintf('FDR q < %.3f', q_threshold_mvpa_reg_st); ...
                       'unc', p_threshold_mvpa_reg_st, sprintf('uncorrected p < %.3f', p_threshold_mvpa_reg_st)};
        region_objs_st = struct(); region_tables_st = struct();

        for th = 1:size(thr_list_st, 1)

            fprintf('\n\n');
            printhdr(sprintf('Bootstrapped weights at %s, k = %d', thr_list_st{th, 3}, k_threshold_mvpa_reg_st));
            fprintf('\n\n');

            t = threshold(weight_si_st, thr_list_st{th, 2}, thr_list_st{th, 1}, 'k', k_threshold_mvpa_reg_st);
            r = region(t, 'noverbose');
            r(cat(1, r.numVox) < k_threshold_mvpa_reg_st) = [];

            if isempty(r)
                fprintf('\nNo regions of %d voxels or more at %s\n', k_threshold_mvpa_reg_st, thr_list_st{th, 3});
                continue
            end

            figure;   % compact montage draws into gcf: without this it lands on the previous figure
            o2 = montage(r, 'colormap', 'splitcolor', {[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
            o2 = title_montage(o2, 5, [analysis_string ' ' thr_list_st{th, 3} ' ' mask_string]);
            figtitle = sprintf('%s_boot_%s_montage_%s_%s', algorithm_mvpa_reg_st, thr_list_st{th, 1}, myscaling_mvpa_reg_st, mask_string);
            set(gcf, 'Tag', figtitle); plugin_set_figure_size;
            drawnow, snapnow;
                if save_figures_mvpa_reg_st, plugin_save_figure; end
            clear o2 figtitle

            if exist('combined_atlas', 'var')
                [rpos, rneg, r_table] = table(r, 'atlas_obj', combined_atlas);
            else
                [rpos, rneg, r_table] = table(r);
            end
            r = [rpos rneg];
            region_objs_st.(thr_list_st{th, 1}) = r;
            region_tables_st.(thr_list_st{th, 1}) = r_table;

            if numel(r) < max_regioncenters_montage
                o3 = montage(r, 'colormap', 'regioncenters', 'splitcolor', {[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
                figtitle = sprintf('%s_boot_%s_regions_%s_%s', algorithm_mvpa_reg_st, thr_list_st{th, 1}, myscaling_mvpa_reg_st, mask_string);
                set(gcf, 'Tag', figtitle); plugin_set_figure_size;
                drawnow, snapnow;
                    if save_figures_mvpa_reg_st, plugin_save_figure; end
                clear o3 figtitle
            else
                fprintf('\nregioncenters montage skipped: %d regions, at or above the display limit of %d\n', numel(r), max_regioncenters_montage);
            end
            clear t r rpos rneg r_table

        end % for thresholds

        stab_si_st = [];
        if show_stab_st
            fprintf('\n\n');
            printhdr(sprintf('Stability selection: voxels in the top %d by |w| in >= %.0f%% of resamples', bs.stability.k, 100 * bs.stability.threshold));
            fprintf('\n\n');
            stab_si_st = weight_si_st;
            stab_si_st.dat = mvpa_st_stats.weight_obj.dat .* bs.stability.stable;   % signed weights of the stable voxels
            stab_si_st.p = []; stab_si_st.sig = [];
            r = region(stab_si_st, 'noverbose');
            r(cat(1, r.numVox) < k_threshold_mvpa_reg_st) = [];
            if ~isempty(r)
                figure;   % compact montage draws into gcf: without this it lands on the previous figure
                o2 = montage(r, 'colormap', 'splitcolor', {[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
                o2 = title_montage(o2, 5, [analysis_string ' stability selection ' mask_string]);
                figtitle = sprintf('%s_stability_montage_%s_%s', algorithm_mvpa_reg_st, myscaling_mvpa_reg_st, mask_string);
                set(gcf, 'Tag', figtitle); plugin_set_figure_size;
                drawnow, snapnow;
                    if save_figures_mvpa_reg_st, plugin_save_figure; end
                clear o2 figtitle
            else
                fprintf('\nNo stable regions of %d voxels or more\n', k_threshold_mvpa_reg_st);
            end
            clear r
        end

    end % if bootstrap


    % SOURCE RECONSTRUCTION ("structure coefficients", Haufe et al. 2014)
    %--------------------------------------------------------------------
    % Covariance of each voxel with the all-data model's in-sample prediction
    % x * w: the activation pattern the decoder relies on, interpretable where
    % the weights themselves are not. Computed in voxel chunks.

    source_recon_obj_st = [];
    if dosourcerecon_mvpa_reg_st

        fprintf('\n\n');
        printhdr('Source reconstruction (Haufe et al. 2014)');
        fprintf('\n\n');

        yhat_full_st = double(fmri_dat.dat' * mvpa_st_stats.weight_obj.dat);
        yhat_full_st = yhat_full_st - mean(yhat_full_st);
        src = zeros(size(fmri_dat.dat, 1), 1);
        for v = 1:20000:size(fmri_dat.dat, 1)
            rows = v:min(v + 19999, size(fmri_dat.dat, 1));
            Xv = double(fmri_dat.dat(rows, :));
            src(rows) = (Xv - mean(Xv, 2)) * yhat_full_st / (numel(yhat_full_st) - 1);
        end
        source_recon_obj_st = mvpa_st_stats.weight_obj;
        source_recon_obj_st.dat = single(src);
        figure
        o2 = canlab_results_fmridisplay([], 'compact');
        o2 = addblobs(o2, region(source_recon_obj_st, 'noverbose'), 'splitcolor', {[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
        o2 = title_montage(o2, 5, [analysis_string ' source reconstruction ' mask_string]);
        figtitle = sprintf('%s_source_recon_montage_%s_%s', algorithm_mvpa_reg_st, myscaling_mvpa_reg_st, mask_string);
        set(gcf, 'Tag', figtitle); plugin_set_figure_size;
        drawnow, snapnow;
            if save_figures_mvpa_reg_st, plugin_save_figure; end
        clear o2 figtitle src Xv rows v yhat_full_st

    end


    % SAVE
    %-----

    if dosavemvparegstats

        fprintf('\n\n');
        printhdr('SAVING SINGLE LEVEL RESULTS');
        fprintf('\n\n');

        if exist('maskname_short', 'var'), mask_part = ['_', maskname_short]; else, mask_part = ''; end
        if ~isempty(cons2exclude_dat_st), excl_part = ['_exclude_cond_', char([cons2exclude_dat_st{:}])]; else, excl_part = ''; end
        if ~isempty(covariates_mvpa_reg_st), excl_part = [excl_part, '_partial_', strjoin(covariates_mvpa_reg_st, '_')]; end
        if ~isempty(group_subset_mvpa_reg_st), excl_part = [excl_part, '_group_', char(string(group_subset_mvpa_reg_st))]; end
        savefilename = fullfile(resultsdir, ['single_trial_', myscaling_mvpa_reg_st, mask_part, '_', algorithm_mvpa_reg_st, '_', ...
            behav_outcome_dat_st, excl_part, '_', results_suffix, '_results.mat']);
        save(savefilename, 'mvpa_st_stats', 'weight_si_st', 'slope_stats', 'engine_args', '-v7.3');
        if dobootstrap_mvpa_reg_st
            save(savefilename, 'region_objs_st', 'region_tables_st', 'stab_si_st', '-append');
        end
        if dosourcerecon_mvpa_reg_st
            save(savefilename, 'source_recon_obj_st', '-append');
        end
        fprintf('Saved %s\n', savefilename);
        clear mask_part excl_part

    end

else % LEGACY fmri_data/predict ENGINE, unchanged from v6.2 apart from the removed ooFmriDataObjML branch


%% FIT SINGLE-LEVEL MVPA MODELS
% -------------------------------------------------------------------------

% NOTE: algorithm choice set in a2_default_options.m

fprintf('\n\n');
printhdr(['RUNNING ', upper(algorithm_mvpa_reg_st)]);
fprintf('\n\n');

% RUN PREDICTIVE REGRESSION MODEL
%--------------------------------
    switch ml_method_mvpa_reg_st

    % CANLAB's PREDICT FUNCTION

        case 'predict'

            % CROSS-VALIDATION FOLD SELECTION

            % NOTE: balancing over groups, stratifying over subjects (i.e. leave whole
            % subject out)

            switch holdout_set_method_mvpa_reg_st

                case 'group'

                    group = fmri_dat.metadata_table.(group_identifier_dat_st);
                    cv = cvpartition2(group, 'Group',subject_id, 'GroupKFold', nfolds_mvpa_reg_st);
                        fold_labels = zeros(size(fmri_dat.dat,2),1);
                        for sub = 1:cv.NumTestSets
                            fold_labels(cv.test(sub)) = sub;
                        end

                case 'onesample'

                    cv = cvpartition2(size(fmri_dat.dat,2),'Group',subject_id, 'GroupKFold', nfolds_mvpa_reg_st);
                        fold_labels = zeros(size(fmri_dat.dat,2),1);
                        for sub = 1:cv.NumTestSets
                            fold_labels(cv.test(sub)) = sub;
                        end

                otherwise

                    error('\ninvalid option "%s" defined in holdout_set_method_mvpa_reg_st variable, choose between "group" and "onesample"\n\n',holdout_set_method_mvpa_reg_st);

            end % switch holdout_set_method

            % FIT MODEL

            t0 = tic;

            [cverr, stats, optout] = predict(fmri_dat, 'algorithm_name', algorithm_mvpa_reg_st, ...
                        'nfolds', fold_labels, 'error_type', 'mse', parallelstr_mvpa_reg_st, 'verbose', 0);

            t_end = toc(t0);        

            

        otherwise

            error('\ninvalid option "%s" defined in ml_method_mvpa_reg_st variable\n\n',ml_method_mvpa_reg_st);

    end % switch machine learning method


% VISUALIZE RESULTS
%------------------

fprintf('\n\n');
printhdr('VISUALIZING RESULTS');
fprintf('\n\n');

% PLOT OBSERVED VERSUS PREDICTED

fprintf('\n\n');
printhdr('Plotting observed versus predicted');
fprintf('\n\n');

    switch ml_method_mvpa_reg_st

        case 'predict'

            fprintf('\n%s r = %0.3f\n\n', algorithm_mvpa_reg_st, corr(stats.yfit, fmri_dat.Y));

            figure
            
            nr_subjs = max(unique(subject_id));
            
            colors = distinguishable_colors(nr_subjs);
            colors_cell = mat2cell(colors,ones(1,nr_subjs));
            [han,~,~,slope_stats] = line_plot_multisubject(fmri_dat.Y, stats.yfit, 'subjid', subject_id, 'group_avg_ref_line', 'MarkerTypes','d', 'colors', colors_cell);
            xlabel({['Observed ' behav_outcome_dat_st],'(across conditions)'},'FontSize',14); 
            ylabel({['Estimated ' behav_outcome_dat_st],'(cross validated)'},'FontSize',14);

            for i = 1:size(han.line_handles,2)
                han.line_handles(1,i).LineWidth = 2.5;
                han.point_handles(1,i).MarkerSize = 5;
            end
            
            han.grpline_handle.LineWidth = 7.5;
            han.grpline_handle.LineStyle = '-';
            han.grpline_handle.Color = 'r';
            
            ax = gca;
            ax.FontWeight = 'bold';

            set(gcf,'Color','w'); plugin_set_figure_size;
            drawnow, snapnow;


    end


% PLOT MONTAGE OF UNTHRESHOLDED WEIGHTS

fprintf('\n\n');
printhdr('Plotting unthresholded weight maps');
fprintf('\n\n');

    whmontage = 5;

    fprintf ('\nSHOWING UNTHRESHOLDED %s RESULTS, %s, SCALING: %s\n\n', upper(algorithm_mvpa_reg_st), mask_string, myscaling_mvpa_reg_st);

    figure

    o2 = canlab_results_fmridisplay([], 'compact');

        switch ml_method_mvpa_reg_st

            case 'predict'
                w = region(stats.weight_obj);

        end

    o2 = addblobs(o2, w, 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
    o2 = title_montage(o2, whmontage, [algorithm_mvpa_reg_st ' unthresholded ' mask_string]);

    figtitle = sprintf('%s_unthresholded_montage_%s_%s', algorithm_mvpa_reg_st, myscaling_mvpa_reg_st, mask_string);
    set(gcf, 'Tag', figtitle); plugin_set_figure_size;
    drawnow, snapnow;

    clear w, clear o2, clear figtitle


%% PERFORM BOOTSTRAPPING, AND/OR PERMUTATION TESTING ON SINGLE-LEVEL MVPA RESULTS IF REQUESTED
% --------------------------------------------------------------------------------------------

% BOOTSTRAP IF REQUESTED
%-----------------------

    if dobootstrap_mvpa_reg_st
        
        delete(gcp('nocreate'));
        c = parcluster('local'); % determine local number of cores, and initiate parallel pool with 80% of them
        nw = c.NumWorkers;
        parpool(round(0.8*nw));
        
        fprintf('\n\n');
        printhdr('BOOTSTRAPPING WEIGHT MAPS');
        fprintf('\n\n');

        t0_boot = tic;

        switch ml_method_mvpa_reg_st
    
            case 'predict'
                [~ , bs_stats] = predict(fmri_dat, 'algorithm_name', algorithm_mvpa_reg_st,...
                    'bootsamples', boot_n_mvpa_reg_st, 'nfolds', 1, 'error_type', 'mse', ...
                    parallelstr_mvpa_reg_st, 'verbose', 0);
                
        end

        t_end_boot = toc(t0_boot);

    elseif ~dobootstrap_mvpa_reg_st && doperm_mvpa_reg_st % bootstrap with few samples just to create a statistic_image weight object for use in permutation code below

        t0_boot = tic;

        [~ , bs_stats] = predict(fmri_dat, 'algorithm_name', algorithm_mvpa_reg_st,...
            'bootsamples', 20, 'nfolds', 1 , 'error_type', 'mse', ...
            parallelstr_mvpa_reg_st, 'verbose', 0);

        t_end_boot = toc(t0_boot);

    end

    
% PERFORM PERMUTATION TESTING IF REQUESTED
%----------------------------------------

% NOTE: code adapted from @pkragel s1_predict_anxiety_ratings_lassopcr.m -
% NEEDS CHECK BY PHIL!

    if doperm_mvpa_reg_st
        
        fprintf('\n\n');
        printhdr('PERFORMING PERMUTATION TESTING ON WEIGHT MAPS');
        fprintf('\n\n');

        t0_perm = tic;

        % OBTAIN PERMUTATION WEIGHTS

        null_beta = zeros(perm_n_mvpa_reg_st,size(fmri_dat.dat,1)); % number of permutations, number of voxels
        null_weights = zeros(perm_n_mvpa_reg_st,size(fmri_dat.dat,1));
        size_dat = size(fmri_dat.dat,1); % more efficient in parfor loop
        size_Y = size(fmri_dat.Y,1);

            parfor perm = 1:perm_n_mvpa_reg_st

                regress_stats_null = cell(max(fold_labels),1);
                betas_null = zeros(max(fold_labels),size_dat);

                random_inds=randperm(size_Y); % number of images/ratings over subjects
                temp_dat=fmri_dat;
                temp_dat.Y=temp_dat.Y(random_inds);

                switch ml_method_mvpa_reg_st

                    case 'predict'
                        [~, stats_null] = predict(temp_dat, 'algorithm_name', algorithm_mvpa_reg_st, 'nfolds', fold_labels, ...
                            'error_type', 'mse', parallelstr_mvpa_reg_st, 'verbose', 0);

                end

                for k = 1:max(fold_labels) % number of cv folds
                    regress_data_null = fmri_dat;
                    regress_data_null.X = stats_null.yfit(fold_labels==k);
                    regress_data_null.dat = regress_data_null.dat(:,fold_labels==k);
                    regress_stats_null{k} = regress(regress_data_null,'nodisplay','noverbose');
            %                         tv = replace_empty(regress_stats(k).b);
                    betas_null(k,:) = regress_stats_null{k}.b.dat(:,1);
                end

                null_beta(perm,:) = mean(betas_null);
                null_weights(perm,:) = stats_null.weight_obj.dat;

                perm/perm_n_mvpa_reg_st

            end % parfor loop over number of permutations

        % GET PROBABILITY FOR OBSERVED WEIGHTS FROM PERMUTATON WEIGHTS

            switch ml_method_mvpa_reg_st

                case 'predict'
                    mean_weight = stats.weight_obj.dat;

            end

            for weight = 1:size(null_weights,2)

                phat(weight) = 1-sum(mean_weight(weight) > null_weights(:,weight)) / (1+size(null_weights,1));

                switch perm_sidedness
                    case 'both'
                        phat(weight) = (length(find(abs(null_weights(:,weight)) > abs(mean_weight(weight))))+1) / (perm_n_mvpa_reg_st+1); 
                    case 'smaller'
                        phat(weight) = (length(find(null_weights(:,weight) < mean_weight(weight)))+1) / (perm_n_mvpa_reg_st+1);
                    case 'larger'
                        phat(weight) = (length(find(null_weights(:,weight) > mean_weight(weight)))+1) / (perm_n_mvpa_reg_st+1);
                end

            end

        clear weight;

        perm_stats_obj = bs_stats.weight_obj; % initiate perm_stats_obj as a statistic_image object identical to bs_stats.weight_obj - is easiest from existing object, but will not work if bootstrapping not (yet) performed
        perm_stats_obj.dat = mean_weight; % Store weights and p-values in statistic_image object
        perm_stats_obj.p = phat';

        t_end_perm = toc(t0_perm);
    
    end % if loop permutation


% VISUALIZE BOOTSTRAPPING, AND/OR PERMUTATION RESULTS
%----------------------------------------------------

    if dobootstrap_mvpa_reg_st || doperm_mvpa_reg_st
        
        fprintf('\n\n');
        printhdr('VISUALIZING BOOTSTRAPPING AND/OR PERMUTATION RESULTS');
        fprintf('\n\n');
        
    end

    % PLOT MONTAGE OF THRESHOLDED WEIGHTS AFTER BOOTSTRAPPING AND/OR PERMUTATION TESTING

    if dobootstrap_mvpa_reg_st

        fprintf ('\nSHOWING BOOTSTRAPPED %s RESULTS, %s, SCALING: %s\n\n', upper(algorithm_mvpa_reg_st), mask_string, myscaling_mvpa_reg_st);

        figure

        o2 = canlab_results_fmridisplay([], 'compact');

        t = bs_stats.weight_obj;
        t = threshold(t, q_threshold_mvpa_reg_st, 'fdr', 'k', k_threshold_mvpa_reg_st); 
        r = region(t);

        o2 = addblobs(o2, r, 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
        o2 = title_montage(o2, whmontage, [algorithm_mvpa_reg_st ' bootstrapped ' mask_string]);

        figtitle = sprintf('%s_%1.4f_bootstrap_FDR_montage_%s_%s', algorithm_mvpa_reg_st, q_threshold_mvpa_reg_st, myscaling_mvpa_reg_st, mask_string);
        set(gcf, 'Tag', figtitle); plugin_set_figure_size;
        drawnow, snapnow;

        clear w, clear o2, clear figtitle

    end % if loop bootstrap
    
    if doperm_mvpa_reg_st

        fprintf ('\nSHOWING PERMUTATION %s RESULTS, %s, SCALING: %s\n\n', upper(algorithm_mvpa_reg_st), mask_string, myscaling_mvpa_reg_st);

        figure

        o2 = canlab_results_fmridisplay([], 'compact');

        t = perm_stats_obj;
        t = threshold(t, q_threshold_mvpa_reg_st, 'fdr', 'k', k_threshold_mvpa_reg_st); 
        r = region(t);

        o2 = addblobs(o2, r, 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
        o2 = title_montage(o2, whmontage, [algorithm_mvpa_reg_st ' permutation ' mask_string]);

        figtitle = sprintf('%s_%1.4f_permutation_FDR_montage_%s_%s', algorithm_mvpa_reg_st, q_threshold_mvpa_reg_st, myscaling_mvpa_reg_st, mask_string);
        set(gcf, 'Tag', figtitle); plugin_set_figure_size;
        drawnow, snapnow;

        clear w, clear o2, clear figtitle

    end % if loop permutation
    

%% PERFORM SOURCE RECONSTRUCTION AKA STRUCTURE COEFFICIENTS ON SINGLE LEVEL MVPA MODELS IF REQUESTED
% --------------------------------------------------------------------------------------------------

    if dosourcerecon_mvpa_reg_st
        
        fprintf('\n\n');
        printhdr('SOURCE RECONSTRUCTION');
        fprintf('\n\n');
        
        fprintf('\n\n');
        printhdr('Calculating source reconstruction weights');
        fprintf('\n\n');

    % OBTAIN SOURCE RECONSTRUCTION WEIGHTS
    %-------------------------------------

        % NOTE: regress each voxel's activity onto yhat
        % Ref: Haufe et al, NeuroImage 2014

        regress_stats = cell(max(fold_labels),1);
        betas = zeros(max(fold_labels),size(fmri_dat.dat,1));

        for k = 1:max(fold_labels) % number of cv folds

            regress_data = fmri_dat;
            
            switch ml_method_mvpa_reg_st
    
                case 'predict'
                    regress_data.X = stats.yfit(fold_labels==k);
                    
            end
            
            regress_data.dat = regress_data.dat(:,fold_labels==k);
            regress_stats{k} = regress(regress_data,'nodisplay','noverbose');
%                         tv = replace_empty(regress_stats(k).b);
            betas(k,:) = regress_stats{k}.b.dat(:,1);

        end % for loop over folds

        clear k;

        mean_beta = mean(betas);
        
        source_recon_data_obj = stats.weight_obj; % initialize as fmri_data object with correct volInfo
        source_recon_data_obj.dat = mean_beta';
        

    % VISUALIZE UNTHRESHOLDED SOURCE RECONSTRUCTION RESULTS
    % -----------------------------------------------------
    
        fprintf('\n\n');
        printhdr('Visualizing unthresholded source reconstruction maps');
        fprintf('\n\n');
        
        fprintf ('\nSHOWING UNTHRESHOLDED SOURCE RECONSTRUCTION %s RESULTS, %s, SCALING: %s\n\n', upper(algorithm_mvpa_reg_st), mask_string, myscaling_mvpa_reg_st);

        figure

        o2 = canlab_results_fmridisplay([], 'compact');

        w = region(source_recon_data_obj);

        o2 = addblobs(o2, w, 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
        o2 = title_montage(o2, whmontage, [algorithm_mvpa_reg_st ' unthresholded source reconstruction' mask_string]);

        figtitle = sprintf('%s_unthresholded_source_reconstruction_montage_%s_%s', algorithm_mvpa_reg_st, myscaling_mvpa_reg_st, mask_string);
        set(gcf, 'Tag', figtitle); plugin_set_figure_size;
        drawnow, snapnow;

        clear w, clear o2, clear figtitle
    
    end % if loop source reconstruction
    
    
    if dosourcerecon_perm_mvpa_reg_st
        
    % PERFORM PERMUTATION ON SOURCE RECONSTRUCTION WEIGHTS
    % ----------------------------------------------------
    
        fprintf('\n\n');
        printhdr('Permutation tests on source reconstruction maps');
        fprintf('\n\n');

        % GET PROBABILITY FOR OBSERVED SOURCE RECONSTRUCTION WEIGHTS FROM PERMUTATON WEIGHTS

        for beta = 1:size(null_beta,2)

            phat_srec(beta) = 1-sum(mean_beta(beta) > null_beta(:,beta)) / (1+size(null_beta,1));

            switch perm_sidedness
                case 'both'
                    phat_srec(beta) = (length(find(abs(null_beta(:,beta)) > abs(mean_beta(beta))))+1) / (perm_n_mvpa_reg_st+1); 
                case 'smaller'
                    phat_srec(beta) = (length(find(null_beta(:,beta) < mean_beta(beta)))+1) / (perm_n_mvpa_reg_st+1);
                case 'larger'
                    phat_srec(beta) = (length(find(null_beta(:,beta) > mean_beta(beta)))+1) / (perm_n_mvpa_reg_st+1);
            end

        end

        source_recon_perm_stats_obj = bs_stats.weight_obj;
        source_recon_perm_stats_obj.dat = mean_beta';
        source_recon_perm_stats_obj.p = phat_srec';
        
        % VISUALIZE THRESHOLDED SOURCE RECONSTRUCTION RESULTS AFTER PERMUTATION
        
        fprintf('\n\n');
        printhdr('Visualizing thresholded source reconstruction maps after permutation tests');
        fprintf('\n\n');

        fprintf ('\nSHOWING PERMUTATION SOURCE RECONSTRUCTION %s RESULTS, %s, SCALING: %s\n\n', upper(algorithm_mvpa_reg_st), mask_string, myscaling_mvpa_reg_st);

        figure

        o2 = canlab_results_fmridisplay([], 'compact');

        t = source_recon_perm_stats_obj;
        t = threshold(t, q_threshold_mvpa_reg_st, 'fdr', 'k', k_threshold_mvpa_reg_st); 
        r = region(t);

        o2 = addblobs(o2, r, 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
        o2 = title_montage(o2, whmontage, [algorithm_mvpa_reg_st ' permutation source reconstruction ' mask_string]);

        figtitle = sprintf('%s_%1.4f_permutation_source_reconstruction_FDR_montage_%s_%s', algorithm_mvpa_reg_st, q_threshold_mvpa_reg_st, myscaling_mvpa_reg_st, mask_string);
        set(gcf, 'Tag', figtitle); plugin_set_figure_size;
        drawnow, snapnow;

        clear w, clear o2, clear figtitle
       
    end % if loop permutation testing on source reconstruction
    
    
%% SAVE STATS FOR SINGLE LEVEL MODELS
% -------------------------------------------------------------------------

if dosavemvparegstats
    
    fprintf('\n\n');
    printhdr('SAVING SINGLE LEVEL RESULTS');
    fprintf('\n\n');
    
    if exist('maskname_short', 'var')
        
        if ~isempty(cons2exclude_dat_st)
            savefilename = fullfile(resultsdir, ['single_trial_', myscaling_mvpa_reg_st, '_', maskname_short, '_', algorithm_mvpa_reg_st, '_', behav_outcome_dat_st, '_exclude_cond_', char([cons2exclude_dat_st{:}]), '_', results_suffix, '_results.mat']);
            
        else
            savefilename = fullfile(resultsdir, ['single_trial_', myscaling_mvpa_reg_st, '_', maskname_short, '_', algorithm_mvpa_reg_st, '_', behav_outcome_dat_st, '_', results_suffix, '_results.mat']);
        
        end
        
    else
        
        if ~isempty(cons2exclude_dat_st)
                        savefilename = fullfile(resultsdir, ['single_trial_', myscaling_mvpa_reg_st, '_', algorithm_mvpa_reg_st, '_', behav_outcome_dat_st, '_exclude_cond_', char([cons2exclude_dat_st{:}]), '_', results_suffix, '_results.mat']);
            
        else
            savefilename = fullfile(resultsdir, ['single_trial_', myscaling_mvpa_reg_st, '_', algorithm_mvpa_reg_st, '_', behav_outcome_dat_st, '_', results_suffix, '_results.mat']);
        
        end
    end
    
    
    switch ml_method_mvpa_reg_st
        
        case 'predict'
    
            save(savefilename, 'stats','slope_stats', '-v7.3');
            
    end
    
    
    if dobootstrap_mvpa_reg_st
        save(savefilename,'bs_stats', '-append');
    end

    if doperm_mvpa_reg_st
        save(savefilename,'perm_stats_obj', '-append');
    end

    if dosourcerecon_mvpa_reg_st
        save(savefilename,'source_recon_data_obj', '-append');
    end 

    if dosourcerecon_perm_mvpa_reg_st
        save(savefilename,'source_recon_perm_stats_obj', '-append');
    end 
        
end
        
end % if ml_method_mvpa_reg_st


%% FIT MULTILEVEL MVPA MODEL
% -------------------------------------------------------------------------

if domultilevel_mvpa_reg_st

    % NEW WIP CODE
    %-------------
    
    fmri_dat.metadata_table.(subj_identifier_dat_st) = subject_id;
    
    % DEFINE ALGORITHM
    
    clear alg

    alg = mlpcrRegressor('randInt',true,'cpca',false,'batch_id_funhan',@(X)(X.metadata));

%             alg.fit(fmri_dat.dat', fmri_dat.Y); % fit alg with brain data as predictor, Y as outcome; note that fields of alg get filled
    % NOTE: fit is not strictly necessary at this stage, but a good test
    alg_params = alg.get_params; % get to know the hyperparams for this algorithm, which we want to optimize

    % NOTE: hyperparms for mlpcrRegressor

%             bt_dim = Inf;
%             wi_dim = Inf;
%             cpca = false; % balances number of trials per subject, but we
%             keep it to false now to be consistent with single level
%             scenario - it could be implemented there too
%             randInt = false;
%             randSlope = false; % probably not really needed, increases computation time

    % DEFINE FEATURE EXTRACTOR

    featConstructor_han = @(X)(X.metadata_table.(subj_identifier_dat_st));
    extractVxl = fmri2VxlFeatTransformer('metadataConstructor_funhan',featConstructor_han); % initiate extractVxl as an empty fmri2VxlFeatTransformer object; other transformers in Github repo/transformers
    extractVxl.fit(fmri_dat); % transformer takes fmri_data_st object as input and stores its metadata in the brainmodel property (in the .volInfo field, nifti header style data)
    % NOTE: fit is not strictly necessary at this stage, but a good test

    % DEFINE PIPELINE

    fmri_pipeline = pipeline({{'featExt',extractVxl},{'alg',alg}}); % define fmri_pcr as a pipeline object including the feature transformer and the algorithm defined above; names are arbitrary
    fmri_pipeline.fit(fmri_dat,fmri_dat.Y);
    % NOTE: fit is not strictly necessary at this stage, but a good test

    % INNER CROSS-VALIDATION FUNCTION

    switch holdout_set_method_mvpa_reg_st

        case 'group'
            innercv = @(X,Y) cvpartition2(X.metadata_table.(group_identifier_dat_st), 'GroupKFold', nfolds_mvpa_reg_st, 'Group', X.metadata_table.(subj_identifier_dat_st));

        case 'onesample'
            innercv = @(X,Y) cvpartition2(size(Y,1), 'GroupKFold', nfolds_mvpa_reg_st, 'Group', X.metadata_table.(subj_identifier_dat_st)); % define innercv as handle for anonymous function cvpartition2; other partitioners in Github repo/partitioners

    end
    % NOTE: we use metadata_table here, since the input to bo.fit is the
    % fmri_data_st object fmri_dat, which has a metadata_table field

    cv_folds_mvpa_reg_st = innercv(fmri_dat,fmri_dat.Y); 
    % NOTE: get cross-validation folds, not strictly necessary, but a good test

    % DEFINE BAYESIAN OPTIMIZATION

    scaling = 0.8;
    wi_dims = optimizableVariable('alg__wi_dim',[1,floor(scaling*(rank(fmri_dat.dat)-n_subj)*(nfolds_mvpa_reg_st-1)/nfolds_mvpa_reg_st)],'Type','integer');
    bt_dims = optimizableVariable('alg__bt_dim',[0,floor((nfolds_mvpa_reg_st-1)/nfolds_mvpa_reg_st*n_subj)-1],'Type','integer');

    % NOTE: Type and number of hyperparams to optimize depends on algorithm (check alg.get_params above), as well as other settings

    bayesOptParams = {[wi_dims,bt_dims], 'AcquisitionFunctionName','expected-improvement-plus',...
        'MaxObjectiveEvaluations',45, 'UseParallel', false, 'verbose',1};

    bo = bayesOptCV(fmri_pipeline,innercv,@get_mse,bayesOptParams); % consider l2norm images scaling option above to work with @get_mse - look at loss landscape in plots; alternative is to get rid of optimization and use max number of components
    bo.fit(fmri_dat,fmri_dat.Y);
    bo_numcomponents = [bo.estimator.estimator.wi_dim,bo.estimator.estimator.bt_dim];

    % OUTER CROSS-VALIDATION FUNCTION

    switch holdout_set_method_mvpa_reg_st

        case 'group'
            outercv = @(X,Y) cvpartition2(X.metadata_table.(group_identifier_dat_st), 'GroupKFold', nfolds_mvpa_reg_st, 'Group', X.metadata_table.(subj_identifier_dat_st));

        case 'onesample'
            outercv = @(X,Y) cvpartition2(size(Y,1), 'GroupKFold', nfolds_mvpa_reg_st, 'Group', X.metadata_table.(subj_identifier_dat_st)); % define innercv as handle for anonymous function cvpartition2; other partitioners in Github repo/partitioners

    end
    % NOTE: we use metadata_table here, since the input to cvGS.do is the
    % fmri_data_st object fmri_dat, which has a metadata_table field

    % ESTIMATE CROSS-VALIDATED MODEL PERFORMANCE

    cvGS = crossValScore(bo, outercv, @get_mse, 'n_parallel', nfolds_mvpa_reg_st, 'verbose', true);
    % NOTE: Bogdan advises not parallizing too much for the purpose of Bayesian
    % model optimization, since each step learns from the previous one, so we
    % only parallelize the outer cv loop with 1 core per outer cv fold,
    % resulting in very acceptable runtimes (on LaBGAS server with 128 GB RAM)

    cvGS.do(fmri_dat, fmri_dat.Y);
    cvGS.do_null(); % fits null model - intercept only
    fold_labels = cvGS.fold_lbls;

    % CREATE FMRI_DATA OBJECTS WITH THE BETAS FOR VISUALIZATION PURPOSES

    weight_obj = bo.estimator.transformers{1}.brainModel; % empty .dat at this stage
    weight_obj.dat = bo.estimator.estimator.B(:); % fills mdl.dat with betas of the sum

    wi_weight_obj = bo.estimator.transformers{1}.brainModel; % empty .dat at this stage
    wi_weight_obj.dat = bo.estimator.estimator.Bw(:); % fills mdl.dat with betas

    bt_weight_obj = bo.estimator.transformers{1}.brainModel; % empty .dat at this stage
    bt_weight_obj.dat = bo.estimator.estimator.Bb(:); % fills mdl.dat with betas
    
    % PLOT OBSERVED VERSUS PREDICTED
    
    fprintf('\n\n');
    printhdr('Plotting observed versus predicted');
    fprintf('\n\n');

%     switch ml_method_mvpa_reg_st
% 
%         case 'predict'
% 
%             fprintf('\n%s r = %0.3f\n\n', algorithm_mvpa_reg_st, corr(stats.yfit, fmri_dat.Y));
% 
%             figure
%             
%             nr_subjs = max(unique(subject_id));
%             
%             colors = distinguishable_colors(nr_subjs);
%             colors_cell = mat2cell(colors,ones(1,nr_subjs));
%             [han,~,~,slope_stats] = line_plot_multisubject(fmri_dat.Y, stats.yfit, 'subjid', subject_id, 'group_avg_ref_line', 'MarkerTypes','d', 'colors', colors_cell);
%             xlabel({['Observed ' behav_outcome_dat_st],'(across conditions)'},'FontSize',14); 
%             ylabel({['Estimated ' behav_outcome_dat_st],'(cross validated)'},'FontSize',14);
% 
%             for i = 1:size(han.line_handles,2)
%                 han.line_handles(1,i).LineWidth = 2.5;
%                 han.point_handles(1,i).MarkerSize = 5;
%             end
%             
%             han.grpline_handle.LineWidth = 7.5;
%             han.grpline_handle.LineStyle = '-';
%             han.grpline_handle.Color = 'r';
%             
%             ax = gca;
%             ax.FontWeight = 'bold';
% 
%             set(gcf,'WindowState','Maximized','Color','w');
%             drawnow, snapnow;
% 
% 
%         case 'oofmridataobj'

            for y = 1:size(cvGS.Y,2)
                r(y,1) = corr(cvGS.yfit{y},cvGS.Y{y});
            end

            cv_r = mean(r); % average r(yfit,y) over folds = cv correlation

            cv_mse = mean(cvGS.scores); % average MSE over folds = cv model performance

            fprintf('\n%s cross-validated r = %0.3f\n\n', algorithm_mvpa_reg_st, cv_r);
            fprintf('\n%s cross-validated mse = %0.3f\n\n', algorithm_mvpa_reg_st, cv_mse);

            f1 = cvGS.plot; % plots predicted versus observed

            plugin_set_figure_size;
            drawnow, snapnow;

%     end


    % PLOT MONTAGE OF UNTHRESHOLDED WEIGHTS

    fprintf('\n\n');
    printhdr('Plotting unthresholded weight maps');
    fprintf('\n\n');

    whmontage = 5;
    
    % total

    fprintf ('\nSHOWING UNTHRESHOLDED MULTILEVEL %s RESULTS, %s, TOTAL EFFECT, SCALING: %s\n\n', upper(algorithm_mvpa_reg_st), mask_string, myscaling_mvpa_reg_st);

    figure;

    o2 = canlab_results_fmridisplay([], 'compact');

%         switch ml_method_mvpa_reg_st
% 
%             case 'predict'
%                 w = region(stats.weight_obj);

%             case 'oofmridataobj'
                w = region(weight_obj);

%         end

    o2 = addblobs(o2, w, 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
    o2 = title_montage(o2, whmontage, ['multilevel ' algorithm_mvpa_reg_st ' total effect, unthresholded ' mask_string]);

    figtitle = sprintf('%s_unthresholded_montage_multilevel_total_%s_%s', algorithm_mvpa_reg_st, myscaling_mvpa_reg_st, mask_string);
    set(gcf, 'Tag', figtitle); plugin_set_figure_size;
    drawnow, snapnow;

    clear w, clear o2, clear figtitle
    
    % within
    
    fprintf ('\nSHOWING UNTHRESHOLDED MULTILEVEL %s RESULTS, %s, WITHIN-SUBJECT EFFECT, SCALING: %s\n\n', upper(algorithm_mvpa_reg_st), mask_string, myscaling_mvpa_reg_st);

    figure;

    o2 = canlab_results_fmridisplay([], 'compact');

%         switch ml_method_mvpa_reg_st
% 
%             case 'predict'
%                 w = region(stats.weight_obj);

%             case 'oofmridataobj'
                w = region(wi_weight_obj);

%         end

    o2 = addblobs(o2, w, 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
    o2 = title_montage(o2, whmontage, ['multilevel ' algorithm_mvpa_reg_st ' within-subject effect, unthresholded ' mask_string]);

    figtitle = sprintf('%s_unthresholded_montage_multilevel_within_%s_%s', algorithm_mvpa_reg_st, myscaling_mvpa_reg_st, mask_string);
    set(gcf, 'Tag', figtitle); plugin_set_figure_size;
    drawnow, snapnow;

    clear w, clear o2, clear figtitle
    
    % between
    
    fprintf ('\nSHOWING UNTHRESHOLDED MULTILEVEL %s RESULTS, %s, BETWEEN-SUBJECT EFFECT, SCALING: %s\n\n', upper(algorithm_mvpa_reg_st), mask_string, myscaling_mvpa_reg_st);

    figure;

    o2 = canlab_results_fmridisplay([], 'compact');

%         switch ml_method_mvpa_reg_st
% 
%             case 'predict'
%                 w = region(stats.weight_obj);

%             case 'oofmridataobj'
                w = region(bt_weight_obj);

%         end

    o2 = addblobs(o2, w, 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
    o2 = title_montage(o2, whmontage, ['multilevel ' algorithm_mvpa_reg_st ' between-subject effect, unthresholded ' mask_string]);

    figtitle = sprintf('%s_unthresholded_montage_multilevel_between_%s_%s', algorithm_mvpa_reg_st, myscaling_mvpa_reg_st, mask_string);
    set(gcf, 'Tag', figtitle); plugin_set_figure_size;
    drawnow, snapnow;

    clear w, clear o2, clear figtitle
            
            
    % OLD PREDICT CODE, COULD BE REINTEGRATED
    %---------------------------------------- 
    
%     % DETERMINE MAXIMUM NUMBER OF COMPONENTS
%     %---------------------------------------
% 
%     max_comp = floor(size(fmri_dat.dat,2).*0.75 - n_subj);
% 
%     % NOTE: we specify the maximum number of components as < the number of columns in
%     % fmri_dat.dat (n_subjects*n_conditions(in every fold)) to avoid overfitting in multilevel models, 
%     % where we need to leave df for the random intercepts (upper bound 1 df per random intercept hence subject)
% 
%     % FIT SINGLE LEVEL MODEL
%     %-----------------------
% 
%     [sl_cverr, sl_stats,sl_optout] = fmri_dat.predict('algorithm_name','cv_pcr',...
%         'nfolds',fold_labels, 'numcomponents',max_comp);
%     fprintf('PCR r = %0.3f\n', corr(sl_stats.yfit,fmri_dat.Y));
% 
%     figure
% 
%     line_plot_multisubject(fmri_dat.Y, sl_stats.yfit, 'subjid', subject_id);
%     xlabel({['Observed ' behav_outcome_dat_st],'(average over conditions)'}); ylabel({['PCR Estimated ' behav_outcome_dat_st],'(cross validated)'})
% 
%     set(gcf, 'WindowState','maximized');
%     drawnow, snapnow;
% 
%     figure
% 
%     sl_stats.weight_obj.montage;
% 
%     set(gcf, 'WindowState','maximized');
%     drawnow, snapnow;
% 
% 
%     % FIT MULTILEVEL MODEL W/FIXED PARAMETER ESTIMATION
%     %--------------------------------------------------
% 
%     % split maximum amount of components in between and within
% 
%     n_bt_comp = floor(0.75*n_subj);
%     n_wi_comp = max_comp - n_bt_comp;
% 
%     % NOTE: max between = n_subj IN EVERY FOLD (hence n_subj - 20% in 5-fold CV), 
%     % and you want to put more money on within since this typically explains
%     % more variance
% 
%     % overall model prediction
% 
%     [ml_cverr, ml_stats, ml_optout] = fmri_dat.predict('algorithm_name','cv_mlpcr',...
%         'nfolds',fold_labels,'numcomponents',[n_bt_comp, n_wi_comp],'subjIDs',subject_id);
%     fprintf('multilevel PCR r = %0.3f\n',corr(ml_stats.yfit, fmri_dat.Y));
% 
%     % NOTE: algorithm option 'cv_mlpcr' requires subject identifier,
%     % which makes sense since this is a multilevel/mixed model
%     % note that fold labels are the same, since they respect subject membership
% 
%     figure
% 
%     line_plot_multisubject(fmri_dat.Y, ml_stats.yfit, 'subjid', subject_id);
%     xlabel({['Observed ' behav_outcome_dat_st],'(average over conditions)'}); ylabel({['MLPCR Estimated ' behav_outcome_dat_st],'(cross validated)'})
% 
%     set(gcf, 'WindowState','maximized');
%     drawnow, snapnow;
% 
%     figure
% 
%     ml_stats.weight_obj.montage;
% 
%     set(gcf, 'WindowState','maximized');
%     drawnow, snapnow;
% 
%     figure
% 
%     subplot(1,2,1)
%     line_plot_multisubject(sl_stats.yfit, ml_stats.yfit, 'subjid', subject_id);
%     xlabel({'PCR model prediction'}); ylabel('Multilevel PCR model prediction');
%     axis square
%     subplot(1,2,2);
%     plot(sl_optout{1}(:),ml_optout{1}(:),'.');
%     lsline;
%     xlabel('PCR model weights'); ylabel('Multilevel PCR model weights');
%     axis square
% 
%     set(gcf, 'WindowState','maximized');
%     drawnow, snapnow;
% 
%     % NOTE: contrary to @bogpetre's walkthrough, the
%     % pcr and the multilevel pcr models are not exactly equivalent anymore
%     % since I have been specifying the number of components
% 
%     % get the variance explained by the between and within component
% 
%     % NOTE: These functions call the same thing under the hood, 
%     % but simply perform cross validation using ONLY between or within
%     % subject models.
% 
%     [ml_bt_cverr, ml_bt_stats] = fmri_dat.predict('algorithm_name','cv_mlpcr_bt',...
%         'nfolds',fold_labels,'numcomponents',[n_bt_comp, n_wi_comp],'subjIDs',subject_id, 'verbose', 1, 'useparallel', 1);
%     pred_bt = ml_bt_stats.yfit;
% 
%     [ml_wi_cverr, ml_wi_stats] = fmri_dat.predict('algorithm_name','cv_mlpcr_wi',...
%         'nfolds',fold_labels,'numcomponents',[n_bt_comp, n_wi_comp],'subjIDs',subject_id, 'verbose', 1, 'useparallel', 1);
%     pred_wi = ml_wi_stats.yfit;
% 
%     % NOTE: algorithm options are created by bogpetre
% 
%     fprintf('Between subject PCR components r = %0.3f\n', corr(ml_bt_stats.yfit, fmri_dat.Y));
%     fprintf('Within subject PCR components r = %0.3f\n', corr(ml_wi_stats.yfit, fmri_dat.Y));
% 
%     figure
% 
%     subplot(1,2,1)
%     line_plot_multisubject(fmri_dat.Y, pred_bt, 'subjid', subject_id);
%     xlabel({['Observed ' behav_outcome_dat_st]}); ylabel('Between subject components'' prediction');
%     axis square
%     subplot(1,2,2)
%     line_plot_multisubject(fmri_dat.Y, pred_wi, 'subjid', subject_id);
%     xlabel({['Observed ' behav_outcome_dat_st]}); ylabel('Within subject components'' prediction');
%     axis square
% 
%     set(gcf, 'WindowState','maximized');
%     drawnow, snapnow;
% 
% 
%     % FIT MULTiLEVEL MODEL W/ MIXED PARAMETER ESTIMATION
%     %---------------------------------------------------
% 
%     % NOTE: this is not part of the walkthrough yet, but @bogpetre pushed
%     % mlpcr3 function to CanlabCore
% 
%     % NOTE bogpetre:
%     % main function is mlpcr3, so help mlpcr3 for usage options.
%     % basically it's the same as cv_mlpcr, except there's a randInt, randSlope and fitlmeOpts now
%     % fitlmeOpts get passed on to fitlme. It picks some sensible defaults
%     % randSlope makes things much slower. randInt is roughly the sae order of magnitude as running the fixed effects version
%     % the function defaults to fixed effects by default, so it's a drop in replacement
%     % for mlpcr2.m (aka cv_mlpcr)
% 
%     % overall model prediction including random intercept only
% 
%     [ml3_cverr, ml3_stats, ml3_optout] = fmri_dat.predict('algorithm_name','cv_mlpcr3',...
%         'nfolds',fold_labels,'numcomponents',[n_bt_comp, n_wi_comp],'subjIDs',subject_id, 'randInt', 1);
% 
%     fprintf('multilevel PCR r = %0.3f\n',corr(ml3_stats.yfit, fmri_dat.Y));
% 
%     % NOTE: compare with code in previous section and note change of algorithm_name option to cv_mlpcr3 and addition of randInt
%     % option - see help mlpcr3 for more details
% 
%     figure
% 
%     line_plot_multisubject(fmri_dat.Y, ml3_stats.yfit, 'subjid', subject_id);
%     xlabel({['Observed ' behav_outcome_dat_st],'(average over conditions)'}); ylabel({['MLPCR3 Estimated ' behav_outcome_dat_st],'(cross validated)'})
% 
%     set(gcf, 'WindowState','maximized');
%     drawnow, snapnow;
% 
%     figure
% 
%     ml3_stats.weight_obj.montage;
% 
%     set(gcf, 'WindowState','maximized');
%     drawnow, snapnow;
% 
%     figure
% 
%     subplot(1,2,1)
%     line_plot_multisubject(ml_stats.yfit, ml3_stats.yfit, 'subjid', subject_id);
%     xlabel({'Multilevel PCR model prediction'}); ylabel('Multilevel PCR model random int model prediction');
%     axis square
%     subplot(1,2,2);
%     plot(ml_optout{1}(:),ml3_optout{1}(:),'.');
%     lsline;
%     xlabel('Multilevel PCR model weights'); ylabel('Multilevel PCR model random int model weights');
%     axis square
% 
%     set(gcf, 'WindowState','maximized');
%     drawnow, snapnow;
% 
%     % NOTE: models are very similar but not exactly equivalent
% 
%     % overall model prediction including random intercept and random slope
% 
%     [ml3rs_cverr, ml3rs_stats, ml3rs_optout] = fmri_dat.predict('algorithm_name','cv_mlpcr3',...
%         'nfolds',fold_labels,'numcomponents',[n_bt_comp, n_wi_comp],'subjIDs',subject_id, 'randInt', 1, 'randSlope', 1);
% 
%     fprintf('multilevel PCR r = %0.3f\n',corr(ml3rs_stats.yfit, fmri_dat.Y));
% 
%     figure
% 
%     line_plot_multisubject(fmri_dat.Y, ml3rs_stats.yfit, 'subjid', subject_id);
%     xlabel({['Observed ' behav_outcome_dat_st],'(average over conditions)'}); ylabel({['MLPCR3 Estimated ' behav_outcome_dat_st],'(cross validated)'})
% 
%     set(gcf, 'WindowState','maximized');
%     drawnow, snapnow;
% 
%     figure
% 
%     ml3rs_stats.weight_obj.montage;
% 
%     set(gcf, 'WindowState','maximized');
%     drawnow, snapnow;


    %% SAVE STATS FOR MULTILEVEL MODELS
    %--------------------------------------------------------------------------
    
    if dosavemvparegstats
        
        fprintf('\n\n');
        printhdr('SAVING MULTILEVEL RESULTS');
        fprintf('\n\n');
    
        if exist('maskname_short', 'var')
        
            if ~isempty(cons2exclude_dat_st)
                savefilename = fullfile(resultsdir, ['single_trial_multilevel_', myscaling_mvpa_reg_st, '_', maskname_short, '_', algorithm_mvpa_reg_st, '_', behav_outcome_dat_st, '_exclude_cond_', char([cons2exclude_dat_st{:}]), '_', results_suffix, '_results.mat']);

            else
                savefilename = fullfile(resultsdir, ['single_trial_multilevel_', myscaling_mvpa_reg_st, '_', maskname_short, '_', algorithm_mvpa_reg_st, '_', behav_outcome_dat_st, '_', results_suffix, '_results.mat']);

            end
        
        else
        
            if ~isempty(cons2exclude_dat_st)
                            savefilename = fullfile(resultsdir, ['single_trial_multilevel_', myscaling_mvpa_reg_st, '_', algorithm_mvpa_reg_st, '_', behav_outcome_dat_st, '_exclude_cond_', char([cons2exclude_dat_st{:}]), '_', results_suffix, '_results.mat']);

            else
                savefilename = fullfile(resultsdir, ['single_trial_multilevel_', myscaling_mvpa_reg_st, '_', algorithm_mvpa_reg_st, '_', behav_outcome_dat_st, '_', results_suffix, '_results.mat']);

            end
        end
        
        save(savefilename, 'weight_obj','wi_weight_obj','bt_weight_obj', '-v7.3');
        
    end
    
end % if loop multilevel

