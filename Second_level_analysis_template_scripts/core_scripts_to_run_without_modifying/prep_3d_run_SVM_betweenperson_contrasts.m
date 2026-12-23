%% prep_3d_run_SVM_betweenperson_contrasts.m
%
%
% *USAGE*
%
% This script classifies GROUP MEMBERSHIP (e.g. patients vs controls) from one
% image per subject - a contrast image (default) or a condition image - with a
% cross-validated linear SVM, and saves the results for
% c2b_SVM_betweenperson_contrasts.m, which bootstraps the weight map and
% displays everything.
%
% Run this script headless from the Linux command line (the default), which
% publishes the html report and fails loudly if the script errors:
%
%   /data/master_github_repos/LaBGAScore/clean/labgascore_run_headless.sh -d /data/proj_xxx \
%       -s <proj>_secondlevel_m<M>_s0_a_set_up_paths_always_run_first \
%       <proj>_secondlevel_m<M>_s<N>_prep_3d_run_SVM_betweenperson_contrasts
%
% Or, interactively (use this when debugging):
%
%   LaBGAScore_prov_publish('prep_3d_run_SVM_betweenperson_contrasts', htmlsavedir)
%
% NOTE: publish() catches a script error into the html and returns normally, so
% a crashed run looks exactly like a successful one. Prefer the routes above.
%
%
% *WHAT IT DOES, PER CONTRAST (OR CONDITION)*
%
% 1. svm_betweenperson_get_data: the image of every subject, masked with
%    maskname_svm_between (resampled to the data grid by
%    plugin_resample_mask_to_data), label = DAT.BETWEENPERSON group (+1/-1).
%    Subjects with another group code or an empty image are dropped.
% 2. svm_betweenperson_predictive_model: linear SVM (fitclinear, fitted in
%    the span of the training subjects from one Gram matrix: exact, fast),
%    K folds stratified on group, repeated over 10 fold splits by default;
%    C = 1 where a training fold is separable, else tuned by an inner CV
%    (criterion AUC); classes weighted equally ('Prior','uniform'). Primary
%    metric: AUC of the repeat-averaged decision values with a DeLong 95% CI;
%    balanced accuracy, sensitivity and specificity alongside. Inference:
%    nperm permutations of the WHOLE repeated procedure (tuning decision and
%    tuning included), labels shuffled within outer folds. Then the model is
%    refitted on all subjects at the median log10 C over the folds, for the
%    weight map and c2b's bootstrap.
%    NUISANCE (optional, columns of DAT.BETWEENPERSON.(field){c}): folds
%    stratified on cv_strata_svm_between; covs_svm_between regressed out of
%    the images IN-FOLD (training subjects only, as LaBGAScore's PLS and
%    elastic net pipelines); folds_var_svm_between for leave-one-site-out; a
%    group x level table of every nuisance factor (levels holding one class
%    flagged) and the NUISANCE BENCHMARK, the cross-validated AUC of the
%    nuisance variables alone on the same folds.
% 3. Optionally svm_betweenperson_searchlight: ridge classifier per sphere,
%    closed-form K-fold CV on the SAME folds, AUC per sphere, the same number
%    of permutations, TFCE and max-statistic FWE (primary), plus the TFCE
%    per-voxel p and its FDR q (secondary; c2b's tfce_correction_svm_between).
%
% The within-person counterpart (two conditions of the same subjects) is
% prep_3c_run_SVMs_on_contrasts_masked.m.
%
%
% *OPTIONS*
%
% Set in a2_set_default_options (prep_3d section); all have guarded defaults
% below, so a study a2 that predates them keeps working.
%
% * mygroupnamefield_svm_between    'contrasts' (default: DATA_OBJ_CON*) or 'conditions'
%                                   (DATA_OBJ / DATA_OBJsc: the condition images, which
%                                   replaces the retired prep_3e)
% * cons2svm_between                indices of the contrasts (or conditions) to run; [] = all
% * groupvar_svm_between            column of DAT.BETWEENPERSON.(field){c} holding the group,
%                                   default 'group'; falls back to DAT.BETWEENPERSON.group
% * myscaling_svm_between           'raw' (DATA_OBJ_CON / DATA_OBJ), 'scaled' (z-scored
%                                   conditions: DATA_OBJ_CONsc / DATA_OBJsc),
%                                   'scaled_contrasts' (DATA_OBJ_CONscc, contrasts only) or
%                                   'zscorevoxels' (raw images, every voxel z-scored across
%                                   subjects, label-blind; as prep_3c)
% * maskname_svm_between            mask; default maskname_svm, then none
% * tune_C_svm_between              'auto' (default): per outer fold, C = 1 when the
%                                   training subjects are separable at C = 1 (whole
%                                   brain: always), else nested C; true: always nested;
%                                   false: C = 1
%    inner_k_svm_between            inner folds, default 4
% * nfolds_svm_between              outer folds, default 5
% * repeat_folds_svm_between        outer CV repeats, default 10: decision values averaged
%                                   over repeats, permutation test of the whole repeated
%                                   procedure (one 5-fold split of ~200 subjects is noisy:
%                                   AUC 0.578 vs 0.635 on two splits, proj_eBPT_Yoni)
% * cv_seed_svm_between             default 20261221
% * balance_svm_between             true (default): classes weighted equally in the SVM loss
% * nperm_svm_between               permutations, default 1000 (5000 for publication)
% * folds_svm_between               [] (default) or a per-subject fold vector, e.g. TDT's
%                                   chunks, for a like-for-like comparison
%
%   NUISANCE: all {} / '' by default, i.e. off. Columns of DAT.BETWEENPERSON.(field){c}
%   (the prep_1b table); subjects with a missing value in any of them are dropped.
%   Numeric columns are continuous, any other column (text, categorical, logical) a
%   factor, dummy-coded k - 1: store a site code as text or categorical, not 0/1/2.
% * cv_strata_svm_between           {} or columns to balance across the outer folds IN
%                                   ADDITION to group (joint levels), e.g. {'site'}: keeps
%                                   a small site or scanner from piling up in a few folds
% * covs_svm_between                {} or columns regressed out of the images IN-FOLD:
%                                   coefficients from each training set only (outer and
%                                   inner folds), applied to its test subjects; the model on
%                                   all subjects (weight map, c2b bootstrap) uses images
%                                   residualised on all subjects. The searchlight
%                                   residualises in-fold too. NOTE: also removes group
%                                   signal to the extent nuisance and group are collinear.
% * folds_var_svm_between           '' or a column that DEFINES the outer folds: one fold
%                                   per level, e.g. 'site' for leave-one-site-out. Sets
%                                   repeat_folds_svm_between to 1 (the folds are fixed);
%                                   permutations within folds = within site. Not with
%                                   folds_svm_between or cv_strata_svm_between.
%
%   Which to use: the group x level tables and the NUISANCE BENCHMARK printed below say
%   how much a nuisance variable predicts group. Little (DISCOVERIE model_2i: centre AUC
%   0.576): stratify. More: add covs_svm_between and/or a leave-one-site-out run. A level
%   holding one group only (DISCOVERIE: a site with patients only): no correction can
%   separate site from group there; restrict the sample (prep_1b / DAT).
% * parallelstr_svm_between         'parallel' (default) / 'noparallel'
% * dosearchlight_svm_between       false (default)
%    searchlight_radius_svm_between radius in voxels, default 3
%    searchlight_alpha_svm_between  ridge penalty, default 1
%    cons2searchlight_svm_between   [] = every contrast run
% * dosave_svm_between              true (default)
% * save_figures_svm_between        false (default)
% * contrast_objects_tag            as prep_3a, default ''
%
%
% *OUTPUT*
%
% svm_betweenperson_stats_results_<field>_<scaling>_<mask>_<results_suffix>.mat with
% svm_between_stats_results{c} (the engine's output struct, see
% svm_betweenperson_predictive_model) and, if run, searchlight_svm_between_stats{c}.
%
%
% -------------------------------------------------------------------------
%
% prep_3d_run_SVM_betweenperson_contrasts.m         v9.3
%
% last modified: 2026/12/23
%
% v9.0  Rewritten on svm_betweenperson_predictive_model (stratified folds,
%       nested C, AUC with DeLong CI, whole-procedure permutation, class
%       weighting) and svm_betweenperson_searchlight; the legacy CANlab
%       predict() version (unseeded folds, fixed C, no permutation test) and
%       prep_3e (the same on condition images) are retired.
%
% v9.1  Engine on svm_linear_path_gram (Gram-space fits, exact), C_best = median
%       log10 C (was the mode: the lowest C when the folds disagreed),
%       tune_C_svm_between 'auto' and repeat_folds_svm_between = 10 by default,
%       permutation of the whole repeated procedure. Matched with prep_3c v9.4.
%       The all-subject model (pm_full, bootstrapped by c2b) is fitted with
%       fitclinear run to the optimum (BetaTolerance 0, DeltaGradientTolerance
%       1e-8), as the Gram core; the defaults stopped at ~8x the minimum.
% v9.2  Nuisance options: cv_strata_svm_between, covs_svm_between (in-fold
%       residualisation, svm_residualize_map; whole brain and searchlight),
%       folds_var_svm_between
%       (leave-one-site-out), group x level tables and the nuisance benchmark;
%       myscaling_svm_between 'zscorevoxels'. All off by default: results
%       without them are unchanged.
% v9.3  A figure is opened before each 'compact' montage. That layout draws
%       into the current figure, so the weight maps landed on the permutation
%       histogram, the ROC curve or the previous regioncenters figure, in
%       interactive and headless runs alike.
%
%
% -------------------------------------------------------------------------


%% GET AND SET OPTIONS
% -------------------------------------------------------------------------

% GET MODEL-SPECIFIC PATHS AND OPTIONS
resultsdir_before_setup = '';
if exist('resultsdir','var'), resultsdir_before_setup = resultsdir; end


a_set_up_paths_always_run_first;


% GUARD: did the path setup just move the output directory? (see prep_3c)
if ~isempty(resultsdir_before_setup) && ~strcmp(resultsdir_before_setup, resultsdir)
    error(['\nPATH SETUP MOVED THE RESULTS DIRECTORY.\n\n' ...
           '  before: %s\n  after : %s\n\n' ...
           'The generic a_set_up_paths_always_run_first re-derived resultsdir and\n' ...
           'discarded the one your study setup had set. In your copy of this script,\n' ...
           'replace that call with your study''s own s0 path script.\n'], ...
           resultsdir_before_setup, resultsdir);
end

% NOTES
%   1. CHANGE THIS TO THE MODEL-SPECIFIC VERSION OF THIS SCRIPT!
%   2. THIS WILL ALSO AUTOMATICALLY CALL A2_SET_DEFAULT_OPTIONS
%   3. s0 MUST RUN BEFORE THE OPTION BLOCK BELOW: it calls a2, which would
%      overwrite anything set above this line

results_suffix = ''; % adds a suffix of your choice to .mat file with results that will be saved

% Guarded defaults (a2 sets them from prep_3d v9.0 on)
if ~exist('mygroupnamefield_svm_between','var') || isempty(mygroupnamefield_svm_between), mygroupnamefield_svm_between = 'contrasts'; end
if ~exist('cons2svm_between','var'),                                                   cons2svm_between = []; end
if ~exist('groupvar_svm_between','var') || isempty(groupvar_svm_between),               groupvar_svm_between = 'group'; end
if ~exist('myscaling_svm_between','var') || isempty(myscaling_svm_between),             myscaling_svm_between = 'raw'; end
if ~exist('maskname_svm_between','var')
    if exist('maskname_svm','var'), maskname_svm_between = maskname_svm; else, maskname_svm_between = []; end
end
if ~exist('tune_C_svm_between','var') || isempty(tune_C_svm_between),                   tune_C_svm_between = 'auto'; end
if ~exist('inner_k_svm_between','var') || isempty(inner_k_svm_between),                 inner_k_svm_between = 4; end
if ~exist('nfolds_svm_between','var') || isempty(nfolds_svm_between),                   nfolds_svm_between = 5; end
if ~exist('repeat_folds_svm_between','var') || isempty(repeat_folds_svm_between),       repeat_folds_svm_between = 10; end
if ~exist('cv_seed_svm_between','var') || isempty(cv_seed_svm_between),                 cv_seed_svm_between = 20261221; end
if ~exist('balance_svm_between','var') || isempty(balance_svm_between),                 balance_svm_between = true; end
if ~exist('nperm_svm_between','var') || isempty(nperm_svm_between),                     nperm_svm_between = 1000; end
if ~exist('folds_svm_between','var'),                                                  folds_svm_between = []; end
if ~exist('cv_strata_svm_between','var'),                                              cv_strata_svm_between = {}; end
if ~exist('covs_svm_between','var'),                                                   covs_svm_between = {}; end
if ~exist('folds_var_svm_between','var'),                                              folds_var_svm_between = ''; end
if ~exist('parallelstr_svm_between','var') || isempty(parallelstr_svm_between),         parallelstr_svm_between = 'parallel'; end
if ~exist('dosearchlight_svm_between','var') || isempty(dosearchlight_svm_between),     dosearchlight_svm_between = false; end
if ~exist('searchlight_radius_svm_between','var') || isempty(searchlight_radius_svm_between), searchlight_radius_svm_between = 3; end
if ~exist('searchlight_alpha_svm_between','var') || isempty(searchlight_alpha_svm_between),   searchlight_alpha_svm_between = 1; end
if ~exist('cons2searchlight_svm_between','var'),                                       cons2searchlight_svm_between = []; end
if ~exist('dosave_svm_between','var') || isempty(dosave_svm_between),                   dosave_svm_between = true; end
if ~exist('save_figures_svm_between','var') || isempty(save_figures_svm_between),       save_figures_svm_between = false; end
if ~exist('contrast_objects_tag','var') || isempty(contrast_objects_tag),               contrast_objects_tag = ''; end


% SET CUSTOM OPTIONS

% NOTE
%   only specify if you want to run multiple versions of your model with different options
%   than the defaults you set in your model-specific version of a2_set_default_options.m

% mygroupnamefield_svm_between = 'contrasts'/'conditions';
% cons2svm_between = [con_indices];
% groupvar_svm_between = 'group';
% myscaling_svm_between = 'raw'/'scaled'/'scaled_contrasts'/'zscorevoxels';
% maskname_svm_between = []/which(maskname);
% tune_C_svm_between = 'auto'/true/false;
%    inner_k_svm_between = [number];
% nfolds_svm_between = [number];
% repeat_folds_svm_between = [number];
% cv_seed_svm_between = [integer];
% balance_svm_between = true/false;
% nperm_svm_between = [number];
% folds_svm_between = [per-subject fold vector];
% cv_strata_svm_between = {'column', ...};
% covs_svm_between = {'column', ...};
% folds_var_svm_between = 'column';
% parallelstr_svm_between = 'parallel'/'noparallel';
% dosearchlight_svm_between = true/false;
%    searchlight_radius_svm_between = [voxels];
%    searchlight_alpha_svm_between = [number];
%    cons2searchlight_svm_between = [con_indices];
% dosave_svm_between = true/false;
% save_figures_svm_between = true/false;


% NUISANCE OPTIONS: checked before anything runs
if ischar(cv_strata_svm_between) || isstring(cv_strata_svm_between), cv_strata_svm_between = cellstr(cv_strata_svm_between); end
if ischar(covs_svm_between) || isstring(covs_svm_between), covs_svm_between = cellstr(covs_svm_between); end
cv_strata_svm_between = cv_strata_svm_between(~cellfun(@isempty, cv_strata_svm_between));
covs_svm_between = covs_svm_between(~cellfun(@isempty, covs_svm_between));
if ~isempty(folds_var_svm_between)
    if ~isempty(folds_svm_between), error('Set folds_var_svm_between or folds_svm_between, not both.'); end
    if ~isempty(cv_strata_svm_between), error('folds_var_svm_between defines the folds, so cv_strata_svm_between cannot also stratify them.'); end
    if repeat_folds_svm_between ~= 1
        fprintf('\nfolds_var_svm_between = ''%s'' fixes the folds: repeat_folds_svm_between %d -> 1\n', folds_var_svm_between, repeat_folds_svm_between);
        repeat_folds_svm_between = 1;
    end
end
nuisance_vars_svm_between = unique([cv_strata_svm_between(:)', covs_svm_between(:)', ...
    repmat({folds_var_svm_between}, 1, ~isempty(folds_var_svm_between))], 'stable');


%% LOAD NECESSARY VARIABLES IF NEEDED
% -------------------------------------------------------------------------

if ~exist('DSGN','var') || ~exist('DAT','var')
    load(fullfile(resultsdir,'image_names_and_setup.mat'));
end

switch mygroupnamefield_svm_between

    case 'contrasts'
        if ~exist('DATA_OBJ_CON','var') || ~exist('DATA_OBJ_CONsc','var') || ~exist('DATA_OBJ_CONscc','var')
            load(fullfile(resultsdir,['contrast_data_objects' contrast_objects_tag '.mat']));
        end
        switch myscaling_svm_between
            case 'raw',              objs = DATA_OBJ_CON;    scaling_string = 'no_scaling';
            case 'scaled',           objs = DATA_OBJ_CONsc;  scaling_string = 'scaling_z_score_conditions';
            case 'scaled_contrasts', objs = DATA_OBJ_CONscc; scaling_string = 'scaling_l2norm_contrasts';
            case 'zscorevoxels',     objs = DATA_OBJ_CON;    scaling_string = 'scaling_z_score_voxels';
            otherwise, error('myscaling_svm_between must be ''raw'', ''scaled'', ''scaled_contrasts'' or ''zscorevoxels''');
        end
        names = DAT.contrastnames;

    case 'conditions'
        if ~exist('DATA_OBJ','var'), load(fullfile(resultsdir,'data_objects.mat')); end
        switch myscaling_svm_between
            case 'raw'
                objs = DATA_OBJ; scaling_string = 'no_scaling';
            case 'zscorevoxels'
                objs = DATA_OBJ; scaling_string = 'scaling_z_score_voxels';
            case 'scaled'
                if ~exist('DATA_OBJsc','var'), load(fullfile(resultsdir,'data_objects_scaled.mat')); end
                objs = DATA_OBJsc; scaling_string = 'scaling_z_score_conditions';
            otherwise, error('myscaling_svm_between must be ''raw'', ''scaled'' or ''zscorevoxels'' for conditions');
        end
        names = DAT.conditions;

    otherwise
        error('mygroupnamefield_svm_between must be ''contrasts'' or ''conditions''');
end

if isempty(which('predictive_model'))
    error('CanlabCore''s @predictive_model not found on the Matlab path')
end
mvpa_reg_cov_require_resampling_fix('prep_3d');


%% GET MASK
% -------------------------------------------------------------------------

if ~isempty(maskname_svm_between) && exist(maskname_svm_between, 'file')
    [~,maskname_short] = fileparts(maskname_svm_between);
    if contains(maskname_short,'nii'), [~,maskname_short] = fileparts(maskname_short); end
    mask_string = sprintf('masked with %s', maskname_short);
    svmmask = fmri_mask_image(maskname_svm_between, 'noverbose');
    fprintf('\nMasked with %s\n\n', maskname_short);
else
    svmmask = []; maskname_short = '';
    mask_string = 'without masking';
    fprintf('\nNo mask\n\n');
end


%% RUN BETWEEN-PERSON SVMs
% -------------------------------------------------------------------------

kc = numel(objs);
if isempty(cons2svm_between), cons_run = 1:kc; else, cons_run = cons2svm_between(:)'; end

svm_between_stats_results = cell(1, kc);
if dosearchlight_svm_between, searchlight_svm_between_stats = cell(1, kc); end

if strcmp(parallelstr_svm_between, 'parallel')
    LaBGAScore_smart_parallel_pool_setup
end

for c = cons_run

    analysisname = names{c};

    fprintf('\n\n');
    printhdr(sprintf('%s #%d: %s', upper(mygroupnamefield_svm_between(1:end-1)), c, upper(analysisname)));
    fprintf('\n\n');

    [cat_obj, info] = svm_betweenperson_get_data(DAT, objs, c, 'field', mygroupnamefield_svm_between, ...
        'groupvar', groupvar_svm_between, 'mask', svmmask, 'maskname', maskname_short, ...
        'vars', nuisance_vars_svm_between, 'rescale', local_rescale_3d(myscaling_svm_between));
    if ~info.ok
        fprintf('\nSkipping: %s\n\n', info.why);
        continue
    end
    gn = info.groupnames; if numel(gn) < 2, gn = {'group +1', 'group -1'}; end

    folds_c = [];
    if ~isempty(folds_svm_between)
        folds_c = folds_svm_between(:);
        if numel(folds_c) == numel(info.keep), folds_c = folds_c(info.keep); end
        if numel(folds_c) ~= numel(info.Y), error('folds_svm_between has %d entries for %d subjects.', numel(folds_c), numel(info.Y)); end
    end

    % NUISANCE: tables, strata, covariates, fold variable
    strata_c = []; covs_c = []; nuis_c = [];
    if ~isempty(nuisance_vars_svm_between)
        printhdr('Nuisance variables');
        nuis_c = local_nuisance_table_3d(info.vars, covs_svm_between);
        local_group_by_level_3d(nuis_c, info.Y, gn);
        if ~isempty(cv_strata_svm_between), strata_c = info.vars(:, cv_strata_svm_between); end
        if ~isempty(covs_svm_between),      covs_c = info.vars(:, covs_svm_between); end
        if ~isempty(folds_var_svm_between)
            [~, ~, folds_c] = unique(categorical(cellstr(string(info.vars.(folds_var_svm_between)))));
            fprintf('Outer folds = levels of %s (leave-one-level-out): %d folds\n', folds_var_svm_between, max(folds_c));
        end
    end

    printhdr('Cross-validated linear SVM (@predictive_model linear_svm)');
    out = svm_betweenperson_predictive_model(cat_obj, 'tune', tune_C_svm_between, ...
        'outer_k', nfolds_svm_between, 'inner_k', inner_k_svm_between, 'repeats', repeat_folds_svm_between, ...
        'folds', folds_c, 'balance', balance_svm_between, 'nperm', nperm_svm_between, ...
        'seed', cv_seed_svm_between, 'parallel', strcmp(parallelstr_svm_between, 'parallel'), ...
        'strata', strata_c, 'covariates', covs_c, 'nuisance', nuis_c);
    out.index = c; out.name = analysisname; out.field = mygroupnamefield_svm_between;
    out.groupnames = gn; out.group_source = info.group_source; out.keep = info.keep;
    out.scaling = myscaling_svm_between; out.maskname = maskname_svm_between;
    out.nuisance_vars = nuisance_vars_svm_between; out.cv_strata_vars = cv_strata_svm_between;
    out.covs_vars = covs_svm_between; out.folds_var = folds_var_svm_between;

    % ROC
    figure;
    [fpr, tpr] = perfcurve(out.Y, out.scores, 1);
    plot(fpr, tpr, 'LineWidth', 2); hold on; plot([0 1], [0 1], 'k:');
    xlabel(sprintf('1 - specificity (%s classified as %s)', gn{2}, gn{1}));
    ylabel(sprintf('sensitivity (%s)', gn{1}));
    title(sprintf('%s: cross-validated ROC, AUC %.3f (%.3f-%.3f)', analysisname, out.metrics.auc, out.metrics.auc_ci), 'Interpreter', 'none');
    axis square
    figtitle = sprintf('%s_between_ROC_%s_%s', analysisname, mask_string, scaling_string);
    set(gcf, 'Tag', figtitle); plugin_set_figure_size;
    drawnow, snapnow;
        if save_figures_svm_between, plugin_save_figure; end
    clear figtitle fpr tpr

    % C PATH: descriptive only
    figure;
    semilogx(out.cpath.C_over_c0, out.cpath.auc, 'o-', 'LineWidth', 1.5); hold on
    xline(1 / out.options.c0, '--', 'C = 1');
    yline(0.5, ':');
    xlabel('C (in units of c_0 = 1/median ||x||^2)'); ylabel('cross-validated AUC');
    title(sprintf('%s: AUC across C (repeat 1, descriptive)', analysisname), 'Interpreter', 'none');
    figtitle = sprintf('%s_between_C_path_%s_%s', analysisname, mask_string, scaling_string);
    set(gcf, 'Tag', figtitle); plugin_set_figure_size;
    drawnow, snapnow;
        if save_figures_svm_between, plugin_save_figure; end
    clear figtitle

    % PERMUTATION NULL
    if out.perm.n > 0
        figure;
        histogram(out.perm.null, 'FaceColor', [.6 .6 .6]); hold on
        xline(out.perm.observed, 'r', 'LineWidth', 2);
        xlabel('cross-validated AUC'); ylabel('permutations');
        title(sprintf('%s: permutation null (%d, within folds), p = %.4g', analysisname, out.perm.n, out.perm.p), 'Interpreter', 'none');
        figtitle = sprintf('%s_between_permutation_null_%s_%s', analysisname, mask_string, scaling_string);
        set(gcf, 'Tag', figtitle); plugin_set_figure_size;
        drawnow, snapnow;
            if save_figures_svm_between, plugin_save_figure; end
        clear figtitle
    end

    % UNTHRESHOLDED WEIGHT MAP OF THE MODEL FITTED ON ALL SUBJECTS
    fprintf('\nMONTAGE UNTHRESHOLDED SVM WEIGHTS (all subjects, C = %.3g; positive = %s), %s, %s, SCALING: %s\n\n', ...
        out.C_best, gn{1}, analysisname, mask_string, scaling_string);
    r = region(out.pm_full.weights.weight_obj, 'noverbose');
    figure;   % compact montage draws into gcf: without this it lands on the previous figure
    o2 = montage(r, 'colormap', 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
    o2 = legend(o2);
    o2 = title_montage(o2, 5, [analysisname ' between-person SVM unthresholded ' mask_string ' ' scaling_string]);
    figtitle = sprintf('%s_between_unthresholded_montage_%s_%s', analysisname, mask_string, scaling_string);
    set(gcf, 'Tag', figtitle); plugin_set_figure_size;
    drawnow, snapnow;
        if save_figures_svm_between, plugin_save_figure; end
    clear o2 r figtitle

    fprintf('\nBootstrap / stability selection of this model: c2b_SVM_betweenperson_contrasts.\n\n');

    % SEARCHLIGHT
    if dosearchlight_svm_between && (isempty(cons2searchlight_svm_between) || ismember(c, cons2searchlight_svm_between))
        fprintf('\n\n');
        printhdr(['SEARCHLIGHT: ', upper(analysisname)]);
        fprintf('\n\n');
        searchlight_svm_between_stats{c} = svm_betweenperson_searchlight(cat_obj, 'folds', out.folds(:, 1), ...
            'radius', searchlight_radius_svm_between, 'alpha', searchlight_alpha_svm_between, ...
            'nperm', nperm_svm_between, 'seed', cv_seed_svm_between, 'covariates', out.options.cov_design);
        searchlight_svm_between_stats{c}.maskname = maskname_svm_between;
        fprintf('\nSearchlight maps, montages and region tables: c2b_SVM_betweenperson_contrasts.\n\n');
    end

    svm_between_stats_results{c} = out;
    clear out cat_obj info

end


%% SAVE RESULTS
% -------------------------------------------------------------------------

if dosave_svm_between

    fprintf('\n\n');
    printhdr('Saving between-person SVM results');
    fprintf('\n\n');

    savefilenamedata = fullfile(resultsdir, ['svm_betweenperson_stats_results_', mygroupnamefield_svm_between, '_', ...
        scaling_string, '_', maskname_short, '_', results_suffix, '.mat']);
    save(savefilenamedata, 'svm_between_stats_results', 'mygroupnamefield_svm_between', 'myscaling_svm_between', '-v7.3');
    if dosearchlight_svm_between
        save(savefilenamedata, 'searchlight_svm_between_stats', '-append');
    end
    fprintf('\nSaved %s\n', savefilenamedata);

end


%% LOCAL FUNCTIONS
% -------------------------------------------------------------------------

function r = local_rescale_3d(myscaling)
if strcmp(myscaling, 'zscorevoxels'), r = 'zscorevoxels'; else, r = ''; end
end


function T = local_nuisance_table_3d(V, covs)
% the nuisance variables for the benchmark: covariates by their own coding,
% strata and fold variables as factors
T = V;
for j = 1:width(V)
    nm = V.Properties.VariableNames{j};
    if ~ismember(nm, covs)
        T.(nm) = categorical(cellstr(string(V.(nm))));
    end
end
end


function local_group_by_level_3d(T, Y, gn)
% group x level counts of every factor; levels holding one group flagged
for j = 1:width(T)
    v = T{:, j};
    if isnumeric(v) && ~islogical(v)
        fprintf('%s (continuous): mean %.3g in %s, %.3g in %s\n', T.Properties.VariableNames{j}, ...
            mean(v(Y > 0)), gn{1}, mean(v(Y < 0)), gn{2});
        continue
    end
    cv = categorical(cellstr(string(v)));
    lv = categories(cv);
    fprintf('\n%-20s %10s %10s\n', T.Properties.VariableNames{j}, gn{1}, gn{2});
    for l = 1:numel(lv)
        a = sum(cv == lv{l} & Y > 0); b = sum(cv == lv{l} & Y < 0);
        flag = ''; if a == 0 || b == 0, flag = '   <- ONE GROUP ONLY: confounded with group'; end
        fprintf('%-20s %10d %10d%s\n', lv{l}, a, b, flag);
    end
end
fprintf('\n');
end
