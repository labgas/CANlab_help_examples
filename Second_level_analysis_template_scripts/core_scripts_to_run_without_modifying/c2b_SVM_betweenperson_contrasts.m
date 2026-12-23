%% c2b_SVM_betweenperson_contrasts.m
%
%
% *USAGE*
%
% Displays the between-person SVM results of prep_3d_run_SVM_betweenperson_contrasts
% and carries their PATTERN INFERENCE: a bootstrap of the weight map of the model
% prep_3d fitted on all subjects (whole subjects resampled), stability selection
% when that bootstrap collapses, and the thresholded searchlight maps (TFCE and
% max-statistic FWE) with region tables.
%
% Run headless (default) or with LaBGAScore_prov_publish, as prep_3d.
%
%
% *OPTIONS*
%
% All have guarded defaults; set them in a2 (prep_3d section) or below.
%
% * copy from prep_3d: mygroupnamefield_svm_between, myscaling_svm_between,
%   maskname_svm_between, groupvar_svm_between, contrast_objects_tag, results_suffix
%   - they rebuild the same features and name the results file. The nuisance
%   options (cv_strata/covs/folds_var_svm_between) need no copying: c2b reads them
%   from prep_3d's results
% * dobootstrap_svm_between         true (default)
%    boot_n_svm_between             default 5000
%    boot_seed_svm_between          default: the seed prep_3d used
%    cons2boot_svm_between          [] = every contrast prep_3d ran
% * dostabilityselection_svm_between  'auto' (default): only when the bootstrap COLLAPSES
%                                   (> 50% of voxels at the p floor 2/(nboot+1), the
%                                   regime where the FDR map is uninterpretable); true;
%                                   false. As c2 v9.2.
%    stab_threshold_svm_between     selection frequency, default 0.9 (> 0.5)
%    stab_EV_svm_between            false-selection budget E(V), default 1
%    stab_k_svm_between             top-k per resample; [] = derived from the
%                                   Meinshausen-Buhlmann bound k = sqrt((2 pi - 1) p E(V))
% * q_threshold_svm_between         FDR q for the bootstrap map, default .05
% * p_threshold_svm_between         uncorrected p for the bootstrap map, default .001
% * k_threshold_svm_between         extent (voxels) for all maps, default 10
% * tfce_correction_svm_between     'fwe' (default) or 'fdr': which correction of the
%                                   searchlight TFCE map to report (montage and table),
%                                   as c2a's tfce_correction. FWE is primary; FDR uses
%                                   the per-voxel TFCE permutation p (prep_3d v9.1 on)
%                                   at q_threshold_svm_between. The voxel max-statistic
%                                   FWE map and an uncorrected TFCE p < .05 montage
%                                   (context, no table) are shown either way.
% * atlasname_svm_between           region labels; default atlasname_svm, then canlab_2018
% * save_figures_svm_between        false (default)
%
%
% *OUTPUT*
%
% c2b_svm_betweenperson_<prep_3d results file>.mat: bootstrap_svm_between_stats,
% region objects and tables of the bootstrap and searchlight maps. A fresh
% file each run, so a later prep_3d run cannot overwrite it.
%
%
% -------------------------------------------------------------------------
%
% c2b_SVM_betweenperson_contrasts.m         v9.3
%
% last modified: 2026/12/23
%
% v9.0  Rewritten for prep_3d v9.0 (svm_betweenperson_predictive_model):
%       bootstrap of the full-data model with the empirical p floor check,
%       'auto' stability selection, searchlight TFCE/FWE maps and tables.
%
% v9.1  tfce_correction_svm_between ('fwe'/'fdr') for the searchlight TFCE map;
%       TFCE FDR and uncorrected counts printed; uncorrected TFCE context montage.
%
% v9.2  For prep_3d v9.2: myscaling_svm_between 'zscorevoxels'; the nuisance
%       variables prep_3d used are read from its results (same subjects), the
%       bootstrap runs on images residualised on all subjects when prep_3d had
%       covs_svm_between (as its all-subject model); nuisance summary printed.
% v9.3  A figure is opened before each 'compact' montage. That layout draws
%       into the current figure, so the weight maps landed on the permutation
%       histogram, the ROC curve or the previous regioncenters figure, in
%       interactive and headless runs alike.
%
% -------------------------------------------------------------------------


%% GET AND SET OPTIONS
% -------------------------------------------------------------------------

resultsdir_before_setup = '';
if exist('resultsdir','var'), resultsdir_before_setup = resultsdir; end


a_set_up_paths_always_run_first;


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

% COPY FROM THE CORRESPONDING PREP_3D SCRIPT
results_suffix = ''; % same as prep_3d

if ~exist('mygroupnamefield_svm_between','var') || isempty(mygroupnamefield_svm_between), mygroupnamefield_svm_between = 'contrasts'; end
if ~exist('groupvar_svm_between','var') || isempty(groupvar_svm_between),               groupvar_svm_between = 'group'; end
if ~exist('myscaling_svm_between','var') || isempty(myscaling_svm_between),             myscaling_svm_between = 'raw'; end
if ~exist('maskname_svm_between','var')
    if exist('maskname_svm','var'), maskname_svm_between = maskname_svm; else, maskname_svm_between = []; end
end
if ~exist('contrast_objects_tag','var') || isempty(contrast_objects_tag),               contrast_objects_tag = ''; end
if ~exist('dobootstrap_svm_between','var') || isempty(dobootstrap_svm_between),         dobootstrap_svm_between = true; end
if ~exist('boot_n_svm_between','var') || isempty(boot_n_svm_between),                   boot_n_svm_between = 5000; end
if ~exist('boot_seed_svm_between','var'),                                              boot_seed_svm_between = []; end
if ~exist('cons2boot_svm_between','var'),                                              cons2boot_svm_between = []; end
if ~exist('dostabilityselection_svm_between','var') || isempty(dostabilityselection_svm_between), dostabilityselection_svm_between = 'auto'; end
if ~exist('stab_threshold_svm_between','var') || isempty(stab_threshold_svm_between),   stab_threshold_svm_between = 0.9; end
if ~exist('stab_EV_svm_between','var') || isempty(stab_EV_svm_between),                 stab_EV_svm_between = 1; end
if ~exist('stab_k_svm_between','var'),                                                 stab_k_svm_between = []; end
if ~exist('q_threshold_svm_between','var') || isempty(q_threshold_svm_between),         q_threshold_svm_between = .05; end
if ~exist('p_threshold_svm_between','var') || isempty(p_threshold_svm_between),         p_threshold_svm_between = .001; end
if ~exist('k_threshold_svm_between','var') || isempty(k_threshold_svm_between),         k_threshold_svm_between = 10; end
if ~exist('tfce_correction_svm_between','var') || isempty(tfce_correction_svm_between), tfce_correction_svm_between = 'fwe'; end
if ~any(strcmpi(tfce_correction_svm_between, {'fwe', 'fdr'})), error('tfce_correction_svm_between must be ''fwe'' or ''fdr''.'); end
if ~exist('atlasname_svm_between','var')
    if exist('atlasname_svm','var'), atlasname_svm_between = atlasname_svm; else, atlasname_svm_between = []; end
end
if ~exist('save_figures_svm_between','var') || isempty(save_figures_svm_between),       save_figures_svm_between = false; end
if ~exist('max_regioncenters_montage','var') || isempty(max_regioncenters_montage),     max_regioncenters_montage = 21; end

stab_mode_between = local_stab_mode_c2b(dostabilityselection_svm_between);   % 'auto', 'always' or 'never'

% SET CUSTOM OPTIONS
% dobootstrap_svm_between = true/false;
%    boot_n_svm_between = [number];
%    boot_seed_svm_between = [integer];
%    cons2boot_svm_between = [con_indices];
% dostabilityselection_svm_between = 'auto'/true/false;
%    stab_threshold_svm_between = [0.5...1];
%    stab_EV_svm_between = [number];
%    stab_k_svm_between = [number];
% q_threshold_svm_between = .xx;
% p_threshold_svm_between = .xxx;
% k_threshold_svm_between = [voxels];
% tfce_correction_svm_between = 'fwe'/'fdr';
% save_figures_svm_between = true/false;


%% LOAD RESULTS AND DATA
% -------------------------------------------------------------------------

if ~exist('DSGN','var') || ~exist('DAT','var')
    load(fullfile(resultsdir,'image_names_and_setup.mat'));
end

switch myscaling_svm_between
    case 'raw',              scaling_string = 'no_scaling';
    case 'scaled',           scaling_string = 'scaling_z_score_conditions';
    case 'scaled_contrasts', scaling_string = 'scaling_l2norm_contrasts';
    case 'zscorevoxels',     scaling_string = 'scaling_z_score_voxels';
    otherwise, error('myscaling_svm_between must be ''raw'', ''scaled'', ''scaled_contrasts'' or ''zscorevoxels''');
end

if ~isempty(maskname_svm_between) && exist(maskname_svm_between, 'file')
    [~,maskname_short] = fileparts(maskname_svm_between);
    if contains(maskname_short,'nii'), [~,maskname_short] = fileparts(maskname_short); end
    mask_string = sprintf('masked with %s', maskname_short);
    svmmask = fmri_mask_image(maskname_svm_between, 'noverbose');
else
    svmmask = []; maskname_short = ''; mask_string = 'without masking';
end

savefilenamedata = fullfile(resultsdir, ['svm_betweenperson_stats_results_', mygroupnamefield_svm_between, '_', ...
    scaling_string, '_', maskname_short, '_', results_suffix, '.mat']);
if ~exist('svm_between_stats_results','var')
    if ~exist(savefilenamedata, 'file')
        fprintf('\nNo saved results %s.\nRun prep_3d_run_SVM_betweenperson_contrasts first.\n\n', savefilenamedata);
        return
    end
    fprintf('\nLoading %s\n\n', savefilenamedata);
    load(savefilenamedata);
end
dosearchlight_c2b = exist('searchlight_svm_between_stats','var') == 1;

if ~isempty(atlasname_svm_between)
    if contains(atlasname_svm_between, '.mat')
        load(atlasname_svm_between); clear mask
    else
        combined_atlas = load_atlas(atlasname_svm_between);
    end
end

if dobootstrap_svm_between
    switch mygroupnamefield_svm_between
        case 'contrasts'
            if ~exist('DATA_OBJ_CON','var') || ~exist('DATA_OBJ_CONsc','var') || ~exist('DATA_OBJ_CONscc','var')
                load(fullfile(resultsdir,['contrast_data_objects' contrast_objects_tag '.mat']));
            end
            switch myscaling_svm_between
                case {'raw', 'zscorevoxels'}, objs = DATA_OBJ_CON;
                case 'scaled', objs = DATA_OBJ_CONsc;
                case 'scaled_contrasts', objs = DATA_OBJ_CONscc;
            end
        case 'conditions'
            if ~exist('DATA_OBJ','var'), load(fullfile(resultsdir,'data_objects.mat')); end
            if strcmp(myscaling_svm_between, 'scaled')
                if ~exist('DATA_OBJsc','var'), load(fullfile(resultsdir,'data_objects_scaled.mat')); end
                objs = DATA_OBJsc;
            else
                objs = DATA_OBJ;
            end
    end
    mvpa_reg_cov_require_resampling_fix('c2b bootstrap');
end


%% RESULTS PER CONTRAST
% -------------------------------------------------------------------------

kc = numel(svm_between_stats_results);
bootstrap_svm_between_stats = cell(1, kc);
region_objs_bs_fdr = cell(1, kc); region_tables_bs_fdr = cell(1, kc);
region_objs_bs_unc = cell(1, kc); region_tables_bs_unc = cell(1, kc);
region_objs_sl_fwe = cell(1, kc); region_tables_sl_fwe = cell(1, kc);

for c = 1:kc

    R_c = svm_between_stats_results{c};
    if isempty(R_c), continue, end
    analysisname = R_c.name;
    gn = R_c.groupnames;

    fprintf('\n\n');
    printhdr(sprintf('%s #%d: %s', upper(R_c.field(1:end-1)), c, upper(analysisname)));
    fprintf('\n\n');

    m = R_c.metrics;
    fprintf('%s (+1, n = %d) vs %s (-1, n = %d)\n', gn{1}, m.n_pos, gn{2}, m.n_neg);
    fprintf('AUC %.3f (95%% DeLong CI %.3f-%.3f)', m.auc, m.auc_ci(1), m.auc_ci(2));
    if R_c.perm.n > 0
        fprintf('; permutation p = %.4g (%d permutations within folds, null mean %.3f)\n', R_c.perm.p, R_c.perm.n, mean(R_c.perm.null));
    else
        fprintf('; no permutation test\n');
    end
    fprintf('Balanced accuracy %.1f%% (sensitivity %.1f, specificity %.1f); accuracy %.1f%%\n', m.bal_acc, m.sens, m.spec, m.acc);
    local_nuisance_summary_c2b(R_c);
    fprintf('C: %s; training accuracy at C = 1: %.1f%%\n\n', local_C_summary_svm(R_c), R_c.separability.train_acc);

    % *BOOTSTRAP OF THE FULL-DATA WEIGHT MAP*
    if dobootstrap_svm_between && (isempty(cons2boot_svm_between) || ismember(c, cons2boot_svm_between))

        fprintf('\n\n');
        printhdr('Bootstrapping the SVM prep_3d saved (subjects resampled)');
        fprintf('\n\n');
        t0_boot = tic;

        nv_c = {}; if isfield(R_c, 'nuisance_vars'), nv_c = R_c.nuisance_vars; end
        [cat_obj_bs, info_bs] = svm_betweenperson_get_data(DAT, objs, c, 'field', R_c.field, ...
            'groupvar', groupvar_svm_between, 'mask', svmmask, 'maskname', maskname_short, 'verbose', false, ...
            'vars', nv_c, 'rescale', local_ifelse_c2b(strcmp(myscaling_svm_between, 'zscorevoxels'), 'zscorevoxels', ''));
        X_bs = double(cat_obj_bs.dat'); Y_bs = info_bs.Y;
        if isfield(R_c.options, 'cov_design') && ~isempty(R_c.options.cov_design)
            % as prep_3d's all-subject model: images residualised on all subjects
            X_bs = svm_residualize_map(R_c.options.cov_design, 1:numel(Y_bs), []) * X_bs;
            fprintf('Bootstrapping on images residualised on all subjects for %s\n', strjoin(R_c.options.cov_names, ', '));
        end
        if numel(Y_bs) ~= numel(R_c.Y) || any(Y_bs ~= R_c.Y) || size(X_bs, 2) ~= size(R_c.fold_w, 1)
            error('c2b: %s %d rebuilt differently from prep_3d. Copy maskname_svm_between and myscaling_svm_between from the prep_3d script.', R_c.field(1:end-1), c);
        end

        pm_bs = R_c.pm_full;
        pm_bs.use_parallel = true;
        seed_c = boot_seed_svm_between; if isempty(seed_c), seed_c = R_c.options.seed; end
        pm_bs.random_state = seed_c;
        pm_bs = bootstrap(pm_bs, X_bs, Y_bs, 'nboot', boot_n_svm_between);

        wobj = pm_bs.weights.weight_obj;     % cached by prep_3d (see c2 v9.0 on .history)
        if isfield(pm_bs.weights, 'p') && ~isempty(pm_bs.weights.p), wobj.p = pm_bs.weights.p(:); end
        if isfield(pm_bs.weights, 'fdr_sig') && ~isempty(pm_bs.weights.fdr_sig), wobj.sig = logical(pm_bs.weights.fdr_sig(:)); end

        pfloor = 2 / (boot_n_svm_between + 1);
        n_at_floor = sum(wobj.p <= pfloor * (1 + 1e-12));
        fprintf('\nbootstrap (%d resamples, seed %d): %d of %d voxels at the p floor 2/(nboot+1) = %.5f (%.1f%%)\n', ...
            boot_n_svm_between, seed_c, n_at_floor, numel(wobj.p), pfloor, 100 * n_at_floor / numel(wobj.p));
        boot_collapsed = n_at_floor > 0.5 * numel(wobj.p);
        if boot_collapsed
            fprintf(['  MOST VOXELS ARE AT THE FLOOR: the weights barely vary across resamples, so the\n' ...
                     '  FDR map below is not interpretable. Read the stability selection map instead.\n']);
        end

        switch stab_mode_between
            case 'always', run_stab = true;  why_stab = 'dostabilityselection_svm_between = true';
            case 'never',  run_stab = false; why_stab = 'dostabilityselection_svm_between = false';
            otherwise
                run_stab = boot_collapsed;
                why_stab = sprintf('''auto'': bootstrap %s, %.1f%% of voxels at the p floor', ...
                    local_ifelse_c2b(boot_collapsed, 'collapsed (> 50%)', 'did not collapse (<= 50%), read the FDR map'), ...
                    100 * n_at_floor / numel(wobj.p));
        end
        fprintf('stability selection: %s (%s)\n', local_ifelse_c2b(run_stab, 'RUN', 'SKIPPED'), why_stab);

        ss_c = [];
        if run_stab
            if stab_threshold_svm_between <= 0.5, error('stab_threshold_svm_between must exceed 0.5.'); end
            n_feat = size(X_bs, 2);
            if isempty(stab_k_svm_between)
                k_c = max(1, min(n_feat, floor(sqrt((2 * stab_threshold_svm_between - 1) * n_feat * stab_EV_svm_between))));
            else
                k_c = stab_k_svm_between;
            end
            fprintf('stability selection: k = %d, pi = %.2f, p = %d -> E(V) <= %.2f\n', k_c, stab_threshold_svm_between, ...
                n_feat, k_c^2 / ((2 * stab_threshold_svm_between - 1) * n_feat));
            ss_c = mvpa_reg_cov_stability_from_boot(pm_bs, X_bs, Y_bs, cat_obj_bs, ...
                'nstab', boot_n_svm_between, 'k', k_c, 'threshold', stab_threshold_svm_between);
            fprintf('stability selection: %d of %d voxels stable at frequency >= %.2f\n', ss_c.n_stable, n_feat, stab_threshold_svm_between);
        end

        bootstrap_svm_between_stats{c} = struct('weight_obj', wobj, 'stability', ss_c, ...
            'nboot', boot_n_svm_between, 'seed', seed_c, 'n_at_p_floor', n_at_floor, ...
            'collapsed', boot_collapsed, 'stab_mode', stab_mode_between, 'stab_decision', why_stab);
        clear pm_bs X_bs cat_obj_bs info_bs
        fprintf('Bootstrap done in %.1f min\n', toc(t0_boot) / 60);

        % THRESHOLDED WEIGHT MAPS: FDR and uncorrected
        thr = {'FDR', q_threshold_svm_between, 'fdr'; 'uncorrected', p_threshold_svm_between, 'unc'};
        for tt = 1:size(thr, 1)
            fprintf('\n\n');
            printhdr(sprintf('Bootstrapped SVM weights, %s p < %g, k = %d', thr{tt, 1}, thr{tt, 2}, k_threshold_svm_between));
            fprintf('\n\n');
            t = threshold(wobj, thr{tt, 2}, thr{tt, 3}, 'k', k_threshold_svm_between, 'noverbose');
            r = region(t, 'noverbose');
            r(cat(1, r.numVox) < k_threshold_svm_between) = [];
            if isempty(r) || ~any(t.sig)
                fprintf('No voxels survive.\n');
                continue
            end
            figure;   % compact montage draws into gcf: without this it lands on the previous figure
            o2 = montage(r, 'colormap', 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
            o2 = legend(o2);
            o2 = title_montage(o2, 5, sprintf('%s SVM weights (+ = %s) %s %g %s %s', analysisname, gn{1}, thr{tt, 1}, thr{tt, 2}, mask_string, scaling_string));
            figtitle = sprintf('%s_%s_between_%s_%g_montage_%s_%s', analysisname, results_suffix, thr{tt, 3}, thr{tt, 2}, mask_string, scaling_string);
            set(gcf, 'Tag', figtitle); plugin_set_figure_size;
            snapnow;
                if save_figures_svm_between, plugin_save_figure; end
            clear o2 figtitle
            drawnow nocallbacks;
            if exist('combined_atlas','var')
                [rpos, rneg, r_table] = table(r, 'atlas_obj', combined_atlas);
            else
                [rpos, rneg, r_table] = table(r);
            end
            r = [rpos rneg];
            if numel(r) < max_regioncenters_montage
                o3 = montage(r, 'colormap', 'regioncenters', 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
                set(gcf, 'Tag', sprintf('%s_%s_between_%s_%g_regions_%s_%s', analysisname, results_suffix, thr{tt, 3}, thr{tt, 2}, mask_string, scaling_string));
                plugin_set_figure_size; snapnow;
                    if save_figures_svm_between, plugin_save_figure; end
                clear o3
                drawnow nocallbacks;
            end
            if tt == 1, region_objs_bs_fdr{c} = r; region_tables_bs_fdr{c} = r_table;
            else,       region_objs_bs_unc{c} = r; region_tables_bs_unc{c} = r_table; end
            clear t r rpos rneg r_table
        end

        % STABILITY MAP
        if ~isempty(ss_c)
            fprintf('\n\n');
            printhdr('Stability selection');
            fprintf('\n\n');
            fobj = ss_c.freq_obj;
            fobj.dat(fobj.dat < ss_c.threshold) = 0;
            if any(fobj.dat)
                r = region(fobj, 'noverbose');
                figure;   % compact montage draws into gcf: without this it lands on the previous figure
                o2 = montage(r, 'colormap', 'maxcolor', [1 1 0], 'mincolor', [.9 .4 0]);
                o2 = title_montage(o2, 5, sprintf('%s selection frequency >= %.2f (top-%d)', analysisname, ss_c.threshold, ss_c.k));
                set(gcf, 'Tag', sprintf('%s_%s_between_stability_montage_%s_%s', analysisname, results_suffix, mask_string, scaling_string));
                plugin_set_figure_size; snapnow;
                    if save_figures_svm_between, plugin_save_figure; end
                clear o2 r
                drawnow nocallbacks;
            else
                fprintf('\nNo voxel reaches selection frequency %.2f\n', ss_c.threshold);
            end
        end
        clear wobj ss_c

    end % bootstrap

    % *SEARCHLIGHT: TFCE AND MAX-STATISTIC FWE*
    if dosearchlight_c2b && numel(searchlight_svm_between_stats) >= c && ~isempty(searchlight_svm_between_stats{c})

        sl = searchlight_svm_between_stats{c};
        fprintf('\n\n');
        printhdr(['SEARCHLIGHT: ', upper(analysisname)]);
        fprintf('\n\n');
        fprintf('Ridge classifier, closed-form %d-fold CV on prep_3d''s folds: radius %d voxels (median %d per sphere), alpha %g, %d permutations within folds\n', ...
            numel(unique(sl.folds)), sl.options.radius, median(sl.size), sl.options.alpha, sl.options.nperm);
        fprintf('AUC per sphere: median %.3f, max %.3f', median(sl.auc), max(sl.auc));

        if isfield(sl, 'tfce_p_fwe')
            fprintf('; permutation null mean %.3f\n', sl.null_mean_auc);
            fprintf('Voxels at FWE p < .05: TFCE %d, AUC max-statistic %d (null max AUC, 95th percentile %.3f)\n', ...
                sum(sl.tfce_p_fwe < .05), sum(sl.auc_p_fwe < .05), prctile(sl.null_max_auc, 95));
            has_tfce_fdr = isfield(sl, 'tfce_q_fdr');          % prep_3d v9.3 searchlights on
            if has_tfce_fdr
                fprintf('TFCE, secondary: FDR q < %g %d voxels, uncorrected p < .05 %d voxels\n', q_threshold_svm_between, sum(sl.tfce_q_fdr < q_threshold_svm_between), sum(sl.tfce_p_unc < .05));
            end
            
            % Maps of AUC: {label, p, key, threshold, region table, tag}.
            % TFCE FWE (primary, default) or TFCE FDR (tfce_correction_svm_between = 'fdr'), as
            % c2a's tfce_correction; then the voxel-level AUC max-statistic FWE
            % (fewer voxels, localising); then uncorrected TFCE p < .05 for context only,
            % without a table (as c2a's dotables_tfce_unc = false).
            if strcmpi(tfce_correction_svm_between, 'fdr') && has_tfce_fdr
                slmaps = {sprintf('TFCE FDR q < %g', q_threshold_svm_between), sl.tfce_q_fdr, 'tfce_fdr', q_threshold_svm_between, true, 'tfce_FDR'};
            else
                if strcmpi(tfce_correction_svm_between, 'fdr')
                    fprintf('tfce_correction_svm_between = ''fdr'', but these searchlight results predate TFCE FDR (prep_3d < v9.3): TFCE FWE reported.\n');
                end
                slmaps = {'TFCE FWE p < .05', sl.tfce_p_fwe, 'tfce', .05, true, 'tfce_FWE'};
            end
            slmaps(end+1, :) = {'voxel max-statistic FWE p < .05', sl.auc_p_fwe, 'maxstat', .05, true, 'maxstat_FWE'};   %#ok<AGROW>
            if has_tfce_fdr
                slmaps(end+1, :) = {'TFCE uncorrected p < .05 (context only)', sl.tfce_p_unc, 'tfce_unc', .05, false, 'tfce_unc'};   %#ok<AGROW>
            end
            
            for mm = 1:size(slmaps, 1)
                
                si = sl.auc_obj; si.p = slmaps{mm, 2}; si.sig = slmaps{mm, 2} < slmaps{mm, 4};
                si = threshold(si, slmaps{mm, 4}, 'unc', 'k', k_threshold_svm_between, 'noverbose');
                [~, fd] = evalc('fmri_data(si)'); fd.dat(~si.sig) = 0;    % values = AUC; evalc: bit-rate chatter
                r = region(fd, 'noverbose');
                
                if isempty(r) || ~any(fd.dat)
                    fprintf('\nNo voxels at %s, k = %d\n', slmaps{mm, 1}, k_threshold_svm_between);
                    continue
                end
                
                fprintf('\nMONTAGE SEARCHLIGHT AUC AT %s, k = %d, %s, %s, SCALING: %s\n\n', upper(slmaps{mm, 1}), k_threshold_svm_between, analysisname, mask_string, scaling_string);
                figure;   % compact montage draws into gcf: without this it lands on the previous figure
                o2 = montage(r, 'colormap', 'maxcolor', [0.94 0.98 0.13], 'mincolor', [0.47 0.11 0.43], 'cmaprange', [0.5 max(sl.auc)]);
                o2 = legend(o2);
                o2 = title_montage(o2, 5, [analysisname ' searchlight AUC, ' slmaps{mm, 1} ' ' mask_string ' ' scaling_string]);
                figtitle = sprintf('%s_%s_%s_between_searchlight_montage_%s_%s', analysisname, results_suffix, slmaps{mm, 6}, mask_string, scaling_string);
                set(gcf, 'Tag', figtitle); plugin_set_figure_size;
                disableDefaultInteractivity(gca);
                snapnow;
                    if save_figures_svm_between, plugin_save_figure; end
                clear o2 figtitle
                drawnow nocallbacks;
                
                if ~slmaps{mm, 5}, clear si fd r, continue, end   % context map: montage only
                fprintf('\nTABLE SEARCHLIGHT AUC AT %s, k = %d, %s, %s, SCALING: %s\n\n', upper(slmaps{mm, 1}), k_threshold_svm_between, analysisname, mask_string, scaling_string);
                r(cat(1, r.numVox) < k_threshold_svm_between) = [];
                if ~isempty(r)
                    if exist('combined_atlas','var')
                        [rpos, ~, r_table] = table(r, 'atlas_obj', combined_atlas);
                    else
                        [rpos, ~, r_table] = table(r);
                    end
                    % table()'s value column does not show the map's values here; add them
                    r_table.max_AUC = arrayfun(@(x) max(x.val), rpos(:));
                    disp(r_table(:, {'Region', 'Volume', 'max_AUC'}));
                    region_objs_sl_fwe{c}.(slmaps{mm, 3}) = rpos;     % keys tfce (FWE), tfce_fdr, maxstat
                    region_tables_sl_fwe{c}.(slmaps{mm, 3}) = r_table;
                end
                clear si fd r rpos r_table
                
            end
            
        else
            fprintf('\nNo permutations: maps only, no inference.\n');
        end
        clear sl
    end

end


%% SAVE
% -------------------------------------------------------------------------

[~, bn] = fileparts(savefilenamedata);
c2bfile = fullfile(resultsdir, ['c2b_svm_betweenperson_' bn '.mat']);
if exist(c2bfile, 'file')
    % an annexed earlier output is a read-only symlink: unannex so save can replace it (as c2a)
    [~, msg] = system(sprintf('cd "%s" && git annex unannex "%s" 2>&1', resultsdir, ['c2b_svm_betweenperson_' bn '.mat']));
    if ~isempty(strtrim(msg)), fprintf('%s\n', strtrim(msg)); end
end
save(c2bfile, 'bootstrap_svm_between_stats', 'region_objs_bs_fdr', 'region_tables_bs_fdr', ...
    'region_objs_bs_unc', 'region_tables_bs_unc', 'region_objs_sl_fwe', 'region_tables_sl_fwe', '-v7.3');
fprintf('\nSaved %s\n', c2bfile);


%% LOCAL FUNCTIONS
% -------------------------------------------------------------------------

function m = local_stab_mode_c2b(x)
if ischar(x) || isstring(x)
    if strcmpi(x, 'auto'), m = 'auto'; return; end
    error('dostabilityselection_svm_between must be ''auto'', true or false, not ''%s''.', char(x));
end
if ~(isscalar(x) && (islogical(x) || isnumeric(x)))
    error('dostabilityselection_svm_between must be ''auto'', true or false.');
end
m = local_ifelse_c2b(logical(x), 'always', 'never');
end

function v = local_ifelse_c2b(c, a, b)
if c, v = a; else, v = b; end
end


function str = local_C_summary_svm(R)
% one line on how C was set; tune 'auto' (engines since 2026-12-21) or true/false
if isfield(R.options, 'tune_mode'), md = R.options.tune_mode;
elseif R.options.tune, md = 'always'; else, md = 'never';
end
switch md
    case 'never', str = 'fixed at 1';
    case 'always', str = sprintf('tuned in every outer fold, C_best = %.3g', R.C_best);
    otherwise
        str = sprintf('''auto'': tuned in %d of %d outer folds (C = 1 where the training fold is separable), C_best = %.3g', ...
            sum(R.tuned(:)), numel(R.tuned), R.C_best);
end
end


function local_nuisance_summary_c2b(R)
% what prep_3d did about nuisance variables (prep_3d v9.2 on)
if ~isfield(R, 'nuisance_vars') || isempty(R.nuisance_vars), return, end
if ~isempty(R.cv_strata_vars), fprintf('Folds stratified on group and %s\n', strjoin(R.cv_strata_vars, ', ')); end
if ~isempty(R.folds_var), fprintf('Outer folds = levels of %s (leave-one-level-out)\n', R.folds_var); end
if ~isempty(R.covs_vars)
    fprintf('Covariates regressed out in-fold: %s (median %.1f%% of voxel variance on all subjects)\n', ...
        strjoin(R.covs_vars, ', '), 100 * R.nuisance.var_removed);
end
if isfield(R, 'nuisance') && ~isempty(R.nuisance.benchmark)
    b = R.nuisance.benchmark;
    fprintf('NUISANCE BENCHMARK: %s alone predict group at cross-validated AUC %.3f; LR chi2(%d) = %.2f, p = %.3g\n', ...
        strjoin(b.names, ', '), b.auc_cv, b.lr_df, b.lr_chi2, b.lr_p);
end
end
