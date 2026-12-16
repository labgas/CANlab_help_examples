%% c2i_dice_conjunction.m
%
%
% *USAGE*
%
% This script quantifies how much two voxel-wise t-maps overlap, over a range
% of thresholds, and where they overlap:
%
% * Dice coefficient (signed: same sign in both maps) for positive voxels,
%   negative voxels and both, at uncorrected, FDR, TFCE-FWE and
%   PROPORTIONAL thresholds (top x% of voxels by |t| in each map)
% * conjunction maps (CanlabCore @statistic_image/conjunction), with
%   montages, region tables and NIfTIs at the thresholds in dc_report
%
% via LaBGAScore's LaBGAScore_dice_conjunction.
%
% Two modes, set with dc_mode:
%
% 'within_groups' (default)
%   The two maps are the effect of each contrast WITHIN each of two groups of
%   one model, e.g. the stress - control map of patient group 1 and of patient
%   group 2. They are fitted here, from the model's contrast_data_objects.mat,
%   with one cell-means GLM:
%
%       Y ~ [group1 indicator, group2 indicator, covariates centred at the
%            WHOLE-SAMPLE mean], no intercept
%
%   so both group maps estimate the response at the SAME covariate values (for
%   a covariate as unevenly distributed as a comorbidity, centring within each
%   group would put the two maps at different reference points). The covariate
%   slopes are common to both groups, as in prep_3a's GLM of the same model.
%   The t-maps follow dorobust, like prep_3a.
%
%   TFCE (doTFCE): group_tfce_from_subject_maps centres covariates WITHIN the
%   data it is given, so a one-sample TFCE on one group with the covariates
%   would test that group's raw mean, not its mean at the whole-sample
%   covariate values. Instead, the covariate part of the OLS cell-means fit is
%   removed from every subject's image first (Y - B_cov * (cov - whole-sample
%   mean)), and each group then gets a one-sample sign-flip TFCE on its
%   adjusted images, with prep_3a's TFCE options (perm_n_tfce, tfce_seed,
%   tfce_sidedness, mask). The covariate slopes are treated as known in that
%   step, which is slightly liberal; with few covariates and n in the tens per
%   group the effect is negligible. Without covariates this is exactly a
%   one-sample TFCE per group.
%
% 'two_results'
%   The two maps are taken from two existing prep_3a results files
%   (dc_results_files), image dc_image_idx(k) of regression_stats_results{c}.t
%   in file k, e.g. the group effect of two case-control models. TFCE-FWE
%   thresholds are used only when both files hold tfce_regression_stats_results
%   for contrast c with p_FWE in the same voxel space as the masked t-maps.
%
% WHAT THE NUMBERS MEAN
% * Dice describes similarity; it carries no p-value. At a FIXED p threshold it
%   also reflects the power of each map, so two groups of unequal size give a
%   lower Dice than their effects warrant. The proportional thresholds take the
%   same number of voxels from each map and remove that dependence.
% * A conjunction voxel is suprathreshold, with the same sign, in BOTH maps at
%   the stated threshold: the valid test of "significant in both" (conjunction
%   null, Nichols et al. 2005). It does not test that the effects are equal -
%   that is the group difference, in prep_3a.
%
% -------------------------------------------------------------------------
%
% author: Lukas Van Oudenhove
%
% date:   KU Leuven, December, 2026
%
% -------------------------------------------------------------------------
%
% c2i_dice_conjunction.m         v1.1
%
% last modified: 2026/12/16
%
% v1.1  conjunction region tables labelled with atlasname_glm at
%       atlas_granularity, as c2a (v1.0 used CANlab's default atlas)
% v1.0  first version
%
% -------------------------------------------------------------------------
%
% OPTIONS (set in a2_set_default_options; guarded defaults below)
%
% * dc_mode            'within_groups' (default) or 'two_results'
% * dc_cons            contrast indices to run; [] = all
% * dc_group_var       within_groups: column of DAT.BETWEENPERSON.contrasts{c}
%                      holding the group code (default 'group')
% * dc_group_levels    the two codes, default [1 -1]
% * dc_group_labels    their names, default {'group +1','group -1'}
% * dc_covs            within_groups: covariates in the cell-means GLM, centred
%                      at the whole-sample mean (default: nuisance_covs)
% * dc_results_files   two_results: {file1, file2}, full paths
% * dc_image_idx       two_results: [i1 i2], image of regression_stats_results{c}.t
% * dc_labels          two_results: {'name1','name2'}
% * dc_p_unc           uncorrected p thresholds, default [.05 .01 .005 .001]
% * dc_q_fdr           FDR q levels, default .05
% * dc_p_fwe           TFCE FWE thresholds, default [.05 .01]
% * dc_prop            proportional thresholds, default [.01 .05 .10]
% * dc_report          thresholds that get conjunction montages, region tables
%                      and NIfTIs, as {family, value} rows, default
%                      {'fdr', .05; 'fwe', .05}
% * dc_suffix          added to the output names (default '')
% * dc_outdir          where outputs go (default '' = resultsdir)
%
% Also used: myscaling_glm, maskname_glm, dorobust, doTFCE, perm_n_tfce,
% tfce_seed, tfce_sidedness, tfce_tail, mask_tfce_input (prep_3a options), and
% atlasname_glm / atlas_granularity (c2a options) to label the conjunction
% region tables with the same atlas as c2a (lab default canlab2024_fine_2mm).
%
% OUTPUTS (in dc_outdir, default resultsdir)
%
% * dice_conjunction_<scaling>[_<dc_suffix>].mat   dc_results{c}: Dice table,
%   conjunction structs, t-maps (and TFCE info) of both maps
% * dice_conjunction_<scaling>[_<dc_suffix>]_<contrast>.csv   the Dice table
% * dice_conjunction_<scaling>[_<dc_suffix>]/   conjunction NIfTIs (+1/-1)
%
%
%% GET AND SET OPTIONS
% -------------------------------------------------------------------------

% GET MODEL-SPECIFIC PATHS AND OPTIONS
resultsdir_before_setup = '';
if exist('resultsdir','var'), resultsdir_before_setup = resultsdir; end

a_set_up_paths_always_run_first;

% NOTES
%   1. CHANGE THIS TO THE MODEL-SPECIFIC VERSION OF THIS SCRIPT
%   2. THIS WILL ALSO AUTOMATICALLY CALL A2_SET_DEFAULT_OPTIONS
% Guard (see c2a): the generic call above re-derives resultsdir.
if ~isempty(resultsdir_before_setup) && ~strcmp(resultsdir_before_setup, resultsdir)
    error(['\nPATH SETUP MOVED THE RESULTS DIRECTORY.\n\n  before: %s\n  after : %s\n\n' ...
           'In your copy of this script, replace a_set_up_paths_always_run_first\n' ...
           'with your study''s own s0 path script.\n'], resultsdir_before_setup, resultsdir);
end

mygroupnamefield = 'contrasts';

% Guarded defaults: a2 normally sets these
if ~exist('dc_mode','var') || isempty(dc_mode),                 dc_mode = 'within_groups'; end
if ~exist('dc_cons','var'),                                       dc_cons = []; end
if ~exist('dc_group_var','var') || isempty(dc_group_var),       dc_group_var = 'group'; end
if ~exist('dc_group_levels','var') || isempty(dc_group_levels), dc_group_levels = [1 -1]; end
if ~exist('dc_group_labels','var') || isempty(dc_group_labels), dc_group_labels = {'group +1','group -1'}; end
if ~exist('dc_covs','var')
    if exist('nuisance_covs','var'), dc_covs = nuisance_covs; else, dc_covs = {}; end
end
if ~exist('dc_results_files','var'),                              dc_results_files = {}; end
if ~exist('dc_image_idx','var') || isempty(dc_image_idx),       dc_image_idx = [1 1]; end
if ~exist('dc_labels','var') || isempty(dc_labels),             dc_labels = {'map 1','map 2'}; end
if ~exist('dc_p_unc','var'),                                      dc_p_unc = [.05 .01 .005 .001]; end
if ~exist('dc_q_fdr','var'),                                      dc_q_fdr = .05; end
if ~exist('dc_p_fwe','var'),                                      dc_p_fwe = [.05 .01]; end
if ~exist('dc_prop','var'),                                       dc_prop = [.01 .05 .10]; end
if ~exist('dc_report','var'),                                     dc_report = {'fdr', .05; 'fwe', .05}; end
if ~exist('dc_suffix','var'),                                     dc_suffix = ''; end
if ~exist('dc_outdir','var') || isempty(dc_outdir),             dc_outdir = resultsdir; end
if ~exist('dorobust','var'),                                      dorobust = false; end
if ~exist('doTFCE','var'),                                        doTFCE = false; end
if ~exist('mask_tfce_input','var') || isempty(mask_tfce_input), mask_tfce_input = true; end
if ischar(dc_covs), dc_covs = {dc_covs}; end

% SET CUSTOM OPTIONS FOR CURRENT SCRIPT
% NOTE: only specify here if you want this run to differ from a2, e.g.
% dc_mode = 'two_results';
% dc_results_files = {fullfile(..., 'regression_stats_and_maps_...mat'), fullfile(...)};
% dc_image_idx = [1 1];
% dc_labels = {'IBS vs HC','CFS vs HC'};


%% CHECK OPTIONS, SCALING AND MASK
% -------------------------------------------------------------------------

if ~ismember(dc_mode, {'within_groups','two_results'})
    error('\ndc_mode must be ''within_groups'' or ''two_results'', not ''%s''\n', dc_mode);
end
if strcmp(dc_mode,'within_groups') && numel(dc_group_levels) ~= 2
    error('\ndc_group_levels must hold exactly two group codes\n');
end
if strcmp(dc_mode,'two_results') && numel(dc_results_files) ~= 2
    error('\ndc_mode ''two_results'' needs dc_results_files = {file1, file2}\n');
end

switch myscaling_glm
    case 'raw',              scaling_string = 'no_scaling';
    case 'scaled',           scaling_string = 'scaling_z_score_conditions';
    case 'scaled_contrasts', scaling_string = 'scaling_l2norm_contrasts';
    otherwise, error('\ninvalid myscaling_glm "%s"\n', myscaling_glm);
end

if exist('maskname_glm', 'var') && ~isempty(maskname_glm) && exist(maskname_glm, 'file')
    [~, maskname_short] = fileparts(maskname_glm);
    if contains(maskname_short, 'nii'), [~, maskname_short] = fileparts(maskname_short); end
    glmmask = fmri_mask_image(maskname_glm, 'noverbose');
    glmmask.dat(glmmask.dat > 0) = 1;
    mask_string = sprintf('masked with %s', maskname_short);
else
    glmmask = [];
    mask_string = 'without masking';
    warning('No maskname_glm: Dice and conjunction are computed over all voxels with a finite t.');
end

% ATLAS FOR LABELLING THE CONJUNCTION REGION TABLES, as c2a: atlasname_glm
% (load_atlas keyword or .mat holding combined_atlas), at atlas_granularity,
% probabilistic canlab2023/2024 atlases thresholded at 0.20. Without it,
% autolabel_regions falls back to CANlab's default atlas.
dc_atlas = [];
if exist('atlasname_glm', 'var') && ~isempty(atlasname_glm)
    if contains(atlasname_glm, '.mat')
        dc_atlas_file = load(atlasname_glm, 'combined_atlas');
        dc_atlas = dc_atlas_file.combined_atlas;
        clear dc_atlas_file
    else
        dc_atlas = load_atlas(atlasname_glm);
    end
    if exist('atlas_granularity', 'var') && ~isempty(atlas_granularity) && atlas_granularity ~= 1
        dc_atlas = dc_atlas.downsample_parcellation(['labels_' num2str(atlas_granularity)]);
    end
    if ~contains(atlasname_glm, '.mat') && (contains(atlasname_glm, 'canlab2023') || contains(atlasname_glm, 'canlab2024'))
        dc_atlas = dc_atlas.threshold(0.20);
    end
    fprintf('Conjunction regions labelled with %s\n', atlasname_glm);
end

outname = ['dice_conjunction_' scaling_string];
if ~isempty(dc_suffix), outname = [outname '_' dc_suffix]; end
niidir = fullfile(dc_outdir, outname);
if ~exist(niidir, 'dir'), mkdir(niidir); end

fprintf('\nDice and conjunction, mode %s, %s, %s\n', dc_mode, scaling_string, mask_string);
fprintf('thresholds: unc p %s; FDR q %s; TFCE p_FWE %s; proportional %s\n\n', ...
    mat2str(dc_p_unc), mat2str(dc_q_fdr), mat2str(dc_p_fwe), mat2str(dc_prop));


%% LOAD DATA
% -------------------------------------------------------------------------

load(fullfile(resultsdir, 'image_names_and_setup.mat'), 'DAT');

if strcmp(dc_mode, 'within_groups')
    if ~exist('contrast_objects_tag','var'), contrast_objects_tag = ''; end
    load(fullfile(resultsdir, ['contrast_data_objects' contrast_objects_tag '.mat']));
    switch myscaling_glm
        case 'raw',              con_objs = DATA_OBJ_CON;
        case 'scaled',           con_objs = DATA_OBJ_CONsc;
        case 'scaled_contrasts', con_objs = DATA_OBJ_CONscc;
    end
    ncons = numel(con_objs);
else
    RS = cell(1, 2);
    for f = 1:2
        RS{f} = load(dc_results_files{f}, 'regression_stats_results');
        w = whos('-file', dc_results_files{f});
        if ismember('tfce_regression_stats_results', {w.name})
            tmp = load(dc_results_files{f}, 'tfce_regression_stats_results');
            RS{f}.tfce_regression_stats_results = tmp.tfce_regression_stats_results;
            clear tmp
        end
    end
    ncons = min(numel(RS{1}.regression_stats_results), numel(RS{2}.regression_stats_results));
end

if isempty(dc_cons), dc_cons = 1:ncons; end

dc_results = cell(1, ncons);


%% DICE AND CONJUNCTION PER CONTRAST
% -------------------------------------------------------------------------

for c = dc_cons

    fprintf('\n\n');
    printhdr(sprintf('CONTRAST #%d: %s', c, upper(DAT.contrastnames{c})));
    fprintf('\n');

    fweA = []; fweB = []; tfce_info = {};

    switch dc_mode

        case 'within_groups'

            % DESIGN: cell-means GLM with whole-sample-centred covariates
            % ------------------------------------------------------------
            T = DAT.BETWEENPERSON.(mygroupnamefield){c};
            if ~ismember(dc_group_var, T.Properties.VariableNames)
                error('\ndc_group_var ''%s'' is not a column of DAT.BETWEENPERSON.%s{%d}\n', dc_group_var, mygroupnamefield, c);
            end
            miss = setdiff(dc_covs, T.Properties.VariableNames);
            if ~isempty(miss)
                error('\ndc_covs not in DAT.BETWEENPERSON.%s{%d}: %s\n', mygroupnamefield, c, strjoin(miss, ', '));
            end

            obj = con_objs{c};
            if height(T) ~= size(obj.dat, 2)
                error('\nDesign table has %d rows but the contrast object %d images\n', height(T), size(obj.dat, 2));
            end

            g = T.(dc_group_var);
            covmat = zeros(height(T), 0);
            if ~isempty(dc_covs), covmat = table2array(T(:, dc_covs)); end
            keep = ismember(g, dc_group_levels) & all(isfinite(covmat), 2);
            if any(~keep)
                fprintf('%d image(s) dropped: group not in dc_group_levels or a covariate missing\n', sum(~keep));
                obj = get_wh_image(obj, find(keep));
                g = g(keep); covmat = covmat(keep, :);
            end
            inA = g == dc_group_levels(1); inB = g == dc_group_levels(2);
            covc = covmat - mean(covmat, 1);      % centred at the WHOLE-SAMPLE mean
            X = [double(inA) double(inB) covc];
            names = [{['mean_' matlab.lang.makeValidName(dc_group_labels{1})], ['mean_' matlab.lang.makeValidName(dc_group_labels{2})]}, dc_covs(:)'];
            labels = dc_group_labels;

            fprintf('%s: n = %d; %s: n = %d; covariates (centred at the whole-sample mean): %s\n', ...
                labels{1}, sum(inA), labels{2}, sum(inB), strjoin([dc_covs(:)' {''}], ' '));
            for k = 1:numel(dc_covs)
                fprintf('  %s: mean %.3f overall, %.3f in %s, %.3f in %s\n', dc_covs{k}, ...
                    mean(covmat(:, k)), mean(covmat(inA, k)), labels{1}, mean(covmat(inB, k)), labels{2});
            end

            % MASK THE DATA: t-maps, TFCE and Dice then share one voxel space
            if ~isempty(glmmask)
                m = glmmask;
                if ~isequal(abs(diag(m.volInfo.mat(1:3,1:3)))', abs(diag(obj.volInfo.mat(1:3,1:3)))')
                    m = resample_space(m, obj); m.dat(m.dat < 1) = 0;
                end
                obj = apply_mask(obj, m);
            end

            % T-MAPS (robust or OLS, following dorobust)
            obj.X = X;
            if dorobust, robuststring = 'robust'; else, robuststring = 'norobust'; end
            rs = regress(obj, 1, 'unc', robuststring, 'analysis_name', DAT.contrastnames{c}, ...
                'variable_names', names, 'nointercept', 'nodisplay');
            tA = get_wh_image(rs.t, 1);
            tB = get_wh_image(rs.t, 2);

            % TFCE PER GROUP on covariate-adjusted images (see header)
            if doTFCE
                if ~exist('tfce_seed','var') || isempty(tfce_seed), tfce_seed = randi(2^31-1); end
                if ~exist('tfce_sidedness','var') || isempty(tfce_sidedness), tfce_sidedness = 'two'; end
                fprintf('\nTFCE per group: %d permutations, %s-sided, seed %d\n', perm_n_tfce, tfce_sidedness, tfce_seed);
                Y = double(obj.dat);
                if ~isempty(dc_covs)
                    B = Y * pinv(X)';                       % OLS, [voxels x columns]
                    Y = Y - B(:, 3:end) * covc';            % remove the covariate part
                end
                LaBGAScore_smart_parallel_pool_setup;
                fwe = cell(1, 2); tfce_info = cell(1, 2);
                grp = {inA, inB};
                for k = 1:2
                    ok = obj; ok.dat = single(Y(:, grp{k})); ok.X = [];
                    args = {'seed', tfce_seed, 'sidedness', tfce_sidedness};
                    if strcmp(tfce_sidedness, 'one'), args = [args {'tail', tfce_tail}]; end
                    [~, ~, info_k] = group_tfce_from_subject_maps(ok, 'onesample', [], [], perm_n_tfce, args{:});
                    if numel(info_k.p_FWE) ~= size(tA.dat, 1)
                        error('\nTFCE returned %d voxels, the t-map has %d\n', numel(info_k.p_FWE), size(tA.dat, 1));
                    end
                    fwe{k} = info_k.p_FWE;
                    info_k = rmfield(info_k, intersect(fieldnames(info_k), {'TFCE_null'})); % large; not needed downstream
                    tfce_info{k} = info_k;
                    fprintf('  %s: global p = %.4g, voxels p_FWE < .05: %d\n', labels{k}, info_k.p_TFCE_global, sum(fwe{k} < .05));
                end
                fweA = fwe{1}; fweB = fwe{2};
            end

        case 'two_results'

            labels = dc_labels;
            ts = cell(1, 2);
            for f = 1:2
                ts{f} = get_wh_image(RS{f}.regression_stats_results{c}.t, dc_image_idx(f));
                if ~isempty(glmmask)
                    m = glmmask;
                    if ~isequal(abs(diag(m.volInfo.mat(1:3,1:3)))', abs(diag(ts{f}.volInfo.mat(1:3,1:3)))')
                        m = resample_space(m, ts{f}); m.dat(m.dat < 1) = 0;
                    end
                    ts{f} = apply_mask(ts{f}, m);
                end
            end
            tA = ts{1}; tB = ts{2};
            rs = [];

            % TFCE FWE only if both files have it, for this contrast, in the t-maps' space
            if all(cellfun(@(s) isfield(s, 'tfce_regression_stats_results') && numel(s.tfce_regression_stats_results) >= c ...
                    && ~isempty(s.tfce_regression_stats_results{c}) && isfield(s.tfce_regression_stats_results{c}.tfce_info, 'p_FWE'), RS))
                pf = cellfun(@(s) s.tfce_regression_stats_results{c}.tfce_info.p_FWE, RS, 'UniformOutput', false);
                if numel(pf{1}) == size(tA.dat, 1) && numel(pf{2}) == size(tB.dat, 1)
                    fweA = pf{1}; fweB = pf{2};
                else
                    fprintf('TFCE p_FWE (%d / %d voxels) not in the masked t-maps'' space (%d); TFCE thresholds skipped\n', ...
                        numel(pf{1}), numel(pf{2}), size(tA.dat, 1));
                end
            end
    end

    % DICE AND CONJUNCTION
    % ------------------------------------------------------------------
    [dtab, conj] = LaBGAScore_dice_conjunction(tA, tB, 'p_unc', dc_p_unc, 'q_fdr', dc_q_fdr, ...
        'prop', dc_prop, 'fweA', fweA, 'fweB', fweB, 'p_fwe', dc_p_fwe, 'labels', labels);

    fprintf('\nDICE: %s vs %s, %s\n\n', labels{1}, labels{2}, dtab.Properties.Description);
    disp(dtab(:, {'label','direction','nA','nB','nOverlap','Dice'}));
    writetable(dtab, fullfile(dc_outdir, sprintf('%s_%s.csv', outname, matlab.lang.makeValidName(DAT.contrastnames{c}))));

    % DICE BY THRESHOLD
    fams = {'unc','fdr','fwe','prop'};
    famtitle = {'uncorrected p','FDR q','TFCE p_{FWE}','proportional (top |t|)'};
    fams_present = fams(ismember(fams, dtab.family));
    figure('Color', 'w');
    dcol = struct('pos', [.85 .33 .1], 'neg', [0 .45 .74], 'both', [.2 .2 .2]);
    for f = 1:numel(fams_present)
        subplot(1, numel(fams_present), f); hold on
        sub = dtab(strcmp(dtab.family, fams_present{f}), :);
        thr = unique(sub.threshold, 'stable');
        for d = {'pos','neg','both'}
            s = sub(strcmp(sub.direction, d{1}), :);
            plot(1:numel(thr), s.Dice, '-o', 'Color', dcol.(d{1}), 'LineWidth', 1.5, 'MarkerFaceColor', dcol.(d{1}));
        end
        set(gca, 'XTick', 1:numel(thr), 'XTickLabel', arrayfun(@(v) num2str(v), thr, 'UniformOutput', false), 'XLim', [.5 numel(thr)+.5]);
        ylim([0 1]); grid on; box off
        title(famtitle{strcmp(fams, fams_present{f})});
        if f == 1, ylabel('Dice'); legend({'positive','negative','both'}, 'Location', 'northeast', 'Box', 'off'); end
    end
    sgtitle(sprintf('Dice, %s vs %s: %s', labels{1}, labels{2}, DAT.contrastnames{c}), 'Interpreter', 'none');
    set(gcf, 'Position', [100 100 300*numel(fams_present) 350]);
    drawnow, snapnow;

    % CONJUNCTION MAPS AT THE REPORT THRESHOLDS
    % ------------------------------------------------------------------
    conj_regions = {}; conj_tables = {};
    for r = 1:size(dc_report, 1)
        k = find(strcmp({conj.family}, dc_report{r, 1}) & abs([conj.threshold] - dc_report{r, 2}) < 1e-12, 1);
        if isempty(k)
            fprintf('\nreport threshold %s %g not computed (e.g. no TFCE); skipped\n', dc_report{r, 1}, dc_report{r, 2});
            continue
        end
        ci = conj(k).img;
        npos = sum(ci.dat > 0); nneg = sum(ci.dat < 0);
        fprintf('\n\nCONJUNCTION at %s: %d voxels positive in both, %d negative in both\n', conj(k).label, npos, nneg);

        % write +1/-1 NIfTI
        % no dots in the name: write() turns them into underscores
        fname = fullfile(niidir, sprintf('conj_%s_%s_%s_%s_%s.nii', matlab.lang.makeValidName(DAT.contrastnames{c}), ...
            conj(k).family, strrep(num2str(conj(k).threshold), '.', 'p'), matlab.lang.makeValidName(labels{1}), matlab.lang.makeValidName(labels{2})));
        write(ci, 'fname', fname, 'overwrite');
        gzip(fname); delete(fname);

        if npos + nneg == 0, continue, end

        cr = region(ci);
        figure;
        o2 = canlab_results_fmridisplay([], 'compact');
        o2 = addblobs(o2, cr, 'splitcolor', {[0 0 1] [0 .8 .8] [1 .5 0] [1 1 0]});
        o2 = title_montage(o2, 5, sprintf('conjunction %s & %s, %s: %s', labels{1}, labels{2}, conj(k).label, DAT.contrastnames{c}));
        plugin_set_figure_size;
        drawnow, snapnow;
        clear o2

        if isempty(dc_atlas)
            [~, ~, ctab] = LaBGAScore_region_table_safe(@LaBGAScore_region_table, cr);
        else
            [~, ~, ctab] = LaBGAScore_region_table_safe(@LaBGAScore_region_table, cr, 'atlas_obj', dc_atlas);
        end
        conj_regions{end+1} = cr; %#ok<SAGROW>
        conj_tables{end+1} = ctab; %#ok<SAGROW>
    end

    % STORE
    dc_results{c} = struct('contrast', DAT.contrastnames{c}, 'mode', dc_mode, 'labels', {labels}, ...
        'dice', dtab, 'conj', conj, 'tA', tA, 'tB', tB, 'tfce_info', {tfce_info}, ...
        'conj_regions', {conj_regions}, 'conj_tables', {conj_tables}, 'mask', mask_string, ...
        'covs', {dc_covs}, 'report', {dc_report});
    if strcmp(dc_mode, 'within_groups')
        dc_results{c}.n = [sum(inA) sum(inB)];
        dc_results{c}.regression_stats = rs;   % regress() output (residuals were not requested)
    end

end


%% SAVE
% -------------------------------------------------------------------------

savefilename = fullfile(dc_outdir, [outname '.mat']);
dc_info = struct('created', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')), 'mode', dc_mode, ...
    'p_unc', dc_p_unc, 'q_fdr', dc_q_fdr, 'p_fwe', dc_p_fwe, 'prop', dc_prop, 'doTFCE', doTFCE, ...
    'dorobust', dorobust, 'mask', mask_string, 'scaling', scaling_string);
if doTFCE && strcmp(dc_mode, 'within_groups')
    dc_info.perm_n_tfce = perm_n_tfce; dc_info.tfce_seed = tfce_seed; dc_info.tfce_sidedness = tfce_sidedness;
end
save(savefilename, 'dc_results', 'dc_info', '-v7.3');
fprintf('\nSaved %s\n', savefilename);
