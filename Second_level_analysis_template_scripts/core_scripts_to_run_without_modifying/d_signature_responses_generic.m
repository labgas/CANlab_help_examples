%% d_signature_responses_generic.m
%
%
% *USAGE*
%
% This script tests and plots the signature responses calculated by
% prep_4_apply_signatures_and_save.m, for every condition and contrast in
% DAT: is the response different from zero? It is the within-person
% counterpart of h_signature_responses_group_diff.m (between groups), and
% the two are built alike:
%
% # path setup and data reload with the same guards as h
% # the same selection (subsets_i_want), corrections (corrections_i_want)
%   and output tag (sig_results_tag) options
% # each condition or contrast is one FAMILY: its signatures are corrected
%   together, with plugin_signature_family_correct (shared with h)
% # one summary table per field (conditions, contrasts), written to .csv,
%   and one .mat with both
% # one violin panel per condition or contrast, from
%   plugin_signature_family_violin (shared with h)
% # an optional NPS subregion pass, off by default, gated as in h
%
% Per signature group (keyword_sigs) it also draws the bar plots v1.2 drew
% through plugin_signature_condition_contrast_plot (all conditions or all
% contrasts side by side, controlling for DAT.BETWEENPERSON.group), now
% sized by figure handle.
%
% THE TESTS. For each signature and each condition/contrast column:
%   unadjusted   one-sample t-test against 0 (mean, sd, t, df, p, Cohen's dz)
%   adjusted     when adjust_for_group is true and DAT.BETWEENPERSON.group
%                exists, or adjust_for_covs names covariates: the intercept
%                of  response ~ 1 + covariates, covariates mean-centred, so
%                the estimate is still the mean response at the average
%                covariate value. This is what v1.2's barplot_columns call
%                ('covs', group, 'wh_reg', 0) tested; it is now in the table.
% As in h, the family is corrected on the ADJUSTED p when there is one (the
% test being interpreted); the unadjusted column is corrected too.
%
% Run this script headless from the Linux command line (the default), which
% publishes the html report and fails loudly if the script errors:
%
%   /data/master_github_repos/LaBGAScore/clean/labgascore_run_headless.sh -d /data/proj_xxx \
%       -s <proj>_secondlevel_m<M>_s0_a_set_up_paths_always_run_first \
%       <proj>_secondlevel_m<M>_s<N>_d_signature_responses_generic
%
% Or, interactively from the Matlab terminal (use this when you want
% higher-resolution figures, or are debugging):
%
%   LaBGAScore_prov_publish('d_signature_responses_generic', htmlsavedir)
%
% NOTE: publish() catches a script error into the html and returns normally, so
% a crashed run looks exactly like a successful one. Prefer the routes above,
% which read the report back and check for a caught error, over a bare
% publish('d_signature_responses_generic','outputDir',htmlsavedir).
%
%
% *OPTIONS*
%
% Set in this script (USER OPTIONS below), as in h; in a study copy, edit
% them there. From a2_set_default_options: myscaling_sigs,
% similarity_metric_sigs, keyword_sigs, signatures_to_plot.
%
% * subsets_i_want      default {} (every signature in keyword_sigs); names
%                       of signatures to test, e.g. {'NPS','SIIPS'}. If empty
%                       and a2's signatures_to_plot is set, that list is used.
% * sig_fields_i_want   default {'conditions','contrasts'}
% * adjust_for_group    default true: DAT.BETWEENPERSON.group as a covariate,
%                       as v1.2 did (ignored if there is no group variable)
% * adjust_for_covs     default {}: columns of DAT.BETWEENPERSON.conditions{i}
%                       / .contrasts{i} to adjust for, as in h
% * corrections_i_want  default {'BH','Storey','adaptiveFDR'}, as in h
% * sig_results_tag     default '': appended to the output file names
% * do_nps_subregions   default false; corrections_i_want_subregions default
%                       {'BH','Storey','holmSidak'}, as in h
%
% OUTPUT (resultsdir)
%   signature_responses_<metric>_<scaling>_<field><tag>.csv   per field
%   signature_responses_<metric>_<scaling><tag>.mat           SIGRESP (both
%                                                             tables), sig_rows
%   NPS_subregion_responses_<metric>_<scaling><tag>.csv/.mat  if requested
%
% -------------------------------------------------------------------------
%
% adapted by: Lukas Van Oudenhove
%
% date:   Leuven, January, 2023
%
% -------------------------------------------------------------------------
%
% d_signature_responses_generic.m         v2.0
%
% last modified: 2026/12/23
%
% v2.0  Rebuilt to match h_signature_responses_group_diff v1.2: tests per
%       condition and contrast in a table, corrected across the signature
%       family (plugin_signature_family_correct), violin panels
%       (plugin_signature_family_violin), csv/mat output, gated NPS
%       subregion pass. Bar plots drawn here, sized by handle, instead of
%       through plugin_signature_condition_contrast_plot. DAT is reloaded
%       only if its signature fields are missing; the data objects are no
%       longer loaded (nothing here used them). No local functions: in
%       R2021a, publish() moves the output of a cell that calls a script-local
%       function to the end of the report.
% v1.2  Path-setup guard; signatures_to_plot defaults to keyword_sigs.


%% LOAD PATHS AND DATA IF NEEDED
% -------------------------------------------------------------------------
% The path/data block comes BEFORE the user options: the setup calls
% a2_set_default_options, which (re)assigns every option a2 defines.

% Remember where the study's own setup put the results, so the call below can be
% checked against it (see the guard immediately after).
resultsdir_before_setup = '';
if exist('resultsdir','var'), resultsdir_before_setup = resultsdir; end


a_set_up_paths_always_run_first;   % NOTE: replace with your study-specific s0 script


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

if ~exist('DAT','var') || ~isfield(DAT,'SIG_conditions') || ~isfield(DAT,'SIG_contrasts')
    load(fullfile(resultsdir,'image_names_and_setup.mat'));
end

% The reload is not proof the data arrived: prep_2 or prep_3 re-run after
% prep_4 rebuilds DAT without SIG_* and overwrites the stored copy.
if ~isfield(DAT,'SIG_conditions') || isempty(DAT.SIG_conditions) || ...
        ~isfield(DAT,'SIG_contrasts') || isempty(DAT.SIG_contrasts)
    error(['\nNO SIGNATURE RESULTS IN DAT.\n\n' ...
           'DAT.SIG_conditions or DAT.SIG_contrasts is missing from %s.\n\n' ...
           'prep_4_apply_signatures_and_save appends them, but prep_2 and prep_3 ' ...
           'rebuild DAT\nand overwrite the stored copy, so re-running either of ' ...
           'them after prep_4\ndiscards the signature results.\n\n' ...
           'Re-run prep_4_apply_signatures_and_save, then this script.\n'], ...
           fullfile(resultsdir,'image_names_and_setup.mat'));
end


%% USER OPTIONS
% -------------------------------------------------------------------------

scalenames = {myscaling_sigs};                          % from a2
simnames   = {similarity_metric_sigs};                  % from a2

% Signatures to test. Empty = every signature in keyword_sigs. NPSpos and
% NPSneg are halves of NPS, not independent signatures: leave them out of a
% first pass (see h's header).
subsets_i_want = {};

sig_fields_i_want = {'conditions','contrasts'};

% Covariates. adjust_for_group: DAT.BETWEENPERSON.group, as v1.2's bar plots
% did. adjust_for_covs: as in h, columns of DAT.BETWEENPERSON.conditions{i} or
% .contrasts{i}; an unordered factor must already be dummy-coded there.
adjust_for_group = true;
adjust_for_covs  = {};

% Corrections across the signature family of each condition/contrast; see
% plugin_signature_family_correct for the methods. Same default as h.
if ~exist('corrections_i_want','var') || isempty(corrections_i_want)
    corrections_i_want = {'BH','Storey','adaptiveFDR'};
end

% Output tag, so a second run over a different subsets_i_want does not
% overwrite the first run's tables.
if ~exist('sig_results_tag','var') || isempty(sig_results_tag), sig_results_tag = ''; end

% NPS subregion decomposition: OFF unless asked for, as in h. Run it in its
% own copy, with subsets_i_want = {'NPSpos','NPSneg'},
% sig_results_tag = '_NPSdecomp' and this flag true, and only when NPS itself
% came out significant.
if ~exist('do_nps_subregions','var') || isempty(do_nps_subregions)
    do_nps_subregions = false;
end
if ~exist('corrections_i_want_subregions','var') || isempty(corrections_i_want_subregions)
    corrections_i_want_subregions = {'BH','Storey','holmSidak'};
end

% a2's signatures_to_plot (v1.2's selection option) still works: used when
% subsets_i_want is empty.
if isempty(subsets_i_want) && exist('signatures_to_plot','var') && ~isempty(signatures_to_plot)
    subsets_i_want = signatures_to_plot;
    while any(cellfun(@iscell, subsets_i_want))
        subsets_i_want = [subsets_i_want{:}];
    end
end

% Group variable (one per subject, same order as the images)
group = [];
if adjust_for_group && isfield(DAT,'BETWEENPERSON') && isfield(DAT.BETWEENPERSON,'group') ...
        && ~isempty(DAT.BETWEENPERSON.group)
    group = double(DAT.BETWEENPERSON.group(:));
end
use_adj = ~isempty(group) || ~isempty(adjust_for_covs);
adj_names = {};
if ~isempty(group), adj_names{end+1} = 'group'; end
adj_names = [adj_names, adjust_for_covs(:)'];

% Signature list per keyword group, filtered by subsets_i_want
sig_groups = {};   % rows: {keyword field name, {signature names}}
for kw = 1:numel(keyword_sigs)
    [~, kwname] = fileparts(char(keyword_sigs{kw}));
    sg = DAT.SIG_conditions.(scalenames{1}).(simnames{1}).(kwname);
    if isstruct(sg)
        names = cellstr(sg.signaturenames);
    else
        names = {kwname};
    end
    if ~isempty(subsets_i_want)
        names = names(ismember(names, subsets_i_want));
    end
    if ~isempty(names), sig_groups(end+1, :) = {kwname, names(:)'}; end %#ok<SAGROW>
end
if isempty(sig_groups)
    error('No signature in keyword_sigs matches subsets_i_want (%s).', strjoin(cellstr(string(subsets_i_want)), ', '));
end

fprintf('\nSignatures: %s\n', strjoin([sig_groups{:,2}], ', '));
fprintf('Metric: %s, scaling: %s\n', simnames{1}, scalenames{1});
if use_adj
    fprintf('Adjusted test: intercept of response ~ 1 + %s (centred); the family is corrected on it\n', strjoin(adj_names, ' + '));
else
    fprintf('No covariates: the family is corrected on the one-sample t-test\n');
end


%% TEST, TABLE AND PLOT PER FIELD (CONDITIONS, CONTRASTS)
% -------------------------------------------------------------------------

SIGRESP  = struct();
sig_rows = struct();

for ff = 1:numel(sig_fields_i_want)

    field = sig_fields_i_want{ff};
    switch field
        case 'conditions'
            SIG = DAT.SIG_conditions.(scalenames{1}).(simnames{1});
            colnames = DAT.conditions;  barcolors = DAT.colors;  unitname = 'condition';  dolines = {'dolines'};
        case 'contrasts'
            SIG = DAT.SIG_contrasts.(scalenames{1}).(simnames{1});
            colnames = DAT.contrastnames;  barcolors = DAT.contrastcolors;  unitname = 'contrast';  dolines = {};
        otherwise
            error('sig_fields_i_want: ''conditions'' and/or ''contrasts'', not ''%s''', field);
    end
    colnames = cellstr(colnames(:)');
    k = numel(colnames);

    fprintf('\n\n');
    printhdr(sprintf('SIGNATURE RESPONSES: %s', upper(field)));
    fprintf('\n\n');

    % ---- bar plots per signature group (as v1.2) -------------------------
    myaxislabels = format_strings_for_legend(colnames);
    myfontsize = 18;                                    % as plugin_signature_condition_contrast_plot
    if k > 2,  myfontsize = 14; end
    if k > 5,  myfontsize = 12; end
    if k > 8,  myfontsize = 9;  end
    if k > 10, myfontsize = 8;  end
    for g = 1:size(sig_groups, 1)
        names  = sig_groups{g, 2};
        nplots = numel(names);
        figtitle = sprintf('%s %s %s %s %s', strjoin(names, ''), upper(field), upper(scalenames{1}), upper(simnames{1}), upper(sig_groups{g, 1}));
        fh_bar = create_figure(figtitle, 1, nplots);
        for n = 1:nplots
            printhdr(['SIGNATURE: ', names{n}]);
            axh = subplot(1, nplots, n);
            mydata = SIG.(sig_groups{g, 1});
            if isstruct(mydata), mydata = mydata.(names{n}); end
            if istable(mydata), mydata = table2array(mydata); end
            mydata = double(mydata);
            bargs = {'title', format_strings_for_legend(names{n}), 'colors', barcolors, ...
                     'MarkerSize', 12 ./ (.5*nplots*log(1 + k)), dolines{:}, 'nofig', 'names', myaxislabels};
            if ~isempty(group), bargs = [bargs, {'covs', group, 'wh_reg', 0}]; end %#ok<AGROW>
            barplot_columns(mydata, bargs{:});
            set(axh, 'FontSize', myfontsize);
            if n == 1, ylabel(format_strings_for_legend(simnames{1})); else, ylabel(' '); end
            xlabel('');
        end
        % Sized by HANDLE, not gcf: barplot_columns can leave another figure current
        if isgraphics(fh_bar), plugin_set_figure_size('fig', fh_bar); end
        drawnow, snapnow
    end

    % ---- tests -----------------------------------------------------------
    rows = struct('signature',{},'unit',{},'y',{},'y_adj',{},'st',{});
    for g = 1:size(sig_groups, 1)
        for n = 1:numel(sig_groups{g, 2})
            signame = sig_groups{g, 2}{n};
            mydata  = SIG.(sig_groups{g, 1});
            if isstruct(mydata), mydata = mydata.(signame); end
            if istable(mydata), mydata = table2array(mydata); end
            mydata = double(mydata);
            for i = 1:k
                covmat = group;
                if ~isempty(adjust_for_covs)          % as h's adjust_for_covs
                    Tcov = DAT.BETWEENPERSON.(field){i};
                    missing = adjust_for_covs(~ismember(adjust_for_covs, Tcov.Properties.VariableNames));
                    if ~isempty(missing)
                        error('adjust_for_covs names column(s) not in DAT.BETWEENPERSON.%s{%d}: %s', field, i, strjoin(missing, ', '));
                    end
                    for kk = 1:numel(adjust_for_covs)
                        covmat = [covmat, double(Tcov.(adjust_for_covs{kk}))]; %#ok<AGROW>
                    end
                end
                st = plugin_signature_onesample_test(mydata(:, i), covmat);
                rows(end+1) = struct('signature', signame, 'unit', colnames{i}, ...
                                     'y', mydata(:, i), 'y_adj', st.y_adj, 'st', st); %#ok<SAGROW>
            end
        end
    end
    sig_rows.(field) = rows;

    % ---- table and violins per condition/contrast (one family each) --------
    T_field = table();
    for i = 1:k
        sel = find(strcmp({rows.unit}, colnames{i}));
        if isempty(sel), continue, end
        S = [rows(sel).st];
        nms = {rows(sel).signature}';
        pu = [S.p]'; pa = [S.p_adj]';

        T = table(repmat(colnames(i), numel(sel), 1), nms, [S.n]', [S.mean]', [S.sd]', [S.t]', [S.df]', [S.dz]', pu, ...
            'VariableNames', {unitname, 'signature', 'n', 'mean', 'sd', 't_unadj', 'df_unadj', 'cohens_dz', 'p_unadj'});
        [Cu, pi0_u, info_u] = plugin_signature_family_correct(pu, corrections_i_want, '_unadj');
        for v = Cu.Properties.VariableNames, T.(v{1}) = Cu.(v{1}); end
        if ismember('Storey', corrections_i_want)
            T.pi0_unadj             = repmat(pi0_u, height(T), 1);
            T.storey_reliable_unadj = repmat(logical(info_u.reliable), height(T), 1);
        end
        info_a = struct('reliable', true);
        if use_adj
            T.mean_adj = [S.mean_adj]'; T.t_adj = [S.t_adj]'; T.df_adj = [S.df_adj]'; T.p_adj = pa;
            [Ca, pi0_a, info_a] = plugin_signature_family_correct(pa, corrections_i_want, '_adj');
            for v = Ca.Properties.VariableNames, T.(v{1}) = Ca.(v{1}); end
            if ismember('Storey', corrections_i_want)
                T.pi0_adj             = repmat(pi0_a, height(T), 1);
                T.storey_reliable_adj = repmat(logical(info_a.reliable), height(T), 1);
            end
        end
        [T, ord] = sortrows(T, 'p_unadj');
        sel = sel(ord);

        fprintf('\n%s: %s   |   metric: %s   |   scaling: %s', unitname, colnames{i}, simnames{1}, scalenames{1});
        if use_adj, fprintf('   |   adjusted for: %s', strjoin(adj_names, ', ')); end
        fprintf('\n\n');
        disp(T(:, 2:end));
        if ~info_u.reliable
            fprintf('  NOTE pi0 not identifiable (unadjusted): q_Storey == q_BH, read q_BH\n');
        end
        if use_adj && ~info_a.reliable
            fprintf('  NOTE pi0 not identifiable (adjusted): q_Storey == q_BH, read q_BH\n');
        end

        T_field = [T_field; T]; %#ok<AGROW>

        % One violin per signature: the OBSERVED responses (with covariates
        % centred the adjusted mean is the same mean; only the test differs).
        % Marks from the corrected test: the adjusted one when there is one.
        if use_adj
            sfx = '_adj'; variant = sprintf('marks: adjusted for %s', strjoin(adj_names, ', '));
        else
            sfx = '_unadj'; variant = '';
        end
        Y1 = arrayfun(@(r) r.y(:), rows(sel), 'UniformOutput', false);
        fh_v = plugin_signature_family_violin(Y1, [], T.signature, T, ...
            'suffix', sfx, 'colors', {[.5 .5 .8], [.5 .5 .8]}, ...
            'figtitle', sprintf('signature responses %s %s %s', simnames{1}, field, colnames{i}), ...
            'title', sprintf('%s: signature responses', colnames{i}), ...
            'ylabel', sprintf('%s (%s)', strrep(simnames{1}, '_', ' '), scalenames{1}), ...
            'variant', variant);
        drawnow, snapnow
    end

    SIGRESP.(field) = T_field;
    csvname = fullfile(resultsdir, sprintf('signature_responses_%s_%s_%s%s.csv', simnames{1}, scalenames{1}, field, sig_results_tag));
    writetable(T_field, csvname);
    fprintf('\n  saved: %s\n', csvname);

end

save(fullfile(resultsdir, sprintf('signature_responses_%s_%s%s.mat', simnames{1}, scalenames{1}, sig_results_tag)), ...
     'SIGRESP', 'sig_rows', 'adj_names', 'corrections_i_want');


%% NPS SUBREGIONS: RESPONSES, TABLE AND PLOT
% -------------------------------------------------------------------------
% The 8 positive and 7 negative NPS regions, from DAT.NPSsubregions (prep_4,
% apply_nps, with whatever metric prep_4 ran). Off by default; see the
% option above. Each set (positive, negative) in each condition/contrast is a
% family, corrected with corrections_i_want_subregions. Unadjusted one-sample
% tests: the subregions are a follow-up of a signature result, not a new one.

if do_nps_subregions && isfield(DAT, 'NPSsubregions')

    fprintf('\n\n');
    printhdr('NPS SUBREGIONS: RESPONSES');
    fprintf('\n\n');

    NPSSUBRESP = table();

    for ff = 1:numel(sig_fields_i_want)
        field = sig_fields_i_want{ff};
        if strcmp(field, 'conditions'), sfxf = ''; colnames = DAT.conditions; else, sfxf = '_contrasts'; colnames = DAT.contrastnames; end
        colnames = cellstr(colnames(:)');
        subr_sets = {['npspos_by_region' sfxf], 'posnames', 'POSITIVE'
                     ['npsneg_by_region' sfxf], 'negnames', 'NEGATIVE'};
        for ss = 1:size(subr_sets, 1)
            fld = subr_sets{ss,1}; lbl = subr_sets{ss,3};
            if ~isfield(DAT.NPSsubregions, fld)
                fprintf('  %s: %s not present, skipped\n', lbl, fld); continue
            end
            regnames = DAT.NPSsubregions.(subr_sets{ss,2});
            for i = 1:numel(colnames)
                mydat = DAT.NPSsubregions.(fld){i};
                nreg = size(mydat, 2);
                pv = nan(nreg,1); tv = nan(nreg,1); mv = nan(nreg,1); dz = nan(nreg,1); Y1 = cell(1, nreg);
                for rgn = 1:nreg
                    [~, pp, ~, st] = ttest(mydat(:, rgn));
                    pv(rgn) = pp; tv(rgn) = st.tstat; mv(rgn) = mean(mydat(:, rgn), 'omitnan');
                    dz(rgn) = mv(rgn) / std(mydat(:, rgn), 'omitnan');
                    Y1{rgn} = mydat(:, rgn);
                end
                [~, pi0_s] = LaBGAScore_Storey_FDR(pv);
                Tsub = table(regnames(:), mv, tv, dz, pv, 'VariableNames', {'region','mean','t','cohens_dz','p'});
                Csub = plugin_signature_family_correct(pv, corrections_i_want_subregions, '');
                sub_cols = Csub.Properties.VariableNames';
                for z = 1:numel(sub_cols), Tsub.(sub_cols{z}) = Csub.(sub_cols{z}); end
                [Tsub, ord] = sortrows(Tsub, 'p');
                Tsub.set = repmat({lbl}, height(Tsub), 1);
                Tsub.field = repmat({field}, height(Tsub), 1);
                Tsub.unit  = repmat(colnames(i), height(Tsub), 1);

                fprintf('\n--- NPS %s subregions, %s, pi0 = %.3f ---\n', lbl, colnames{i}, pi0_s);
                disp(Tsub(:, [{'region','mean','t','cohens_dz','p'}, sub_cols(:)']));

                NPSSUBRESP = [NPSSUBRESP; Tsub(:, [{'region','mean','t','cohens_dz','p'}, sub_cols(:)', {'set','field','unit'}])]; %#ok<AGROW>

                fh_s = plugin_signature_family_violin(Y1(ord), [], Tsub.region, Tsub, ...
                    'suffix', '', 'p', Tsub.p, 'colors', {[.5 .5 .8], [.5 .5 .8]}, ...
                    'figtitle', sprintf('NPS %s subregions %s', lbl, colnames{i}), ...
                    'title', sprintf('NPS %s subregions: %s', lbl, colnames{i}), ...
                    'ylabel', sprintf('NPS %s subregion response', lower(lbl)));
                drawnow, snapnow
            end
        end
    end

    if ~isempty(NPSSUBRESP)
        csvsub = fullfile(resultsdir, sprintf('NPS_subregion_responses_%s_%s%s.csv', simnames{1}, scalenames{1}, sig_results_tag));
        writetable(NPSSUBRESP, csvsub);
        fprintf('\n  saved: %s\n', csvsub);
        save(strrep(csvsub, '.csv', '.mat'), 'NPSSUBRESP');
    end

elseif ~do_nps_subregions

    % Say whether the decomposition is warranted, as h does
    fprintf('\n\nNPS SUBREGION DECOMPOSITION SKIPPED (do_nps_subregions is false, the default).\n');
    nps_sig = {};
    for ff = 1:numel(sig_fields_i_want)
        if ~isfield(SIGRESP, sig_fields_i_want{ff}), continue, end
        Tf = SIGRESP.(sig_fields_i_want{ff});
        wh = strcmpi(Tf.signature, 'NPS');
        if use_adj, pcol = 'p_adj'; else, pcol = 'p_unadj'; end
        hits = Tf{wh & Tf.(pcol) < .05, 1};
        nps_sig = [nps_sig; hits(:)]; %#ok<AGROW>
    end
    if ~any(strcmpi([sig_groups{:,2}], 'NPS'))
        fprintf('  NPS is not in this run''s family, so the question does not arise.\n');
    elseif ~isempty(nps_sig)
        fprintf(['  NPS is significant (uncorrected) in: %s.\n  The decomposition IS warranted: ' ...
                 'run a copy of this script with\n      subsets_i_want = {''NPSpos'',''NPSneg''};\n' ...
                 '      sig_results_tag = ''_NPSdecomp'';\n      do_nps_subregions = true;\n'], strjoin(nps_sig, '; '));
    else
        fprintf('  NPS is not significant in any condition or contrast: the decomposition is NOT warranted.\n');
    end

else
    fprintf('\n\nDAT.NPSsubregions not present - run prep_4 with nps among keyword_sigs first.\n\n');
end
