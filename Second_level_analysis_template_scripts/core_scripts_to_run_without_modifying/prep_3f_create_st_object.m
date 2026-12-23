%% prep_3f_create_st_object.m
%
%
% *USAGE*
%
% This script builds and saves an fmri_data_st object of SINGLE-TRIAL con
% images, one per trial, with the trial-wise outcome (e.g. a pain rating) in
% .Y and one row per trial in .metadata_table. The images come from a
% first-level model fitted by LaBGAScore_firstlevel_s2(a)_fit_model with
% DSGN.singletrials set; c2f_run_MVPA_regression_st.m fits the
% predictive model on the saved object.
%
% It
%
% # reads, per subject, the first-level SPM.mat and takes the single-trial
%   regressors (SPM names <condition>_trial<nnnn>), their onsets, the con
%   image that isolates each of them, and its variance inflation factor (vif)
%   from diagnostics/vifs.mat (LaBGAScore_firstlevel_s3_diagnose_model)
% # attaches the outcome of every trial, by default from the subject's BIDS
%   events.tsv files, matching each trial on run + condition + ONSET (see
%   HOW TRIALS ARE MATCHED), optionally also the group from
%   DAT.BEHAVIOR.behavioral_data_table
% # checks every row (not a sample) and stops on any mismatch
% # loads the images into one fmri_data_st object, drops trials without an
%   outcome, reports and plots the vifs, drops trials at or above the vif
%   threshold, and saves the object plus a .tsv of its metadata_table
%
% Run this script headless from the Linux command line (the default), which
% publishes the html report and fails loudly if the script errors:
%
%   /data/master_github_repos/LaBGAScore/clean/labgascore_run_headless.sh -d /data/proj_xxx \
%       -s <proj>_secondlevel_m<M>_s0_a_set_up_paths_always_run_first \
%       <proj>_secondlevel_m<M>_s<N>_prep_3f_create_st_object
%
% Or, interactively from the Matlab terminal (use this when you want
% higher-resolution figures, or are debugging):
%
%   LaBGAScore_prov_publish('prep_3f_create_st_object', htmlsavedir)
%
% NOTE: publish() catches a script error into the html and returns normally, so
% a crashed run looks exactly like a successful one. Prefer the routes above,
% which read the report back and check for a caught error, over a bare
% publish('prep_3f_create_st_object','outputDir',htmlsavedir).
%
%
% *HOW TRIALS ARE MATCHED* (v4.0)
%
% Nothing is matched by sort order. For every single-trial regressor in
% SPM.Sess(run).U, the script takes
%
% * its design-matrix column, from SPM.Sess(run).col/Fc - not from its name
% * the con image whose weight vector is exactly 1 on that column and 0
%   elsewhere (canlab_spm_contrast_job_single_trials_lukasvo writes one per
%   trial after the model's own contrasts)
% * its vif, from the entry of vifs.name equal to SPM.xX.name of that column
% * its outcome, from the events row of the SAME run with trial_type equal to
%   the condition and |onset - SPM onset| <= onset_tolerance_dat_st
%
% Exactly one match is required at every step, for every trial. v3.4 sorted
% the con images by name and the behavioural rows by subject + condition and
% assumed the two orders agreed; its row checks ran on the last row only.
%
%
% *OPTIONS*
%
% NOTE:
%       defaults are specified in a2_set_default_options for any given model,
%       but if you want to run the same model with different options, you can
%       make a copy of this script with a letter index (e.g. _s6a_) and
%       change the default option here. Options a2 does not define get the
%       defaults below (v4.0 options).
%
% * cons2exclude_dat_st        cell array of single-trial CONDITION names to
%                              leave out, e.g. {'infl_2'}; default {}
%
% * behav_outcome_dat_st       name of the outcome column: in the events.tsv
%                              files (ratings_source_dat_st = 'events', e.g.
%                              'vas_rating'), or in
%                              DAT.BEHAVIOR.behavioral_st_data_table ('phenotype')
%
% * ratings_source_dat_st      'events' (default, v4.0): the subject's BIDS
%                              events.tsv files, one per run.
%                              'phenotype': DAT.BEHAVIOR.behavioral_st_data_table
%                              (prep_1b), matched on subject + condition +
%                              onset if that table has an 'onset' column, else
%                              on the trial's rank within its condition (warns)
%
% * events_filepattern_dat_st  file name pattern of the events files, searched
%                              in every 'func' folder under the subject's
%                              directory in DSGN.subjects; default
%                              '*_events.tsv'. Must give one file per run.
%
% * events_rating_row_dat_st   'same' (default): the outcome is on the trial's
%                              own events row. Otherwise a regular expression
%                              for the trial_type of the row that carries the
%                              outcome, taken as the FIRST such row after the
%                              trial (designs that put the rating on a separate
%                              rating row)
%
% * baseline_conds_dat_st      conditions NOT modelled as single trials whose
%                              mean outcome per subject is added as
%                              <outcome>_baseline_mean, with
%                              <outcome>_minus_baseline = outcome - that mean;
%                              e.g. {'infl_1'} when infl_1 is the implicit
%                              baseline. Default {} (columns not added)
%
% * subj_identifier_dat_st     subject id column of
%                              DAT.BEHAVIOR.behavioral_data_table (and of the
%                              single-trial table for 'phenotype')
%
% * cond_identifier_dat_st     condition column: trial_type in events.tsv
%                              (default 'trial_type')
%
% * group_identifier_dat_st    group column of DAT.BEHAVIOR.behavioral_data_table;
%                              added per trial as 'group' (c2f balances folds
%                              on it). Leave undefined or '' if no groups.
%                              Subjects without a row in that table are
%                              dropped with a warning
%
% * vif_threshold_dat_st       trials with vif >= this are excluded; default 4
%
% * onset_tolerance_dat_st     seconds; default 0.05
%
%
% *MANDATORY OPTIONS TO BE SPECIFIED IN THIS SCRIPT*
%
% * results_suffix             name to add to results file to specify model in
%                              case of multiple models, e.g. 'water_excluded'
%
%
% *OUTPUT* (resultsdir)
%
% single_trial_fmri_data_st_object_<outcome>[_exclude_cond_<conds>]_<suffix>.mat
%   fmri_dat (fmri_data_st; .Y outcome, .metadata_table one row per trial:
%   subject, run, condition, trial, onset, duration, regressor, connumber,
%   conpath, vifvalue, the outcome, group if available, baseline columns if
%   requested), the options, and trial_report (per-subject counts)
% <same name>_metadata.tsv   the metadata_table, for inspection
%
% -------------------------------------------------------------------------
%
% author: lukas.vanoudenhove@kuleuven.be
%
% date:   Dartmouth, March, 2021
%
% -------------------------------------------------------------------------
%
% prep_3f_create_st_object.m         v4.1
%
% last modified: 2026/12/23
%
% v4.1  Vif plots on a log axis, excluded trials in red: one extreme vif had
%       flattened every other trial onto the zero line. The ten highest vifs
%       are listed, and trial counts are printed again after the exclusion.
% v4.0  Rewritten (proj_eBPT_Yoni model_2_singletrial). Trials matched on
%       SPM design column + run + condition + onset instead of sort order
%       (v3.4 could pair a con image with another trial's rating); every row
%       checked (v3.4 checked the last row only, and its missing-rating loop
%       the last subject only); outcome from BIDS events.tsv by default;
%       optional baseline-condition outcome; group per trial; vifs matched by
%       regressor name and reported per subject; source_notes text (was a
%       byte count); metadata .tsv saved.
%       Renamed from prep_3f_create_fmri_data_single_trial_object (44
%       characters): a study copy's name must stay within MATLAB's 63, and
%       study prefixes run to 33 characters.


%% GET AND SET OPTIONS
% -------------------------------------------------------------------------

% SET MANDATORY OPTIONS

% NOTE: do NOT delete the latter option, leave empty if not needed
% NOTE: do NOT use to add a suffix specifying the behavioral outcome nor excluded conditions, this will be added automatically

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

% NOTE: CHANGE THIS TO THE MODEL-SPECIFIC VERSION OF THIS SCRIPT!
% NOTE: THIS WILL ALSO AUTOMATICALLY CALL A2_SET_DEFAULT_OPTIONS

% SET CUSTOM OPTIONS

% NOTE: only specify if you want to run multiple versions of your model with different options
% than the defaults you set in your model-specific version of a2_set_default_options.m

% s0 MUST RUN BEFORE THE OPTION BLOCK BELOW. It calls a2_set_default_options,
% so every option a2 defines is (re)assigned at this point - anything set above
% this line is silently discarded, which is how a parcelwise variant could
% quietly revert to voxelwise. Script-specific options belong AFTER it.

results_suffix = ''; % adds a suffix of your choice to .mat file with results that will be saved

% cons2exclude_dat_st = {'condname'};          % single-trial conditions to leave out
% behav_outcome_dat_st = 'vas_rating';         % outcome column (events.tsv or phenotype table)
% ratings_source_dat_st = 'events';            % 'events' or 'phenotype'
% events_filepattern_dat_st = '*_events.tsv';  % one file per run, in the subject's func folder(s)
% events_rating_row_dat_st = 'same';           % 'same', or regexp of the trial_type of the rating row
% baseline_conds_dat_st = {'condname'};        % unmodelled conditions whose mean outcome is added
% subj_identifier_dat_st = 'participant_id';   % subject id column
% cond_identifier_dat_st = 'trial_type';       % condition column
% group_identifier_dat_st = 'group';           % group column of DAT.BEHAVIOR.behavioral_data_table
% vif_threshold_dat_st = 4;                    % trials with vif >= this are excluded

% DEFAULTS FOR OPTIONS a2 MAY NOT DEFINE (v4.0)

if ~exist('cons2exclude_dat_st','var'),                                         cons2exclude_dat_st = {}; end
if ~exist('ratings_source_dat_st','var') || isempty(ratings_source_dat_st),     ratings_source_dat_st = 'events'; end
if ~exist('events_filepattern_dat_st','var') || isempty(events_filepattern_dat_st), events_filepattern_dat_st = '*_events.tsv'; end
if ~exist('events_rating_row_dat_st','var') || isempty(events_rating_row_dat_st), events_rating_row_dat_st = 'same'; end
if ~exist('baseline_conds_dat_st','var'),                                       baseline_conds_dat_st = {}; end
if ~exist('subj_identifier_dat_st','var') || isempty(subj_identifier_dat_st),   subj_identifier_dat_st = 'participant_id'; end
if ~exist('cond_identifier_dat_st','var') || isempty(cond_identifier_dat_st),   cond_identifier_dat_st = 'trial_type'; end
if ~exist('group_identifier_dat_st','var'),                                     group_identifier_dat_st = ''; end
if ~exist('vif_threshold_dat_st','var') || isempty(vif_threshold_dat_st),       vif_threshold_dat_st = 4; end
if ~exist('onset_tolerance_dat_st','var') || isempty(onset_tolerance_dat_st),   onset_tolerance_dat_st = 0.05; end

cons2exclude_dat_st = cellstr(cons2exclude_dat_st);
baseline_conds_dat_st = cellstr(baseline_conds_dat_st);
if ~ismember(ratings_source_dat_st, {'events','phenotype'})
    error('ratings_source_dat_st must be ''events'' or ''phenotype'', not ''%s''.', ratings_source_dat_st);
end


%% LOAD NECESSARY VARIABLES IF NEEDED
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('LOADING FIRST-LEVEL MODEL INFO');
fprintf('\n\n');

if ~exist('DSGN','var') || ~exist('DAT','var')
    load(fullfile(resultsdir,'image_names_and_setup.mat'));
end

if ~isfield(DSGN,'singletrials') || isempty(DSGN.singletrials)
    error(['DSGN.singletrials is not set: %s is not a single-trial first-level model.\n' ...
           'prep_3f needs a model fitted with DSGN.singletrials (LaBGAScore_firstlevel_s1/s2).'], DSGN.modeldir);
end

subjdirs_deriv = cellstr(DSGN.subjects);
[~, subjs] = cellfun(@fileparts, subjdirs_deriv, 'UniformOutput', false);
subjs = subjs(:); subjdirs_deriv = subjdirs_deriv(:);

has_spm = cellfun(@(s) isfile(fullfile(DSGN.modeldir, s, 'SPM.mat')), subjs);
if any(~has_spm)
    warning('%d subject(s) have no SPM.mat in %s and are skipped: %s', sum(~has_spm), DSGN.modeldir, strjoin(subjs(~has_spm)', ' '));
end
subjs = subjs(has_spm); subjdirs_deriv = subjdirs_deriv(has_spm);
fprintf('%d subjects with a fitted single-trial model in %s\n', numel(subjs), DSGN.modeldir);

% subject -> group (optional)
subj2group = containers.Map('KeyType','char','ValueType','any');
if ~isempty(group_identifier_dat_st)
    if ~isfield(DAT,'BEHAVIOR') || ~isfield(DAT.BEHAVIOR,'behavioral_data_table')
        error('group_identifier_dat_st is set but DAT.BEHAVIOR.behavioral_data_table is missing - run prep_1b first, or set it to ''''.');
    end
    bt = DAT.BEHAVIOR.behavioral_data_table;
    for r = 1:height(bt)
        subj2group(char(string(bt.(subj_identifier_dat_st)(r)))) = bt.(group_identifier_dat_st)(r);
    end
end

if strcmp(ratings_source_dat_st, 'phenotype')
    if ~isfield(DAT,'BEHAVIOR') || ~isfield(DAT.BEHAVIOR,'behavioral_st_data_table')
        error('ratings_source_dat_st = ''phenotype'' needs DAT.BEHAVIOR.behavioral_st_data_table (prep_1b).');
    end
    pheno_st = DAT.BEHAVIOR.behavioral_st_data_table;
    pheno_has_onset = ismember('onset', pheno_st.Properties.VariableNames);
    if ~pheno_has_onset
        warning(['The single-trial phenotype table has no ''onset'' column: trials are matched on their ' ...
                 'RANK within subject + condition, which assumes the table lists each condition''s trials in onset order.']);
    end
end


%% BUILD THE TRIAL TABLE: ONE ROW PER SINGLE-TRIAL REGRESSOR
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('MATCHING TRIALS: SPM REGRESSOR -> CON IMAGE -> VIF -> OUTCOME');
fprintf('\n\n');

rows = cell(numel(subjs), 1);
problems = {};
nospace = @(x) regexprep(x, '\s', '');

for s = 1:numel(subjs)

    subj = subjs{s};
    subjfirstdir = fullfile(DSGN.modeldir, subj);
    tmp = load(fullfile(subjfirstdir, 'SPM.mat'), 'SPM'); SPM_s = tmp.SPM;

    vfile = fullfile(subjfirstdir, 'diagnostics', 'vifs.mat');
    if ~isfile(vfile)
        problems{end+1} = sprintf('%s: no %s (run LaBGAScore_firstlevel_s3_diagnose_model)', subj, vfile); %#ok<SAGROW>
        continue
    end
    tmp = load(vfile, 'vifs'); vifnames = cellfun(nospace, cellstr(tmp.vifs.name(:)), 'UniformOutput', false); vifvals = tmp.vifs.allvifs(:);

    % con images that isolate one design column with weight 1
    C = [SPM_s.xCon.c];
    single_col = sum(C ~= 0, 1) == 1 & sum(C, 1) == 1;

    if strcmpi(SPM_s.xBF.UNITS, 'scans'), ons_scale = SPM_s.xY.RT; else, ons_scale = 1; end

    % events files, one per run
    if strcmp(ratings_source_dat_st, 'events')
        ev = dir(fullfile(subjdirs_deriv{s}, '**', 'func', events_filepattern_dat_st));
        ev = ev(~[ev.isdir]);
        [~, o] = sort(fullfile({ev.folder}, {ev.name})); ev = ev(o);
        if numel(ev) ~= numel(SPM_s.Sess)
            problems{end+1} = sprintf('%s: %d events file(s) matching %s, but %d run(s) in SPM.mat', subj, numel(ev), events_filepattern_dat_st, numel(SPM_s.Sess)); %#ok<SAGROW>
            continue
        end
        EV = cell(numel(ev), 1);
        for run = 1:numel(ev)
            EV{run} = readtable(fullfile(ev(run).folder, ev(run).name), 'FileType', 'text', 'Delimiter', '\t', 'TreatAsEmpty', {'n/a','NaN'});
            if ~all(ismember({cond_identifier_dat_st, 'onset', behav_outcome_dat_st}, EV{run}.Properties.VariableNames))
                error('%s: %s lacks column(s) %s.', subj, ev(run).name, strjoin(setdiff({cond_identifier_dat_st,'onset',behav_outcome_dat_st}, EV{run}.Properties.VariableNames), ', '));
            end
            EV{run}.(cond_identifier_dat_st) = cellstr(string(EV{run}.(cond_identifier_dat_st)));
        end
    end

    srows = {};
    for run = 1:numel(SPM_s.Sess)
        U = SPM_s.Sess(run).U;
        for u = 1:numel(U)
            nm = strtrim(U(u).name{1});   % SPM pads the names with a trailing space
            tok = regexp(nm, '^(.*)_trial(\d+)$', 'tokens', 'once');
            if isempty(tok), continue, end
            cond = tok{1}; trial = str2double(tok{2});
            if ismember(cond, cons2exclude_dat_st), continue, end
            if numel(U(u).ons) ~= 1
                problems{end+1} = sprintf('%s run %d %s: %d onsets for one single-trial regressor', subj, run, nm, numel(U(u).ons)); %#ok<SAGROW>
                continue
            end
            onset = U(u).ons * ons_scale; dur = U(u).dur * ons_scale;
            col = SPM_s.Sess(run).col(SPM_s.Sess(run).Fc(u).i(1));
            regname = SPM_s.xX.name{col};

            k = find(single_col & C(col, :) == 1);
            if numel(k) ~= 1
                problems{end+1} = sprintf('%s %s: %d con images isolate this regressor (need 1)', subj, regname, numel(k)); %#ok<SAGROW>
                continue
            end
            conpath = fullfile(subjfirstdir, SPM_s.xCon(k).Vcon.fname);

            v = find(strcmp(vifnames, nospace(regname)));
            if numel(v) ~= 1
                problems{end+1} = sprintf('%s %s: %d vif entries (need 1)', subj, regname, numel(v)); %#ok<SAGROW>
                continue
            end

            % outcome
            switch ratings_source_dat_st
                case 'events'
                    T = EV{run};
                    r = find(strcmp(T.(cond_identifier_dat_st), cond) & abs(T.onset - onset) <= onset_tolerance_dat_st);
                    if numel(r) ~= 1
                        problems{end+1} = sprintf('%s run %d %s: %d events rows at onset %.3f (need 1)', subj, run, nm, numel(r), onset); %#ok<SAGROW>
                        continue
                    end
                    rr = local_rating_row(T, r, events_rating_row_dat_st, cond_identifier_dat_st);
                    if isempty(rr)
                        problems{end+1} = sprintf('%s run %d %s: no rating row matching ''%s'' after the trial', subj, run, nm, events_rating_row_dat_st); %#ok<SAGROW>
                        continue
                    end
                    yval = double(T.(behav_outcome_dat_st)(rr));
                case 'phenotype'
                    P = pheno_st(strcmp(string(pheno_st.(subj_identifier_dat_st)), subj) & strcmp(string(pheno_st.(cond_identifier_dat_st)), cond), :);
                    if pheno_has_onset
                        r = find(abs(P.onset - onset) <= onset_tolerance_dat_st);
                    else
                        r = trial * (trial <= height(P));
                        r = r(r > 0);
                    end
                    if numel(r) ~= 1
                        problems{end+1} = sprintf('%s %s: %d phenotype rows (need 1)', subj, nm, numel(r)); %#ok<SAGROW>
                        continue
                    end
                    yval = double(P.(behav_outcome_dat_st)(r));
            end

            srows(end+1, :) = {subj, run, cond, trial, onset, dur, regname, k, conpath, vifvals(v), yval}; %#ok<SAGROW>
        end
    end

    if isempty(srows)
        problems{end+1} = sprintf('%s: no single-trial regressors found', subj); %#ok<SAGROW>
        continue
    end
    rows{s} = srows;

    % baseline-condition outcome (unmodelled conditions, events route)
    if ~isempty(baseline_conds_dat_st) && strcmp(ratings_source_dat_st, 'events')
        b = [];
        for run = 1:numel(EV)
            T = EV{run};
            for r = find(ismember(T.(cond_identifier_dat_st), baseline_conds_dat_st))'
                rr = local_rating_row(T, r, events_rating_row_dat_st, cond_identifier_dat_st);
                if ~isempty(rr), b(end+1) = double(T.(behav_outcome_dat_st)(rr)); end %#ok<SAGROW>
            end
        end
        rows{s}(:, end+1) = {mean(b, 'omitnan')};
    end

end

if ~isempty(problems)
    fprintf('\n%d MATCHING PROBLEM(S):\n', numel(problems));
    fprintf('  %s\n', problems{:});
    error('prep_3f: %d trial(s)/subject(s) could not be matched one-to-one - see the list above. Nothing was saved.', numel(problems));
end

vn = {'subject','run','condition','trial','onset','duration','regressor','connumber','conpath','vifvalue', behav_outcome_dat_st};
if ~isempty(baseline_conds_dat_st) && strcmp(ratings_source_dat_st, 'events'), vn{end+1} = [behav_outcome_dat_st '_baseline_mean']; end
trials = cell2table(vertcat(rows{:}), 'VariableNames', vn);
trials.subject = categorical(trials.subject); trials.condition = categorical(trials.condition);

if ~isempty(baseline_conds_dat_st) && strcmp(ratings_source_dat_st, 'events')
    trials.([behav_outcome_dat_st '_minus_baseline']) = trials.(behav_outcome_dat_st) - trials.([behav_outcome_dat_st '_baseline_mean']);
end

if ~isempty(group_identifier_dat_st)
    % Subjects without a row in the behavioural table (e.g. not in
    % participants.tsv) have no group: drop them, as the condition-level
    % analyses of the same study do (DAT.BETWEENPERSON is built from that table).
    missing_grp = setdiff(cellstr(unique(trials.subject)), keys(subj2group));
    if ~isempty(missing_grp)
        warning('prep_3f:nogroup', '%d subject(s) have no row in DAT.BEHAVIOR.behavioral_data_table (no %s) and are DROPPED: %s', ...
            numel(missing_grp), group_identifier_dat_st, strjoin(missing_grp, ' '));
        trials = trials(~ismember(cellstr(trials.subject), missing_grp), :);
        trials.subject = removecats(trials.subject);
    end
    trials.group = cellfun(@(x) subj2group(x), cellstr(trials.subject));
end

% CHECKS ON EVERY ROW

if numel(unique(trials.conpath)) ~= height(trials)
    error('prep_3f: the same con image is assigned to more than one trial.');
end
dup = groupsummary(trials, {'subject','run','condition','trial'});
if any(dup.GroupCount > 1)
    error('prep_3f: duplicate subject/run/condition/trial rows.');
end
fprintf('All %d trials of %d subjects matched one-to-one (regressor, con image, vif, outcome).\n', height(trials), numel(unique(trials.subject)));

trial_report = groupsummary(trials, {'subject','condition'});
fprintf('\nTrials per subject and condition: median %g (range %g-%g)\n', median(trial_report.GroupCount), min(trial_report.GroupCount), max(trial_report.GroupCount));
disp(groupsummary(trials, 'condition', {'mean','std'}, behav_outcome_dat_st));


%% LOAD THE CON IMAGES INTO AN FMRI_DATA_ST OBJECT
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('LOADING SINGLE-TRIAL CON IMAGES');
fprintf('\n\n');

fmri_dat = fmri_data_st(trials.conpath, 'noverbose');
fmri_dat = remove_empty(fmri_dat);
fmri_dat.source_notes = sprintf('single-trial con images of %s (%s), %d subjects, %d trials', char(DSGN.modeldir), char(string(DSGN.metadata)), numel(unique(trials.subject)), height(trials));
fmri_dat.mask_descrip = fmri_dat.mask.dat_descrip;

if size(fmri_dat.dat, 2) ~= height(trials)
    error('prep_3f: %d images loaded for %d trials.', size(fmri_dat.dat, 2), height(trials));
end
loaded = regexprep(strtrim(cellstr(fmri_dat.fullpath)), ',\d+$', '');
if numel(loaded) ~= height(trials) || ~all(strcmp(loaded, trials.conpath))
    error('prep_3f: image order in the object differs from the trial table.');
end

fmri_dat.metadata_table = trials;


%% OUTCOME: Y FIELD, TRIALS WITHOUT AN OUTCOME
% -------------------------------------------------------------------------

fmri_dat.Y = trials.(behav_outcome_dat_st);
fmri_dat.Y_descrip = behav_outcome_dat_st;

no_y = isnan(fmri_dat.Y);
if any(no_y)
    fprintf('%d trial(s) without %s removed (%s)\n', sum(no_y), behav_outcome_dat_st, strjoin(cellstr(unique(trials.subject(no_y)))', ' '));
    fmri_dat = get_wh_image(fmri_dat, find(~no_y));
end


%% VARIANCE INFLATION: REPORT, PLOT, EXCLUDE
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('VARIANCE INFLATION FACTORS');
fprintf('\n\n');

mt = fmri_dat.metadata_table;
bad = mt.vifvalue >= vif_threshold_dat_st;
fprintf('vif: median %.2f, max %.2f; %d of %d trials (%.2f%%) at or above %g are excluded\n', ...
    median(mt.vifvalue), max(mt.vifvalue), sum(bad), numel(bad), 100*mean(bad), vif_threshold_dat_st);

[g, gs] = findgroups(mt.subject);
nbad = splitapply(@sum, bad, g);
if any(nbad)
    fprintf('Subjects with excluded trials:\n');
    for i = find(nbad)'
        fprintf('  %s: %d of %d trials\n', char(gs(i)), nbad(i), sum(g == i));
    end
end

% Plots on a log axis (v4.1): one extreme vif (eBPT: 70572) put every other
% trial on a linear axis's zero line, so the plots read as "all vifs are 0".
% Kept trials are grey, excluded ones red; the threshold is the red line.
vv = mt.vifvalue;
vv_plot = max(vv, 1);                               % vif >= 1 by definition; guards log(0)
fprintf('\nHighest vifs:\n');
[~, ord] = sort(vv, 'descend');
for i = ord(1:min(10, numel(ord)))'
    fprintf('  %-12s %-10s trial %2d: %10.2f%s\n', char(mt.subject(i)), char(mt.condition(i)), mt.trial(i), vv(i), ...
        ternary_vif(bad(i), '  (excluded)', ''));
end

figure;
semilogy(find(~bad), vv_plot(~bad), '.', 'Color', [.5 .5 .5]); hold on
semilogy(find(bad), vv_plot(bad), '.', 'Color', [.85 .1 .1], 'MarkerSize', 12);
yline(vif_threshold_dat_st, 'r');
box off; xlabel('trial (all subjects)'); ylabel('variance inflation factor (log scale)');
title(sprintf('vifs over all trials; %d of %d at or above %g (red) are excluded', sum(bad), numel(bad), vif_threshold_dat_st));
plugin_set_figure_size;
drawnow, snapnow;

figure;
boxplot(vv_plot, mt.condition); hold on
set(gca, 'YScale', 'log'); ylim([1, 1.5 * max(vv_plot)]);   % explicit limits: boxplot's own are linear
yline(vif_threshold_dat_st, 'r');
box off; ylabel('variance inflation factor (log scale)'); title('vifs per condition, before exclusion');
plugin_set_figure_size;
drawnow, snapnow;

if any(bad)
    fmri_dat = get_wh_image(fmri_dat, find(~bad));
end
trial_report = groupsummary(fmri_dat.metadata_table, {'subject','condition'});

% Counts AFTER the vif exclusion (v4.1): the table printed when the trials
% were matched is from before it.
fprintf('\nAfter vif exclusion: trials per subject and condition median %g (range %g-%g)\n', ...
    median(trial_report.GroupCount), min(trial_report.GroupCount), max(trial_report.GroupCount));
if ismember('group', fmri_dat.metadata_table.Properties.VariableNames)
    disp(groupsummary(fmri_dat.metadata_table, {'condition','group'}, {'mean','std'}, behav_outcome_dat_st));
else
    disp(groupsummary(fmri_dat.metadata_table, 'condition', {'mean','std'}, behav_outcome_dat_st));
end

fprintf('\nFinal object: %d trials, %d subjects, %d voxels\n', size(fmri_dat.dat, 2), numel(unique(fmri_dat.metadata_table.subject)), size(fmri_dat.dat, 1));


%% SAVE FMRI_DATA_ST OBJECT
% -------------------------------------------------------------------------

if ~isempty(cons2exclude_dat_st)
    savefilename = fullfile(resultsdir, ['single_trial_fmri_data_st_object_', behav_outcome_dat_st, '_exclude_cond_', char([cons2exclude_dat_st{:}]), '_', results_suffix, '.mat']);
else
    savefilename = fullfile(resultsdir, ['single_trial_fmri_data_st_object_', behav_outcome_dat_st, '_', results_suffix, '.mat']);
end

save(savefilename, 'fmri_dat', 'trial_report', 'cons2exclude_dat_st', 'behav_outcome_dat_st', 'subj_identifier_dat_st', 'cond_identifier_dat_st', ...
    'group_identifier_dat_st', 'ratings_source_dat_st', 'events_filepattern_dat_st', 'events_rating_row_dat_st', 'baseline_conds_dat_st', ...
    'vif_threshold_dat_st', 'onset_tolerance_dat_st', '-v7.3');
writetable(removevars(fmri_dat.metadata_table, 'conpath'), strrep(savefilename, '.mat', '_metadata.tsv'), 'FileType', 'text', 'Delimiter', '\t');
fprintf('\nSaved %s\n', savefilename);


%% LOCAL FUNCTIONS
% -------------------------------------------------------------------------

function rr = local_rating_row(T, r, rule, condcol)
% row of events table T that carries the outcome of the trial on row r
if strcmp(rule, 'same')
    rr = r;
else
    after = find((1:height(T))' > r & ~cellfun(@isempty, regexp(T.(condcol), rule, 'once')), 1);
    rr = after;
end
end

function s = ternary_vif(c, a, b)
% a if c, else b
if c, s = a; else, s = b; end
end
