function T = svm_contrasts_benchmark(DAT, DATA_OBJ, outdir, varargin)
% svm_contrasts_benchmark  Compare within-subject SVM engines on identical grouped folds.
%
% The benchmark behind prep_3c v9.0's default engine. Every engine gets the
% SAME subject-grouped outer folds (stratified on DAT.BETWEENPERSON.group when
% it exists), so differences are the estimator, not the split.
%
% :Usage:
% ::
%     T = svm_contrasts_benchmark(DAT, DATA_OBJ, outdir);
%     T = svm_contrasts_benchmark(DAT, DATA_OBJ, outdir, 'contrasts', 4:6, ...
%             'seeds', 1:3, 'preps', 1:4, 'legacy', true, 'nworkers', 18);
%
% :Inputs:
%   **DAT, DATA_OBJ:** as saved by prep_2/prep_3 (image_names_and_setup.mat,
%                      data_objects.mat). Contrasts must pair one image per
%                      subject per condition (prep_3c's requirement).
%   **outdir:**        folder for the .mat and .csv outputs.
%
% :Optional Inputs:
%   **'contrasts':** indices into DAT.contrasts, default all with both a
%                    positive and a negative weight.
%   **'seeds':**     fold seeds, default 1:3.
%   **'preps':**     1 raw, 2 raw + subject centering, 3 zscoreimages,
%                    4 zscoreimages + subject centering; default 1:4.
%   **'legacy':**    also run fmri_data/predict cv_svm (Spider) at C = 1 and
%                    with 'EstimateParams', on prep 3; default true.
%   **'mask':**      mask file or object, default the CANlab2023 GM mask; brought into
%                    data space by plugin_resample_mask_to_data, as prep_3c.
%   **'nworkers':**  parallel workers, 0 = serial; default 18.
%   **'nfolds', 'ninner':** outer and inner fold counts, default 5 and 4.
%
% :Output:
%   **T:** table, one row per contrast x seed x prep x engine: forced choice
%          (fc, fc_p), balanced accuracy, AUC, d_within, chosen C, seconds.
%          Also written to outdir as svm_contrasts_benchmark.csv, with a
%          mean/min/max-over-seeds summary in svm_contrasts_benchmark_summary.csv.
%
% ENGINES
%   pm_linear_svm_default   @predictive_model 'linear_svm' (fitclinear, Lambda
%                           auto = C 1); what the 'pmobj' engine used
%   pm_svm_C1               @predictive_model 'svm' (fitcsvm linear), C = 1
%   pm_svm_nested           as above, C tuned on a scale-relative grid by inner
%                           grouped folds rebuilt from the TRAINING subjects,
%                           criterion d_within
%   centroid                class-mean difference (the C -> 0 limit)
%   legacy_C1, legacy_estimateparams   fmri_data/predict cv_svm
%
% RESULTS, proj_eBPT_Yoni model_1 (n = 195, contrasts 4-6, 2026-12-18; see
% svm_contrasts_benchmark_results.csv). Run with the pre-v9.0 mask handling,
% which eroded the GM mask to 38,271 voxels; the current mask (62,664) adds
% 0-3 points (svm_contrasts_benchmark_C):
%   - every non-degenerate SVM agrees within seed noise (forced choice about
%     91.5 / 72 / 81.5%); fitclinear 'linear_svm' ~ fitcsvm C = 1, 7x faster
%   - nested C tuning: no gain on whole-brain masks, ~200x the cost here
%   - centroid and legacy 'EstimateParams' (which picks C = eps) 9-10 points worse
%   - raw vs zscoreimages: no consistent difference
%   - subject centering leaves forced choice unchanged but makes single-
%     interval accuracy/AUC equal forced choice (transductive): not comparable,
%     and dropped from prep_3c
%
% See also: svm_contrasts_benchmark_C, svm_contrasts_predictive_model,
% prep_3c_run_SVMs_on_contrasts_masked

p = inputParser;
addParameter(p, 'contrasts', []);
addParameter(p, 'seeds', 1:3);
addParameter(p, 'preps', 1:4);
addParameter(p, 'legacy', true);
addParameter(p, 'mask', which('gm_mask_canlab2023_coarse_fmriprep20_0_20.nii'));
addParameter(p, 'nworkers', 18);
addParameter(p, 'nfolds', 5);
addParameter(p, 'ninner', 4);
parse(p, varargin{:});
o = p.Results;
if isempty(o.contrasts)
    o.contrasts = find(any(DAT.contrasts > 0, 2) & any(DAT.contrasts < 0, 2))';
end
if ischar(o.mask) && ~isempty(o.mask), o.mask = fmri_mask_image(o.mask, 'noverbose'); end

if ~exist(outdir, 'dir'), mkdir(outdir); end
prepnames = {'raw', 'raw_subjcenter', 'zscoreimages', 'zscoreimages_subjcenter'};
Cmult = 10.^(-2:0.5:3);   % grid, in units of c0 = 1/median(||x||^2)
t_all = tic;

% ---- build features per contrast, as prep_3c does -----------------------
D = struct();
for ci = 1:numel(o.contrasts)
    c = o.contrasts(ci);
    [cat_obj, info] = svm_contrasts_get_data(DAT, DATA_OBJ, c, 'mask', o.mask, ...
        'maskname', 'benchmark mask', 'scaling', 'raw', 'verbose', ci == 1);
    if ~info.ok, error('svm_contrasts_benchmark: %s', info.why); end
    zobj = rescale(cat_obj, 'zscoreimages');
    D(ci).c = c; D(ci).name = DAT.contrastnames{c};
    D(ci).X = {double(cat_obj.dat'), double(zobj.dat')};
    D(ci).Y = info.Y; D(ci).subj = info.subj; D(ci).grp_subj = local_subject_strata(info);
    D(ci).obj = zobj;   % for legacy predict
    fprintf('contrast %d (%s): %d images x %d voxels\n', c, D(ci).name, size(D(ci).X{1}, 1), size(D(ci).X{1}, 2));
end
clear DATA_OBJ cat_obj zobj

% ---- job list -----------------------------------------------------------
jobs = struct('ci', {}, 'seed', {}, 'prep', {});
for ci = 1:numel(D), for s = o.seeds, for pr = o.preps
    jobs(end+1) = struct('ci', ci, 'seed', s, 'prep', pr); %#ok<AGROW>
end, end, end

local_pool(o.nworkers);
if o.nworkers > 0, Dc = parallel.pool.Constant(rmfield(D, 'obj')); else, Dc = struct('Value', rmfield(D, 'obj')); end
res = cell(numel(jobs), 1);
parfor (j = 1:numel(jobs), o.nworkers)
    res{j} = run_job(Dc.Value, jobs(j), o, Cmult, prepnames);
end
R = cat(1, res{:});

% ---- legacy engines (Spider) ------------------------------------------------
if o.legacy
    ljobs = struct('ci', {}, 'seed', {});
    for ci = 1:numel(D), for s = o.seeds, ljobs(end+1) = struct('ci', ci, 'seed', s); end, end %#ok<AGROW>
    lres = cell(numel(ljobs), 1);
    if o.nworkers > 0, Dl = parallel.pool.Constant(D); else, Dl = struct('Value', D); end
    parfor (j = 1:numel(ljobs), o.nworkers)
        lres{j} = run_legacy(Dl.Value, ljobs(j), o);
    end
    R = [R; cat(1, lres{:})];
end

T = struct2table(R);
save(fullfile(outdir, 'svm_contrasts_benchmark.mat'), 'T', 'o', 'Cmult');
writetable(removevars(T, 'chosenC'), fullfile(outdir, 'svm_contrasts_benchmark.csv'));
G = groupsummary(T, {'contrast', 'engine', 'prep'}, {'mean', 'min', 'max'}, {'fc', 'bal', 'auc', 'dwithin'});
writetable(G, fullfile(outdir, 'svm_contrasts_benchmark_summary.csv'));
disp(G(:, {'contrast','engine','prep','GroupCount','mean_fc','min_fc','max_fc','mean_bal','mean_auc','mean_dwithin'}));
fprintf('Total time %.1f min\n', toc(t_all)/60);
end


% =========================================================================
function out = run_job(D, job, o, Cmult, prepnames)
d = D(job.ci);
X = d.X{1 + (job.prep >= 3)};
if any(job.prep == [2 4]), X = subject_center(X, d.subj); end
Y = d.Y; subj = d.subj;
fold = grouped_folds(subj, d.grp_subj, o.nfolds, 1000 + job.seed);
c0 = 1 / median(sum(X.^2, 2));

engines = {'pm_linear_svm_default', 'pm_svm_C1', 'pm_svm_nested', 'centroid'};
out = [];
for e = 1:numel(engines)
    t0 = tic; s = nan(size(Y)); chosen = nan(1, o.nfolds);
    for f = 1:o.nfolds
        tr = fold ~= f; te = fold == f;
        switch engines{e}
            case 'pm_linear_svm_default'
                s(te) = pm_scores('linear_svm', {}, X(tr,:), Y(tr), X(te,:));
            case 'pm_svm_C1'
                s(te) = pm_scores('svm', {'BoxConstraint', 1}, X(tr,:), Y(tr), X(te,:));
            case 'pm_svm_nested'
                % inner folds rebuilt from the TRAINING subjects only
                trsubj = subj(tr); trgrp = d.grp_subj(unique(trsubj));
                [~, ~, trsubj_re] = unique(trsubj);
                ifold = grouped_folds(trsubj_re, trgrp, o.ninner, 2000 + 10*job.seed + f);
                Xtr = X(tr,:); Ytr = Y(tr);
                crit = nan(1, numel(Cmult));
                for g = 1:numel(Cmult)
                    si = nan(size(Ytr));
                    for k = 1:o.ninner
                        itr = ifold ~= k; ite = ifold == k;
                        si(ite) = pm_scores('svm', {'BoxConstraint', Cmult(g)*c0}, Xtr(itr,:), Ytr(itr), Xtr(ite,:));
                    end
                    mi = fc_metrics(si, Ytr, trsubj_re);
                    crit(g) = mi.dwithin;
                end
                [~, gbest] = max(crit);
                chosen(f) = Cmult(gbest);
                s(te) = pm_scores('svm', {'BoxConstraint', Cmult(gbest)*c0}, Xtr, Ytr, X(te,:));
            case 'centroid'
                Xtr = X(tr,:); Ytr = Y(tr);
                w = mean(Xtr(Ytr > 0,:), 1) - mean(Xtr(Ytr < 0,:), 1);
                b = (mean(Xtr(Ytr > 0,:), 1) + mean(Xtr(Ytr < 0,:), 1)) * w' / 2;
                s(te) = X(te,:) * w' - b;
        end
    end
    M = fc_metrics(s, Y, subj);
    r = struct('contrast', d.c, 'cname', {d.name}, 'seed', job.seed, 'prep', {prepnames{job.prep}}, ...
        'engine', {engines{e}}, 'fc', M.fc, 'fc_p', M.fc_p, 'bal', M.bal, 'auc', M.auc, ...
        'dwithin', M.dwithin, 'chosenC', {chosen}, 'modalC', mode(chosen), 'c0', c0, 'sec', toc(t0));
    out = [out; r]; %#ok<AGROW>
end
end


function out = run_legacy(D, job, o)
d = D(job.ci);
obj = d.obj; obj.Y = d.Y;
fold = grouped_folds(d.subj, d.grp_subj, o.nfolds, 1000 + job.seed);
names = {'legacy_C1', 'legacy_estimateparams'};
out = [];
for e = 1:2
    t0 = tic;
    if e == 1
        [~, st] = predict(obj, 'algorithm_name', 'cv_svm', 'nfolds', fold, 'error_type', 'mcr', ...
            'C', 1, 'noparallel', 'verbose', 0);
    else
        [~, st] = predict(obj, 'algorithm_name', 'cv_svm', 'nfolds', fold, 'error_type', 'mcr', ...
            'noparallel', 'verbose', 0, 'EstimateParams');
    end
    s = st.dist_from_hyperplane_xval;
    M = fc_metrics(s, d.Y, d.subj);
    Cstr = '';
    try, Cstr = st.other_output{1,4}.C; catch, end
    r = struct('contrast', d.c, 'cname', {d.name}, 'seed', job.seed, 'prep', {'zscoreimages'}, ...
        'engine', {names{e}}, 'fc', M.fc, 'fc_p', M.fc_p, 'bal', M.bal, 'auc', M.auc, ...
        'dwithin', M.dwithin, 'chosenC', {Cstr}, 'modalC', NaN, 'c0', NaN, 'sec', toc(t0));
    out = [out; r]; %#ok<AGROW>
end
end


function s = pm_scores(alg, opts, Xtr, Ytr, Xte)
pm = predictive_model('algorithm', alg, 'task', 'classification', 'modeloptions', opts);
pm = fit(pm, Xtr, Ytr);
[~, sc] = predict(pm, Xte);
s = sc(:, end);   % ClassNames [-1 1]: last column = +1 class
end


function M = fc_metrics(s, Y, subj)
pos = Y > 0;
[~, ~, ui] = unique(subj);
sp = accumarray(ui(pos), s(pos), [], @mean);
sn = accumarray(ui(~pos), s(~pos), [], @mean);
dif = sp - sn;
M.fc = 100 * mean(dif > 0);
M.fc_p = binocdf(sum(dif > 0) - 1, numel(dif), 0.5, 'upper');
M.dwithin = mean(dif) / std(dif);
M.bal = 100 * mean([mean(s(pos) > 0), mean(s(~pos) < 0)]);
[~, ~, ~, M.auc] = perfcurve(Y, s, 1);
end


function fold = grouped_folds(subj, grp_subj, k, seed)
% subject-grouped k folds, stratified on the between-person group, seeded
rs = RandStream('mt19937ar', 'Seed', seed);
us = unique(subj);
fs = zeros(numel(us), 1);
counter = 0;
for g = unique(grp_subj(:))'
    idx = find(grp_subj(:) == g);
    idx = idx(randperm(rs, numel(idx)));
    fs(idx) = mod(counter + (0:numel(idx)-1), k) + 1;
    counter = counter + numel(idx);
end
fold = fs(subj);
assert(all(accumarray(subj, fold, [], @(x) numel(unique(x))) == 1));
end


function Xc = subject_center(X, subj)
[~, ~, ui] = unique(subj);
mu = zeros(max(ui), size(X, 2));
for i = 1:max(ui), mu(i,:) = mean(X(ui == i, :), 1); end
Xc = X - mu(ui, :);
end


function g = local_subject_strata(info)
% one stratum value per subject: the group svm_contrasts_get_data found, else one stratum
nsubj = max(info.subj);
if isempty(info.strata)
    g = ones(nsubj, 1);
else
    g = accumarray(info.subj(:), info.strata(:), [nsubj 1], @(x) x(1));
end
end


function local_pool(nworkers)
if nworkers > 0 && isempty(gcp('nocreate'))
    cl = parcluster('local'); cl.NumWorkers = max(cl.NumWorkers, nworkers);
    parpool(cl, nworkers);
end
end
