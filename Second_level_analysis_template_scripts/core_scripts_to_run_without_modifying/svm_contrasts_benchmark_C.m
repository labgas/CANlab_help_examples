function [T, P, S] = svm_contrasts_benchmark_C(DAT, DATA_OBJ, outdir, varargin)
% svm_contrasts_benchmark_C  Fixed C = 1 vs nested-tuned C for the within-subject
% linear SVM, across mask sizes.
%
% The benchmark behind prep_3c's tune_C_svm option. Whole-brain masks give
% p >> n and separable images (any C above a small threshold gives the same
% classifier); small ROIs give p < n, where C can matter. All engines get the
% SAME subject-grouped outer folds (stratified on DAT.BETWEENPERSON.group when
% it exists).
%
% :Usage:
% ::
%     [T, P, S] = svm_contrasts_benchmark_C(DAT, DATA_OBJ, outdir);
%     [T, P, S] = svm_contrasts_benchmark_C(DAT, DATA_OBJ, outdir, 'contrasts', 4:6, ...
%                     'seeds', 1:3, 'roi_centers', [40 -15 15; -40 -15 15], ...
%                     'roi_sizes', [100 500 2000], 'nworkers', 16);
%
% :Inputs:
%   **DAT, DATA_OBJ:** as saved by prep_2/prep_3.
%   **outdir:**        folder for the .mat and .csv outputs.
%
% :Optional Inputs:
%   **'contrasts':**   default all with both a positive and a negative weight.
%   **'seeds':**       fold seeds, default 1:3.
%   **'mask':**        whole-brain mask file or object, default the CANlab2023
%                      GM mask, brought into data space as prep_3c does.
%   **'roi_centers':** k x 3 mm coordinates; each ROI mask is the N mask voxels
%                      nearest to any of them. Default bilateral dorsal
%                      posterior insula / S2, [+-40 -15 15].
%   **'roi_sizes':**   N values, default [100 500 2000].
%   **'nworkers':**    parallel workers, 0 = serial; default 16.
%   **'nfolds', 'ninner':** default 5 and 4.
%
% :Outputs:
%   **T:** one row per contrast x mask x prep (raw, zscoreimages within the
%          mask) x seed x engine: forced choice, d_within, balanced accuracy,
%          chosen C (in units of c0 = 1/median ||x||^2), seconds.
%   **P:** C path: outer-CV forced choice at every grid C (descriptive, not nested).
%   **S:** separability at C = 1 on all images: training accuracy, % margin violators.
%   All three are written to outdir as svm_contrasts_benchmark_C*.csv.
%
% ENGINES
%   fixed_linear_svm  @predictive_model 'linear_svm' (fitclinear, C = 1)
%   fixed_svm_C1      @predictive_model 'svm' (fitcsvm linear), C = 1
%   nested_path       fitclinear Lambda path; C chosen by inner grouped CV on
%                     the training subjects (criterion d_within), as
%                     svm_contrasts_predictive_model with 'tune' true
%   centroid          class-mean difference (C -> 0)
%
% RESULTS, proj_eBPT_Yoni model_1 (n = 195, contrasts 4-6, 2026-12-18; see
% svm_contrasts_benchmark_C_results.csv): whole-brain (62,664 voxels) no
% difference between fixed and nested C; ROIs of 500-2000 voxels (not
% separable) nested +2 points on average (up to +6), at ~11x the cost
% (100 s vs 9 s per run); 100 voxels too few for either. The pre-v9.0 eroded
% GM mask (38,271 voxels) cost 0-3 points.
%
% See also: svm_contrasts_benchmark, svm_contrasts_predictive_model

p = inputParser;
addParameter(p, 'contrasts', []);
addParameter(p, 'seeds', 1:3);
addParameter(p, 'mask', which('gm_mask_canlab2023_coarse_fmriprep20_0_20.nii'));
addParameter(p, 'roi_centers', [40 -15 15; -40 -15 15]);
addParameter(p, 'roi_sizes', [100 500 2000]);
addParameter(p, 'nworkers', 16);
addParameter(p, 'nfolds', 5);
addParameter(p, 'ninner', 4);
parse(p, varargin{:});
o = p.Results;
if isempty(o.contrasts)
    o.contrasts = find(any(DAT.contrasts > 0, 2) & any(DAT.contrasts < 0, 2))';
end
if ischar(o.mask) && ~isempty(o.mask), o.mask = fmri_mask_image(o.mask, 'noverbose'); end

if ~exist(outdir, 'dir'), mkdir(outdir); end
Cmult = 10.^(-3:0.5:5);   % grid in units of c0 = 1/median(||x||^2); C = 1 is added per fit
prepnames = {'raw', 'zscoreimages'};
masknames = [{'gm'}, arrayfun(@(N) sprintf('roi%d', N), o.roi_sizes, 'UniformOutput', false)];
t_all = tic;

D = struct();
for ci = 1:numel(o.contrasts)
    c = o.contrasts(ci);
    [obj, info] = svm_contrasts_get_data(DAT, DATA_OBJ, c, 'mask', o.mask, ...
        'maskname', 'benchmark mask', 'scaling', 'raw', 'verbose', ci == 1);
    if ~info.ok, error('svm_contrasts_benchmark_C: %s', info.why); end
    xyz = obj_xyz_mm(obj);
    idx = struct('gm', (1:size(xyz, 1))');
    dctr = inf(size(xyz, 1), 1);
    for r = 1:size(o.roi_centers, 1)
        dctr = min(dctr, sqrt(sum((xyz - o.roi_centers(r, :)).^2, 2)));
    end
    [~, ord] = sort(dctr);
    for N = o.roi_sizes, idx.(sprintf('roi%d', N)) = sort(ord(1:min(N, numel(ord)))); end

    D(ci).c = c; D(ci).name = DAT.contrastnames{c}; D(ci).X = double(obj.dat'); D(ci).idx = idx;
    D(ci).Y = info.Y; D(ci).subj = info.subj; D(ci).grp_subj = local_subject_strata(info);
    fprintf('contrast %d (%s): %d images, %d voxels\n', c, D(ci).name, size(D(ci).X, 1), size(D(ci).X, 2));
end
clear DATA_OBJ obj

jobs = struct('ci', {}, 'seed', {}, 'prep', {}, 'mask', {});
for ci = 1:numel(D), for mk = 1:numel(masknames), for pr = 1:2, for s = o.seeds
    jobs(end+1) = struct('ci', ci, 'seed', s, 'prep', pr, 'mask', masknames{mk}); %#ok<AGROW>
end, end, end, end
big = strcmp({jobs.mask}, 'gm'); jobs = [jobs(big) jobs(~big)];   % longest jobs first

if o.nworkers > 0 && isempty(gcp('nocreate'))
    cl = parcluster('local'); cl.NumWorkers = max(cl.NumWorkers, o.nworkers);
    parpool(cl, o.nworkers);
end
if o.nworkers > 0, Dc = parallel.pool.Constant(D); else, Dc = struct('Value', D); end
res = cell(numel(jobs), 1); pres = res; sres = res;
parfor (j = 1:numel(jobs), o.nworkers)
    [res{j}, pres{j}, sres{j}] = run_job(Dc.Value, jobs(j), o, Cmult, prepnames);
end
T = struct2table(cat(1, res{:}));
P = struct2table(cat(1, pres{:}));
S = struct2table(cat(1, sres{~cellfun(@isempty, sres)}));

save(fullfile(outdir, 'svm_contrasts_benchmark_C.mat'), 'T', 'P', 'S', 'o', 'Cmult');
writetable(removevars(T, 'chosenC'), fullfile(outdir, 'svm_contrasts_benchmark_C.csv'));
writetable(P, fullfile(outdir, 'svm_contrasts_benchmark_C_path.csv'));
writetable(S, fullfile(outdir, 'svm_contrasts_benchmark_C_separability.csv'));
G = groupsummary(T, {'mask', 'prep', 'contrast', 'engine'}, {'mean', 'min', 'max'}, {'fc', 'dwithin', 'sec'});
writetable(G, fullfile(outdir, 'svm_contrasts_benchmark_C_summary.csv'));
disp(G(:, {'mask','prep','contrast','engine','mean_fc','min_fc','max_fc','mean_sec'}));
disp(S);
fprintf('Total time %.1f min\n', toc(t_all)/60);
end

% =========================================================================
function [out, pout, sout] = run_job(D, job, o, Cmult, prepnames)
d = D(job.ci);
X = d.X(:, d.idx.(job.mask));
if job.prep == 2, X = (X - mean(X, 2)) ./ std(X, 0, 2); end   % zscoreimages within mask
Y = d.Y; subj = d.subj; nv = size(X, 2);
fold = grouped_folds(subj, d.grp_subj, o.nfolds, 1000 + job.seed);
c0 = 1 / median(sum(X.^2, 2));
base = struct('contrast', d.c, 'mask', {job.mask}, 'nvox', nv, 'prep', {prepnames{job.prep}}, 'seed', job.seed);

% separability at C = 1 on all data (seed-independent: once per mask/prep/contrast)
sout = [];
if job.seed == min(o.seeds)
    M1 = fitclinear(X, Y, 'Learner', 'svm', 'ClassNames', [-1 1]);
    [~, sc] = predict(M1, X); f = sc(:, 2);
    sout = struct('contrast', d.c, 'mask', {job.mask}, 'nvox', nv, 'prep', {prepnames{job.prep}}, ...
        'train_acc', 100*mean(sign(f) == Y), 'pct_margin_viol', 100*mean(Y.*f < 1), ...
        'C1_over_c0', 1/c0);
end

engines = {'fixed_linear_svm', 'fixed_svm_C1', 'nested_path', 'centroid'};
out = []; pout = []; spath = []; Cgs = [];
for e = 1:numel(engines)
    t0 = tic; s = nan(size(Y)); chosen = nan(1, o.nfolds);
    for f = 1:o.nfolds
        tr = fold ~= f; te = fold == f; Xtr = X(tr,:); Ytr = Y(tr); ntr = nnz(tr);
        switch engines{e}
            case 'fixed_linear_svm'
                s(te) = pm_scores('linear_svm', {}, Xtr, Ytr, X(te,:));
            case 'fixed_svm_C1'
                s(te) = pm_scores('svm', {'BoxConstraint', 1}, Xtr, Ytr, X(te,:));
            case 'nested_path'
                Cg = unique([Cmult * c0, 1]);            % C values, includes C = 1
                lam = 1 ./ (Cg * ntr);                    % fitclinear: C = 1/(Lambda*n)
                trsubj = subj(tr); [~, ~, trs] = unique(trsubj);
                trgrp = d.grp_subj(unique(trsubj));
                ifold = grouped_folds(trs, trgrp, o.ninner, 2000 + 10*job.seed + f);
                si = nan(ntr, numel(Cg));
                for k = 1:o.ninner
                    itr = ifold ~= k; ite = ifold == k;
                    si(ite, :) = path_scores(Xtr(itr,:), Ytr(itr), Xtr(ite,:), 1 ./ (Cg * nnz(itr)));
                end
                crit = arrayfun(@(g) dwithin_only(si(:, g), Ytr, trs), 1:numel(Cg));
                [~, gb] = max(crit);
                chosen(f) = Cg(gb) / c0;
                sp = path_scores(Xtr, Ytr, X(te,:), lam);   % outer path: refit + diagnostic
                s(te) = sp(:, gb);
                if isempty(spath), spath = nan(numel(Y), numel(Cg)); Cgs = Cg; end
                spath(te, :) = sp;
            case 'centroid'
                w = mean(Xtr(Ytr > 0,:), 1) - mean(Xtr(Ytr < 0,:), 1);
                b = (mean(Xtr(Ytr > 0,:), 1) + mean(Xtr(Ytr < 0,:), 1)) * w' / 2;
                s(te) = X(te,:) * w' - b;
        end
    end
    M = fc_metrics(s, Y, subj);
    r = base; r.engine = engines{e}; r.fc = M.fc; r.dwithin = M.dwithin; r.bal = M.bal;
    r.chosenC = chosen; r.median_chosen_over_c0 = median(chosen); r.C1_over_c0 = 1/c0; r.sec = toc(t0);
    out = [out; r]; %#ok<AGROW>
    if strcmp(engines{e}, 'nested_path')
        for g = 1:numel(Cgs)
            Mg = fc_metrics(spath(:, g), Y, subj);
            q = base; q.C_over_c0 = Cgs(g) / c0; q.isC1 = Cgs(g) == 1; q.fc = Mg.fc; q.dwithin = Mg.dwithin;
            pout = [pout; q]; %#ok<AGROW>
        end
    end
end
end


function xyz = obj_xyz_mm(obj)
xyz = obj.volInfo.xyzlist;
if ~isempty(obj.removed_voxels) && numel(obj.removed_voxels) == size(xyz, 1) && any(obj.removed_voxels)
    xyz = xyz(~obj.removed_voxels, :);
end
assert(size(xyz, 1) == size(obj.dat, 1), 'xyz/dat size mismatch');
xyz = voxel2mm(double(xyz'), obj.volInfo.mat)';
end


function S = path_scores(Xtr, Ytr, Xte, lam)
% fitclinear SVM over a Lambda path (same solver as the @predictive_model default)
[lam_s, ord] = sort(lam);
Mdl = fitclinear(Xtr, Ytr, 'Learner', 'svm', 'Lambda', lam_s, 'ClassNames', [-1 1]);
sc = Xte * Mdl.Beta + Mdl.Bias;            % n_te x nLambda decision values (+1 class)
S = nan(size(sc)); S(:, ord) = sc;
end


function s = pm_scores(alg, opts, Xtr, Ytr, Xte)
pm = predictive_model('algorithm', alg, 'task', 'classification', 'modeloptions', opts);
pm = fit(pm, Xtr, Ytr);
[~, sc] = predict(pm, Xte);
s = sc(:, end);
end


function dw = dwithin_only(s, Y, subj)
pos = Y > 0;
sp = accumarray(subj(pos), s(pos), [], @mean);
sn = accumarray(subj(~pos), s(~pos), [], @mean);
dif = sp - sn; dw = mean(dif) / std(dif);
end


function M = fc_metrics(s, Y, subj)
pos = Y > 0;
[~, ~, ui] = unique(subj);
sp = accumarray(ui(pos), s(pos), [], @mean);
sn = accumarray(ui(~pos), s(~pos), [], @mean);
dif = sp - sn;
M.fc = 100 * mean(dif > 0);
M.dwithin = mean(dif) / std(dif);
M.bal = 100 * mean([mean(s(pos) > 0), mean(s(~pos) < 0)]);
end


function fold = grouped_folds(subj, grp_subj, k, seed)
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


function g = local_subject_strata(info)
nsubj = max(info.subj);
if isempty(info.strata)
    g = ones(nsubj, 1);
else
    g = accumarray(info.subj(:), info.strata(:), [nsubj 1], @(x) x(1));
end
end
