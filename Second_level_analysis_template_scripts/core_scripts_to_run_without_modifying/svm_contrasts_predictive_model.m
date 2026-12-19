function out = svm_contrasts_predictive_model(cat_obj, varargin)
% svm_contrasts_predictive_model  Within-subject linear SVM: grouped nested CV, forced choice, permutation.
%
% :Usage:
% ::
%
%     out = svm_contrasts_predictive_model(cat_obj, 'strata', info.strata, ...
%               'tune', true, 'outer_k', 5, 'inner_k', 4, 'repeats', 1, ...
%               'nperm', 1000, 'seed', 20261218);
%
% The default engine of prep_3c since v9.0 (ml_method_svm = 'predictive_model').
%
% :Inputs:
%
%   **cat_obj:** fmri_data from svm_contrasts_get_data: n subjects x m
%        conditions, .Y = +1/-1, metadata_table.subject_id. Every subject needs
%        at least one image of each class; forced choice compares the mean
%        decision value of a subject's +1 images with that of its -1 images.
%
% :Optional Inputs:
%
%   **'strata':** per-image between-person group (e.g. patient/control), or [].
%        Outer and inner folds are stratified on it.
%   **'tune':** true (default): C chosen per outer fold by an inner CV rebuilt
%        from that fold's TRAINING subjects. false: C = 1.
%   **'Cmult':** grid, in units of c0 = 1/median(||x||^2) (scale-free), default
%        10.^(-3:0.5:5). C = 1 is always added.
%   **'outer_k', 'inner_k':** default 5, 4.
%   **'repeats':** outer CV repeats with different fold seeds, default 1. The
%        decision values are averaged over repeats; the permutation test uses
%        repeat 1 only, against repeat 1's observed statistic.
%   **'nperm':** within-subject label-swap permutations of the WHOLE procedure
%        (tuning included); 0 = skip. Default 0.
%   **'seed':** integer, default 20261218. Folds of repeat r use seed + r, the
%        permutation draws seed + 1e6.
%   **'parallel':** parfor over permutations, default true.
%   **'verbose':** default true.
%
% :Outputs:
%
%   **out:** struct with
%        .metrics        forced choice (primary) and single-interval metrics,
%                        from the repeat-averaged decision values
%        .metrics_rep    the same per repeat
%        .scores         2n x 1 repeat-averaged decision values (+ = class +1)
%        .scores_rep, .folds  2n x repeats
%        .C_chosen       outer_k x repeats, absolute C; .C_best (mode)
%        .cpath          descriptive outer-CV forced choice per grid C (repeat 1)
%        .separability   training accuracy and margin at C = 1 on all data
%        .fold_w, .fold_b  repeat-1 fold models (voxels x outer_k), for c2's
%                        cross-classification
%        .perm           .p, .null, .n, .stat ('forced choice, repeat 1')
%        .pm_full        @predictive_model 'linear_svm' fitted on ALL images at
%                        C_best, with weight map; c2 bootstraps this object
%        .options, .Y, .subj, .strata, .time_s
%
% WHY THIS EXISTS (benchmarked 2026-12-18 on proj_eBPT_Yoni model_1, n = 195,
% three within-subject contrasts, 3 fold seeds; see svm_contrasts_benchmark.m):
%
%   1. FOLDS MUST BE GROUPED BY SUBJECT. With a subject's two images split
%      across training and test, the training partner carries the opposite
%      label and pushes the test image to the wrong side: below-chance accuracy
%      on contrasts that classify at 70-80% with grouped folds.
%      cv_splitter.repeated_kfold ignores 'groups' (it calls do_kfold on the
%      row count), which is what the 'pmobj' WIP engine used.
%   2. FORCED CHOICE IS THE PRIMARY METRIC. For a within-subject contrast the
%      question is whether the model ranks a subject's two images correctly
%      (CANlab's two-choice accuracy). Single-interval accuracy also tests a
%      shared threshold across subjects with different baselines.
%   3. C. With whole-brain features (p >> n) the training images are
%      separable and every C above a small threshold gives the same classifier:
%      fixed C = 1 and nested tuning agree within seed noise. With fewer
%      features than images (ROI masks of 500-2000 voxels) they are not, and
%      nested tuning gained ~2 points on average, up to 6. Tuning is the
%      default because it never lost meaningfully and the fitclinear Lambda
%      path makes it ~11x, not ~200x, the cost of one fit. Legacy predict's
%      'EstimateParams' instead chose C = eps (Spider gridsel, ungrouped
%      folds), i.e. the class-mean-difference classifier, 9-10 points worse.
%   4. PERMUTATION. A within-subject swap flips all labels of a subject,
%      preserving the pairing; the folds stay fixed, the tuning is redone.
%
% ..
%     Copyright (C) 2026 Lukas Van Oudenhove. GPLv3.
% ..

p = inputParser;
p.addParameter('strata', []);
p.addParameter('tune', true, @islogical);
p.addParameter('Cmult', 10.^(-3:0.5:5), @isnumeric);
p.addParameter('outer_k', 5, @isscalar);
p.addParameter('inner_k', 4, @isscalar);
p.addParameter('repeats', 1, @isscalar);
p.addParameter('nperm', 0, @isscalar);
p.addParameter('seed', 20261218, @isscalar);
p.addParameter('parallel', true, @islogical);
p.addParameter('verbose', true, @islogical);
p.parse(varargin{:});
o = p.Results;

t0 = tic;
X = double(cat_obj.dat');
Y = double(cat_obj.Y(:));
subj = double(cat_obj.metadata_table.subject_id(:));
[~, ~, subj] = unique(subj);
nsubj = max(subj);
if ~all(accumarray(subj, Y > 0) > 0) || ~all(accumarray(subj, Y < 0) > 0)
    error('svm_contrasts_predictive_model: every subject needs at least one +1 and one -1 image.');
end
strata = o.strata(:);
if isempty(strata), strata_s = ones(nsubj, 1);
else, strata_s = accumarray(subj, double(strata), [], @(v) v(1));
end
c0 = 1 / median(sum(X.^2, 2));
Cgrid = unique([o.Cmult * c0, 1]);
o.c0 = c0; o.Cgrid = Cgrid;

% ---- observed: outer CV, possibly repeated --------------------------------
S = nan(numel(Y), o.repeats); F = S; Cch = nan(o.outer_k, o.repeats);
for r = 1:o.repeats
    fold_s = local_grouped_folds(strata_s, o.outer_k, o.seed + r);
    F(:, r) = fold_s(subj);
    [S(:, r), Cch(:, r), sp, fw, fb] = local_outer_cv(X, Y, subj, strata_s, F(:, r), o, true);
    if r == 1, spath = sp; fold_w = fw; fold_b = fb; end
end
scores = mean(S, 2);

out = struct();
out.metrics = local_metrics(scores, Y, subj);
for r = 1:o.repeats, out.metrics_rep(r) = local_metrics(S(:, r), Y, subj); end %#ok<AGROW>
out.scores = scores; out.scores_rep = S; out.folds = F;
out.C_chosen = Cch;
out.C_best = mode(Cch(:));
out.cpath = struct('C', Cgrid, 'C_over_c0', Cgrid / c0, ...
    'fc', arrayfun(@(g) local_metrics(spath(:, g), Y, subj).fc, 1:numel(Cgrid)), ...
    'note', 'outer-CV forced choice of repeat 1 at each C; DESCRIPTIVE, choosing C from it would be double dipping');
out.fold_w = fold_w; out.fold_b = fold_b;

% ---- separability at C = 1 on all data --------------------------------------
M1 = fitclinear(X, Y, 'Learner', 'svm', 'Lambda', 1/numel(Y), 'ClassNames', [-1 1]);
f1 = X * M1.Beta + M1.Bias;
out.separability = struct('train_acc', 100 * mean(sign(f1) == Y), ...
    'pct_margin_violations', 100 * mean(Y .* f1 < 1), 'nvox', size(X, 2), 'nimages', numel(Y));

if o.verbose
    m = out.metrics;
    fprintf('\nForced choice: %.1f%% (%d/%d subjects, 95%% CI %.1f-%.1f, binomial p = %.2g)\n', ...
        m.fc, round(m.fc/100*m.n), m.n, m.fc_ci(1), m.fc_ci(2), m.fc_p);
    fprintf('Single interval: balanced accuracy %.1f%%, AUC %.3f; d_within %.2f\n', m.bal_acc, m.auc, m.d_within);
    if o.repeats > 1
        fprintf('Forced choice per repeat: %s\n', mat2str(round([out.metrics_rep.fc], 1)));
    end
    if o.tune
        fprintf('C chosen per outer fold (x c0 = %.3g): %s; C_best = %.3g\n', c0, ...
            mat2str(round(log10(Cch(:)' / c0), 1)), out.C_best);
    else
        fprintf('C fixed at 1\n');
    end
    fprintf('Training accuracy at C = 1 on all images: %.1f%% (%s)\n', out.separability.train_acc, ...
        local_ifelse(out.separability.train_acc >= 99, 'separable: C barely matters', ...
        'NOT separable: C matters, keep tune_C_svm = true'));
end

% ---- permutation: within-subject swaps, whole procedure, repeat-1 folds -----
out.perm = struct('n', 0, 'p', NaN, 'null', [], 'stat', 'forced choice (%), repeat 1');
if o.nperm > 0
    rs = RandStream('mt19937ar', 'Seed', o.seed + 1e6);
    flips = rand(rs, nsubj, o.nperm) < 0.5;       % drawn up front: reproducible serial or parfor
    F1 = F(:, 1); obs = out.metrics_rep(1).fc;
    nullfc = nan(o.nperm, 1);
    op = o; op.verbose = false;
    if o.verbose, fprintf('\nPermuting the whole procedure %d times (within-subject swaps)\n', o.nperm); end
    tp = tic;
    if o.parallel
        Xc = parallel.pool.Constant(X);
        parfor pp = 1:o.nperm
            sg = 1 - 2 * flips(:, pp);
            Yp = Y .* sg(subj);
            sc = local_outer_cv(Xc.Value, Yp, subj, strata_s, F1, op, false);
            nullfc(pp) = local_fc(sc, Yp, subj);
        end
    else
        for pp = 1:o.nperm
            sg = 1 - 2 * flips(:, pp);
            Yp = Y .* sg(subj);
            sc = local_outer_cv(X, Yp, subj, strata_s, F1, op, false);
            nullfc(pp) = local_fc(sc, Yp, subj);
        end
    end
    out.perm = struct('n', o.nperm, 'p', (sum(nullfc >= obs) + 1) / (o.nperm + 1), 'null', nullfc, ...
        'observed', obs, 'stat', 'forced choice (%), repeat 1', 'seed', o.seed + 1e6, 'time_s', toc(tp));
    if o.verbose
        fprintf('Null forced choice: mean %.1f%%, 95th pct %.1f%%; permutation p = %.4g (%.1f min)\n', ...
            mean(nullfc), prctile(nullfc, 95), out.perm.p, out.perm.time_s / 60);
        if abs(mean(nullfc) - 50) > 5
            fprintf('WARNING: null mean %.1f%% is far from 50%%: check the fold structure.\n', mean(nullfc));
        end
    end
end

% ---- full-data model at C_best, for the weight map and c2's bootstrap --------
% @predictive_model 'linear_svm' = fitclinear(X, Y, 'Learner', 'svm', ...); C = 1/(Lambda*n)
mvpa_reg_cov_require_resampling_fix('prep_3c full-data SVM');
pm = predictive_model('algorithm', 'linear_svm', 'task', 'classification', ...
    'modeloptions', {'Lambda', 1 / (out.C_best * numel(Y))}, ...
    'use_parallel', true, 'random_state', o.seed);
pm = fit(pm, X, Y);
out.pm_full = weight_map_object(pm, cat_obj);

out.options = rmfield(o, {'verbose'});
out.Y = Y; out.subj = subj; out.strata = strata;
out.time_s = toc(t0);

end % main


% =========================================================================
function [s, chosen, spath, fold_w, fold_b] = local_outer_cv(X, Y, subj, strata_s, fold, o, keep)
% one outer CV; tuning (if any) on the training subjects only
K = max(fold);
s = nan(numel(Y), 1); chosen = nan(K, 1);
spath = []; fold_w = []; fold_b = [];
if keep, spath = nan(numel(Y), numel(o.Cgrid)); fold_w = nan(size(X, 2), K); fold_b = nan(1, K); end
for k = 1:K
    te = fold == k; tr = ~te;
    Xtr = X(tr, :); Ytr = Y(tr);
    if o.tune
        [~, ~, trs] = unique(subj(tr));
        trstrata = strata_s(unique(subj(tr)));
        ifold_s = local_grouped_folds(trstrata, o.inner_k, o.seed + 1000 + k);
        ifold = ifold_s(trs);
        si = nan(numel(Ytr), numel(o.Cgrid));
        for j = 1:o.inner_k
            ite = ifold == j; itr = ~ite;
            [si(ite, :)] = local_path(Xtr(itr, :), Ytr(itr), Xtr(ite, :), o.Cgrid);
        end
        crit = arrayfun(@(g) local_dwithin(si(:, g), Ytr, trs), 1:numel(o.Cgrid));
        [~, gb] = max(crit);
        Cg = o.Cgrid(gb);
    else
        Cg = 1;
    end
    chosen(k) = Cg;
    if keep
        [sp, B, b0] = local_path(Xtr, Ytr, X(te, :), o.Cgrid);
        spath(te, :) = sp;
        g = find(o.Cgrid == Cg, 1);
        s(te) = sp(:, g); fold_w(:, k) = B(:, g); fold_b(k) = b0(g);
    else
        s(te) = local_path(Xtr, Ytr, X(te, :), Cg);
    end
end
end


function [S, B, b0] = local_path(Xtr, Ytr, Xte, Cvals)
% fitclinear SVM over C values in one call (warm-started Lambda path)
lam = 1 ./ (Cvals * numel(Ytr));
[lam_s, ord] = sort(lam);
M = fitclinear(Xtr, Ytr, 'Learner', 'svm', 'Lambda', lam_s, 'ClassNames', [-1 1]);
B = nan(size(M.Beta)); B(:, ord) = M.Beta;
b0 = nan(1, numel(lam)); b0(ord) = M.Bias;
S = Xte * B + b0;
end


function fold = local_grouped_folds(strata_s, k, seed)
% per-SUBJECT fold labels, stratified on strata_s, seeded
rs = RandStream('mt19937ar', 'Seed', seed);
fold = zeros(numel(strata_s), 1);
counter = 0;
for g = unique(strata_s(:))'
    idx = find(strata_s(:) == g);
    idx = idx(randperm(rs, numel(idx)));
    fold(idx) = mod(counter + (0:numel(idx)-1), k) + 1;
    counter = counter + numel(idx);
end
end


function d = local_pairdiff(s, Y, subj)
pos = Y > 0;
d = accumarray(subj(pos), s(pos), [], @mean) - accumarray(subj(~pos), s(~pos), [], @mean);
end


function fc = local_fc(s, Y, subj)
d = local_pairdiff(s, Y, subj);
fc = 100 * (sum(d > 0) + 0.5 * sum(d == 0)) / numel(d);
end


function dw = local_dwithin(s, Y, subj)
d = local_pairdiff(s, Y, subj);
dw = mean(d) / std(d);
end


function m = local_metrics(s, Y, subj)
d = local_pairdiff(s, Y, subj);
n = numel(d); k = sum(d > 0) + 0.5 * sum(d == 0);
m.n = n;
m.fc = 100 * k / n;
m.fc_p = binocdf(ceil(k) - 1, n, 0.5, 'upper');          % one-sided, H0: 50%; 'upper' avoids 1 - ~1 = 0
[~, ci] = binofit(round(k), n); m.fc_ci = 100 * ci;
m.d_within = mean(d) / std(d);
pos = Y > 0;
m.sens = 100 * mean(s(pos) > 0); m.spec = 100 * mean(s(~pos) < 0);
m.bal_acc = (m.sens + m.spec) / 2;
[~, ~, ~, m.auc] = perfcurve(Y, s, 1);
end


function v = local_ifelse(c, a, b)
if c, v = a; else, v = b; end
end
