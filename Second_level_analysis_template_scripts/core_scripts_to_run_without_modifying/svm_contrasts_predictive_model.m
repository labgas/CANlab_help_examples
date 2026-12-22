function out = svm_contrasts_predictive_model(cat_obj, varargin)
% svm_contrasts_predictive_model  Within-subject linear SVM: grouped nested CV, forced choice, permutation.
%
% :Usage:
% ::
%
%     out = svm_contrasts_predictive_model(cat_obj, 'strata', info.strata, ...
%               'tune', 'auto', 'outer_k', 5, 'inner_k', 4, 'repeats', 10, ...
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
%   **'tune':** 'auto' (default): per outer fold, C = 1 when that fold's
%        training images are separable at C = 1 (whole-brain masks: always,
%        and then C barely matters), otherwise C chosen by an inner CV rebuilt
%        from the fold's TRAINING subjects. true: always tune. false: C = 1.
%        The decision is part of the procedure, so it is redone on every
%        permutation.
%   **'Cmult':** grid, in units of c0 = 1/median(||x||^2) (scale-free), default
%        10.^(-3:0.5:5). C = 1 is always added.
%   **'outer_k', 'inner_k':** default 5, 4.
%   **'repeats':** outer CV repeats with different fold seeds, default 1
%        (prep_3c default 10). The decision values are averaged over repeats,
%        and the permutation test repeats the WHOLE repeated procedure: its
%        statistic is the forced choice of the repeat-averaged decision values.
%   **'nperm':** within-subject label-swap permutations of the WHOLE procedure
%        (tuning included); 0 = skip. Default 0.
%   **'seed':** integer, default 20261218. Folds of repeat r use seed + r, the
%        permutation draws seed + 1e6.
%   **'parallel':** parfor over permutations, default true.
%   **'verbose':** default true.
%   **'refit_from':** UPDATE MODE, not needed in a normal run. A result
%        struct this engine saved earlier for the SAME data. Its
%        cross-validation and permutation results are kept (they
%        do not depend on C_best); only C_best is recomputed with
%        the current rule and the all-image model .pm_full refitted
%        (seconds). Exists to update results saved before
%        2026-12-21, when C_best was the mode of the per-fold C and
%        picked the lowest C whenever the folds all disagreed;
%        prep_3c option refit_from_saved_svm.
%
% :Outputs:
%
%   **out:** struct with
%        .metrics        forced choice (primary) and single-interval metrics,
%                        from the repeat-averaged decision values
%        .metrics_rep    the same per repeat
%        .scores         2n x 1 repeat-averaged decision values (+ = class +1)
%        .scores_rep, .folds  2n x repeats
%        .C_chosen       outer_k x repeats, absolute C; .C_best (median log10 C, on the grid)
%        .tuned          outer_k x repeats, true where C was tuned (tune 'auto')
%        .cpath          descriptive outer-CV forced choice per grid C (repeat 1)
%        .separability   training accuracy and margin at C = 1 on all data
%        .fold_w, .fold_b  repeat-1 fold models (voxels x outer_k), for c2's
%                        cross-classification
%        .perm           .p, .null, .n, .stat (forced choice of the
%                        repeat-averaged decision values)
%        .pm_full        @predictive_model 'linear_svm' fitted on ALL images at
%                        C_best, with weight map; c2 bootstraps this object.
%                        fitclinear is run to the optimum ('BetaTolerance' 0,
%                        'DeltaGradientTolerance' 1e-8, as svm_linear_path_gram):
%                        its defaults stop at ~8x the minimum objective (weights
%                        r 0.9985 with the optimum, eBPT 2026-12-22) and each
%                        bootstrap resample would stop at a different point.
%                        The options sit in pm_full.modeloptions, so c2's
%                        bootstrap inherits them (~1.6x slower per resample)
%        .options, .Y, .subj, .strata, .time_s
%        .refit          only in UPDATE MODE ('refit_from'), see below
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
%      default ('auto' since 2026-12-21: only where a training fold is not
%      separable) because it never lost meaningfully and the fitclinear Lambda
%      path makes it ~11x, not ~200x, the cost of one fit. Legacy predict's
%      'EstimateParams' instead chose C = eps (Spider gridsel, ungrouped
%      folds), i.e. the class-mean-difference classifier, 9-10 points worse.
%   4. PERMUTATION. A within-subject swap flips all labels of a subject,
%      preserving the pairing; the folds (of every repeat) stay fixed, the
%      tuning decision and the tuning are redone.
%   5. SPEED (2026-12-21): every fit runs in the span of the training images
%      (svm_linear_path_gram, exact for the L2 SVM) from one Gram matrix
%      X * X', so a fit costs n_train instead of n_voxel columns; repeated CV
%      and permuting the whole repeated procedure are affordable. Shared with
%      svm_betweenperson_predictive_model (prep_3d), which mirrors this file.
%
% ..
%     Copyright (C) 2026 Lukas Van Oudenhove. GPLv3.
% ..

p = inputParser;
p.addParameter('strata', []);
p.addParameter('tune', 'auto', @local_valid_tune);
p.addParameter('Cmult', 10.^(-3:0.5:5), @isnumeric);
p.addParameter('outer_k', 5, @isscalar);
p.addParameter('inner_k', 4, @isscalar);
p.addParameter('repeats', 1, @isscalar);
p.addParameter('nperm', 0, @isscalar);
p.addParameter('seed', 20261218, @isscalar);
p.addParameter('parallel', true, @islogical);
p.addParameter('verbose', true, @islogical);
p.addParameter('refit_from', [], @(x) isempty(x) || isstruct(x));
p.parse(varargin{:});
o = p.Results;
o.tune_mode = local_tune_mode(o.tune);             % 'auto', 'always' or 'never'

t0 = tic;
X = double(cat_obj.dat');
Y = double(cat_obj.Y(:));
subj = double(cat_obj.metadata_table.subject_id(:));
[~, ~, subj] = unique(subj);
if ~isempty(o.refit_from)                          % UPDATE MODE, see 'refit_from' in the help
    out = local_refit_only(o.refit_from, cat_obj, X, Y, subj, o.verbose);
    return
end
nsubj = max(subj);
if ~all(accumarray(subj, Y > 0) > 0) || ~all(accumarray(subj, Y < 0) > 0)
    error('svm_contrasts_predictive_model: every subject needs at least one +1 and one -1 image.');
end
strata = o.strata(:);
if isempty(strata), strata_s = ones(nsubj, 1);
else, strata_s = accumarray(subj, double(strata), [], @(v) v(1));
end
G = X * X';                                        % all fits run from the Gram matrix
c0 = 1 / median(diag(G));
Cgrid = unique([o.Cmult * c0, 1]);
o.c0 = c0; o.Cgrid = Cgrid;

% ---- observed: outer CV, possibly repeated --------------------------------
S = nan(numel(Y), o.repeats); F = S; Cch = nan(o.outer_k, o.repeats); Tun = false(o.outer_k, o.repeats);
for r = 1:o.repeats
    fold_s = local_grouped_folds(strata_s, o.outer_k, o.seed + r);
    F(:, r) = fold_s(subj);
    [S(:, r), Cch(:, r), Tun(:, r), sp, fw, fb] = local_outer_cv(G, Y, subj, strata_s, F(:, r), o, r == 1, X);
    if r == 1, spath = sp; fold_w = fw; fold_b = fb; end
end
scores = mean(S, 2);

out = struct();
out.metrics = local_metrics(scores, Y, subj);
for r = 1:o.repeats, out.metrics_rep(r) = local_metrics(S(:, r), Y, subj); end %#ok<AGROW>
out.scores = scores; out.scores_rep = S; out.folds = F;
out.C_chosen = Cch; out.tuned = Tun;
out.C_best = local_central_C(Cch, Cgrid);         % median log10 C, not mode() (2026-12-21)
out.cpath = struct('C', Cgrid, 'C_over_c0', Cgrid / c0, ...
    'fc', arrayfun(@(g) local_metrics(spath(:, g), Y, subj).fc, 1:numel(Cgrid)), ...
    'note', 'outer-CV forced choice of repeat 1 at each C; DESCRIPTIVE, choosing C from it would be double dipping');
out.fold_w = fold_w; out.fold_b = fold_b;

% ---- separability at C = 1 on all data --------------------------------------
f1 = svm_linear_path_gram(G, 1:numel(Y), 1:numel(Y), Y, 1, {});
out.separability = struct('train_acc', 100 * mean(sign(f1) == Y), ...
    'pct_margin_violations', 100 * mean(Y .* f1 < 1), 'nvox', size(X, 2), 'nimages', numel(Y));

if o.verbose
    m = out.metrics;
    fprintf('\nForced choice: %.1f%% (%d/%d subjects, 95%% CI %.1f-%.1f, binomial p = %.2g)\n', ...
        m.fc, round(m.fc/100*m.n), m.n, m.fc_ci(1), m.fc_ci(2), m.fc_p);
    fprintf('Single interval: balanced accuracy %.1f%%, AUC %.3f; d_within %.2f\n', m.bal_acc, m.auc, m.d_within);
    if o.repeats > 1
        fr = [out.metrics_rep.fc];
        fprintf('%d CV repeats: forced choice per repeat median %.1f%% (range %.1f-%.1f); the forced choice above is of the repeat-averaged decision values\n', ...
            o.repeats, median(fr), min(fr), max(fr));
    end
    local_print_C(o, Cch, Tun, out.C_best);
    fprintf('Training accuracy at C = 1 on all images: %.1f%% (%s)\n', out.separability.train_acc, ...
        local_ifelse(out.separability.train_acc >= 99, 'separable: C barely matters', ...
        'NOT separable: C matters, keep tune_C_svm = ''auto'' or true'));
end

% ---- permutation of the whole (repeated) procedure: within-subject swaps ----
out.perm = struct('n', 0, 'p', NaN, 'null', [], 'stat', 'forced choice (%) of the repeat-averaged decision values');
if o.nperm > 0
    rs = RandStream('mt19937ar', 'Seed', o.seed + 1e6);
    flips = rand(rs, nsubj, o.nperm) < 0.5;       % drawn up front: reproducible serial or parfor
    obs = out.metrics.fc;
    nullfc = nan(o.nperm, 1);
    op = o; op.verbose = false;
    if o.verbose, fprintf('\nPermuting the whole procedure %d times (%d CV repeat(s); within-subject swaps)\n', o.nperm, o.repeats); end
    tp = tic;
    if o.parallel
        parfor pp = 1:o.nperm
            sg = 1 - 2 * flips(:, pp);
            Yp = Y .* sg(subj);
            nullfc(pp) = local_fc(local_procedure(G, Yp, subj, strata_s, F, op), Yp, subj);
        end
    else
        for pp = 1:o.nperm
            sg = 1 - 2 * flips(:, pp);
            Yp = Y .* sg(subj);
            nullfc(pp) = local_fc(local_procedure(G, Yp, subj, strata_s, F, op), Yp, subj);
        end
    end
    out.perm = struct('n', o.nperm, 'p', (sum(nullfc >= obs) + 1) / (o.nperm + 1), 'null', nullfc, ...
        'observed', obs, 'stat', 'forced choice (%) of the repeat-averaged decision values', ...
        'scheme', 'within-subject label swaps; folds of every repeat fixed', ...
        'repeats', o.repeats, 'seed', o.seed + 1e6, 'time_s', toc(tp));
    if o.verbose
        fprintf('Null forced choice: mean %.1f%%, 95th pct %.1f%%; permutation p = %.4g (%.1f min)\n', ...
            mean(nullfc), prctile(nullfc, 95), out.perm.p, out.perm.time_s / 60);
        if abs(mean(nullfc) - 50) > 5
            fprintf('WARNING: null mean %.1f%% is far from 50%%: check the fold structure.\n', mean(nullfc));
        end
    end
end

% ---- full-data model at C_best, for the weight map and c2's bootstrap --------
out.pm_full = local_fit_full(X, Y, cat_obj, out.C_best, o.seed);

out.options = rmfield(o, {'verbose', 'refit_from'});
out.Y = Y; out.subj = subj; out.strata = strata;
out.time_s = toc(t0);

end % main


% =========================================================================
function s = local_procedure(G, Y, subj, strata_s, F, o)
% the whole CV procedure on labels Y over the fixed folds F (one column per
% repeat); returns the repeat-averaged decision values
S = nan(numel(Y), size(F, 2));
for r = 1:size(F, 2)
    S(:, r) = local_outer_cv(G, Y, subj, strata_s, F(:, r), o, false, []);
end
s = mean(S, 2);
end


function [s, chosen, tuned, spath, fold_w, fold_b] = local_outer_cv(G, Y, subj, strata_s, fold, o, keep, X)
% one outer CV; the tuning decision and tuning (if any) on the training subjects only
K = max(fold);
s = nan(numel(Y), 1); chosen = nan(K, 1); tuned = false(K, 1);
spath = []; fold_w = []; fold_b = [];
if keep, spath = nan(numel(Y), numel(o.Cgrid)); fold_w = nan(size(X, 2), K); fold_b = nan(1, K); end
for k = 1:K
    te = find(fold == k); tr = find(fold ~= k);
    Ytr = Y(tr);
    do_tune = local_do_tune(o.tune_mode, G, tr, Ytr);
    if do_tune
        [~, ~, trs] = unique(subj(tr));
        trstrata = strata_s(unique(subj(tr)));
        ifold_s = local_grouped_folds(trstrata, o.inner_k, o.seed + 1000 + k);
        ifold = ifold_s(trs);
        si = nan(numel(tr), numel(o.Cgrid));
        for j = 1:o.inner_k
            ite = ifold == j;
            si(ite, :) = svm_linear_path_gram(G, tr(~ite), tr(ite), Ytr(~ite), o.Cgrid, {});
        end
        crit = arrayfun(@(g) local_dwithin(si(:, g), Ytr, trs), 1:numel(o.Cgrid));
        [~, gb] = max(crit);
        Cg = o.Cgrid(gb);
    else
        Cg = 1;
    end
    chosen(k) = Cg; tuned(k) = do_tune;
    if keep
        [sp, ~, b0, B] = svm_linear_path_gram(G, tr, te, Ytr, o.Cgrid, {}, X);
        spath(te, :) = sp;
        g = find(o.Cgrid == Cg, 1);
        s(te) = sp(:, g); fold_w(:, k) = B(:, g); fold_b(k) = b0(g);
    else
        s(te) = svm_linear_path_gram(G, tr, te, Ytr, Cg, {});
    end
end
end


function d = local_do_tune(mode, G, tr, Ytr)
% 'auto': tune only when the training images are NOT separable at C = 1
switch mode
    case 'always', d = true;
    case 'never',  d = false;
    otherwise
        f1 = svm_linear_path_gram(G, tr, tr, Ytr, 1, {});
        d = any(sign(f1) ~= Ytr(:));
end
end


function local_print_C(o, Cch, Tun, C_best)
switch o.tune_mode
    case 'never'
        fprintf('C fixed at 1\n');
    otherwise
        fprintf('C: tuned in %d of %d outer folds (tune ''%s''%s); log10 C/c0 per fold (c0 = %.3g): %s; C_best = %.3g\n', ...
            sum(Tun(:)), numel(Tun), o.tune_mode, ...
            local_ifelse(strcmp(o.tune_mode, 'auto'), ': C = 1 where the training fold is separable', ''), ...
            o.c0, mat2str(round(log10(Cch(:)' / o.c0), 1)), C_best);
end
end


function ok = local_valid_tune(x)
ok = (islogical(x) && isscalar(x)) || (isnumeric(x) && isscalar(x)) || ...
    ((ischar(x) || isstring(x)) && strcmpi(x, 'auto'));
end


function m = local_tune_mode(x)
if ischar(x) || isstring(x), m = 'auto';
elseif logical(x), m = 'always';
else, m = 'never';
end
end


function pmw = local_fit_full(X, Y, cat_obj, C, seed)
% @predictive_model 'linear_svm' on all images at C, with its weight map
mvpa_reg_cov_require_resampling_fix('prep_3c full-data SVM');
pm = predictive_model('algorithm', 'linear_svm', 'task', 'classification', ...
    'modeloptions', [{'Lambda', 1 / (C * numel(Y))}, local_tight_options()], ...
    'use_parallel', true, 'random_state', seed);
pm = fit(pm, X, Y);
pmw = weight_map_object(pm, cat_obj);
end


function c = local_tight_options()
% fitclinear to the optimum, as in svm_linear_path_gram (see .pm_full in the help)
c = {'BetaTolerance', 0, 'DeltaGradientTolerance', 1e-8, 'IterationLimit', 1e6};
end


function out = local_refit_only(out, cat_obj, X, Y, subj, verbose)
% UPDATE MODE ('refit_from'; prep_3c refit_from_saved_svm): keep a saved
% run's cross-validation and permutation results, recompute C_best with the
% current rule and refit the all-image model. Not part of a normal run.
if ~isfield(out, 'C_chosen') || ~isfield(out, 'options') || ~isfield(out.options, 'Cgrid')
    error('svm_contrasts_predictive_model: refit_from is not a saved result of this engine.');
end
if ~isequal(out.Y(:), Y(:)) || ~isequal(out.subj(:), subj(:)) || size(out.fold_w, 1) ~= size(X, 2)
    error(['svm_contrasts_predictive_model: refit_from does not match these data (labels, ' ...
        'subjects or voxels differ). Run the full procedure instead.']);
end
C_old = out.C_best;
out.C_best = local_central_C(out.C_chosen, out.options.Cgrid);
t0 = tic;
out.pm_full = local_fit_full(X, Y, cat_obj, out.C_best, out.options.seed);
out.refit = struct('date', datestr(now, 'yyyy-mm-dd HH:MM'), 'C_best_before', C_old, ...
    'C_best', out.C_best, 'time_s', toc(t0), 'note', ['UPDATE MODE: cross-validation and ' ...
    'permutation results of the saved run kept; C_best recomputed (median log10 C) and ' ...
    'the all-image model refitted']);
if verbose
    fprintf(['\nUPDATE MODE (refit_from): cross-validation and permutation results of the saved run kept.\n' ...
        'C chosen per outer fold (log10 C/c0): %s; C_best %.3g -> %.3g (median log10 C); all-image model refitted\n'], ...
        mat2str(round(log10(out.C_chosen(:)' / out.options.c0), 1)), C_old, out.C_best);
end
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


function Cb = local_central_C(Cch, Cgrid)
% Central C across outer folds and repeats: the median of log10 C, snapped to
% the grid. (2026-12-21: was mode(), which returns the SMALLEST value when the
% folds all pick a different C, i.e. the most extreme fold on the low side;
% eBPT HC vs CLBP gave log10 C/c0 = [1.5 2 3 2.5 -3] -> -3.)
lc = log10(Cch(isfinite(Cch) & Cch > 0));
[~, i] = min(abs(log10(Cgrid(:)) - median(lc)));
Cb = Cgrid(i);
end
