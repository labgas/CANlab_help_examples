function out = svm_betweenperson_predictive_model(cat_obj, varargin)
% svm_betweenperson_predictive_model  Between-person linear SVM (group A vs B): stratified nested CV, AUC, permutation.
%
% :Usage:
% ::
%
%     [cat_obj, info] = svm_betweenperson_get_data(DAT, DATA_OBJ_CON, c, 'mask', m);
%     out = svm_betweenperson_predictive_model(cat_obj, 'tune', true, ...
%               'outer_k', 5, 'inner_k', 4, 'nperm', 1000, 'seed', 20261221);
%
% The engine of prep_3d since v9.0. The between-person counterpart of
% svm_contrasts_predictive_model (prep_3c): one image per subject, the label
% is the subject's group.
%
% :Inputs:
%
%   **cat_obj:** fmri_data, one image per subject, .Y = +1/-1
%
% :Optional Inputs:
%
%   **'strata':** per-subject variable(s) to balance across folds IN ADDITION
%        to the class (e.g. site): a vector, a matrix or a table (joint levels
%        of its columns), or []. Folds are always stratified on class.
%   **'covariates':** nuisance covariates regressed out of the images IN-FOLD:
%        coefficients estimated on each training set only (outer folds, inner
%        folds, the 'auto' separability check) and applied to its test
%        subjects, exactly as LaBGAScore's residualizeFold/foldPreprocess (PLS,
%        elastic net), via svm_residualize_map in Gram space. A numeric n x q
%        matrix or a table: numeric columns enter as they are (continuous),
%        any other column (categorical, char, string, cellstr, logical) is a
%        factor, dummy-coded k - 1 (first level in sorted order the reference,
%        as LaBGAScore_dummy_code). [] = none (default). The all-subject model
%        (.pm_full) is fitted on images residualised on all subjects.
%   **'nuisance':** variables for the NUISANCE BENCHMARK only (a table or
%        matrix, same coding rules as 'covariates'): how well do they predict
%        the class on their own? Cross-validated AUC of a logistic model on the
%        SAME folds and repeats as the SVM (with 'folds' given: class-
%        stratified outer_k folds), plus an in-sample likelihood-ratio test. Default: the covariates and the strata (as a factor). Reported,
%        not used in any fit.
%   **'tune':** 'auto' (default): per outer fold, C = 1 when that fold's
%        training subjects are separable at C = 1 (whole-brain masks: always,
%        and then C barely matters), otherwise C chosen by an inner CV on the
%        fold's training subjects (criterion inner AUC). true: always tune.
%        false: C = 1. The decision is part of the procedure, so it is redone
%        on every permutation.
%   **'Cmult':** grid, in units of c0 = 1/median(||x||^2), default
%        10.^(-3:0.5:5). C = 1 is always added.
%   **'outer_k', 'inner_k':** default 5, 4.
%   **'repeats':** outer CV repeats with different fold seeds, default 1
%        (prep_3d default 10). Decision values are averaged over repeats, and
%        the permutation test repeats the WHOLE repeated procedure: its
%        statistic is the AUC of the repeat-averaged decision values.
%   **'folds':** per-subject outer fold labels for repeat 1, e.g. a site
%        variable for leave-one-site-out (prep_3d's folds_var_svm_between,
%        which sets repeats to 1), or TDT's chunks for a like-for-like
%        comparison; [] = drawn here. Permutations shuffle within these folds,
%        so with site as the folds each site keeps its class counts.
%   **'balance':** true (default): fitclinear 'Prior','uniform', so each class
%        weighs equally in the hinge loss whatever the group sizes. Leaves AUC
%        nearly unchanged; moves the threshold, i.e. balanced accuracy.
%   **'nperm':** permutations of the WHOLE procedure (tuning included), labels
%        shuffled within outer folds; 0 = skip. Default 0.
%   **'seed':** integer, default 20261221. Folds of repeat r use seed + r,
%        inner folds seed + 1000 + k, permutations seed + 1e6.
%   **'parallel':** parfor over permutations, default true.
%   **'verbose':** default true.
%   **'refit_from':** UPDATE MODE, not needed in a normal run; as
%        svm_contrasts_predictive_model: a result struct this engine saved
%        for the SAME data; its CV and permutation results are kept, C_best is
%        recomputed and .pm_full refitted.
%
% :Outputs:
%
%   **out:** struct with
%        .metrics       AUC (primary, DeLong 95% CI), balanced accuracy,
%                       sensitivity (class +1), specificity, accuracy, n_pos,
%                       n_neg; from the repeat-averaged decision values
%        .metrics_rep   the same per repeat
%        .scores        n x 1 repeat-averaged decision values (+ = class +1)
%        .scores_rep, .folds  n x repeats
%        .C_chosen      outer_k x repeats; .C_best = median of log10 C, on the grid
%        .tuned         outer_k x repeats, true where C was tuned (tune 'auto')
%        .cpath         AUC of repeat 1 at every C (DESCRIPTIVE only)
%        .fold_w, .fold_b  repeat-1 fold weights and biases
%        .separability  training accuracy at C = 1 on all subjects
%        .perm          .n, .p, .null, .observed (AUC of the repeat-averaged
%                       decision values), .scheme
%        .nuisance      .covariate_names, .var_removed (median fraction of voxel
%                       variance removed, all subjects), .benchmark (.auc_cv,
%                       .auc_cv_rep, .lr_chi2, .lr_df, .lr_p, .names); empty
%                       fields when no covariates or nuisance variables
%        .pm_full       @predictive_model fitted on all subjects at C_best,
%                       weight map in .weights.weight_obj (c2b bootstraps it).
%                       fitclinear is run to the optimum ('BetaTolerance' 0,
%                       'DeltaGradientTolerance' 1e-8, as svm_linear_path_gram);
%                       its defaults stop well short of it (eBPT 2026-12-22: ~8x
%                       the minimum objective). The options sit in
%                       pm_full.modeloptions, so c2b's bootstrap inherits them
%        .options, .Y, .time_s
%
% DESIGN NOTES
%   1. FOLDS ARE STRATIFIED ON CLASS (and 'strata'). With unequal groups an
%      unstratified fold can be short of the minority class, and a training
%      set depleted in the test fold's majority class pushes performance
%      below chance (anti-learning).
%   2. AUC IS THE PRIMARY METRIC: threshold-free, so unequal group sizes do
%      not shift it. Accuracy is reported, but with 3:1 groups an all-majority
%      classifier already scores 75%; read balanced accuracy instead.
%   3. PERMUTATION WITHIN OUTER FOLDS, as TDT (cfg.permute.exchangeable = 0):
%      each fold keeps its class counts, so the null cannot drift below chance
%      through anti-learning, and tuning is redone on every permutation.
%   4. C: with whole-brain features (p >> n) the subjects are separable and C
%      barely matters above a small threshold (see .separability); with ROI
%      masks it can. tune 'auto' (default, as prep_3c) tunes only where a
%      training fold is not separable. On proj_eBPT_Yoni HC vs CLBP (n = 195,
%      whole brain) nested tuning chose log10 C/c0 = [1.5 2 3 2.5 -3] across
%      the five folds at 18x the cost of C = 1: noise, not signal.
%   5. SPEED: every fit runs in the span of the training images
%      (svm_linear_path_gram, exact for the L2 SVM), from one Gram matrix
%      X * X', so a fit costs n_train instead of n_voxel columns. Repeated
%      CV and permuting the whole repeated procedure are affordable.
%   6. REPEATED CV: one 5-fold split of ~200 subjects is noisy. On
%      proj_eBPT_Yoni the same nested model scored AUC 0.578 on TDT's folds
%      and 0.635 on this engine's (2026-12-21); prep_3d defaults to 10 repeats.
%   7. NUISANCE (2026-12-21), three tools for three problems:
%      'strata'      keeps a nuisance level (site, scanner) from piling up in a
%                    few folds; changes nothing else.
%      'covariates'  removes nuisance variance from the images, in-fold, so no
%                    test subject informs the coefficients that transform it
%                    (TDT's nuisance_resid_vars fitted them on all subjects).
%                    It also removes group signal to the extent nuisance and
%                    group are collinear: with a level that holds one class
%                    only (a site with patients only) no correction can
%                    separate site from group.
%      'folds'       = site: leave-one-site-out, the strictest test that the
%                    model generalises beyond the sites it was trained on.
%      The nuisance benchmark says how much there is to worry about: DISCOVERIE
%      (centre AUC 0.576) handled site by stratification alone on that basis.
%      Permuting within nuisance levels (TDT's perm_within_vars) is not
%      offered: it was used only in DISCOVERIE's early models; with site as
%      the folds the within-fold permutation already does it.
%
% ..
%     Copyright (C) 2026 Lukas Van Oudenhove. GPLv3.
% ..

p = inputParser;
p.addParameter('strata', []);
p.addParameter('covariates', []);
p.addParameter('nuisance', []);
p.addParameter('tune', 'auto', @local_valid_tune);
p.addParameter('Cmult', 10.^(-3:0.5:5), @isnumeric);
p.addParameter('outer_k', 5, @isscalar);
p.addParameter('inner_k', 4, @isscalar);
p.addParameter('repeats', 1, @isscalar);
p.addParameter('folds', []);
p.addParameter('balance', true, @islogical);
p.addParameter('nperm', 0, @isscalar);
p.addParameter('seed', 20261221, @isscalar);
p.addParameter('parallel', true, @islogical);
p.addParameter('verbose', true, @islogical);
p.addParameter('refit_from', [], @(x) isempty(x) || isstruct(x));
p.parse(varargin{:});
o = p.Results;
o.tune_mode = local_tune_mode(o.tune);             % 'auto', 'always' or 'never'

t0 = tic;
X = double(cat_obj.dat');
Y = double(cat_obj.Y(:));
n = numel(Y);
if size(X, 1) ~= n, error('svm_betweenperson_predictive_model: .Y has %d entries for %d images.', n, size(X, 1)); end
if ~all(Y == 1 | Y == -1), error('svm_betweenperson_predictive_model: .Y must be +1/-1.'); end
if ~isempty(o.refit_from)                          % UPDATE MODE, see 'refit_from' in the help
    out = local_refit_only(o.refit_from, cat_obj, X, Y, o.verbose);
    return
end
o.strata_code = local_codes(o.strata, n, 'strata');
[o.cov_design, o.cov_names] = local_design(o.covariates, n, 'covariates');
strat = local_strat(Y, o.strata_code);
G = X * X';                                        % all fits run from the Gram matrix
if isempty(o.cov_design)
    c0 = 1 / median(diag(G));
else                                               % C grid in units of the residualised images
    Rall = svm_residualize_map(o.cov_design, 1:n, []);
    c0 = 1 / median(diag(Rall * G * Rall'));
    clear Rall
end
Cgrid = unique([o.Cmult * c0, 1]);
o.c0 = c0; o.Cgrid = Cgrid;

% ---- observed: outer CV, possibly repeated --------------------------------
S = nan(n, o.repeats); F = S; Cch = nan(o.outer_k, o.repeats); Tun = false(o.outer_k, o.repeats);
for r = 1:o.repeats
    if r == 1 && ~isempty(o.folds)
        F(:, r) = o.folds(:);
    else
        F(:, r) = local_strat_folds(strat, o.outer_k, o.seed + r);
    end
    [S(:, r), cr, tu, sp, fw, fb] = local_outer_cv(G, Y, F(:, r), o, r == 1, X);
    Cch(1:numel(cr), r) = cr; Tun(1:numel(tu), r) = tu;
    if r == 1, spath = sp; fold_w = fw; fold_b = fb; end
end
scores = mean(S, 2);

out = struct();
out.metrics = local_metrics(scores, Y);
for r = 1:o.repeats, out.metrics_rep(r) = local_metrics(S(:, r), Y); end %#ok<AGROW>
out.scores = scores; out.scores_rep = S; out.folds = F;
out.C_chosen = Cch; out.tuned = Tun;
out.C_best = local_central_C(Cch, Cgrid);         % median log10 C, not mode() (2026-12-21)
out.cpath = struct('C', Cgrid, 'C_over_c0', Cgrid / c0, ...
    'auc', arrayfun(@(g) local_auc(spath(:, g), Y), 1:numel(Cgrid)), ...
    'note', 'outer-CV AUC of repeat 1 at each C; DESCRIPTIVE, choosing C from it would be double dipping');
out.fold_w = fold_w; out.fold_b = fold_b;

% ---- separability at C = 1 on all data --------------------------------------
prior = local_prior(o.balance);
f1 = local_fit(G, o.cov_design, 1:n, 1:n, Y, 1, prior);
out.separability = struct('train_acc', 100 * mean(sign(f1) == Y), ...
    'pct_margin_violations', 100 * mean(Y .* f1 < 1), 'nvox', size(X, 2), 'nsubj', n);

if o.verbose
    m = out.metrics;
    fprintf('\nAUC %.3f (95%% DeLong CI %.3f-%.3f); balanced accuracy %.1f%% (sensitivity %.1f, specificity %.1f); accuracy %.1f%%; n = %d vs %d\n', ...
        m.auc, m.auc_ci(1), m.auc_ci(2), m.bal_acc, m.sens, m.spec, m.acc, m.n_pos, m.n_neg);
    if o.repeats > 1
        ar = [out.metrics_rep.auc];
        fprintf('%d CV repeats: AUC per repeat median %.3f (range %.3f-%.3f); the AUC above is of the repeat-averaged decision values\n', ...
            o.repeats, median(ar), min(ar), max(ar));
    end
    local_print_C(o, Cch, Tun, out.C_best);
    fprintf('Training accuracy at C = 1 on all subjects: %.1f%% (%s)\n', out.separability.train_acc, ...
        local_ifelse(out.separability.train_acc >= 99, 'separable: C barely matters', 'NOT separable: C matters'));
end

% ---- nuisance: what the covariates remove, and the benchmark ----------------
out.nuisance = local_nuisance(X, Y, F, o);

% ---- permutation of the whole (repeated) procedure --------------------------
% Labels are shuffled within repeat-1 folds (each fold keeps its class
% counts, as TDT); repeats 2..R redraw their folds stratified on the
% PERMUTED labels with the observed seeds, exactly as the observed run drew
% them on the true labels. Inner folds and the 'auto' tuning decision are
% redone on the permuted labels.
out.perm = struct('n', 0, 'p', NaN, 'null', [], 'stat', 'AUC of the repeat-averaged decision values');
if o.nperm > 0
    rs = RandStream('mt19937ar', 'Seed', o.seed + 1e6);
    F1 = F(:, 1); obs = out.metrics.auc;
    Yperm = repmat(Y, 1, o.nperm);                 % drawn up front: reproducible serial or parfor
    for pp = 1:o.nperm
        for k = unique(F1)'
            idx = find(F1 == k);
            Yperm(idx, pp) = Y(idx(randperm(rs, numel(idx))));
        end
    end
    nullauc = nan(o.nperm, 1);
    op = o; op.verbose = false;
    if o.verbose, fprintf('\nPermuting the whole procedure %d times (%d CV repeat(s); labels shuffled within outer folds)\n', o.nperm, o.repeats); end
    tp = tic;
    if o.parallel
        parfor pp = 1:o.nperm
            Yp = Yperm(:, pp);
            nullauc(pp) = local_auc(local_procedure(G, Yp, F1, op), Yp);
        end
    else
        for pp = 1:o.nperm
            Yp = Yperm(:, pp);
            nullauc(pp) = local_auc(local_procedure(G, Yp, F1, op), Yp);
        end
    end
    out.perm = struct('n', o.nperm, 'p', (sum(nullauc >= obs) + 1) / (o.nperm + 1), 'null', nullauc, ...
        'observed', obs, 'stat', 'AUC of the repeat-averaged decision values', ...
        'scheme', 'labels shuffled within repeat-1 outer folds; repeats 2..R refolded on the permuted labels', ...
        'repeats', o.repeats, 'seed', o.seed + 1e6, 'time_s', toc(tp));
    if o.verbose
        fprintf('Null AUC: mean %.3f, 95th pct %.3f; permutation p = %.4g (%.1f min)\n', ...
            mean(nullauc), prctile(nullauc, 95), out.perm.p, out.perm.time_s / 60);
        if abs(mean(nullauc) - 0.5) > 0.05
            fprintf('WARNING: null mean AUC %.3f is far from 0.5: check the fold structure.\n', mean(nullauc));
        end
    end
end

% ---- full-data model at C_best, for the weight map and c2b's bootstrap -------
out.pm_full = local_fit_full(X, Y, cat_obj, out.C_best, o.balance, o.seed, o.cov_design);

out.options = rmfield(o, {'verbose', 'refit_from'});
out.Y = Y;
out.time_s = toc(t0);

end % main


% =========================================================================
function s = local_procedure(G, Y, F1, o)
% the whole CV procedure on labels Y: repeat 1 on folds F1, repeats 2..R on
% folds stratified on Y; returns the repeat-averaged decision values
S = nan(numel(Y), o.repeats);
strat = local_strat(Y, o.strata_code);
for r = 1:o.repeats
    if r == 1, fr = F1; else, fr = local_strat_folds(strat, o.outer_k, o.seed + r); end
    S(:, r) = local_outer_cv(G, Y, fr, o, false, []);
end
s = mean(S, 2);
end


function [s, chosen, tuned, spath, fold_w, fold_b] = local_outer_cv(G, Y, fold, o, keep, X)
% one outer CV; the tuning decision and tuning (if any) on the training subjects only
ks = unique(fold(:))'; K = numel(ks);
prior = local_prior(o.balance);
strat = local_strat(Y, o.strata_code);
s = nan(numel(Y), 1); chosen = nan(K, 1); tuned = false(K, 1);
spath = []; fold_w = []; fold_b = [];
if keep, spath = nan(numel(Y), numel(o.Cgrid)); fold_w = nan(size(X, 2), K); fold_b = nan(1, K); end
for kk = 1:K
    te = find(fold == ks(kk)); tr = find(fold ~= ks(kk));
    Ytr = Y(tr);
    do_tune = local_do_tune(o.tune_mode, G, o.cov_design, tr, Ytr, prior);
    if do_tune
        ifold = local_strat_folds(strat(tr), o.inner_k, o.seed + 1000 + kk);
        si = nan(numel(tr), numel(o.Cgrid));
        for j = 1:o.inner_k
            ite = ifold == j;
            si(ite, :) = local_fit(G, o.cov_design, tr(~ite), tr(ite), Ytr(~ite), o.Cgrid, prior);
        end
        crit = arrayfun(@(g) local_auc(si(:, g), Ytr), 1:numel(o.Cgrid));
        [~, gb] = max(crit);                       % ties: the smallest C (first in the sorted grid)
        Cg = o.Cgrid(gb);
    else
        Cg = 1;
    end
    chosen(kk) = Cg; tuned(kk) = do_tune;
    if keep
        [sp, ~, b0, B] = local_fit(G, o.cov_design, tr, te, Ytr, o.Cgrid, prior, X);
        spath(te, :) = sp;
        g = find(o.Cgrid == Cg, 1);
        s(te) = sp(:, g); fold_w(:, kk) = B(:, g); fold_b(kk) = b0(g);
    else
        s(te) = local_fit(G, o.cov_design, tr, te, Ytr, Cg, prior);
    end
end
end


function d = local_do_tune(mode, G, Cd, tr, Ytr, prior)
% 'auto': tune only when the training images are NOT separable at C = 1
switch mode
    case 'always', d = true;
    case 'never',  d = false;
    otherwise
        f1 = local_fit(G, Cd, tr, tr, Ytr, 1, prior);
        d = any(sign(f1) ~= Ytr(:));
end
end


function st = local_strat(Y, strata_code)
st = 1 + (Y(:) > 0);
if ~isempty(strata_code), st = st * 1000 + strata_code(:); end
end


function local_print_C(o, Cch, Tun, C_best)
switch o.tune_mode
    case 'never'
        fprintf('C fixed at 1\n');
    otherwise
        ok = isfinite(Cch(:));                     % fewer folds than outer_k with 'folds' (e.g. 3 sites)
        fprintf('C: tuned in %d of %d outer folds (tune ''%s''%s); log10 C/c0 per fold (c0 = %.3g): %s; C_best = %.3g\n', ...
            sum(Tun(ok)), sum(ok), o.tune_mode, ...
            local_ifelse(strcmp(o.tune_mode, 'auto'), ': C = 1 where the training fold is separable', ''), ...
            o.c0, mat2str(round(log10(Cch(ok)' / o.c0), 1)), C_best);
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


function pmw = local_fit_full(X, Y, cat_obj, C, balance, seed, Cd)
% @predictive_model 'linear_svm' = fitclinear(X, Y, 'Learner', 'svm', ...); C = 1/(Lambda*n)
% With covariates: on the images residualised on all subjects (c2b bootstraps the same)
mvpa_reg_cov_require_resampling_fix('prep_3d full-data SVM');
if nargin > 6 && ~isempty(Cd)
    X = svm_residualize_map(Cd, 1:numel(Y), []) * X;
end
pm = predictive_model('algorithm', 'linear_svm', 'task', 'classification', ...
    'modeloptions', [{'Lambda', 1 / (C * numel(Y))}, local_prior(balance), local_tight_options()], ...
    'use_parallel', true, 'random_state', seed);
pm = fit(pm, X, Y);
pmw = weight_map_object(pm, cat_obj);
end


function c = local_tight_options()
% fitclinear to the optimum, as in svm_linear_path_gram (see .pm_full in the help)
c = {'BetaTolerance', 0, 'DeltaGradientTolerance', 1e-8, 'IterationLimit', 1e6};
end


function out = local_refit_only(out, cat_obj, X, Y, verbose)
% UPDATE MODE ('refit_from'): keep a saved run's CV and permutation results,
% recompute C_best with the current rule and refit the all-subject model.
if ~isfield(out, 'C_chosen') || ~isfield(out, 'options') || ~isfield(out.options, 'Cgrid')
    error('svm_betweenperson_predictive_model: refit_from is not a saved result of this engine.');
end
if ~isequal(out.Y(:), Y(:)) || size(out.fold_w, 1) ~= size(X, 2)
    error(['svm_betweenperson_predictive_model: refit_from does not match these data (labels ' ...
        'or voxels differ). Run the full procedure instead.']);
end
C_old = out.C_best;
out.C_best = local_central_C(out.C_chosen, out.options.Cgrid);
t0 = tic;
Cd = []; if isfield(out.options, 'cov_design'), Cd = out.options.cov_design; end
out.pm_full = local_fit_full(X, Y, cat_obj, out.C_best, out.options.balance, out.options.seed, Cd);
out.refit = struct('date', datestr(now, 'yyyy-mm-dd HH:MM'), 'C_best_before', C_old, ...
    'C_best', out.C_best, 'time_s', toc(t0), 'note', ['UPDATE MODE: cross-validation and ' ...
    'permutation results of the saved run kept; C_best recomputed (median log10 C) and ' ...
    'the all-subject model refitted']);
if verbose
    fprintf(['\nUPDATE MODE (refit_from): cross-validation and permutation results of the saved run kept.\n' ...
        'C chosen per outer fold (log10 C/c0): %s; C_best %.3g -> %.3g (median log10 C); all-subject model refitted\n'], ...
        mat2str(round(log10(out.C_chosen(:)' / out.options.c0), 1)), C_old, out.C_best);
end
end


function c = local_prior(balance)
if balance, c = {'Prior', 'uniform'}; else, c = {}; end
end


function fold = local_strat_folds(strat, k, seed)
% per-subject fold labels, stratified on strat, seeded
rs = RandStream('mt19937ar', 'Seed', seed);
fold = zeros(numel(strat), 1);
counter = 0;
for g = unique(strat(:))'
    idx = find(strat(:) == g);
    idx = idx(randperm(rs, numel(idx)));
    fold(idx) = mod(counter + (0:numel(idx)-1), k) + 1;
    counter = counter + numel(idx);
end
end


function a = local_auc(s, Y)
% Mann-Whitney AUC, ties count 1/2
pos = Y > 0; n1 = sum(pos); n0 = sum(~pos);
r = tiedrank(s);
a = (sum(r(pos)) - n1 * (n1 + 1) / 2) / (n1 * n0);
end


function m = local_metrics(s, Y)
pos = Y > 0; n1 = sum(pos); n0 = sum(~pos);
m.n_pos = n1; m.n_neg = n0;
m.auc = local_auc(s, Y);
% DeLong (1988) variance from the placement values
sp = s(pos); sn = s(~pos);
cmp = (sp > sn') + 0.5 * (sp == sn');              % n1 x n0
v10 = mean(cmp, 2); v01 = mean(cmp, 1)';
se = sqrt(var(v10) / n1 + var(v01) / n0);
m.auc_se = se;
m.auc_ci = min(1, max(0, m.auc + [-1 1] * 1.959964 * se));
m.sens = 100 * mean(sp > 0); m.spec = 100 * mean(sn < 0);
m.bal_acc = (m.sens + m.spec) / 2;
m.acc = 100 * mean(sign(s) == Y);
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


function [S, A, b0, B] = local_fit(G, Cd, tr, te, Ytr, Cvals, prior, X)
% svm_linear_path_gram, with in-fold residualisation when there are covariates:
% R from the training subjects only (svm_residualize_map), Gram R G R'. Without
% covariates this is exactly the call it replaces.
if isempty(Cd)
    if nargin < 8, [S, A, b0] = svm_linear_path_gram(G, tr, te, Ytr, Cvals, prior);
    else, [S, A, b0, B] = svm_linear_path_gram(G, tr, te, Ytr, Cvals, prior, X); end
    return
end
tr = tr(:); te = te(:); ntr = numel(tr);
R = svm_residualize_map(Cd, tr, te);
idx = [tr; te];
Gr = R * G(idx, idx) * R';
Gr = (Gr + Gr') / 2;
itr = (1:ntr)'; ite = ntr + (1:numel(te))';
if nargin < 8
    [S, A, b0] = svm_linear_path_gram(Gr, itr, ite, Ytr, Cvals, prior);
else                                               % weights in the residualised image space
    [S, A, b0, B] = svm_linear_path_gram(Gr, itr, ite, Ytr, Cvals, prior, R(1:ntr, 1:ntr) * X(tr, :));
end
end


function code = local_codes(s, n, what)
% joint levels of a vector, matrix or table -> integer codes; [] stays []
code = [];
if isempty(s), return, end
if istable(s)
    M = zeros(height(s), width(s));
    for j = 1:width(s)
        [~, ~, M(:, j)] = unique(categorical(local_cellify(s{:, j})));
    end
elseif iscell(s) || ischar(s) || isstring(s) || iscategorical(s)
    [~, ~, M] = unique(categorical(local_cellify(s)));
else
    M = s; if isvector(M), M = M(:); end
end
if size(M, 1) ~= n, error('svm_betweenperson_predictive_model: ''%s'' has %d rows for %d subjects.', what, size(M, 1), n); end
[~, ~, code] = unique(M, 'rows');
end


function v = local_cellify(v)
if ischar(v), v = cellstr(v); end
if isnumeric(v) || islogical(v), v = cellstr(string(v(:))); end
if isstring(v), v = cellstr(v(:)); end
if iscategorical(v), v = cellstr(v(:)); end
v = v(:);
end


function [D, names] = local_design(c, n, what)
% numeric columns as they are, other columns dummy-coded k - 1 (first level the reference)
D = []; names = {};
if isempty(c), return, end
if ~istable(c)
    if ~isnumeric(c), error('svm_betweenperson_predictive_model: ''%s'' must be numeric or a table.', what); end
    D = double(c); names = arrayfun(@(j) sprintf('%s_%d', what, j), 1:size(D, 2), 'UniformOutput', false);
else
    for j = 1:width(c)
        v = c{:, j}; nm = c.Properties.VariableNames{j};
        if isnumeric(v) && ~islogical(v)
            D = [D, double(v)]; names{end + 1} = nm; %#ok<AGROW>
        else
            cv = categorical(local_cellify(v));
            if any(isundefined(cv)), error('svm_betweenperson_predictive_model: ''%s'' column %s has missing values.', what, nm); end
            lv = categories(cv);
            for l = 2:numel(lv)
                D = [D, double(cv == lv{l})]; names{end + 1} = sprintf('%s_%s', nm, lv{l}); %#ok<AGROW>
            end
        end
    end
end
if size(D, 1) ~= n, error('svm_betweenperson_predictive_model: ''%s'' has %d rows for %d subjects.', what, size(D, 1), n); end
if any(~isfinite(D(:))), error('svm_betweenperson_predictive_model: ''%s'' has missing or non-finite values.', what); end
end


function nu = local_nuisance(X, Y, F, o)
% what the covariates remove (all subjects), and the nuisance benchmark
nu = struct('covariate_names', {o.cov_names}, 'var_removed', [], 'benchmark', []);
n = numel(Y);
if ~isempty(o.cov_design)
    Xr = svm_residualize_map(o.cov_design, 1:n, []) * X;
    vr = 1 - var(Xr, 0, 1) ./ max(var(X, 0, 1), eps);
    nu.var_removed = median(vr);
    if o.verbose
        fprintf('Covariates regressed out IN-FOLD (training subjects only): %s; on all subjects they remove a median %.1f%% of voxel variance\n', ...
            strjoin(o.cov_names, ', '), 100 * nu.var_removed);
    end
end
% benchmark design: 'nuisance', else covariates + strata (as a factor)
if ~isempty(o.nuisance)
    [Nd, nn] = local_design(o.nuisance, n, 'nuisance');
else
    Nd = o.cov_design; nn = o.cov_names;
    if ~isempty(o.strata_code) && max(o.strata_code) > 1
        lv = unique(o.strata_code);
        Nd = [Nd, double(o.strata_code == lv(2:end)')];
        nn = [nn, arrayfun(@(l) sprintf('strata_%d', l), lv(2:end)', 'UniformOutput', false)];
    end
end
if isempty(Nd), return, end
% cross-validated: logistic model on the SVM's folds, every repeat. With
% given 'folds' (leave-one-site-out) a site variable cannot predict a site
% it never saw, so the benchmark then uses class-stratified folds instead.
if ~isempty(o.folds)
    F = local_strat_folds(local_strat(Y, []), o.outer_k, o.seed + 1);
end
S = nan(n, size(F, 2));
for r = 1:size(F, 2)
    for k = unique(F(:, r))'
        te = F(:, r) == k; tr = ~te;
        Ztr = Nd(tr, :); mu = mean(Ztr, 1); sd = std(Ztr, 0, 1); kp = sd > 0;
        if ~any(kp) || numel(unique(Y(tr))) < 2, S(te, r) = 0; continue, end
        mdl = fitclinear((Ztr(:, kp) - mu(kp)) ./ sd(kp), Y(tr), 'Learner', 'logistic', 'Regularization', 'ridge');
        [~, sc] = predict(mdl, (Nd(te, kp) - mu(kp)) ./ sd(kp));
        S(te, r) = sc(:, mdl.ClassNames == 1);
    end
end
b.names = nn;
b.auc_cv = local_auc(mean(S, 2), Y);
b.auc_cv_rep = arrayfun(@(r) local_auc(S(:, r), Y), 1:size(F, 2));
% in-sample likelihood-ratio test (glmfit), separation warnings silenced
ws = warning('off', 'all');
[~, dev] = glmfit(Nd, Y > 0, 'binomial');
[~, dev0] = glmfit(ones(n, 1), Y > 0, 'binomial', 'constant', 'off');
warning(ws);
b.lr_df = rank(Nd - mean(Nd, 1));
b.lr_chi2 = max(0, dev0 - dev);
b.lr_p = chi2cdf(b.lr_chi2, b.lr_df, 'upper');
nu.benchmark = b;
if o.verbose
    fprintf(['NUISANCE BENCHMARK (%s): the nuisance alone predicts the class at cross-validated AUC %.3f ' ...
        '(logistic, same folds); likelihood-ratio chi2(%d) = %.2f, p = %.3g\n'], ...
        strjoin(nn, ', '), b.auc_cv, b.lr_df, b.lr_chi2, b.lr_p);
end
end
