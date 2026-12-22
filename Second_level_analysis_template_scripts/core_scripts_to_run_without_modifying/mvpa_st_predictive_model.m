function out = mvpa_st_predictive_model(dat, subj, varargin)
% mvpa_st_predictive_model  Nested, subject-grouped lasso-PCR / PCR on single trials.
%
% Trains a whole-brain regression model that predicts a trial-wise outcome
% (e.g. a pain rating) from single-trial images, with ALL trials of a subject
% always in the same fold. The engine of c2f_run_MVPA_regression_st
% (v7); the single-trial counterpart of mvpa_reg_cov_tuned_nested (prep_3a).
%
% :Usage:
% ::
%     out = mvpa_st_predictive_model(dat, subj);
%     out = mvpa_st_predictive_model(dat, subj, 'strata', group, ...
%               'covariates', level, 'nperm', 1000, 'nboot', 5000);
%
% :Inputs:
%   **dat:**   fmri_data / fmri_data_st; .dat voxels x trials, .Y the outcome
%              (no NaN: prep_3f drops trials without an outcome).
%   **subj:**  n x 1 subject id per trial (cellstr, string, categorical or
%              numeric). Defines the folds, the bootstrap units and the
%              within/between decomposition of performance.
%
% :Optional Inputs:
%   **'algorithm':**    'lassopcr' (default) or 'pcr'.
%   **'grid':**         hyperparameter values: the lasso path step (lassopcr,
%                       CanlabCore's 'lasso_num') or the number of
%                       components (pcr, 'numcomponents'). Default
%                       [1:10, round(logspace(1, 3, 21))], clipped to the
%                       number of components available in each fit.
%   **'k':**            outer folds over SUBJECTS, default 10.
%   **'inner_k':**      inner folds over the training subjects, default 4.
%   **'strata':**       n x 1 subject-level stratum (e.g. group); subjects of
%                       each stratum are dealt evenly over the outer folds,
%                       and over the inner folds within each training set.
%   **'covariates':**   n x q trial-level nuisance variables, partialled out
%                       INSIDE every fold (fit on training trials, applied to
%                       test trials). Numeric columns are used as is;
%                       categorical / cellstr / string columns (pass a table)
%                       become dummies. E.g. the stimulus level, to get a
%                       model of the rating BEYOND the stimulus.
%   **'covariate_mode':** 'both' (default: images AND outcome residualized,
%                       Frisch-Waugh) or 'Y' (outcome only).
%   **'tune_metric':**  inner-CV criterion: 'r' (default, overall correlation,
%                       as mvpa_reg_cov_tuned_nested) or 'mse'.
%   **'nperm':**        permutations per scheme, default 0. Every permutation
%                       redoes the whole nested procedure (tuning included).
%   **'perm_schemes':** default {'two_level','within','between'}:
%                         two_level  shuffle trials within subjects AND swap
%                                    subject means -> null of overall r
%                         within     shuffle trials within subjects
%                                    -> null of within-subject r
%                         between    swap subject means, keep each subject's
%                                    trial deviations -> null of between-subject r
%                       With covariates the schemes permute the residuals of
%                       the outcome on the covariates (Freedman-Lane).
%   **'nboot':**        subject-resampling bootstrap of the voxel weights at
%                       the selected hyperparameter, default 0.
%   **'stab_k', 'stab_threshold':** stability selection from the bootstrap
%                       resamples: top-k voxels by |w| per resample (default
%                       min(2000, voxels)), 'stable' at frequency >= threshold
%                       (default 0.9). As mvpa_reg_cov_stability_from_boot.
%   **'seed':**         folds, default 20261222. 'perm_seed' and 'boot_seed'
%                       default to seed + 1 and seed + 2.
%   **'pm_full':**      also fit CanlabCore's @predictive_model ('lassopcr' /
%                       'pcr') on all data at the selected hyperparameter and
%                       report its agreement with this engine. Default false:
%                       it runs an SVD of the full trials x voxels matrix and,
%                       for lassopcr, the full LARS path.
%   **'trial_weights':** n x 1 non-negative counts for the ALL-DATA model only
%                       (default all 1). This is how the bootstrap weights a
%                       resample; exposed so the test can check that a count
%                       of 2 equals a duplicated trial. Not for analyses.
%   **'parallel':**     parfor over permutation columns and bootstrap
%                       resamples, default true (uses the current pool).
%   **'verbose':**      default true.
%
% :Outputs:
%   **out:** struct with
%     .yfit, .Yeval      cross-validated prediction and the outcome it is
%                        scored against (the in-fold residual when there are
%                        covariates)
%     .fold, .subj       outer fold and subject index per trial
%     .chosen, .best     hyperparameter per outer fold; median-index choice
%     .stats             r, r2, rmse (overall); r_within (back-transformed mean
%                        Fisher z of per-subject r), r_within_subj, t / p of
%                        the z across subjects; n_within / n_within_excluded
%                        (subjects with < 3 trials or a constant outcome or
%                        prediction have no r and are left out);
%                        r_between (subject means)
%     .perm.<scheme>     .null [nperm x 3: r, mean z within, r_between],
%                        .p for the scheme's own metric, .p_all [1 x 3]
%     .w, .intercept     voxel weights of the all-data model; prediction for
%                        new images x is intercept + x * w
%     .weight_obj        fmri_data holding w
%     .boot              .w_mean .w_ste .z .p (empirical, two-tailed, as
%                        @predictive_model/bootstrap) .p_wald .fdr_thr .nboot
%                        .frac_at_floor .collapsed .stability
%     .pm_full, .pm_agreement   (when 'pm_full')
%
% HOW IT WORKS, AND WHY IT IS FAST
% --------------------------------
% Everything is done in TRIAL space (n x n Gram matrix K = X X'), never in
% voxel space, so a fit costs an n_train x n_train eigendecomposition rather
% than an SVD of n_train x 100k voxels:
%
%   centring (and covariate residualization) of the images:  K -> M K M'
%   PCA:              eig(M K M') = V L V';  training scores S = V sqrt(L)
%   test scores:      S_te = (K_te,tr - C_te pinv(C_tr) K_tr,tr) M V / sqrt(L)
%
% PCA scores are ORTHOGONAL in the training set. For orthogonal predictors
% the lasso path is soft thresholding: variables enter in order of |corr with
% Y| and never leave. So CanlabCore's lasso-PCR at path step n
% (fit_lassopcr: lasso_rocha, then OLS on the selected components) is exactly
% "keep the n components with the largest |V' y|, OLS on those", and PCR at
% n components is "keep the first n". One projection z = V' y gives the whole
% grid, which is what makes nested CV with thousands of permutations
% affordable. Equivalence with @predictive_model's fit is checked by
% test_mvpa_st_predictive_model.m (weights and predictions) and, optionally,
% at run time ('pm_full').
%
% The eigendecompositions depend on the images only, so they are computed
% once per fold and reused for the observed outcome and every permutation.
% Folds (outer and inner) are fixed across permutations: the null is
% conditional on the partition.
%
% Voxel weights are recovered only for the all-data model and the bootstrap:
% w = X' alpha, with alpha an n-vector, computed in voxel chunks.
%
% NOT HERE (phase 2): a multilevel model separating within- and
% between-subject components (cf. CanlabCore mlpcr2 / mlpcr3).
%
% ..
%     2026-12-22  v1.0 (draft)  Lukas Van Oudenhove, with Claude
%     2026-12-22  v1.1  within-subject r: subjects without an r (constant
%                       outcome or prediction, < 3 trials) were clipped to
%                       r = 1 (z = 14.2) instead of left out, because min/max
%                       skip NaN; now left out and listed. Inflated z_within
%                       and shifted the within / two_level permutation nulls
%                       when such subjects exist (eBPT: 2 of 195 subjects)
%     Copyright (C) 2026 Lukas Van Oudenhove. GPLv3.
% ..

% ---- OPTIONS -------------------------------------------------------------
p = inputParser;
p.addParameter('algorithm', 'lassopcr', @(x) any(strcmpi(x, {'lassopcr','pcr'})));
p.addParameter('grid', [1:10, round(logspace(1, 3, 21))], @isnumeric);
p.addParameter('k', 10, @isscalar);
p.addParameter('inner_k', 4, @isscalar);
p.addParameter('strata', []);
p.addParameter('covariates', []);
p.addParameter('covariate_mode', 'both', @(x) any(strcmpi(x, {'both','Y'})));
p.addParameter('tune_metric', 'r', @(x) any(strcmpi(x, {'r','mse'})));
p.addParameter('nperm', 0, @isscalar);
p.addParameter('perm_schemes', {'two_level','within','between'}, @iscell);
p.addParameter('nboot', 0, @isscalar);
p.addParameter('seed', 20261222, @isscalar);
p.addParameter('perm_seed', [], @(x) isempty(x) || isscalar(x));
p.addParameter('boot_seed', [], @(x) isempty(x) || isscalar(x));
p.addParameter('stab_k', [], @(x) isempty(x) || isscalar(x));
p.addParameter('stab_threshold', 0.9, @isscalar);
p.addParameter('pm_full', false, @islogical);
p.addParameter('trial_weights', [], @(x) isempty(x) || (isnumeric(x) && all(x >= 0)));
p.addParameter('parallel', true, @islogical);
p.addParameter('verbose', true, @islogical);
p.parse(varargin{:});
o = p.Results;
o.algorithm = lower(char(o.algorithm));
if isempty(o.perm_seed), o.perm_seed = o.seed + 1; end
if isempty(o.boot_seed), o.boot_seed = o.seed + 2; end
o.grid = unique(round(o.grid(:)'));
if any(o.grid < 1), error('grid values must be >= 1.'); end
nw = 0; if o.parallel, nw = Inf; end
t0 = tic;

% ---- DATA ----------------------------------------------------------------
Y = double(dat.Y(:));
n = numel(Y);
if size(dat.dat, 2) ~= n, error('dat.dat has %d images, dat.Y %d values.', size(dat.dat, 2), n); end
if any(~isfinite(Y)), error('dat.Y has %d non-finite values; drop those trials first.', sum(~isfinite(Y))); end
[usubj, ~, sidx] = unique(local_ids(subj));
if numel(sidx) ~= n, error('subj has %d entries, Y has %d.', numel(sidx), n); end
nsubj = numel(usubj);

if isempty(o.strata)
    sstrat = ones(nsubj, 1);
else
    st = local_ids(o.strata);
    if numel(st) ~= n, error('strata has %d entries, Y has %d.', numel(st), n); end
    [~, ~, stn] = unique(st);
    sstrat = accumarray(sidx, stn, [], @(v) v(1));
    if any(accumarray(sidx, stn, [], @(v) numel(unique(v))) > 1)
        error('strata must be constant within subject.');
    end
end

Cy = [ones(n, 1), local_design(o.covariates, n)];       % intercept + covariates
hascov = size(Cy, 2) > 1;
if hascov && strcmpi(o.covariate_mode, 'both'), Cx = Cy; else, Cx = ones(n, 1); end

if o.verbose
    fprintf('\nmvpa_st_predictive_model: %s, %d trials, %d subjects, %d voxels\n', ...
        o.algorithm, n, nsubj, size(dat.dat, 1));
    if hascov
        fprintf('covariates: %d column(s), partialled out in-fold (%s)\n', size(Cy, 2) - 1, o.covariate_mode);
    end
end

K = local_gram(dat.dat);

% ---- FOLDS (subjects; balanced over strata) ----------------------------
rng(o.seed, 'twister');
sfold = local_subject_folds(sstrat, o.k);
fold = sfold(sidx);
inner = cell(o.k, 1);                     % inner fold per training trial
for kk = 1:o.k
    trs = find(sfold ~= kk);
    sinner = zeros(nsubj, 1);
    sinner(trs) = local_subject_folds(sstrat(trs), o.inner_k);
    inner{kk} = sinner(sidx(fold ~= kk));
end

% ---- OUTCOME COLUMNS: observed + permutations ---------------------------
Ycols = Y;
schemes = {};
if o.nperm > 0
    schemes = o.perm_schemes(:)';
    rng(o.perm_seed, 'twister');
    fitted = Cy * (pinv(Cy) * Y);         % Freedman-Lane: permute residuals
    e = Y - fitted;
    for s = 1:numel(schemes)
        Ycols = [Ycols, fitted + local_permute(e, sidx, schemes{s}, o.nperm)]; %#ok<AGROW>
    end
end
ncol = size(Ycols, 2);

% ---- NESTED CV, all outcome columns at once -----------------------------
pred_all = nan(n, ncol);                  % prediction, on the scoring scale
eval_all = nan(n, ncol);                  % what it is scored against
chosen_all = nan(o.k, ncol);
for kk = 1:o.k
    tr = find(fold ~= kk); te = find(fold == kk);
    F = local_prep(K, Cx, tr, te);        % outer eigendecomposition
    I = cell(o.inner_k, 1);               % inner eigendecompositions
    for j = 1:o.inner_k
        I{j} = local_prep(K, Cx, tr(inner{kk} ~= j), tr(inner{kk} == j));
    end
    gv = o.grid; alg = o.algorithm; tm = o.tune_metric; ik = o.inner_k; inn = inner{kk};
    Ytr = Ycols(tr, :); Yte = Ycols(te, :);
    Cytr = Cy(tr, :); Cyte = Cy(te, :);
    pk = nan(numel(te), ncol); ek = pk; ck = nan(1, ncol);
    parfor (c = 1:ncol, nw)
        % inner grid search on the training subjects only
        yin = Ytr(:, c);
        pin = nan(numel(yin), numel(gv)); ein = nan(numel(yin), 1);
        for j = 1:ik
            itr = inn ~= j; ite = inn == j;
            [pj, ej] = local_fit_predict(I{j}, yin(itr), Cytr(itr, :), yin(ite), Cytr(ite, :), gv, alg, hascov);
            pin(ite, :) = pj; ein(ite) = ej;
        end
        sc = local_score(pin, ein, tm);
        [~, bi] = max(sc);
        ck(c) = gv(bi);
        [pk(:, c), ek(:, c)] = local_fit_predict(F, Ytr(:, c), Cytr, Yte(:, c), Cyte, gv(bi), alg, hascov);
    end
    pred_all(te, :) = pk; eval_all(te, :) = ek; chosen_all(kk, :) = ck;
    if o.verbose
        fprintf('outer fold %2d/%d: %4d test trials, %d component(s) available, chosen %s = %d (%.0f s)\n', ...
            kk, o.k, numel(te), numel(F.sqrtL), local_hpname(o.algorithm), ck(1), toc(t0));
    end
end

% ---- PERFORMANCE -----------------------------------------------------------
out = struct();
out.options = o;
out.subj = usubj(sidx); out.subject_index = sidx; out.fold = fold;
out.yfit = pred_all(:, 1); out.Yeval = eval_all(:, 1);
out.chosen = chosen_all(:, 1);
[~, gi] = ismember(out.chosen, o.grid);
out.best = o.grid(round(median(gi)));     % median index, not mode (cf. C_best)
out.stats = local_metrics(out.yfit, out.Yeval, sidx);
if o.verbose
    s = out.stats;
    fprintf('\ncross-validated performance (%d folds over subjects)%s\n', o.k, local_tern(hascov, ', covariates partialled out', ''));
    fprintf('  overall:  r = %+.3f, R2 = %+.3f, RMSE = %.3f\n', s.r, s.r2, s.rmse);
    fprintf('  within:   r = %+.3f (mean Fisher z %.3f over %d subjects; t(%d) = %.2f, p = %.2g)\n', ...
        s.r_within, s.z_within, s.n_within, s.n_within - 1, s.t_within, s.p_within);
    if s.n_within_excluded > 0
        noR = usubj(isnan(s.r_within_subj));
        fprintf('            %d subject(s) without a within-subject r (< 3 trials, or constant outcome or prediction) left out: %s\n', ...
            s.n_within_excluded, strjoin(cellstr(string(noR(:)')), ', '));
    end
    fprintf('  between:  r = %+.3f (subject means, %d subjects)\n', s.r_between, nsubj);
    fprintf('  %s per outer fold: %s; all-data model uses %d\n', local_hpname(o.algorithm), mat2str(out.chosen'), out.best);
end

out.perm = struct();
for s = 1:numel(schemes)
    cols = 1 + (s - 1) * o.nperm + (1:o.nperm);
    null = nan(o.nperm, 3);
    for c = 1:o.nperm
        m = local_metrics(pred_all(:, cols(c)), eval_all(:, cols(c)), sidx);
        null(c, :) = [m.r, m.z_within, m.r_between];
    end
    obs = [out.stats.r, out.stats.z_within, out.stats.r_between];
    pall = (sum(null >= obs, 1) + 1) ./ (sum(~isnan(null), 1) + 1);
    target = find(strcmp(schemes{s}, {'two_level','within','between'}));
    out.perm.(schemes{s}) = struct('null', null, 'p_all', pall, 'p', pall(target), ...
        'metric', local_pick({'r overall','r within','r between'}, target), 'n', sum(~isnan(null(:, target))));
    if o.verbose
        fprintf('  permutation (%s, %d): %s p = %.4f (null mean %+.3f)\n', schemes{s}, o.nperm, ...
            out.perm.(schemes{s}).metric, pall(target), mean(null(:, target), 'omitnan'));
    end
end

% ---- ALL-DATA MODEL ---------------------------------------------------------
tw = o.trial_weights; if isempty(tw), tw = ones(n, 1); end
a = local_fit_alpha(K, Cx, Cy, Y, tw(:), out.best, o.algorithm);
out.w = local_xt_times(dat.dat, a);
mimg = local_xt_times(dat.dat, tw(:) / sum(tw));      % (weighted) mean image
out.intercept = (tw(:)' * Y) / sum(tw) - mimg' * out.w;
out.weight_obj = get_wh_image(dat, 1);          % one image in the data's space
out.weight_obj.dat = single(out.w);
out.weight_obj.image_names = 'mvpa_st_predictive_model weights';
out.weight_obj.fullpath = '';
out.weight_obj.Y = [];
if isprop(out.weight_obj, 'metadata_table'), out.weight_obj.metadata_table = table(); end
if o.verbose, fprintf('\nall-data model: %s = %d (%.0f s)\n', local_hpname(o.algorithm), out.best, toc(t0)); end

% ---- BOOTSTRAP (subjects) ---------------------------------------------------
out.boot = struct('nboot', 0);
if o.nboot > 0
    rng(o.boot_seed, 'twister');
    cnt = zeros(nsubj, o.nboot);
    for b = 1:o.nboot
        cnt(:, b) = accumarray(randi(nsubj, nsubj, 1), 1, [nsubj 1]);
    end
    A = zeros(n, o.nboot);
    best = out.best; alg = o.algorithm;
    parfor (b = 1:o.nboot, nw)
        A(:, b) = local_fit_alpha(K, Cx, Cy, Y, cnt(sidx, b), best, alg);
    end
    out.boot = local_boot_stats(dat.dat, A, o.stab_k, o.stab_threshold);
    if o.verbose
        fprintf('bootstrap (%d subject resamples): %d of %d voxels at FDR q < .05 (%.0f s)\n', ...
            o.nboot, sum(out.boot.p <= out.boot.fdr_thr), numel(out.boot.p), toc(t0));
    end
end

% ---- OPTIONAL CROSS-CHECK AGAINST @predictive_model --------------------------
if o.pm_full
    Xf = double(dat.dat)';
    yf = Y;
    if hascov
        Xf = Xf - Cx * (pinv(Cx) * Xf);
        yf = yf - Cy * (pinv(Cy) * yf);
    end
    hp = local_pick({'lasso_num', 'numcomponents'}, 1 + strcmp(o.algorithm, 'pcr'));
    pm = predictive_model('algorithm', o.algorithm, 'task', 'regression', 'modeloptions', {hp, out.best});
    pm = fit(pm, Xf, yf);
    wpm = pm.ml_model.w;
    out.pm_full = pm;
    out.pm_agreement = struct('corr_w', corr(wpm, out.w), ...
        'max_rel_diff', max(abs(wpm - out.w)) / max(abs(out.w)));
    if o.verbose
        fprintf('@predictive_model all-data fit: corr(w) = %.6f, max |dw| / max |w| = %.2g\n', ...
            out.pm_agreement.corr_w, out.pm_agreement.max_rel_diff);
    end
end
out.seconds = toc(t0);
end % main


% =========================================================================
function F = local_prep(K, Cx, tr, te)
% Eigendecomposition of the training Gram matrix after residualizing the
% images on Cx (intercept = centring), and the matching test scores.
Ctr = Cx(tr, :);
P = pinv(Ctr);                                   % q x ntr
M = eye(numel(tr)) - Ctr * P;                    % residual-forming, symmetric
Ktt = K(tr, tr);
Kr = M * Ktt * M; Kr = (Kr + Kr') / 2;
[V, L] = eig(Kr, 'vector');
[L, ord] = sort(L, 'descend'); V = V(:, ord);
keep = L > max(L) * 1e-10;
V = V(:, keep); L = L(keep);
F.V = V;
F.sqrtL = sqrt(L);
F.Ste = ((K(te, tr) - Cx(te, :) * P * Ktt) * M) * (V ./ F.sqrtL');   % test scores
end

function [pred, ev] = local_fit_predict(F, ytr, Cytr, yte, Cyte, grid, alg, hascov)
% Fit lasso-PCR / PCR on one training set (precomputed F) for every grid
% value; return test predictions (nte x numel(grid)) and the scoring target.
beta = pinv(Cytr) * ytr;
yr = ytr - Cytr * beta;                          % residual (centred) outcome
off = Cyte * beta;                               % training-model offset for the test trials
z = F.V' * yr;                                   % = S' y / sqrt(L); ranks the components
m = numel(z);
if strcmp(alg, 'lassopcr')
    [~, ord] = sort(abs(z), 'descend');
else
    ord = (1:m)';
end
g = min(grid, m);
gmax = max(g);
b = z(ord(1:gmax)) ./ F.sqrtL(ord(1:gmax));      % OLS coefficients on the scores
cp = cumsum(F.Ste(:, ord(1:gmax)) .* b', 2);
pred = cp(:, g);
if hascov
    ev = yte - off;                              % residual target
else
    pred = pred + off;                           % back on the outcome scale
    ev = yte;
end
end

function a = local_fit_alpha(K, Cx, Cy, y, c, nsel, alg)
% All-data (c = 1) or bootstrap (c = resampling counts) fit; returns alpha
% such that the voxel weights are w = X' * alpha. Counts are handled as
% weights on the unique trials, which is algebraically identical to fitting
% the duplicated rows (see the header of test_mvpa_st_predictive_model.m).
n = numel(y);
u = find(c > 0); cu = c(u); wh = sqrt(cu);
Cxu = Cx(u, :); Cyu = Cy(u, :);
Mx = eye(numel(u)) - Cxu * ((Cxu' * (cu .* Cxu)) \ (Cxu' .* cu'));   % weighted residualizer
yr = y(u) - Cyu * ((Cyu' * (cu .* Cyu)) \ (Cyu' * (cu .* y(u))));
G = wh .* (Mx * K(u, u) * Mx') .* wh'; G = (G + G') / 2;
[V, L] = eig(G, 'vector');
[L, ord] = sort(L, 'descend'); V = V(:, ord);
keep = L > max(L) * 1e-10; V = V(:, keep); L = L(keep);
z = V' * (wh .* yr);
if strcmp(alg, 'lassopcr')
    [~, o] = sort(abs(z), 'descend');
else
    o = (1:numel(z))';
end
sel = o(1:min(nsel, numel(z)));
au = Mx' * (wh .* (V(:, sel) * (z(sel) ./ L(sel))));
a = zeros(n, 1); a(u) = au;
end

function sc = local_score(pin, ein, tm)
if strcmp(tm, 'r')
    sc = corr(pin, ein)';
else
    sc = -mean((pin - ein).^2, 1);
end
sc(isnan(sc)) = -Inf;
end

function m = local_metrics(yfit, y, sidx)
m.r = corr(yfit, y);
m.r2 = 1 - sum((y - yfit).^2) / sum((y - mean(y)).^2);
m.rmse = sqrt(mean((y - yfit).^2));
ns = max(sidx);
rs = nan(ns, 1);
for s = 1:ns
    w = sidx == s;
    if sum(w) >= 3 && std(y(w)) > 0 && std(yfit(w)) > 0
        rs(s) = corr(yfit(w), y(w));
    end
end
% a subject with < 3 trials or a constant outcome or prediction has no r
% (NaN) and is left out. Clip only the defined r: min/max skip NaN, so
% clipping first would turn NaN into r = 1 (z = 14.2)
ok = ~isnan(rs);
zs = nan(ns, 1);
zs(ok) = atanh(max(min(rs(ok), 1 - 1e-12), -1 + 1e-12));
m.r_within_subj = rs;
m.n_within = sum(ok);
m.n_within_excluded = ns - sum(ok);
m.z_within = mean(zs(ok));
m.r_within = tanh(m.z_within);
[~, m.p_within, ~, st] = ttest(zs(ok));
m.t_within = st.tstat;
m.r_between = corr(accumarray(sidx, yfit, [], @mean), accumarray(sidx, y, [], @mean));
end

function Yp = local_permute(e, sidx, scheme, nperm)
n = numel(e); ns = max(sidx);
mu = accumarray(sidx, e, [], @mean);
dev = e - mu(sidx);
Yp = zeros(n, nperm);
for pp = 1:nperm
    d = dev;
    if any(strcmp(scheme, {'within','two_level'}))
        for s = 1:ns
            w = find(sidx == s);
            d(w) = dev(w(randperm(numel(w))));
        end
    end
    mm = mu;
    if any(strcmp(scheme, {'between','two_level'}))
        mm = mu(randperm(ns));
    end
    Yp(:, pp) = mm(sidx) + d;
end
if ~any(strcmp(scheme, {'within','between','two_level'}))
    error('unknown perm scheme ''%s''.', scheme);
end
end

function f = local_subject_folds(strata, k)
% Subjects of each stratum shuffled and dealt round-robin, continuing the
% deal across strata so fold sizes stay balanced.
f = zeros(numel(strata), 1);
start = 0;
for lev = unique(strata(:))'
    idx = find(strata == lev);
    idx = idx(randperm(numel(idx)));
    f(idx) = mod(start + (0:numel(idx)-1), k) + 1;
    start = start + numel(idx);
end
if numel(unique(f)) < k, error('fewer subjects than folds (%d).', k); end
end

function K = local_gram(D)
% K = X X' with X = D' (trials x voxels), accumulated over voxel chunks in
% double precision without copying the whole matrix.
n = size(D, 2); K = zeros(n);
ch = 20000;
for v = 1:ch:size(D, 1)
    Xc = double(D(v:min(v + ch - 1, end), :));
    K = K + Xc' * Xc;
end
K = (K + K') / 2;
end

function w = local_xt_times(D, a)
% w = X' * a = D * a, chunked over voxels
w = zeros(size(D, 1), size(a, 2));
ch = 20000;
for v = 1:ch:size(D, 1)
    r = v:min(v + ch - 1, size(D, 1));
    w(r, :) = double(D(r, :)) * a;
end
end

function B = local_boot_stats(D, A, stab_k, stab_thr)
% Bootstrap weight statistics with the conventions of
% @predictive_model/bootstrap (empirical two-tailed p, FDR on it), plus
% stability selection derived from the same resamples, as
% mvpa_reg_cov_stability_from_boot does (top-k by |w| per resample).
% Processed in batches of resamples: W = X' A for all voxels at once.
nv = size(D, 1); nb = size(A, 2);
s1 = zeros(nv, 1); s2 = zeros(nv, 1); npos = zeros(nv, 1); nneg = zeros(nv, 1); nsel = zeros(nv, 1);
if isempty(stab_k), stab_k = min(2000, nv); end
bs = max(1, floor(2e8 / (8 * nv)));                  % ~200 MB per batch
for b = 1:bs:nb
    W = local_xt_times(D, A(:, b:min(b + bs - 1, nb)));
    s1 = s1 + sum(W, 2); s2 = s2 + sum(W.^2, 2);
    npos = npos + sum(W > 0, 2); nneg = nneg + sum(W < 0, 2);
    [~, ix] = maxk(abs(W), stab_k, 1);
    nsel = nsel + accumarray(ix(:), 1, [nv 1]);
end
B.w_mean = s1 / nb;
B.w_ste = sqrt(max(s2 - nb * B.w_mean.^2, 0) / (nb - 1));
ste_safe = max(B.w_ste, max(eps('single'), 1e-6 * abs(B.w_mean)));
B.z = B.w_mean ./ ste_safe;
B.p_wald = max(2 * (1 - normcdf(abs(B.z))), eps);
B.p = min(2 * (min(npos, nneg) + 1) ./ (nb + 1), 1);
B.fdr_thr = FDR(B.p, 0.05);
if isempty(B.fdr_thr), B.fdr_thr = -Inf; end
B.nboot = nb;
B.p_floor = 2 / (nb + 1);
B.frac_at_floor = mean(B.p <= B.p_floor * (1 + 1e-12));
B.collapsed = B.frac_at_floor > 0.5;               % c2a's criterion for 'auto' stability selection
B.stability = struct('selection_freq', nsel / nb, 'k', stab_k, 'threshold', stab_thr, ...
    'stable', nsel / nb >= stab_thr, 'n_stable', sum(nsel / nb >= stab_thr), 'valid_boots', nb);
end

function C = local_design(cv, n)
% numeric matrix -> as is; table -> numeric columns as is, others as dummies
% (first level dropped, the intercept is added by the caller)
if isempty(cv), C = zeros(n, 0); return; end
if ~istable(cv)
    if isnumeric(cv) || islogical(cv), C = double(cv); else, cv = table(cv); end
end
if istable(cv)
    C = zeros(n, 0);
    for v = 1:width(cv)
        x = cv.(v);
        if isnumeric(x) || islogical(x)
            C = [C, double(x)]; %#ok<AGROW>
        else
            d = dummyvar(categorical(x));
            C = [C, d(:, 2:end)]; %#ok<AGROW>
        end
    end
end
if size(C, 1) ~= n, error('covariates have %d rows, Y has %d.', size(C, 1), n); end
C = C - mean(C, 1);
end

function ids = local_ids(x)
if iscategorical(x) || isstring(x), ids = cellstr(x(:)); elseif iscell(x), ids = x(:); else, ids = x(:); end
end

function s = local_hpname(alg)
s = local_pick({'lasso_num', 'numcomponents'}, 1 + strcmp(alg, 'pcr'));
end

function v = local_pick(c, i)
v = c{i};
end

function v = local_tern(t, a, b)
if t, v = a; else, v = b; end
end
