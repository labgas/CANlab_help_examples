function out = mvpa_reg_cov_tuned_nested(mvpa_dat, fold_labels, strata, varargin)
% mvpa_reg_cov_tuned_nested  Nested CV for MVPA-on-covariate, structure-aware.
%
% Implements the nesting pattern CanlabCore's own tutorials teach
% (docs/markdown_tutorials/.../part3, "Nested cross-validation (the honest
% estimate)"), which @predictive_model does NOT do for you:
%
%   outer folds  -> for each: grid_search on the TRAINING rows only, using an
%                   inner splitter built under the SAME structural constraints
%                   -> fit at the chosen hyperparameter -> predict the untouched
%                   outer test fold.
%
% :Usage:
% ::
%     out = mvpa_reg_cov_tuned_nested(mvpa_dat, fold_labels, strata);
%     out = mvpa_reg_cov_tuned_nested(mvpa_dat, fold_labels, strata, ...
%               'algorithm','lassopcr', 'grid', struct('lasso_num',1:12), ...
%               'inner_k', 4, 'nperm', 1000, 'seed', 20260923);
%
% :Inputs:
%   **mvpa_dat:**    fmri_data; .dat voxels x subjects, .Y the outcome.
%   **fold_labels:** n x 1 OUTER fold ids.
%   **strata:**      n x 1 stratification key (e.g. num_center). The inner
%                    folds are rebuilt from the TRAINING SUBSET of this, which
%                    is the whole point - see WHY THIS EXISTS.
%
% :Optional Inputs:
%   **'algorithm':** default 'lassopcr'. See WHICH ALGORITHMS WORK HERE below -
%                    NOT every @predictive_model algorithm can be used, and the
%                    grid field name has to match the one you pick.
%   **'grid':**      struct of hyperparameter vectors. Default
%                    struct('lasso_num', 1:12) - the PATH STEP, which is what
%                    the tutorials tune, NOT 'estimateparam'.
%   **'inner_k':**   inner fold count, default 4. Chosen INDEPENDENTLY of the
%                    outer count on purpose.
%   **'nperm':**     permutations of the whole nested procedure (0 = skip).
%   **'seed':**      RNG seed.
%
% :Outputs:
%   **out:** struct with .yfit, .r, .r2, .rmse, .chosen (per outer fold),
%            .perm (.p, .null_r, .n), .pm_full (model refit on all data).
%
% WHY THIS EXISTS
% ---------------
% @predictive_model can tune lasso-PCR two ways, and both are unsatisfactory
% for a structured design:
%
%   'estimateparam'  runs an INTERNAL nested CV whose folds are a deterministic
%                    round-robin over ROW INDEX (fit_lassopcr:
%                    cv_assignment = mod(0:n-1,5)'+1). That ignores grouping and
%                    stratification entirely. Under exchangeable rows it is
%                    valid; with grouped data it splits a dependent cluster
%                    across inner folds and leaks; with stratified outer folds
%                    it selects lambda under a different sampling model than the
%                    one being estimated. The function accepts a cv_assignment
%                    argument that would fix this, but NOTHING ever supplies it
%                    - fit.m calls it with three arguments.
%
%   grid_search      does not nest itself; its own documentation says nested CV
%                    is "not yet automated". Wrapping it is left to the caller,
%                    which is what this function does.
%
% Legacy fmri_data/predict takes a third route: it reuses the OUTER partition
% as the inner one (predict.m: options.cv_assignment = cv_assignment). That is
% structure-aware by construction but welds inner k to outer k - degenerate at
% outer k = 2 - and makes the inner partitions near-identical across outer
% folds, so the selected lambdas are strongly dependent.
%
% This function takes the third option: rebuild the inner folds under the SAME
% constraints as the outer ones, with inner k free. Strata are re-derived from
% the training subset each time, so nothing has to be sliced by hand.
%
% WHICH ALGORITHMS WORK HERE
% --------------------------
% The algorithm name is passed straight to predictive_model with
% 'task','regression', so the candidates are its regression algorithms. Two
% requirements narrow that list, and neither is enforced by the class:
%
%   1. IT MUST EXPOSE ONE WEIGHT PER FEATURE. This function ends by building a
%      weight map from the full-data refit, which needs a coefficient per voxel.
%      Measured on 40 x 200 synthetic data (p = 200 features):
%
%        pcr / lassopcr / ridge / lasso / linear_svr / svr  ->  [200 1]   usable
%        tree_regressor / rf_regressor / nnet_regressor     ->  [0 0]     empty
%        gp                                                 ->  [1 1]     WRONG
%
%      The first three of those failures are honest: extract_weights finds no
%      Beta and weight_map_object errors (NoWeights). gp is the nastier one -
%      RegressionGP HAS a Beta, but it holds the EXPLICIT BASIS coefficients
%      (one value under the default Constant basis, measured at -0.5814), not
%      per-feature weights. extract_weights takes it anyway, so the result is
%      non-empty and WRONG rather than absent. Either way the failure lands
%      AFTER the whole nested CV has run, so the guard below refuses all four up
%      front.
%   2. THE GRID FIELD MUST BE A HYPERPARAMETER THAT ALGORITHM ACCEPTS, under
%      exactly that name. modeloptions is built as {gridfieldname, value}.
%
% WORKS (tunable, and produces a weight map):
%
%   algorithm        grid field to use        notes
%   ---------------  ----------------------   ------------------------------------
%   lassopcr         lasso_num                THE DEFAULT, and the only one
%                                             exercised on real data so far
%                                             (proj_discoverie model_2k)
%   pcr              numcomponents            NOT lasso_num - see the trap below
%   linear_svr       Lambda                   fitrlinear
%   lasso            Lambda                   fitrlinear, Regularization lasso
%   ridge            Lambda                   fitrlinear, Regularization ridge
%   svr              BoxConstraint, Epsilon   fitrsvm; KEEP the default linear
%                    or KernelScale           kernel, or there are no Beta
%                                             weights and (1) fails
%
% DOES NOT WORK, and the guard below refuses them: tree_regressor,
% rf_regressor, nnet_regressor, gp. All four are legitimate regressors that this
% function cannot serve, because none exposes one coefficient per voxel to map
% onto the brain (see the measurements above). Nothing is wrong with them - there
% is just no weight map, and so nothing for c2a to bootstrap either. If you want
% a non-linear regressor here, the honest route is a permutation test on
% prediction accuracy with no weight map at all, which this function does not do.
%
% Classification algorithms (svm, logistic, lda, ...) are not candidates at all:
% 'task' is hardcoded to regression here, and domvpa_reg_cov predicts a
% CONTINUOUS covariate. Use prep_3c / c2 to classify groups.
%
% THE TRAP, and why the guard checks the grid name for the two PCA estimators.
% fit_pcr and fit_lassopcr read their options BY NAME via
% predictive_model.opt_value and IGNORE everything else. So 'pcr' with the
% default grid struct('lasso_num', 1:12) fits the IDENTICAL model at all twelve
% grid points, scores them identically, and reports lasso_num = 1 as "chosen" -
% no error, no warning, and no tuning whatsoever. The registry algorithms are
% safe from this, because MATLAB's fit*() functions reject an unknown parameter
% name outright.
%
% ONLY THE FIRST FIELD OF THE GRID IS USED (see local_nested). A grid with two
% fields silently tunes one of them; the guard below warns.
%
% NOT USED HERE, DELIBERATELY: select_features. It is applied to the FULL data
% and carried via omitted_features, so calling it before a cross-validation
% leaks the outcome into feature selection. Any feature selection must happen
% inside the fold loop below.
%
% ..
%     2026-12-15: the full-data refit (out.pm_full, which c2a bootstraps) now
%     carries use_parallel = true and random_state = seed. Since CanlabCore
%     b531ca83 @predictive_model's bootstrap runs parfor only when use_parallel
%     is set, and a seeded bootstrap is reproducible; before it, a seeded object
%     made every resample identical, so a seed requires that commit (checked by
%     mvpa_reg_cov_require_resampling_fix). The fit itself is unchanged
%     (verified identical weights on model_2k).
%
%     Copyright (C) 2026 Lukas Van Oudenhove. GPLv3.
% ..

p = inputParser;
p.addParameter('algorithm', 'lassopcr', @(x) ischar(x) || isstring(x));
p.addParameter('grid',      struct('lasso_num', 1:12), @isstruct);
p.addParameter('inner_k',   4,  @isscalar);
p.addParameter('nperm',     0,  @isscalar);
p.addParameter('seed',      [], @(x) isempty(x) || isscalar(x));
p.addParameter('verbose',   true, @islogical);
p.parse(varargin{:});
o = p.Results;

% ---- ALGORITHM / GRID COMPATIBILITY, CHECKED BEFORE ANY FITTING ----------
% Both failures below are otherwise expensive or silent: a weightless algorithm
% errors only at the final refit, after every outer fold has been fitted, and a
% mismatched grid name on a PCA estimator never errors at all.
alg_tn = lower(char(o.algorithm));
no_weights = {'tree_regressor','rf_regressor','nnet_regressor','gp'};
if ismember(alg_tn, no_weights)
    if isequal(alg_tn, 'gp')
        extra = [' RegressionGP does expose a Beta, but it holds the EXPLICIT BASIS ' ...
                 'coefficients - one value under the default Constant basis - not one ' ...
                 'weight per voxel, so the map would be wrong rather than absent.'];
    else
        extra = '';
    end
    error(['algorithm ''%s'' does not expose one weight per feature, so this function ' ...
           'cannot build a weight map from it and the failure would land after the whole ' ...
           'nested CV had run.%s Use lassopcr (default), pcr, linear_svr, lasso, ridge ' ...
           'or svr - see WHICH ALGORITHMS WORK HERE in the header.'], alg_tn, extra);
end
gnames_tn = fieldnames(o.grid);
if numel(gnames_tn) > 1
    warning('mvpa_reg_cov_tuned_nested:GridFirstFieldOnly', ...
        ['grid has %d fields (%s) but ONLY THE FIRST (%s) is tuned. Pass one ' ...
         'hyperparameter at a time.'], numel(gnames_tn), ...
         strjoin(gnames_tn', ', '), gnames_tn{1});
end
% The two PCA estimators read their option by name and ignore anything else, so
% a wrong name here means twelve identical fits and no tuning. Check it.
pca_tunable = struct('lassopcr', {{'lasso_num'}}, 'pcr', {{'numcomponents'}});
if isfield(pca_tunable, alg_tn) && ~ismember(gnames_tn{1}, pca_tunable.(alg_tn))
    error(['algorithm ''%s'' tunes on %s, but the grid names ''%s''. fit_%s reads its ' ...
           'options BY NAME and ignores the rest, so this would fit the IDENTICAL model ' ...
           'at every grid point and report no error - tuning nothing. Set grid = ' ...
           'struct(''%s'', <values>).'], alg_tn, ...
           strjoin(pca_tunable.(alg_tn), ' or '), gnames_tn{1}, alg_tn, ...
           pca_tunable.(alg_tn){1});
end

X = double(mvpa_dat.dat)';
Y = mvpa_dat.Y(:);
n = numel(Y);
if numel(fold_labels) ~= n, error('fold_labels has %d entries, Y has %d.', numel(fold_labels), n); end
if numel(strata)      ~= n, error('strata has %d entries, Y has %d.',      numel(strata), n);      end
if ~isempty(o.seed), rng(o.seed, 'twister'); end

out = local_nested(X, Y, fold_labels, strata, o);

if o.verbose
    fprintf('\nnested CV (%s, tuned on %s): r = %+.4f, R2 = %+.4f, RMSE = %.4f\n', ...
        char(o.algorithm), strjoin(fieldnames(o.grid)', ', '), out.r, out.r2, out.rmse);
    fprintf('hyperparameter chosen per outer fold: %s\n', mat2str(out.chosen(:)'));
    if numel(unique(out.chosen)) > 1
        fprintf(['  NOTE it varies across folds, so "the best value" is itself\n' ...
                 '  uncertain - the tutorials make the same point.\n']);
    end
end

% ---- permutation null over the WHOLE nested procedure -------------------
% Permuting inside the nesting is the only honest null: the tuning is part of
% the procedure being tested, so it has to be redone on every permutation.
% This is why @predictive_model's permutation_test cannot be used here - it
% calls crossval internally and cannot wrap a tuned model.
out.perm = struct('n', 0, 'p', NaN, 'null_r', []);
if o.nperm > 0
    if o.verbose
        fprintf('\npermuting the whole nested procedure %d time(s)\n', o.nperm);
    end
    nullr = nan(o.nperm, 1);
    permidx = zeros(n, o.nperm);
    for pp = 1:o.nperm, permidx(:,pp) = randperm(n)'; end
    parfor pp = 1:o.nperm
        try
            op = o; op.nperm = 0; op.verbose = false;
            rp = local_nested(X, Y(permidx(:,pp)), fold_labels, strata, op);
            nullr(pp) = rp.r;
        catch
            nullr(pp) = NaN;
        end
    end
    nv = nullr(~isnan(nullr));
    out.perm = struct('n', numel(nv), 'p', (sum(nv >= out.r) + 1) / (numel(nv) + 1), ...
                      'null_r', nv, 'n_failed', sum(isnan(nullr)));
    if o.verbose
        fprintf('null: n = %d, mean %+.4f, sd %.4f ; p = %.4f\n', ...
            numel(nv), mean(nv), std(nv), out.perm.p);
        % THE NULL OF A CROSS-VALIDATED r IS NOT CENTRED AT ZERO. Under the
        % null the model still fits training noise that does not generalise, so
        % held-out predictions are mildly ANTI-correlated with Y and the null
        % mean sits slightly negative. A small negative mean is therefore the
        % expected, healthy result - it is a POSITIVE mean, or a large negative
        % one, that indicates a broken fold structure. Flagging |mean| > 0.10
        % would fire on every correct run (measured: -0.067 on model_2k).
        if mean(nv) > 0.02
            fprintf(['WARNING: null mean is POSITIVE (%+.4f). A cross-validated null\n' ...
                     '         should sit at or just below zero; a positive mean means\n' ...
                     '         fold membership is carrying signal. Check the folds.\n'], mean(nv));
        elseif mean(nv) < -0.20
            fprintf(['WARNING: null mean is strongly negative (%+.4f) - more than\n' ...
                     '         optimism alone explains. Check the fold structure.\n'], mean(nv));
        end
    end
end

% full-data refit at the modal hyperparameter, for the weight map
% use_parallel and random_state are set because c2a BOOTSTRAPS this object.
% Since CanlabCore b531ca83, @predictive_model's bootstrap / permutation_test
% run parfor only when use_parallel is set (serial otherwise), and draw each
% resample from a substream seeded by random_state, so a seeded bootstrap is
% reproducible and identical in serial and parallel runs. Before that commit a
% seeded object made every resample identical, hence the version check.
best = mode(out.chosen);
pmf_args = {'algorithm', char(o.algorithm), 'task', 'regression', ...
            'modeloptions', local_opts(o.grid, best), 'use_parallel', true};
if ~isempty(o.seed)
    mvpa_reg_cov_require_resampling_fix('tuned_nested full-data refit');
    pmf_args = [pmf_args, {'random_state', o.seed}];
end
pmf  = predictive_model(pmf_args{:});
out.pm_full = weight_map_object(fit(pmf, X, Y), mvpa_dat);
out.best_overall = best;

end % main


function res = local_nested(X, Y, fold_labels, strata, o)
% One full outer CV, with an inner grid search per outer training set.
ufold  = unique(fold_labels(:))';
yfit   = nan(numel(Y), 1);
chosen = nan(numel(ufold), 1);
gname  = fieldnames(o.grid); gname = gname{1};
gvals  = o.grid.(gname);

for k = 1:numel(ufold)
    te = fold_labels(:) == ufold(k);
    tr = ~te;

    % INNER folds rebuilt from the TRAINING subset's own strata, under the same
    % constraint as the outer split. This is the step the class's round-robin
    % skips and the reason this function exists.
    inner = local_stratified_folds(strata(tr), o.inner_k);

    % grid search on training rows only
    sc = nan(numel(gvals), 1);
    Xtr = X(tr,:); Ytr = Y(tr);
    for g = 1:numel(gvals)
        yf_in = nan(numel(Ytr), 1);
        for j = unique(inner(:))'
            ite = inner == j; itr = ~ite;
            m = predictive_model('algorithm', char(o.algorithm), 'task', 'regression', ...
                                 'modeloptions', local_opts(o.grid, gvals(g)));
            m = fit(m, Xtr(itr,:), Ytr(itr));
            yf_in(ite) = predict(m, Xtr(ite,:));
        end
        sc(g) = corr(yf_in, Ytr);
    end
    [~, bi]   = max(sc);
    chosen(k) = gvals(bi);

    m = predictive_model('algorithm', char(o.algorithm), 'task', 'regression', ...
                         'modeloptions', local_opts(o.grid, gvals(bi)));
    m = fit(m, Xtr, Ytr);
    yfit(te) = predict(m, X(te,:));
end

sse = sum((Y - yfit).^2); sst = sum((Y - mean(Y)).^2);
res = struct('yfit', yfit, 'chosen', chosen, 'r', corr(yfit, Y), ...
             'r2', 1 - sse/sst, 'rmse', sqrt(sse/numel(Y)));
end


function f = local_stratified_folds(strata, k)
% Stratified k-fold over an arbitrary key: each stratum is dealt round-robin
% across folds, so every fold gets a proportional share of every level.
s = string(strata(:));
f = zeros(numel(s), 1);
for lev = unique(s)'
    idx = find(s == lev);
    idx = idx(randperm(numel(idx)));
    f(idx) = mod(0:numel(idx)-1, k) + 1;
end
end


function c = local_opts(grid, val)
gname = fieldnames(grid); gname = gname{1};
c = {gname, val};
end
