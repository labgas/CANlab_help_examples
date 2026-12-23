% test_mvpa_st_predictive_model  Equivalence and timing checks for mvpa_st_predictive_model.
%
% Compares the Gram-space engine with CanlabCore's @predictive_model on real
% single-trial data (the 24-subject prep_3f test object):
%   T1  lassopcr, fixed lasso_num: all-data weights and cross-validated
%       predictions vs predictive_model fit / predict per fold
%   T2  pcr, fixed numcomponents: same
%   T3  covariates (condition) partialled out in-fold, voxel-space reference
%   T4  trial_weights (bootstrap counts) == duplicated trials
%   T5  tuned nested CV with permutations and bootstrap: timing, null means
%   T6  a subject with a constant outcome is left out of the within-subject
%       mean z and the within / two_level nulls (regression test, v1.1)
%
% Why T4 matters: the bootstrap resamples subjects with replacement, and the
% engine handles a subject drawn c times as weight c on its trials instead of
% duplicating rows: eig(W^1/2 Mw K Mw' W^1/2) has the nonzero spectrum of the
% duplicated Gram matrix, with Mw the weighted residualizer.

% USAGE: set test_object_file to a prep_3f v4.0 object (.mat with fmri_dat),
% then run this script. A subset of ~25 subjects keeps it to a few minutes;
% validated 2026-12-22 on a 24-subject subset of eBPT model 2 (VALIDATION.md).
%   test_object_file = '/data/proj_xxx/secondlevel/model_x/results/single_trial_fmri_data_st_object_<outcome>_.mat';
%   test_mvpa_st_predictive_model

if ~exist('test_object_file', 'var') || isempty(test_object_file)
    error('Set test_object_file to a prep_3f v4.0 single-trial object first (see the header).');
end
load(test_object_file, 'fmri_dat');
dat = fmri_dat;
md = dat.metadata_table;
subj = cellstr(string(md.subject));
cond = categorical(string(md.condition));
X = double(dat.dat)';
Y = double(dat.Y(:));
fprintf('\nTEST DATA: %d trials, %d subjects, %d voxels\n', numel(Y), numel(unique(subj)), size(X, 2));

tol = 1e-6;
nfail = 0;
common = {'k', 4, 'nperm', 0, 'nboot', 0, 'parallel', false, 'verbose', false, 'seed', 1};

% ---- T1 / T2 ---------------------------------------------------------------
for alg = {'lassopcr', 'pcr'}
    hp = 'lasso_num'; if strcmp(alg{1}, 'pcr'), hp = 'numcomponents'; end
    for nsel = [1 5 20 100]
        o = mvpa_st_predictive_model(dat, subj, 'algorithm', alg{1}, 'grid', nsel, common{:});
        pm = fit(predictive_model('algorithm', alg{1}, 'task', 'regression', 'modeloptions', {hp, nsel}), X, Y);
        dw = max(abs(pm.ml_model.w - o.w)) / max(abs(pm.ml_model.w));
        di = abs(pm.ml_model.intercept - o.intercept) / std(Y);
        yref = nan(size(Y));
        for kk = unique(o.fold)'
            tr = o.fold ~= kk; te = ~tr;
            m = fit(predictive_model('algorithm', alg{1}, 'task', 'regression', 'modeloptions', {hp, nsel}), X(tr, :), Y(tr));
            yref(te) = predict(m, X(te, :));
        end
        dy = max(abs(yref - o.yfit)) / std(Y);
        ok = dw < tol && di < tol && dy < tol;
        nfail = nfail + ~ok;
        fprintf('T%d %-8s %-13s = %3d: weights %.1e, intercept %.1e, CV predictions %.1e  %s\n', ...
            1 + strcmp(alg{1}, 'pcr'), alg{1}, hp, nsel, dw, di, dy, local_ok(ok));
    end
end

% ---- T3 covariates ------------------------------------------------------------
nsel = 20;
o = mvpa_st_predictive_model(dat, subj, 'grid', nsel, 'covariates', table(cond), common{:});
D = dummyvar(cond); C = [ones(numel(Y), 1), D(:, 2:end)];
pref = nan(size(Y)); eref = nan(size(Y));
for kk = unique(o.fold)'
    tr = o.fold ~= kk; te = ~tr;
    Bx = pinv(C(tr, :)) * X(tr, :); by = pinv(C(tr, :)) * Y(tr);
    m = fit(predictive_model('algorithm', 'lassopcr', 'task', 'regression', 'modeloptions', {'lasso_num', nsel}), ...
        X(tr, :) - C(tr, :) * Bx, Y(tr) - C(tr, :) * by);
    pref(te) = predict(m, X(te, :) - C(te, :) * Bx);
    eref(te) = Y(te) - C(te, :) * by;
end
dy = max(abs(pref - o.yfit)) / std(Y); de = max(abs(eref - o.Yeval)) / std(Y);
ok = dy < tol && de < tol; nfail = nfail + ~ok;
fprintf('T3 covariates (condition), lasso_num = %d: CV predictions %.1e, residual target %.1e  %s\n', nsel, dy, de, local_ok(ok));

% ---- T4 trial weights == duplicated trials ----------------------------------------
rng(5);
[us, ~, si] = unique(subj);
cs = randi([0 3], numel(us), 1); cs(1) = 2;           % subject counts, as in a bootstrap
c = cs(si);
for alg = {'lassopcr', 'pcr'}
    ow = mvpa_st_predictive_model(dat, subj, 'algorithm', alg{1}, 'grid', 20, 'trial_weights', c, 'covariates', table(cond), common{:});
    idx = repelem((1:numel(Y))', c);
    dd = dat; dd.dat = dat.dat(:, idx); dd.Y = Y(idx); dd.removed_images = false(numel(idx), 1);
    if isprop(dd, 'metadata_table'), dd.metadata_table = dd.metadata_table(idx, :); end
    dsub = strcat(subj(idx), '_', string(1:numel(idx))');   % ids only needed for folds
    od = mvpa_st_predictive_model(dd, cellstr(dsub), 'algorithm', alg{1}, 'grid', 20, 'covariates', table(cond(idx)), common{:});
    dw = max(abs(od.w - ow.w)) / max(abs(od.w));
    di = abs(od.intercept - ow.intercept) / std(Y);
    ok = dw < tol && di < tol; nfail = nfail + ~ok;
    fprintf('T4 %-8s counts 0-3 per subject vs duplicated trials: weights %.1e, intercept %.1e  %s\n', alg{1}, dw, di, local_ok(ok));
end

% ---- T5 tuned run with permutations and bootstrap -----------------------------------
grp = string(md.group);
for cv = {{}, {'covariates', table(cond)}}
    t = tic;
    o5 = mvpa_st_predictive_model(dat, subj, 'strata', grp, 'k', 10, 'nperm', 200, 'nboot', 200, ...
        'pm_full', true, 'parallel', true, cv{1}{:});
    fprintf('T5 %s: %.0f s; null means two_level r %+.3f, within z %+.3f, between r %+.3f; pm agreement %.1e\n', ...
        local_tern(isempty(cv{1}), 'no covariates', 'condition partialled'), toc(t), ...
        mean(o5.perm.two_level.null(:, 1)), mean(o5.perm.within.null(:, 2)), mean(o5.perm.between.null(:, 3)), ...
        o5.pm_agreement.max_rel_diff);
    fprintf('   bootstrap: %.1f%% of voxels at the p floor, %d at FDR q < .05; stability: %d voxels at freq >= %.2f\n', ...
        100 * o5.boot.frac_at_floor, sum(o5.boot.p <= o5.boot.fdr_thr), o5.boot.stability.n_stable, o5.boot.stability.threshold);
end

% ---- T6 subject with a constant outcome -------------------------------------------
% its within-subject r is undefined: it must be left out of the mean z and of
% every within / two_level null (v1.0 clipped it to r = 1, z = 14.2)
d6 = dat; y6 = Y; [us6, ~, si6] = unique(subj);
y6(si6 == 1) = 0; d6.Y = y6;
o6 = mvpa_st_predictive_model(d6, subj, 'grid', 20, 'nperm', 50, 'perm_schemes', {'within', 'two_level'}, ...
    'k', 4, 'nboot', 0, 'parallel', false, 'verbose', false, 'seed', 1);
r6 = o6.stats.r_within_subj; okr = ~isnan(r6);
dz = abs(o6.stats.z_within - mean(atanh(r6(okr))));
nullz = [o6.perm.within.null(:, 2); o6.perm.two_level.null(:, 2)];
ok = isnan(r6(1)) && o6.stats.n_within == numel(us6) - 1 && o6.stats.n_within_excluded == 1 && ...
    dz < 1e-12 && all(isfinite(nullz)) && max(abs(nullz)) < 1;
nfail = nfail + ~ok;
fprintf('T6 constant-outcome subject (%s): n_within %d of %d, z_within vs mean of defined z %.1e, null mean z %+.3f, max |null z| %.2f  %s\n', ...
    us6{1}, o6.stats.n_within, numel(us6), dz, mean(nullz), max(abs(nullz)), local_ok(ok));

fprintf('\n%s: %d failed equivalence check(s)\n', local_tern(nfail == 0, 'ALL PASSED', 'FAILURES'), nfail);
if nfail > 0, error('test_mvpa_st_predictive_model: %d failure(s)', nfail); end

function s = local_ok(ok)
if ok, s = 'OK'; else, s = '<<< FAIL'; end
end

function v = local_tern(t, a, b)
if t, v = a; else, v = b; end
end
