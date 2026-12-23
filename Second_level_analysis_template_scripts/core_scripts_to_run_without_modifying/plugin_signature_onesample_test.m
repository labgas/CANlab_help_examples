function st = plugin_signature_onesample_test(y, covmat)
%
% st = plugin_signature_onesample_test(y, covmat)
%
% The test d_signature_responses_generic (v2.0) runs per signature and
% condition/contrast. y: responses (NaN allowed). covmat: [] or subjects x
% covariates. Returns n, mean, sd, t, df, p, dz (one-sample t-test against 0)
% and, with covariates, mean_adj, t_adj, df_adj, p_adj: the intercept of
% y ~ 1 + covariates, covariates mean-centred (constant columns dropped), so
% the estimate is the mean response at the average covariate value. This is
% what barplot_columns(..., 'covs', cov, 'wh_reg', 0) tests. y_adj: y with
% the covariate effects removed.
%
% A separate file, not a local function of d: in R2021a publish() moves the
% output of a cell that calls a script-local function to the end of the report.
%
% See also: d_signature_responses_generic, plugin_signature_family_correct
y = double(y(:));
st = struct('n', sum(~isnan(y)), 'mean', mean(y, 'omitnan'), 'sd', std(y, 'omitnan'), ...
            't', NaN, 'df', NaN, 'p', NaN, 'dz', NaN, ...
            'mean_adj', NaN, 't_adj', NaN, 'df_adj', NaN, 'p_adj', NaN, 'y_adj', []);
if st.n < 2, return, end
[~, p, ~, s] = ttest(y);
st.t = s.tstat; st.df = s.df; st.p = p; st.dz = st.mean / st.sd;

if isempty(covmat), return, end
ok = ~isnan(y) & all(~isnan(covmat), 2);
yy = y(ok);
Xc = covmat(ok, :) - mean(covmat(ok, :), 1);
Xc = Xc(:, std(Xc, 0, 1) > 0);                 % drop constant columns (e.g. one group only)
X  = [ones(numel(yy), 1) Xc];
dfe = numel(yy) - size(X, 2);
if dfe < 1, return, end
b  = X \ yy;
r  = yy - X * b;
covb = (r' * r) / dfe * ((X' * X) \ eye(size(X, 2)));
st.mean_adj = b(1);
st.t_adj    = b(1) / sqrt(covb(1, 1));
st.df_adj   = dfe;
st.p_adj    = 2 * tcdf(-abs(st.t_adj), dfe);
st.y_adj    = yy - Xc * b(2:end);
end

