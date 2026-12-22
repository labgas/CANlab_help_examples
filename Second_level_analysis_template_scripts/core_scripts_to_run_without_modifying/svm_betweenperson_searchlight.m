function sl = svm_betweenperson_searchlight(cat_obj, varargin)
% svm_betweenperson_searchlight  Between-person searchlight: ridge classifier, closed-form K-fold CV,
% label permutations within folds, AUC per sphere, TFCE and max-statistic FWE.
%
% The searchlight of prep_3d since v9.0; the between-person counterpart of
% svm_contrasts_searchlight (prep_3c). Per sphere it fits ridge regression
% of the +1/-1 group label on the sphere's voxels, with an unpenalised
% intercept, and scores the held-out predictions of K-fold CV by AUC.
%
% Why ridge and not the SVM: inference needs the classifier refitted in
% every sphere for every permutation. For ridge the held-out predictions of
% ANY label vector follow from one n x n smoother matrix per sphere, so all
% permutations of a sphere cost a few matrix products; a per-sphere SVM
% (e.g. TDT with libsvm) refits K models per sphere per permutation.
%
% :Usage:
% ::
%     [cat_obj, info] = svm_betweenperson_get_data(DAT, DATA_OBJ_CON, c, 'mask', m);
%     sl = svm_betweenperson_searchlight(cat_obj, 'folds', out.folds(:, 1), 'nperm', 1000);
%
% :Inputs:
%   **cat_obj:** fmri_data, one image per subject, .Y = +1/-1
%
% :Optional Inputs:
%   **'folds':**    per-subject fold labels (use prep_3d's repeat-1 folds, so
%                   whole brain and searchlight share them); [] = 5 folds
%                   stratified on class, seeded
%   **'radius':**   sphere radius in voxels, default 3
%   **'alpha':**    ridge penalty per sphere, lambda = alpha * mean diag of
%                   the sphere's centred linear kernel; default 1
%   **'covariates':** n x q numeric covariate design (factors dummy-coded;
%                   the whole-brain engine's .options.cov_design), regressed
%                   out IN-FOLD as there: coefficients from each fold's
%                   training subjects only (svm_residualize_map), applied to
%                   its test subjects. [] = none (default: closed form below)
%   **'nperm':**    permutations, default 1000 (5000 for publication); 0 = maps only
%   **'seed':**     default 20261221 (+ 1e6 for the permutation draws, as the
%                   whole-brain engine)
%   **'tfce':**     default true: TFCE (H 2, E 0.5, 26-connectivity, one-sided
%                   positive) of the Welch t map of the held-out predictions
%   **'nworkers':** parfor workers, default 0 = the current pool's size, or
%                   serial without a pool
%   **'verbose':**  default true
%
% :Output:
%   **sl:** struct with
%     .auc_obj   statistic_image: AUC per sphere centre; .p = TFCE FWE p (if
%                nperm > 0 and tfce), .sig = .p < .05
%     .t_obj     statistic_image: Welch t (class +1 minus -1) of the held-out
%                predictions; .p = max-statistic FWE p
%     .tfce_obj  statistic_image: TFCE of the t map; .p = TFCE FWE p
%     .tfce_p_unc  per-voxel permutation p of the TFCE map (uncorrected) and
%     .tfce_q_fdr  its Benjamini-Hochberg q (FDR), both SECONDARY to the TFCE
%                FWE p, as prep_3a/c2a (2026-12-21; c2/c2b option
%                tfce_correction_svm(_between) = 'fdr' reports them)
%     .auc, .t, .tfce, .auc_p_unc, .auc_p_fwe, .t_p_fwe, .tfce_p_fwe (vectors)
%     .size, .null_max_auc/_t/_tfce, .null_mean_auc, .folds, .options, .n, .time_s
%
% CLOSED FORM. Centre the sphere's voxels over ALL subjects (label-blind, as
% TDT's scale estimation 'all'); then the full-data ridge fit with an
% unpenalised intercept is the linear smoother H = J/n + K (K + lam I)^-1,
% K = Zc Zc'. For a generalised ridge smoother the held-out residuals of a
% fold T are e_(-T) = (I - H_TT)^-1 e_T with e = y - H y (exact, no
% approximation), and H does not depend on y, so every permutation is one
% more column of y.
%
% WITH COVARIATES the training images differ per fold, so the all-subject
% smoother no longer applies. Per sphere and fold: K_f = R_f K R_f' with the
% fold's residualisation map R_f (the same for every sphere), centred on the
% training subjects, lambda = alpha * mean diag of that training kernel,
% and the held-out predictions of ALL label vectors from one solve,
% ybar + K_te,tr (K_tr,tr + lam I)^-1 (y_tr - ybar). About the same cost.
%
% PERMUTATIONS shuffle the labels WITHIN folds, as TDT and the whole-brain
% engine: each fold keeps its class counts (no anti-learning drift of the
% null). FWE: per-permutation maximum over the search volume.
%
% See also: svm_betweenperson_predictive_model, svm_betweenperson_get_data,
% svm_contrasts_searchlight, tfce_volume (LaBGAScore)
%
% ..
%     Copyright (C) 2026 Lukas Van Oudenhove. GPLv3.
% ..

p = inputParser;
p.addParameter('folds', []);
p.addParameter('radius', 3);
p.addParameter('alpha', 1);
p.addParameter('covariates', []);
p.addParameter('nperm', 1000);
p.addParameter('seed', 20261221);
p.addParameter('tfce', true);
p.addParameter('nworkers', 0);
p.addParameter('verbose', true);
p.parse(varargin{:});
o = p.Results;
t0 = tic;

X = double(cat_obj.dat');
Y = double(cat_obj.Y(:));
n = numel(Y);
if ~all(Y == 1 | Y == -1), error('svm_betweenperson_searchlight: .Y must be +1/-1.'); end
pos = Y > 0; n1 = sum(pos); n0 = n - n1;
X = X - mean(X, 1);                                % label-blind centring over all subjects
v = size(X, 2);

if isempty(o.folds)
    fold = local_strat_folds(1 + pos, 5, o.seed + 1);
else
    fold = o.folds(:);
end
ks = unique(fold)';

% labels: column 1 observed, then permutations within folds
rs = RandStream('mt19937ar', 'Seed', o.seed + 1e6);
YP = repmat(Y, 1, o.nperm + 1);
for pp = 2:o.nperm + 1
    for k = ks
        idx = find(fold == k);
        YP(idx, pp) = Y(idx(randperm(rs, numel(idx))));
    end
end
POS = YP > 0;                                      % n x (P+1)

xyz = double(cat_obj.volInfo.xyzlist(~cat_obj.removed_voxels, :));
assert(size(xyz, 1) == v, 'svm_betweenperson_searchlight: voxel list and data differ in size');
A = local_sphere_adjacency(xyz, o.radius);       % member x centre

pool = gcp('nocreate');
nw = o.nworkers;
if nw == 0 && ~isempty(pool), nw = pool.NumWorkers; end
if nw > 0 && isempty(pool)
    cl = parcluster('local'); cl.NumWorkers = max(cl.NumWorkers, nw); parpool(cl, nw);
end
if o.verbose
    fprintf('Searchlight (ridge, closed-form %d-fold CV): %d subjects (%d vs %d), %d spheres, radius %d voxels, alpha %g, %d permutations within folds\n', ...
        numel(ks), n, n1, n0, v, o.radius, o.alpha, o.nperm);
end

nchunk = max(1, min(v, 4 * max(nw, 1)));
edges = round(linspace(0, v, nchunk + 1));
AUC = cell(nchunk, 1); TT = cell(nchunk, 1);
if nw > 0
    Xc = parallel.pool.Constant(X); Ac = parallel.pool.Constant(A);
else
    Xc = struct('Value', X); Ac = struct('Value', A);
end
alpha = o.alpha;
Tidx = arrayfun(@(k) find(fold == k), ks, 'UniformOutput', false);
Cd = double(o.covariates);
if ~isempty(Cd) && size(Cd, 1) ~= n
    error('svm_betweenperson_searchlight: ''covariates'' has %d rows for %d subjects.', size(Cd, 1), n);
end
useres = ~isempty(Cd);
Rf = cell(1, numel(Tidx)); TRidx = Rf; IDX = Rf;
if useres                                          % per-fold residualisation maps, the same for every sphere
    for f = 1:numel(Tidx)
        TRidx{f} = find(~ismember((1:n)', Tidx{f}));
        IDX{f} = [TRidx{f}; Tidx{f}];
        Rf{f} = svm_residualize_map(Cd, TRidx{f}, Tidx{f});
    end
    if o.verbose, fprintf('Covariates (%d columns) regressed out in-fold, per fold from its training subjects\n', size(Cd, 2)); end
end
J = ones(n) / n;
P1 = size(YP, 2);
colofs = (0:P1-1) * n;
parfor (k = 1:nchunk, nw)
    Xk = Xc.Value; Ak = Ac.Value;
    cc = edges(k)+1:edges(k+1);
    auc = zeros(numel(cc), P1, 'single'); tt = auc;
    for j = 1:numel(cc)
        Zs = Xk(:, Ak(:, cc(j)) ~= 0);
        Kz = Zs * Zs';
        pred = zeros(n, P1);
        if ~useres
            lam = alpha * mean(diag(Kz));
            if lam <= 0, lam = 1; end
            H = J + eye(n) - lam * inv(Kz + lam * eye(n)); %#ok<MINV>
            E = YP - H * YP;                       % full-data residuals, all label vectors
            for f = 1:numel(Tidx)
                T = Tidx{f};
                pred(T, :) = YP(T, :) - (eye(numel(T)) - H(T, T)) \ E(T, :);
            end
        else                                       % in-fold residualisation: ridge per fold
            for f = 1:numel(Tidx)
                ntr = numel(TRidx{f});
                Kr = Rf{f} * Kz(IDX{f}, IDX{f}) * Rf{f}';
                Ktt = Kr(1:ntr, 1:ntr); Kst = Kr(ntr+1:end, 1:ntr);
                m = mean(Ktt, 1); mm = mean(m);
                Ktc = Ktt - mean(Ktt, 2) - m + mm; Ktc = (Ktc + Ktc') / 2;   % centred on the training subjects
                Ksc = Kst - mean(Kst, 2) - m + mm;
                lam = alpha * mean(diag(Ktc));
                if lam <= 0, lam = 1; end
                Ytr = YP(TRidx{f}, :); ybar = mean(Ytr, 1);
                pred(Tidx{f}, :) = ybar + (Ksc / (Ktc + lam * eye(ntr))) * (Ytr - ybar);
            end
        end
        % AUC from ranks (continuous predictions: ties negligible)
        [~, ord] = sort(pred, 1);
        R = zeros(n, P1);
        R(ord + colofs) = repmat((1:n)', 1, P1);
        auc(j, :) = (sum(R .* POS, 1) - n1 * (n1 + 1) / 2) / (n1 * n0);
        % Welch t, class +1 minus class -1
        m1 = sum(pred .* POS, 1) / n1; m0 = sum(pred .* ~POS, 1) / n0;
        v1 = sum(((pred - m1) .* POS).^2, 1) / (n1 - 1);
        v0 = sum(((pred - m0) .* ~POS).^2, 1) / (n0 - 1);
        tt(j, :) = (m1 - m0) ./ sqrt(v1 / n1 + v0 / n0);
    end
    AUC{k} = auc; TT{k} = tt;
end
AUC = cat(1, AUC{:}); TT = cat(1, TT{:});

sl = struct();
sl.auc = double(AUC(:, 1)); sl.t = double(TT(:, 1));
sl.size = full(sum(A, 1))';
sl.n = n; sl.n_pos = n1; sl.n_neg = n0; sl.folds = fold; sl.options = o;
wh = cat_obj.volInfo.wh_inmask(~cat_obj.removed_voxels);
dim = cat_obj.volInfo.dim;

if o.nperm > 0
    nullauc = AUC(:, 2:end); nullt = TT(:, 2:end);
    clear AUC TT
    sl.auc_p_unc = (sum(nullauc >= sl.auc, 2) + 1) / (o.nperm + 1);
    sl.null_mean_auc = mean(nullauc(:));
    sl.null_max_auc = double(max(nullauc, [], 1))';
    sl.auc_p_fwe = local_fwe(sl.auc, sl.null_max_auc);
    sl.null_max_t = double(max(nullt, [], 1))';
    sl.t_p_fwe = local_fwe(sl.t, sl.null_max_t);
    clear nullauc
    if o.tfce
        [sl.tfce, dh] = local_tfce(sl.t, wh, dim, []);
        tmax = zeros(o.nperm, 1);
        obs_tfce = sl.tfce;
        cnt = zeros(size(obs_tfce));               % per-voxel exceedances: TFCE p_unc, then FDR
        parfor (b = 1:o.nperm, nw)
            tfb = local_tfce(double(nullt(:, b)), wh, dim, dh);
            tmax(b) = max(tfb);
            cnt = cnt + (tfb >= obs_tfce);
        end
        sl.null_max_tfce = tmax;
        sl.tfce_p_fwe = local_fwe(sl.tfce, tmax);          % PRIMARY
        sl.tfce_p_unc = (cnt + 1) / (o.nperm + 1);         % secondary: per-voxel permutation p
        sl.tfce_q_fdr = local_bh(sl.tfce_p_unc);           % secondary: Benjamini-Hochberg q of it
    end
end

sl.auc_obj = local_si(cat_obj, sl.auc, 'searchlight AUC');
sl.t_obj = local_si(cat_obj, sl.t, 'searchlight Welch t of held-out predictions');
if isfield(sl, 't_p_fwe')
    sl.t_obj.p = sl.t_p_fwe; sl.t_obj.sig = sl.t_p_fwe < .05;
end
if isfield(sl, 'tfce')
    sl.tfce_obj = local_si(cat_obj, sl.tfce, 'searchlight TFCE of t');
    sl.tfce_obj.p = sl.tfce_p_fwe; sl.tfce_obj.sig = sl.tfce_p_fwe < .05;
    sl.auc_obj.p = sl.tfce_p_fwe; sl.auc_obj.sig = sl.tfce_p_fwe < .05;
end
sl.time_s = toc(t0);

if o.verbose
    fprintf('AUC per sphere: median %.3f, max %.3f', median(sl.auc), max(sl.auc));
    if o.nperm > 0
        fprintf('; null mean %.3f\nVoxels at FWE p < .05: TFCE %d, AUC max-statistic %d, t max-statistic %d', ...
            sl.null_mean_auc, sum(local_get(sl, 'tfce_p_fwe') < .05), sum(sl.auc_p_fwe < .05), sum(sl.t_p_fwe < .05));
        if isfield(sl, 'tfce_q_fdr')
            fprintf('\nTFCE, secondary: FDR q < .05 %d, uncorrected p < .05 %d', sum(sl.tfce_q_fdr < .05), sum(sl.tfce_p_unc < .05));
        end
    end
    fprintf(' (%.1f min)\n', sl.time_s / 60);
end
end


% =========================================================================
function fold = local_strat_folds(strat, k, seed)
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


function pv = local_fwe(obs, nullmax)
s = sort(nullmax(:));
pv = (numel(s) - arrayfun(@(x) sum(s < x), obs) + 1) / (numel(s) + 1);
end


function [tf, dh] = local_tfce(vals, wh, dim, dh)
vol = zeros(dim);
vol(wh) = vals;
vol(~isfinite(vol)) = 0;
[tfv, dh] = tfce_volume(vol, 2, 0.5, 26, 'one', 'pos', dh);
tf = tfv(wh);
end


function si = local_si(cat_obj, vals, descrip)
si = statistic_image;
si.volInfo = cat_obj.volInfo;
si.removed_voxels = cat_obj.removed_voxels;
si.dat = vals(:);
si.dat_descrip = descrip;
end


function x = local_get(s, f)
if isfield(s, f), x = s.(f); else, x = []; end
end


function A = local_sphere_adjacency(xyz, r)
% voxel-grid offsets within radius r, as svm_contrasts_searchlight
mn = min(xyz, [], 1);
xyz0 = xyz - mn + 1;
dims = max(xyz0, [], 1);
vol = zeros(dims);
vol(sub2ind(dims, xyz0(:,1), xyz0(:,2), xyz0(:,3))) = 1:size(xyz0, 1);
[dx, dy, dz] = ndgrid(-r:r, -r:r, -r:r);
off = [dx(:) dy(:) dz(:)];
off = off(sum(off.^2, 2) <= r^2, :);
nv = size(xyz0, 1);
ii = cell(size(off, 1), 1); jj = ii;
for q = 1:size(off, 1)
    nb = xyz0 + off(q, :);
    inb = all(nb >= 1, 2) & all(nb <= dims, 2);
    centre = find(inb);
    nbidx = zeros(size(centre));
    nbidx(:) = vol(sub2ind(dims, nb(inb,1), nb(inb,2), nb(inb,3)));
    ok = nbidx > 0;
    ii{q} = nbidx(ok); jj{q} = centre(ok);
end
A = sparse(vertcat(ii{:}), vertcat(jj{:}), 1, nv, nv);
end


function q = local_bh(p)
% Benjamini-Hochberg adjusted p (q) values; voxels with q < .05 are the BH FDR .05 set
[ps, i] = sort(p(:));
m = numel(ps);
qs = min(1, cummin(ps .* m ./ (1:m)', 'reverse'));
q = zeros(size(p)); q(i) = qs;
end
