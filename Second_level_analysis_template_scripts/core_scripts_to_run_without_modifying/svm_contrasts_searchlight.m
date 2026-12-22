function sl = svm_contrasts_searchlight(cat_obj, info, varargin)
% svm_contrasts_searchlight  Searchlight for a within-subject (paired) contrast:
% ridge on the paired differences, leave-one-subject-out (default) or K-fold
% on given folds, sign-flip permutations.
%
% The searchlight of prep_3c's default engine (ml_method_svm =
% 'predictive_model'), since v9.1. Per sphere it fits ridge regression of
% y = 1 on the subjects' paired-difference vectors d_i = mean x_i(+) -
% mean x_i(-), with no intercept: the least-squares linear classifier on
% {d_i -> +1, -d_i -> -1}, whose hyperplane passes through the origin by
% symmetry. Forced choice for subject i is correct when its held-out
% prediction is > 0, the same metric prep_3c reports for the whole brain.
%
% Why ridge and not the SVM: inference needs the classifier refitted in
% every sphere for every permutation. Ridge has closed-form leave-one-
% subject-out predictions and its sign-flip permutations reduce to one
% matrix product per sphere: 62,664 spheres x 1000 permutations with TFCE
% in under a minute (proj_eBPT_Yoni, 32 workers), where one unpermuted
% per-sphere SVM map takes hours. Validated against a per-sphere linear SVM
% (fitclinear, C = 1) on 500 spheres x 3 contrasts: ridge agrees with it as
% closely as the SVM's 5-fold and leave-one-subject-out estimates agree
% with each other (r 0.73-0.82 vs 0.76-0.88), 0.1-1.5 points higher.
%
% :Usage:
% ::
%     [cat_obj, info] = svm_contrasts_get_data(DAT, DATA_OBJ, c, 'mask', m);
%     sl = svm_contrasts_searchlight(cat_obj, info, 'radius', 3, 'nperm', 1000);
%
% :Inputs:
%   **cat_obj, info:** from svm_contrasts_get_data (masked, scaled).
%
% :Optional Inputs:
%   **'radius':**   sphere radius in voxels, default 3
%   **'alpha':**    ridge penalty per sphere, lambda = alpha * mean ||d_i||^2
%                   over the sphere's subjects; default 1 (0.1 and 10 gave
%                   the same accuracy within a point on proj_eBPT_Yoni)
%   **'nperm':**    sign-flip permutations, default 1000 (5000 for
%                   publication); 0 = maps only
%   **'seed':**     default 20261219
%   **'folds':**    [] (default) = leave one subject out. Otherwise fold
%                   labels, per image (as info.subj, e.g. column 1 of
%                   svm_contrasts_predictive_model's out.folds, so the whole
%                   brain and the searchlight share folds) or per subject;
%                   constant within subject. Exact closed form, about 4x the
%                   time of leave one subject out (see K-FOLD below).
%   **'tfce':**     default true: TFCE (H 2, E 0.5, 26-connectivity,
%                   one-sided positive) of the t map of the held-out predictions
%   **'nworkers':** parfor workers, default 0 = the current pool's size, or
%                   serial without a pool
%   **'verbose':**  default true
%
% :Output:
%   **sl:** struct with
%     .acc_obj   statistic_image: forced choice (%) per sphere centre;
%                .p = TFCE FWE p (if nperm > 0 and tfce), .sig = .p < .05
%     .t_obj     statistic_image: one-sample t of the held-out predictions;
%                .p = max-statistic FWE p
%     .tfce_obj  statistic_image: TFCE of the t map; .p = TFCE FWE p
%     .tfce_p_unc  per-voxel permutation p of the TFCE map (uncorrected) and
%     .tfce_q_fdr  its Benjamini-Hochberg q (FDR), both SECONDARY to the TFCE
%                FWE p, as prep_3a/c2a (2026-12-21; c2/c2b option
%                tfce_correction_svm(_between) = 'fdr' reports them)
%     .acc, .t, .tfce, .acc_p_unc, .acc_p_fwe, .t_p_fwe, .tfce_p_fwe (vectors)
%     .size (voxels per sphere), .null_max_acc/_t/_tfce, .null_mean_acc,
%     .cv ('leave one subject out' or 'K-fold'), .folds (per subject),
%     .options, .n, .time_s
%
% SIGN-FLIP NULL. Under H0 each d_i is symmetric about 0, so flipping its
% sign is exchangeable. With flips f, H_f = F H F (F = diag(f)), so the held-
% out predictions of every permutation follow from one product H * Fmat.
% A d_i flip is the same as swapping subject i's labels, the permutation
% prep_3c uses for the whole brain. FWE: per-permutation maximum over the
% search volume (Phipson & Smyth p).
%
% K-FOLD (v9.5). Held-out residuals of a linear smoother for test fold T are
% e_(-T) = (I - H_TT)^-1 e_T, e = y - H y (exact; T = {i} gives the leave-
% one-out formula). With flips, H_f = F H F and y = 1, so per fold
% pred_T = 1 - F_T (I - H_TT)^-1 (F_T - (H F)_T): one small inverse per fold
% and sphere on top of the H * F product both schemes need, applied to all
% permutation columns, which makes it about 4x slower (proj_eBPT_Yoni model_1,
% 195 subjects, 5000 permutations: 9-11 vs 2.3-2.5 min per contrast). lambda
% is set from all subjects' images, label-free, as for leave one subject out.
% Leave one subject out has no fold-split randomness and is faster, hence the
% default; 'folds' gives the whole-brain model's split. The maps agree closely
% and both are calibrated (VALIDATION.md, fork).
%
% See also: svm_contrasts_predictive_model, svm_contrasts_get_data,
% tfce_volume (LaBGAScore), prep_3c_run_SVMs_on_contrasts_masked

p = inputParser;
p.addParameter('radius', 3);
p.addParameter('alpha', 1);
p.addParameter('nperm', 1000);
p.addParameter('seed', 20261219);
p.addParameter('tfce', true);
p.addParameter('nworkers', 0);
p.addParameter('verbose', true);
p.addParameter('folds', []);
p.parse(varargin{:});
o = p.Results;
t0 = tic;

% PAIRED DIFFERENCES, one row per subject (mean over images within class)
X = double(cat_obj.dat');
subj = info.subj(:); Y = info.Y(:); n = max(subj);
pos = Y > 0;
Xp = local_classmean(X(pos, :), subj(pos), n);
Xn = local_classmean(X(~pos, :), subj(~pos), n);
D = Xp - Xn;
clear X Xp Xn
ok_subj = all(isfinite(D), 2);
if ~all(ok_subj)
    error('svm_contrasts_searchlight: %d subjects lack an image in one class.', sum(~ok_subj));
end
v = size(D, 2);

% FOLDS, per subject: 0 = leave one subject out
if isempty(o.folds)
    sfold = (1:n)';
    cvname = 'leave one subject out';
else
    fl = o.folds(:);
    if numel(fl) == numel(subj)
        sfold = accumarray(subj, fl, [n 1], @(x) x(1));
        if any(accumarray(subj, fl, [n 1], @(x) numel(unique(x))) > 1)
            error('svm_contrasts_searchlight: folds must be constant within subject.');
        end
    elseif numel(fl) == n
        sfold = fl;
    else
        error('svm_contrasts_searchlight: folds needs %d (images) or %d (subjects) entries, not %d.', numel(subj), n, numel(fl));
    end
    [~, ~, sfold] = unique(sfold);
    cvname = sprintf('%d-fold', max(sfold));
end
kfold = max(sfold) < n;
fidx = arrayfun(@(k) find(sfold == k), 1:max(sfold), 'UniformOutput', false);

xyz = double(cat_obj.volInfo.xyzlist(~cat_obj.removed_voxels, :));
assert(size(xyz, 1) == v, 'svm_contrasts_searchlight: voxel list and data differ in size');
A = local_sphere_adjacency(xyz, o.radius);       % member x centre

rs = RandStream('mt19937ar', 'Seed', o.seed);
F = ones(n, o.nperm + 1);
if o.nperm > 0, F(:, 2:end) = 2 * (rand(rs, n, o.nperm) > 0.5) - 1; end   % column 1 = observed

pool = gcp('nocreate');
nw = o.nworkers;
if nw == 0 && ~isempty(pool), nw = pool.NumWorkers; end
if nw > 0 && isempty(pool)
    cl = parcluster('local'); cl.NumWorkers = max(cl.NumWorkers, nw); parpool(cl, nw);
end
if o.verbose
    fprintf('Searchlight (ridge on paired differences, %s): %d subjects, %d spheres, radius %d voxels, alpha %g, %d sign-flip permutations\n', ...
        cvname, n, v, o.radius, o.alpha, o.nperm);
end

nchunk = max(1, min(v, 4 * max(nw, 1)));
edges = round(linspace(0, v, nchunk + 1));
ACC = cell(nchunk, 1); TT = cell(nchunk, 1);
if nw > 0
    Dc = parallel.pool.Constant(D); Ac = parallel.pool.Constant(A);
else
    Dc = struct('Value', D); Ac = struct('Value', A);
end
alpha = o.alpha;
parfor (k = 1:nchunk, nw)
    Dk = Dc.Value; Ak = Ac.Value;
    cc = edges(k)+1:edges(k+1);
    acc = zeros(numel(cc), size(F, 2), 'single'); tt = acc;
    for j = 1:numel(cc)
        Ds = Dk(:, Ak(:, cc(j)) ~= 0);
        K = Ds * Ds';
        lam = alpha * mean(diag(K));
        H = eye(n) - lam * inv(K + lam * eye(n)); %#ok<MINV>
        if kfold
            HF = H * F;
            pred = zeros(size(F));
            for q = 1:numel(fidx)
                T = fidx{q};
                pred(T, :) = 1 - F(T, :) .* ((eye(numel(T)) - H(T, T)) \ (F(T, :) - HF(T, :)));
            end
        else
            h = diag(H);
            pred = (F .* (H * F) - h) ./ (1 - h);  % held-out predictions, n x (P+1)
        end
        acc(j, :) = 100 * mean(pred > 0, 1);
        tt(j, :) = mean(pred, 1) ./ (std(pred, 0, 1) / sqrt(n));
    end
    ACC{k} = acc; TT{k} = tt;
end
ACC = cat(1, ACC{:}); TT = cat(1, TT{:});

sl = struct();
sl.acc = double(ACC(:, 1)); sl.t = double(TT(:, 1));
sl.size = full(sum(A, 1))';
sl.n = n; sl.options = o; sl.cv = cvname; sl.folds = sfold;
wh = cat_obj.volInfo.wh_inmask(~cat_obj.removed_voxels);
dim = cat_obj.volInfo.dim;

if o.nperm > 0
    nullacc = ACC(:, 2:end); nullt = TT(:, 2:end);
    clear ACC TT
    sl.acc_p_unc = (sum(nullacc >= sl.acc, 2) + 1) / (o.nperm + 1);
    sl.null_mean_acc = mean(nullacc(:));
    sl.null_max_acc = double(max(nullacc, [], 1))';
    sl.acc_p_fwe = local_fwe(sl.acc, sl.null_max_acc);
    sl.null_max_t = double(max(nullt, [], 1))';
    sl.t_p_fwe = local_fwe(sl.t, sl.null_max_t);
    clear nullacc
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

% statistic_image objects in the data space
sl.acc_obj = local_si(cat_obj, sl.acc, 'searchlight forced choice (%)');
sl.t_obj = local_si(cat_obj, sl.t, 'searchlight t of held-out predictions');
if isfield(sl, 'acc_p_fwe')
    sl.t_obj.p = sl.t_p_fwe; sl.t_obj.sig = sl.t_p_fwe < .05;
end
if isfield(sl, 'tfce')
    sl.tfce_obj = local_si(cat_obj, sl.tfce, 'searchlight TFCE of t');
    sl.tfce_obj.p = sl.tfce_p_fwe; sl.tfce_obj.sig = sl.tfce_p_fwe < .05;
    sl.acc_obj.p = sl.tfce_p_fwe; sl.acc_obj.sig = sl.tfce_p_fwe < .05;
end
sl.time_s = toc(t0);

if o.verbose
    fprintf('Forced choice per sphere: median %.1f%%, max %.1f%%', median(sl.acc), max(sl.acc));
    if o.nperm > 0
        fprintf('; null mean %.1f%%\nVoxels at FWE p < .05: TFCE %d, accuracy max-statistic %d, t max-statistic %d', ...
            sl.null_mean_acc, sum(local_get(sl, 'tfce_p_fwe') < .05), sum(sl.acc_p_fwe < .05), sum(sl.t_p_fwe < .05));
        if isfield(sl, 'tfce_q_fdr')
            fprintf('\nTFCE, secondary: FDR q < .05 %d, uncorrected p < .05 %d', sum(sl.tfce_q_fdr < .05), sum(sl.tfce_p_unc < .05));
        end
    end
    fprintf(' (%.1f min)\n', sl.time_s / 60);
end
end


% =========================================================================
function M = local_classmean(X, subj, n)
M = nan(n, size(X, 2));
cnt = accumarray(subj, 1, [n 1]);
S = zeros(n, size(X, 2));
for i = 1:numel(subj), S(subj(i), :) = S(subj(i), :) + X(i, :); end
has = cnt > 0;
M(has, :) = S(has, :) ./ cnt(has);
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
% voxel-grid offsets within radius r, as plugin_searchlight_correlation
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
