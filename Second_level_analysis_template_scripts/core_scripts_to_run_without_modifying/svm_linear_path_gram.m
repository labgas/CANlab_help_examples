function [S, A, b0, B] = svm_linear_path_gram(G, tr, te, Ytr, Cvals, prior, X)
% svm_linear_path_gram  Linear SVM over a path of C values, fitted in the span of the training images (exact, fast).
%
% :Usage:
% ::
%     G = X * X';                                   % once per data set
%     S = svm_linear_path_gram(G, tr, te, Y(tr), Cvals, {});
%     [S, A, b0, B] = svm_linear_path_gram(G, tr, te, Y(tr), Cvals, {'Prior', 'uniform'}, X);
%
% The shared fitting core of svm_contrasts_predictive_model (prep_3c) and
% svm_betweenperson_predictive_model (prep_3d), since 2026-12-21.
%
% WHY THIS IS EXACT. The L2-penalised SVM (fitclinear 'Learner','svm',
% ridge, unpenalised bias) has its weight vector in the span of the
% training images: w = Xtr' * alpha (representer theorem). With V an
% orthonormal basis of that span, fitting on Ztr = Xtr * V (n_tr columns)
% and mapping back w = V * a solves the same problem: the margins Xtr * w
% and the penalty ||w||^2 = ||a||^2 are unchanged. Everything needed
% follows from the Gram matrix G = X * X':
%   Gtr = G(tr, tr) = U L U',  V = Xtr' U L^(-1/2),
%   Ztr = U L^(1/2),  Zte = G(te, tr) U L^(-1/2),  w = Xtr' U L^(-1/2) a.
% fitclinear's dual solver (forced here; it is also its default for hinge
% loss with > 100 predictors, i.e. the whole-brain voxel problem) sees the
% data only through Ztr * Ztr' = Gtr, so the solution matches the
% voxel-space fit to solver precision. Cost per fit: n_tr instead of
% p_voxels columns, e.g. 156 instead of 62,664 (proj_eBPT_Yoni).
%
% CONVERGENCE (2026-12-21). fitclinear's default stopping rule
% ('BetaTolerance' 1e-4, dual 'DeltaGradientTolerance' 1) stops the dual
% solver far from the optimum: on a 120-image test, 10x the minimum
% objective, decision values ~3% of their range apart between random
% coordinate orders, and the C-path and single-C fits at the same C as far
% apart. With 'BetaTolerance' 0, 'DeltaGradientTolerance' 1e-8 the fit
% reaches the optimum (seeds agree to ~3e-6); cost on proj_eBPT_Yoni:
% between-person permutations 0.88x, within-person 1.21x. Even then
% differences of ~1e-5 can flip discrete steps downstream (the 'auto'
% separability check, the argmax over near-tied inner-CV C values), so the
% solver's random coordinate order is seeded (fixed seed, the caller's
% random state saved and restored): identical inputs, identical outputs,
% on any worker and in any session.
%
% :Inputs:
%   **G:**      n x n Gram matrix X * X' of ALL images (rows of X = images)
%   **tr, te:** training and test images (logical or index vectors into G)
%   **Ytr:**    +1/-1 labels of the training images
%   **Cvals:**  C values (absolute); fitted as one warm-started Lambda path,
%               Lambda = 1 / (C * n_tr)
%   **prior:**  extra fitclinear arguments, e.g. {'Prior', 'uniform'} or {}
%   **X:**      optional, n x p data; needed only for B (voxel weights)
%
% :Outputs:
%   **S:**  n_te x numel(Cvals) decision values of the test images
%   **A:**  weights in the training-span basis; **b0:** 1 x numel(Cvals) biases
%   **B:**  p x numel(Cvals) voxel weights, w = Xtr' U L^(-1/2) A (needs X)
%
% See also: svm_contrasts_predictive_model, svm_betweenperson_predictive_model, fitclinear
%
% ..
%     Copyright (C) 2026 Lukas Van Oudenhove. GPLv3.
% ..

if islogical(tr), tr = find(tr); end
if islogical(te), te = find(te); end
Gtr = G(tr, tr);
Gtr = (Gtr + Gtr') / 2;
[U, L] = eig(Gtr, 'vector');
keep = L > max(L) * numel(L) * eps;                % numerical rank of the training images
P = U(:, keep) ./ sqrt(L(keep))';                  % n_tr x r; Xtr' * P is orthonormal
Ztr = Gtr * P;                                     % = U L^(1/2)
Zte = G(te, tr) * P;

lam = 1 ./ (Cvals(:)' * numel(Ytr));
[lam_s, ord] = sort(lam);
rng_caller = rng;                                  % the dual solver draws its coordinate order from the
rng(20261221, 'twister');                          % global stream: seeded here, so identical inputs give
M = fitclinear(Ztr, Ytr(:), 'Learner', 'svm', 'Solver', 'dual', 'Lambda', lam_s, ...   % identical fits on any worker
    'ClassNames', [-1 1], 'BetaTolerance', 0, 'DeltaGradientTolerance', 1e-8, 'IterationLimit', 1e6, prior{:});
rng(rng_caller);
A = nan(size(M.Beta)); A(:, ord) = M.Beta;
b0 = nan(1, numel(lam)); b0(ord) = M.Bias;
S = Zte * A + b0;
if nargout > 3
    B = X(tr, :)' * (P * A);
end
end
