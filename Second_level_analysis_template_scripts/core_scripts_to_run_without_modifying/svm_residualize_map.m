function [R, info] = svm_residualize_map(Cd, tr, te)
% svm_residualize_map  Train-only nuisance regression as a linear map on subjects (rows).
%
% :Usage:
% ::
%
%     R  = svm_residualize_map(Cd, tr, te);
%     Xr = R * X([tr(:); te(:)], :);          % residualised training rows, then test rows
%     Gr = R * G([tr(:); te(:)], [tr(:); te(:)]) * R';   % the same in Gram space
%
% Residualises with coefficients estimated on the TRAINING subjects tr only
% and applied to tr and the test subjects te: exactly LaBGAScore's
% residualizeFold (and so foldPreprocess, used by the PLS and elastic net
% pipelines), written as a matrix R that acts on the rows [tr; te]. Because residualisation is linear in X for fixed covariates, the
% residualised Gram matrix is R G R', so the Gram-space SVM engines
% (svm_linear_path_gram) residualise in-fold without touching the voxels.
%
% As residualizeFold: covariates centred on the training mean (the intercept
% is absorbed, so feature means survive), columns constant within the
% training subjects dropped, truncated SVD for the minimum-norm solution
% under collinearity (tolerance max(size) * eps(largest singular value)).
%
% :Inputs:
%   **Cd:** n x q numeric covariate design (factors already dummy-coded,
%        k - 1 columns, no column of ones), rows = all subjects
%   **tr:** indices of the training subjects
%   **te:** indices of the test subjects, or []
%
% :Outputs:
%   **R:** (ntr + nte) x (ntr + nte); identity when no covariate varies
%        within tr
%   **info:** .keep (columns used), .rank
%
% See also: svm_betweenperson_predictive_model, residualizeFold (LaBGAScore)
%
% -------------------------------------------------------------------------
% svm_residualize_map.m         v1.0
% last modified: 2026/12/21
% @lukasvo76, written with Claude Code
% -------------------------------------------------------------------------

tr = tr(:); te = te(:);
ntr = numel(tr); nte = numel(te);
R = eye(ntr + nte);
info = struct('keep', false(1, size(Cd, 2)), 'rank', 0);
if isempty(Cd), return, end

mu = mean(Cd(tr, :), 1);
Cc = Cd(tr, :) - mu;
keep = std(Cc, 0, 1) > 0;
info.keep = keep;
if ~any(keep), return, end
Cc = Cc(:, keep);

[U, S, V] = svd(Cc, 'econ');
sv = diag(S);
k = sum(sv > max(size(Cc)) * eps(sv(1)));
U = U(:, 1:k); V = V(:, 1:k); sv = sv(1:k);
info.rank = k;

R(1:ntr, 1:ntr) = eye(ntr) - U * U';                               % training: X - U U' X
if nte > 0
    R(ntr+1:end, 1:ntr) = -(((Cd(te, keep) - mu(keep)) * V) ./ sv') * U';   % test: X - (C - mu) Bc
end
end
