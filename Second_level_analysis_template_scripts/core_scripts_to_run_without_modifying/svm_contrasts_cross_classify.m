function [dist_from_hyperplane, Y, svm_dist_pos_neg, svm_dist_pos_neg_matrix] = svm_contrasts_cross_classify(DAT, DATA_OBJ, svm_stats_results, varargin)
% svm_contrasts_cross_classify  Per-subject decision values and cross-classification for the predictive_model engine.
%
% :Usage:
% ::
%
%     [dist_from_hyperplane, Y, svm_dist_pos_neg, svm_dist_pos_neg_matrix] = ...
%         svm_contrasts_cross_classify(DAT, DATA_OBJ, svm_stats_results, ...
%             'mask', svmmask, 'maskname', maskname_short, 'scaling', myscaling_svm);
%
% Same outputs as plugin_svm_contrasts_get_results_per_subject (legacy
% predict) and plugin_oofmridataobj_svm_contrasts_get_results_per_subject, so
% c2_SVM_contrasts_masked's ROC plots and cross-classification figures run
% unchanged on all three engines.
%
% :Outputs:
%
%   **dist_from_hyperplane{c}:** [n x 2] per-subject mean decision value of
%        the +1 images (column 1) and the -1 images (column 2), stacked as
%        [col1; col2] (2n x 1), the layout roc_plot 'twochoice' expects.
%   **Y{c}:** 2n x 1, +1 for the first n rows, -1 for the last n.
%   **svm_dist_pos_neg{c}:** [n x 2], as above.
%   **svm_dist_pos_neg_matrix{i,j}:** [n x 2] decision values of contrast j's
%        images under contrast i's model, CROSS-VALIDATED: each subject is
%        scored by the repeat-1 fold model of contrast i that did not train on
%        that subject. The diagonal reproduces prep_3c's held-out scores.
%
% The fold models of different contrasts are only comparable subject by
% subject if the subjects are the same rows; this is checked through
% svm_stats_results{c}.subj and the number of subjects. A model is applied to
% another contrast's images on the VOXELS BOTH SHARE (they differ only if
% trim_mask removed different empty voxels).
%
% -------------------------------------------------------------------------
% svm_contrasts_cross_classify.m         v1.0
% last modified: 2026/12/18
% @lukasvo76, written with Claude Code
% -------------------------------------------------------------------------

p = inputParser;
p.addParameter('mask', []);
p.addParameter('maskname', 'mask');
p.addParameter('scaling', 'raw');
p.parse(varargin{:});
o = p.Results;

kc = size(DAT.contrasts, 1);
dist_from_hyperplane = cell(1, kc); Y = cell(1, kc);
svm_dist_pos_neg = cell(1, kc); svm_dist_pos_neg_matrix = cell(kc, kc);

ok = false(1, kc);
for c = 1:kc
    ok(c) = numel(svm_stats_results) >= c && isstruct(svm_stats_results{c}) ...
        && isfield(svm_stats_results{c}, 'fold_w') && ~isempty(svm_stats_results{c}.fold_w);
end

% data of every usable contrast, built exactly as prep_3c built it
D = cell(1, kc); vox = cell(1, kc);
for c = find(ok)
    [obj, info] = svm_contrasts_get_data(DAT, DATA_OBJ, c, 'mask', o.mask, ...
        'maskname', o.maskname, 'scaling', o.scaling, 'verbose', false);
    if ~info.ok || numel(info.Y) ~= numel(svm_stats_results{c}.Y) || any(info.Y ~= svm_stats_results{c}.Y)
        error('svm_contrasts_cross_classify: contrast %d rebuilt differently from prep_3c (labels/images differ). Same mask and scaling as prep_3c?', c);
    end
    if size(obj.dat, 1) ~= size(svm_stats_results{c}.fold_w, 1)
        error('svm_contrasts_cross_classify: contrast %d has %d voxels now, %d in prep_3c. Same mask and scaling as prep_3c?', ...
            c, size(obj.dat, 1), size(svm_stats_results{c}.fold_w, 1));
    end
    D{c} = struct('X', double(obj.dat'), 'Y', info.Y, 'subj', info.subj);
    vox{c} = local_voxel_index(obj);
end

for i = find(ok)
    Ri = svm_stats_results{i};
    fold_subj = accumarray(Ri.subj, Ri.folds(:, 1), [], @(v) v(1));   % fold of each subject in i's CV
    for j = find(ok)
        nsj = max(D{j}.subj);
        if nsj ~= numel(fold_subj)
            warning('svm_contrasts_cross_classify:nsubj', 'contrasts %d and %d have different numbers of subjects; cross-classification skipped.', i, j);
            continue
        end
        [~, ia, ja] = intersect(vox{i}, vox{j});
        s = nan(numel(D{j}.Y), 1);
        for k = 1:size(Ri.fold_w, 2)
            rows = fold_subj(D{j}.subj) == k;
            s(rows) = D{j}.X(rows, ja) * Ri.fold_w(ia, k) + Ri.fold_b(k);
        end
        pos = D{j}.Y > 0;
        svm_dist_pos_neg_matrix{i, j} = [accumarray(D{j}.subj(pos), s(pos), [], @mean), ...
                                         accumarray(D{j}.subj(~pos), s(~pos), [], @mean)];
    end
    % own-contrast distances: prep_3c's (repeat-averaged) held-out scores
    pos = Ri.Y > 0;
    pn = [accumarray(Ri.subj(pos), Ri.scores(pos), [], @mean), accumarray(Ri.subj(~pos), Ri.scores(~pos), [], @mean)];
    svm_dist_pos_neg{i} = pn;
    dist_from_hyperplane{i} = pn(:);
    Y{i} = [ones(size(pn, 1), 1); -ones(size(pn, 1), 1)];
end

end


function idx = local_voxel_index(obj)
% linear index into the full volume of each row of obj.dat
wh = find(obj.volInfo.image_indx);
if ~isempty(obj.removed_voxels) && numel(obj.removed_voxels) == numel(wh) && any(obj.removed_voxels)
    wh = wh(~obj.removed_voxels);
end
idx = wh(:);
if numel(idx) ~= size(obj.dat, 1), error('svm_contrasts_cross_classify: voxel index / data size mismatch'); end
end
