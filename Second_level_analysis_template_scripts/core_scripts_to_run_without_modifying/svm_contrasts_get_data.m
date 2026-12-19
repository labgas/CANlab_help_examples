function [cat_obj, info] = svm_contrasts_get_data(DAT, DATA_OBJ, c, varargin)
% svm_contrasts_get_data  Build the paired image set for one within-subject SVM contrast.
%
% :Usage:
% ::
%
%     [cat_obj, info] = svm_contrasts_get_data(DAT, DATA_OBJ, c, ...
%         'mask', svmmask, 'maskname', maskname_short, 'scaling', myscaling_svm);
%
% Shared by prep_3c (which classifies) and c2_SVM_contrasts_masked (which
% bootstraps and cross-classifies), so both see exactly the same features.
%
% :Inputs:
%
%   **DAT, DATA_OBJ:** as saved by prep_1/prep_2 (image_names_and_setup.mat,
%        data_objects.mat)
%
%   **c:** row of DAT.contrasts. It must weight at least one condition
%        positively and one negatively (a within-subject contrast); images of
%        +weight conditions are class +1, of -weight conditions class -1. With
%        more than one condition per side, each subject contributes several
%        images per class; forced choice averages them per subject and class.
%
% :Optional Inputs:
%
%   **'mask':** fmri_mask_image, or [] for no mask. Resampled to the data by
%        plugin_resample_mask_to_data.
%
%   **'maskname':** short name for printing.
%
%   **'scaling':** 'raw' (default), 'subjectnorm', 'imagenorm',
%        'zscoreimages', 'zscorevoxels'. Applied AFTER masking, so
%        'zscoreimages' standardises each image within the mask.
%
%   **'verbose':** default true
%
% :Outputs:
%
%   **cat_obj:** fmri_data, images of the weighted conditions in DAT order,
%        with .Y (+1/-1) and metadata_table.subject_id (1..n per condition).
%
%   **info:** struct with .ok (false if the contrast is not a usable
%        two-condition within-subject contrast), .why, .Y, .subj, .strata
%        (between-person group per IMAGE, [] if none), .strata_name,
%        .scaling_string, .nvox, .wh, .condition_codes
%
% ASSUMPTION, as in the original template: subject i is in row i of each
% condition's DATA_OBJ. The function checks that all conditions have the same
% number of images, but it cannot check the order.
%
% -------------------------------------------------------------------------
% svm_contrasts_get_data.m         v1.0
% last modified: 2026/12/18
% @lukasvo76, written with Claude Code
% -------------------------------------------------------------------------

p = inputParser;
p.addParameter('mask', []);
p.addParameter('maskname', 'mask');
p.addParameter('scaling', 'raw');
p.addParameter('verbose', true);
p.parse(varargin{:});
o = p.Results;

info = struct('ok', false, 'why', '', 'Y', [], 'subj', [], 'strata', [], 'strata_name', '', ...
    'scaling_string', '', 'nvox', 0, 'wh', [], 'condition_codes', []);

mycontrast = DAT.contrasts(c, :);
wh = find(mycontrast);
info.wh = wh;
if ~any(mycontrast > 0) || ~any(mycontrast < 0)
    info.why = sprintf(['contrast %d (%s) has no condition with a %s weight: nothing to ' ...
        'classify against (e.g. a condition vs implicit baseline)'], c, DAT.contrastnames{c}, ...
        local_ifelse(any(mycontrast > 0), 'negative', 'positive'));
    cat_obj = [];
    return
end

[cat_obj, condition_codes] = cat(DATA_OBJ{wh});
cat_obj = enforce_variable_types(cat_obj);   % cat() includes replace_empty, which breaks later stats objects
ncond = accumarray(condition_codes(:), 1);
if numel(unique(ncond)) > 1
    error('svm_contrasts_get_data: contrast %d has %s images per condition; a within-subject SVM needs one image per subject per condition.', c, mat2str(ncond'));
end
n1 = ncond(1);
info.condition_codes = condition_codes;

% MASK
if ~isempty(o.mask)
    m = plugin_resample_mask_to_data(o.mask, cat_obj, o.maskname, repmat({'noverbose'}, 1, ~o.verbose));
    cat_obj = apply_mask(cat_obj, m);
    cat_obj = trim_mask(cat_obj);
end

% SCALING, after masking
switch o.scaling
    case 'raw'
        info.scaling_string = 'no_scaling';
    case 'subjectnorm'
        cat_obj = local_normalize_each_subject_by_l2norm(cat_obj, condition_codes);
        info.scaling_string = 'scaling_l2norm_subjects';
    case 'imagenorm'
        cat_obj = rescale(cat_obj, 'l2norm_images');
        info.scaling_string = 'scaling_l2norm_conditions';
    case 'zscoreimages'
        cat_obj = rescale(cat_obj, 'zscoreimages');
        info.scaling_string = 'scaling_z_score_conditions';
    case 'zscorevoxels'
        % before 2026-12-18 prep_3c called rescale(...,'zscoreimages') here
        cat_obj = rescale(cat_obj, 'zscorevoxels');
        info.scaling_string = 'scaling_z_score_voxels';
    otherwise
        error('svm_contrasts_get_data: unknown scaling "%s"; choose raw, subjectnorm, imagenorm, zscoreimages or zscorevoxels.', o.scaling);
end

% OUTCOME AND SUBJECT IDS
Y = zeros(numel(condition_codes), 1);
subj = zeros(numel(condition_codes), 1);
for k = 1:numel(wh)
    rows = find(condition_codes == k);
    Y(rows) = sign(mycontrast(wh(k)));
    subj(rows) = (1:numel(rows))';
end
cat_obj.Y = Y;
cat_obj.metadata_table.subject_id = subj;

% BETWEEN-PERSON GROUP, for stratifying the folds (per subject -> per image)
nsubj = n1;
g = [];
if isfield(DAT, 'BETWEENPERSON')
    if isfield(DAT.BETWEENPERSON, 'group') && numel(DAT.BETWEENPERSON.group) == nsubj
        g = DAT.BETWEENPERSON.group(:); info.strata_name = 'DAT.BETWEENPERSON.group';
    elseif isfield(DAT.BETWEENPERSON, 'contrasts') && numel(DAT.BETWEENPERSON.contrasts) >= c ...
            && isstruct(DAT.BETWEENPERSON.contrasts{c}) && isfield(DAT.BETWEENPERSON.contrasts{c}, 'group') ...
            && numel(DAT.BETWEENPERSON.contrasts{c}.group) == nsubj
        g = DAT.BETWEENPERSON.contrasts{c}.group(:); info.strata_name = sprintf('DAT.BETWEENPERSON.contrasts{%d}.group', c);
    end
end
if ~isempty(g)
    info.strata = g(subj);
    cat_obj.metadata_table.group_id = info.strata;
end

info.ok = true;
info.Y = Y;
info.subj = subj;
info.nvox = size(cat_obj.dat, 1);

if o.verbose
    fprintf('\nContrast %d (%s): %d subjects x %d images, %d voxels, %s', c, DAT.contrastnames{c}, ...
        nsubj, numel(wh), info.nvox, info.scaling_string);
    if ~isempty(g)
        ug = unique(g);
        fprintf(', folds stratified on %s (%s)\n\n', info.strata_name, ...
            strjoin(arrayfun(@(u) sprintf('%g: n = %d', u, sum(g == u)), ug(:)', 'UniformOutput', false), ', '));
    else
        fprintf(', no between-person group found: folds not stratified\n\n');
    end
end

end


function cat_obj = local_normalize_each_subject_by_l2norm(cat_obj, condition_codes)
% divide all images of a subject by the L2 norm of its condition-1 image
wh1 = find(condition_codes == 1);
for i = 1:numel(wh1)
    nv = norm(cat_obj.dat(:, wh1(i)));
    for k = 1:max(condition_codes)
        whk = find(condition_codes == k);
        cat_obj.dat(:, whk(i)) = cat_obj.dat(:, whk(i)) ./ nv;
    end
end
end


function v = local_ifelse(c, a, b)
if c, v = a; else, v = b; end
end
