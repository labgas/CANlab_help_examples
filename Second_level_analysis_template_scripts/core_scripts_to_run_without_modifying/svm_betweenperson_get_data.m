function [cat_obj, info] = svm_betweenperson_get_data(DAT, objs, c, varargin)
% svm_betweenperson_get_data  Build the image set for one between-person SVM (group A vs group B).
%
% :Usage:
% ::
%
%     [cat_obj, info] = svm_betweenperson_get_data(DAT, DATA_OBJ_CON, c, ...
%         'field', 'contrasts', 'mask', svmmask, 'maskname', maskname_short);
%
% Shared by prep_3d (which classifies) and c2b (which bootstraps), so both
% see exactly the same features.
%
% :Inputs:
%
%   **DAT:** as saved by prep_1/prep_1b (image_names_and_setup.mat)
%
%   **objs:** cell array of fmri_data objects, one per contrast or condition:
%        DATA_OBJ_CON / DATA_OBJ_CONsc / DATA_OBJ_CONscc (contrasts) or
%        DATA_OBJ / DATA_OBJsc (conditions). One image per subject, subjects
%        in the row order of DAT.BETWEENPERSON.
%
%   **c:** index into objs (and DAT.contrastnames or DAT.conditions)
%
% :Optional Inputs:
%
%   **'field':** 'contrasts' (default) or 'conditions'. Selects the name list
%        and DAT.BETWEENPERSON.(field){c}, if that holds a per-image table.
%
%   **'groupvar':** column of DAT.BETWEENPERSON.(field){c} holding the group,
%        default 'group'. Falls back to DAT.BETWEENPERSON.group.
%
%   **'mask':** fmri_mask_image, or [] for no mask; brought into the data
%        space by plugin_resample_mask_to_data.
%
%   **'maskname':** short name for printing.
%
%   **'vars':** cell array of columns of DAT.BETWEENPERSON.(field){c} to
%        return in info.vars (nuisance variables for prep_3d: strata,
%        covariates, a fold variable). Subjects with a missing value in any of
%        them (NaN, empty text, undefined categorical) are dropped, so prep_3d
%        and c2b see the same subjects. Default {}.
%
%   **'rescale':** '' (default) or 'zscorevoxels': z-score every voxel across
%        the kept subjects (label-blind, all subjects; as prep_3c's
%        'zscorevoxels'). Voxels constant across subjects are dropped.
%
%   **'verbose':** default true
%
% :Outputs:
%
%   **cat_obj:** fmri_data, one image per kept subject, .Y = +1/-1 (the
%        DAT.BETWEENPERSON group code), metadata_table.subject_id = row in DAT.
%
%   **info:** struct with .ok, .why, .Y, .keep (logical, rows of DAT kept),
%        .n_pos, .n_neg, .name, .groupnames, .group_source, .nvox, .vars
%        (table of the 'vars' columns for the kept subjects, or [])
%
% Subjects whose group code is not +1 or -1 (e.g. NaN) and images that are
% empty (all zero or non-finite within the mask) are dropped, with a message.
%
% -------------------------------------------------------------------------
% svm_betweenperson_get_data.m         v1.1
% last modified: 2026/12/21
%
% v1.1  'vars' (nuisance columns, subjects with missing values dropped) and
%       'rescale' 'zscorevoxels'.
% @lukasvo76, written with Claude Code
% -------------------------------------------------------------------------

p = inputParser;
p.addParameter('field', 'contrasts');
p.addParameter('groupvar', 'group');
p.addParameter('mask', []);
p.addParameter('maskname', 'mask');
p.addParameter('vars', {});
p.addParameter('rescale', '');
p.addParameter('verbose', true);
p.parse(varargin{:});
o = p.Results;

info = struct('ok', false, 'why', '', 'Y', [], 'keep', [], 'n_pos', 0, 'n_neg', 0, ...
    'name', '', 'groupnames', {{}}, 'group_source', '', 'nvox', 0, 'vars', []);
if ischar(o.vars) || isstring(o.vars), o.vars = cellstr(o.vars); end
o.vars = o.vars(~cellfun(@isempty, o.vars));
if ~ismember(o.rescale, {'', 'zscorevoxels'})
    error('svm_betweenperson_get_data: ''rescale'' must be '''' or ''zscorevoxels''.');
end

switch o.field
    case 'contrasts',  names = DAT.contrastnames;
    case 'conditions', names = DAT.conditions;
    otherwise, error('svm_betweenperson_get_data: field must be ''contrasts'' or ''conditions''.');
end
info.name = names{c};

if numel(objs) < c || isempty(objs{c})
    info.why = sprintf('no data object for %s %d', o.field(1:end-1), c);
    cat_obj = [];
    return
end
cat_obj = objs{c};
n = size(cat_obj.dat, 2);

% GROUP
g = [];
if isfield(DAT, 'BETWEENPERSON')
    BP = DAT.BETWEENPERSON;
    if isfield(BP, o.field) && iscell(BP.(o.field)) && numel(BP.(o.field)) >= c && istable(BP.(o.field){c}) ...
            && ismember(o.groupvar, BP.(o.field){c}.Properties.VariableNames)
        g = double(BP.(o.field){c}.(o.groupvar));
        info.group_source = sprintf('DAT.BETWEENPERSON.%s{%d}.%s', o.field, c, o.groupvar);
    elseif isfield(BP, 'group') && ~isempty(BP.group)
        g = double(BP.group);
        info.group_source = 'DAT.BETWEENPERSON.group';
    end
    if isfield(BP, 'groupnames'), info.groupnames = BP.groupnames; end
end
if isempty(g)
    info.why = 'no between-person group variable (DAT.BETWEENPERSON.group)';
    cat_obj = [];
    return
end
g = g(:);
if numel(g) ~= n
    error('svm_betweenperson_get_data: %s has %d entries but %s %d has %d images.', ...
        info.group_source, numel(g), o.field(1:end-1), c, n);
end

% NUISANCE VARIABLES
V = [];
okv = true(n, 1);
if ~isempty(o.vars)
    if ~(isfield(DAT, 'BETWEENPERSON') && isfield(DAT.BETWEENPERSON, o.field) && iscell(DAT.BETWEENPERSON.(o.field)) ...
            && numel(DAT.BETWEENPERSON.(o.field)) >= c && istable(DAT.BETWEENPERSON.(o.field){c}))
        error('svm_betweenperson_get_data: nuisance variables need the table DAT.BETWEENPERSON.%s{%d} (prep_1b).', o.field, c);
    end
    Tc = DAT.BETWEENPERSON.(o.field){c};
    miss = setdiff(o.vars, Tc.Properties.VariableNames);
    if ~isempty(miss)
        error('svm_betweenperson_get_data: DAT.BETWEENPERSON.%s{%d} has no column(s) %s.', o.field, c, strjoin(miss, ', '));
    end
    V = Tc(:, unique(o.vars, 'stable'));
    if height(V) ~= n
        error('svm_betweenperson_get_data: DAT.BETWEENPERSON.%s{%d} has %d rows but %s %d has %d images.', ...
            o.field, c, height(V), o.field(1:end-1), c, n);
    end
    for j = 1:width(V)
        okv = okv & ~local_missing(V{:, j});
    end
end

% MASK
if ~isempty(o.mask)
    m = plugin_resample_mask_to_data(o.mask, cat_obj, o.maskname, repmat({'noverbose'}, 1, ~o.verbose));
    cat_obj = apply_mask(cat_obj, m);
end
cat_obj = replace_empty(cat_obj);   % full in-mask voxel list, so the row subsetting below is safe

% SUBJECTS TO KEEP
okg = g == 1 | g == -1;
dat = cat_obj.dat;
okimg = all(isfinite(dat), 1)' & any(dat ~= 0, 1)';
keep = okg & okimg & okv;
if any(~okg) && o.verbose
    fprintf('Dropping %d subject(s) with a group code other than +1/-1\n', sum(~okg));
end
if any(okg & ~okimg) && o.verbose
    fprintf('Dropping %d subject(s) with an empty or non-finite image\n', sum(okg & ~okimg));
end
if any(okg & okimg & ~okv) && o.verbose
    fprintf('Dropping %d subject(s) with a missing value in %s\n', sum(okg & okimg & ~okv), strjoin(V.Properties.VariableNames, ', '));
end
cat_obj.dat = cat_obj.dat(:, keep);
if ~isempty(cat_obj.image_names) && size(cat_obj.image_names, 1) == n
    cat_obj.image_names = cat_obj.image_names(keep, :);
end
if ~isempty(cat_obj.fullpath) && size(cat_obj.fullpath, 1) == n
    cat_obj.fullpath = cat_obj.fullpath(keep, :);
end
cat_obj.Y = g(keep);
if numel(cat_obj.removed_images) == n, cat_obj.removed_images = cat_obj.removed_images(keep); end   % v1.1: dropping subjects crashed remove_empty
if size(cat_obj.X, 1) == n, cat_obj.X = cat_obj.X(keep, :); end
cat_obj.metadata_table = table(find(keep), 'VariableNames', {'subject_id'});
if strcmp(o.rescale, 'zscorevoxels')                % label-blind, across the kept subjects
    d = double(cat_obj.dat);
    sd = std(d, 0, 2); sd(sd == 0) = Inf;          % constant voxels -> 0, removed below
    cat_obj.dat = (d - mean(d, 2)) ./ sd;
    if o.verbose, fprintf('Z-scoring each voxel across the %d subjects (label-blind)\n', sum(keep)); end
end
cat_obj = remove_empty(cat_obj);
if ~isempty(V), info.vars = V(keep, :); end

info.Y = cat_obj.Y;
info.keep = keep;
info.n_pos = sum(info.Y == 1);
info.n_neg = sum(info.Y == -1);
info.nvox = size(cat_obj.dat, 1);
if info.n_pos < 2 || info.n_neg < 2
    info.why = sprintf('fewer than 2 subjects in a group (%d vs %d)', info.n_pos, info.n_neg);
    return
end
info.ok = true;

if o.verbose
    gn = info.groupnames;
    if numel(gn) < 2, gn = {'+1', '-1'}; end
    fprintf('\n%s %d (%s): %d subjects (%s +1: %d, %s -1: %d), %d voxels; group from %s\n\n', ...
        o.field(1:end-1), c, info.name, numel(info.Y), gn{1}, info.n_pos, gn{2}, info.n_neg, ...
        info.nvox, info.group_source);
end

end


function m = local_missing(v)
% missing per subject: NaN, empty text, undefined categorical
if iscategorical(v), m = isundefined(v);
elseif isnumeric(v), m = isnan(v);
elseif islogical(v), m = false(size(v));
elseif iscell(v), m = cellfun(@(x) isempty(x) || (isnumeric(x) && any(isnan(x))) || (ischar(x) && isempty(strtrim(x))), v);
elseif isstring(v), m = ismissing(v) | strlength(strtrim(v)) == 0;
else, m = false(size(v));
end
m = any(m, 2);
end
