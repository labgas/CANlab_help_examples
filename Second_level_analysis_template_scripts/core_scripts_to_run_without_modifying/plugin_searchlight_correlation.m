function [r_map, sl_size, stats] = plugin_searchlight_correlation(obj1, obj2, varargin)
% plugin_searchlight_correlation  Searchlight pattern correlation between two
% sets of images, on group-mean images or within each subject
%
% USAGE
%
%   [r_map, sl_size, stats] = plugin_searchlight_correlation(obj1, obj2, ...
%       'level', 'group'|'within', 'type', 'Pearson'|'Spearman'|'Kendall', ...
%       'radius', 4, 'verbose', true)
%
% Called by e1_corr_patterns.m. For every in-mask voxel, the voxels within a
% sphere of 'radius' VOXELS (not mm: 4 voxels is 8 mm on 2 mm data, 10.7 mm on
% 2.68 mm data) form two patterns, one from obj1 and one from obj2, and their
% correlation is written to the sphere's centre voxel. The sphere is the one
% CanlabCore's searchlight_correlation uses (squared voxel distance <= r^2,
% restricted to voxels with data in both objects; default radius 4).
%
% WHY NOT searchlight_correlation
%
%   CanlabCore's searchlight_correlation selects the sphere with a logical
%   index as long as ONE image, dat1.dat(searchlight_indx). On a voxels x
%   images matrix MATLAB applies that to the first column only, so with more
%   than one image per object every map correlated the FIRST image (subject 1)
%   and ignored the rest. Its loop over voxels is also too slow to repeat per
%   subject. Here Pearson correlations come from sparse sphere sums
%   (A * X, with A the voxel-by-voxel sphere adjacency), for all subjects at
%   once.
%
% LEVELS
%
%   'group'   (default) correlate the group-MEAN image of obj1 with that of
%             obj2: one correlation per sphere, describing how similar the
%             average local patterns are. stats.p is the parametric p of each
%             sphere's r, DESCRIPTIVE only (voxels within a sphere are not
%             independent), so threshold on r.
%
%   'within'  correlate obj1 and obj2 within each subject (images paired by
%             ORDER: image i of obj1 with image i of obj2, which holds for
%             DATA_OBJ / DATA_OBJ_CON cells), Fisher-z the per-subject maps
%             and test them against 0 with a one-sample t-test across
%             subjects. r_map holds the mean r (tanh of the mean z) and
%             r_map.p the two-sided p of that t-test, so threshold(r_map, q,
%             'fdr') gives inference across subjects. stats.t / stats.z_subj
%             keep the t map and the per-subject z maps. Pearson and Spearman
%             only: Kendall's tau per subject and sphere has no vectorised
%             form and would take hours.
%
% OUTPUTS
%
%   r_map    statistic_image: .dat r (group) or mean r (within), .p as above
%   sl_size  number of voxels in each sphere (sphere sizes shrink at the mask
%            edge, so edge correlations rest on fewer voxels)
%   stats    struct: level, type, radius, n_images, time_s; within adds t, df,
%            z_subj (voxels x subjects)
%
% -------------------------------------------------------------------------
%
% author: Lukas Van Oudenhove (written with Claude Code)
%
% date:   KU Leuven, December, 2026
%
% -------------------------------------------------------------------------
%
% plugin_searchlight_correlation.m      v1.0
%
% last modified: 2026/12/18

level = 'group';
corr_type = 'Pearson';
r = 4;
doverbose = true;

for i = 1:2:numel(varargin)
    switch lower(varargin{i})
        case 'level',   level = lower(varargin{i+1});
        case 'type',    corr_type = varargin{i+1};
        case 'radius',  r = varargin{i+1};
        case 'verbose', doverbose = varargin{i+1};
        otherwise, error('plugin_searchlight_correlation: unknown option %s', varargin{i});
    end
end

if ~any(strcmp(level, {'group','within'}))
    error('plugin_searchlight_correlation: level must be ''group'' or ''within'', not ''%s''', level);
end
corr_type = validatestring(corr_type, {'Pearson','Spearman','Kendall'});
if strcmp(level, 'within') && strcmp(corr_type, 'Kendall')
    error(['plugin_searchlight_correlation: Kendall''s tau is not available at the within-subject ' ...
        'level (no vectorised form; it would take hours). Use ''Pearson'' or ''Spearman''.']);
end

t0 = tic;

% DATA: full in-mask space, voxels with data in both objects
% -------------------------------------------------------------------------
obj1 = replace_empty(obj1);
obj2 = replace_empty(obj2);

if size(obj1.dat, 1) ~= size(obj2.dat, 1) || any(obj1.volInfo.xyzlist(:) ~= obj2.volInfo.xyzlist(:))
    error('plugin_searchlight_correlation: the two objects must be in the same space with the same mask');
end

X = double(obj1.dat);
Y = double(obj2.dat);

if strcmp(level, 'within') && size(X, 2) ~= size(Y, 2)
    error(['plugin_searchlight_correlation: within-subject level needs the same number of images ' ...
        'in both objects (paired by order); got %d and %d'], size(X, 2), size(Y, 2));
end

hasdat = @(M) any(M ~= 0 & ~isnan(M), 2);
keep = hasdat(X) & hasdat(Y);

X = X(keep, :);
Y = Y(keep, :);

if strcmp(level, 'group')
    X = mean(X, 2, 'omitnan');
    Y = mean(Y, 2, 'omitnan');
end

X(isnan(X)) = 0;
Y(isnan(Y)) = 0;

xyz = double(obj1.volInfo.xyzlist(keep, :));   % stored as int32
nv = size(xyz, 1);
ns = size(X, 2);

% SPHERE ADJACENCY (sparse nv x nv, A(i,j) = 1 if voxel i lies in j's sphere)
% -------------------------------------------------------------------------
A = local_sphere_adjacency(xyz, r);
k = full(sum(A, 1))';                   % sphere size per centre voxel
sl_size = k;

if doverbose
    fprintf('\nSearchlight correlation (%s, %s level, radius %d voxels): %d voxels, median %d voxels per sphere, %d image pair(s)\n', ...
        corr_type, level, r, nv, round(median(k)), ns);
end

% CORRELATIONS: nv x ns
% -------------------------------------------------------------------------
switch corr_type
    case 'Pearson'
        R = local_sparse_pearson(A, X, Y, k);

    case 'Spearman'
        % ranks are taken WITHIN each sphere, so this cannot use the sums;
        % loop over spheres, vectorised across subjects
        R = NaN(nv, ns);
        for i = 1:nv
            idx = find(A(:, i));
            R(i, :) = local_colcorr(tiedrank(X(idx, :)), tiedrank(Y(idx, :)));
        end

    case 'Kendall'      % group level only (one column)
        R = NaN(nv, 1);
        for i = 1:nv
            idx = find(A(:, i));
            R(i) = corr(X(idx), Y(idx), 'type', 'Kendall');
        end
end

% STATISTICS
% -------------------------------------------------------------------------
stats = struct('level', level, 'type', corr_type, 'radius', r, 'n_images', ns);

switch level
    case 'group'
        rr = R;
        df = k - 2;
        tt = rr .* sqrt(df ./ max(1 - rr.^2, eps));
        pp = 2 * tcdf(-abs(tt), max(df, 1));

    case 'within'
        Z = atanh(max(min(R, 1 - 1e-12), -1 + 1e-12));
        nsub = sum(~isnan(Z), 2);
        mz = mean(Z, 2, 'omitnan');
        sz = std(Z, 0, 2, 'omitnan');
        tt = mz ./ (sz ./ sqrt(nsub));
        pp = 2 * tcdf(-abs(tt), max(nsub - 1, 1));
        rr = tanh(mz);
        stats.t = tt;
        stats.df = nsub - 1;
        stats.z_subj = Z;
end

bad = isnan(rr) | isnan(pp);
rr(bad) = 0;
pp(bad) = 1;

% OUTPUT IMAGE (same layout as searchlight_correlation's output)
% -------------------------------------------------------------------------
r_map = statistic_image;
r_map.volInfo = obj1.volInfo;
r_map.removed_voxels = ~keep;
r_map.dat = rr;
r_map.p = pp;
r_map.sig = true(size(rr));
r_map.removed_images = false;
r_map.dat_descrip = sprintf('searchlight %s r (%s level, radius %d voxels)', corr_type, level, r);

stats.time_s = toc(t0);

if doverbose
    fprintf('   done in %.1f s; median r = %.2f\n', stats.time_s, median(rr(~bad)));
end

end % main function


% =========================================================================
function A = local_sphere_adjacency(xyz, r)
% voxel-grid offsets within radius r, looked up in a volume of indices

mn = min(xyz, [], 1);
xyz0 = xyz - mn + 1;
dims = max(xyz0, [], 1);
vol = zeros(dims);
vol(sub2ind(dims, xyz0(:,1), xyz0(:,2), xyz0(:,3))) = 1:size(xyz0, 1);

[dx, dy, dz] = ndgrid(-r:r, -r:r, -r:r);
off = [dx(:) dy(:) dz(:)];
off = off(sum(off.^2, 2) <= r^2, :);

nv = size(xyz0, 1);
ii = cell(size(off, 1), 1);
jj = cell(size(off, 1), 1);

for o = 1:size(off, 1)
    nb = xyz0 + off(o, :);
    inb = all(nb >= 1, 2) & all(nb <= dims, 2);
    centre = find(inb);
    nbidx = zeros(size(centre));
    nbidx(:) = vol(sub2ind(dims, nb(inb,1), nb(inb,2), nb(inb,3)));
    ok = nbidx > 0;
    ii{o} = nbidx(ok);          % member voxel
    jj{o} = centre(ok);         % sphere centre
end

A = sparse(vertcat(ii{:}), vertcat(jj{:}), 1, nv, nv);

end


% =========================================================================
function R = local_sparse_pearson(A, X, Y, k)
% Pearson r per sphere and column from sphere sums: A' * X sums X over
% each centre's sphere

At = A';
Sx  = At * X;
Sy  = At * Y;
Sxx = At * (X.^2);
Syy = At * (Y.^2);
Sxy = At * (X.*Y);

vx = k .* Sxx - Sx.^2;
vy = k .* Syy - Sy.^2;
R = (k .* Sxy - Sx .* Sy) ./ sqrt(max(vx, 0) .* max(vy, 0));

% a flat pattern has no correlation; test relative to the sums, because
% rounding leaves a tiny positive variance where it should be 0
flat = vx <= 1e-10 * k .* Sxx | vy <= 1e-10 * k .* Syy;
R(flat) = NaN;
R = max(min(R, 1), -1);

end


% =========================================================================
function r = local_colcorr(x, y)
% Pearson r between matching columns of x and y

x = x - mean(x, 1);
y = y - mean(y, 1);
den = sqrt(sum(x.^2, 1) .* sum(y.^2, 1));
r = sum(x .* y, 1) ./ den;
r(den == 0) = NaN;

end
