function [mask, wasresampled] = plugin_resample_mask_to_data(mask, dataobj, maskname, varargin)
% plugin_resample_mask_to_data  Bring a binary mask into the space of a data object.
%
% :Usage:
% ::
%
%     [mask, wasresampled] = plugin_resample_mask_to_data(mask, dataobj, maskname, ['noverbose'])
%
% :Inputs:
%
%   **mask:**
%        fmri_mask_image (or other image_vector) holding a binary mask;
%        any non-zero value counts as in-mask
%
%   **dataobj:**
%        fmri_data / statistic_image whose space the mask must match
%
%   **maskname:**
%        short name, only used in the printed voxel count ('' is fine)
%
%   **'noverbose':**
%        do not print the voxel count
%
% :Outputs:
%
%   **mask:**
%        the mask, resampled to dataobj's space when needed, values 0/1
%
%   **wasresampled:**
%        true if resample_space was called
%
% WHY THIS EXISTS. The templates used to resample a mask only when its
% VOXEL SIZE differed from the data, and then re-binarized with
% mask.dat(mask.dat < 1) = 0. Two problems:
%
%   1. resample_space interpolates linearly: a data voxel gets a weighted
%      mean of the 8 mask voxels around it, which is exactly 1 only when all
%      of them are in the mask. Keeping only the 1s strips a one-voxel shell
%      off every surface of the mask. Measured 2026-12-18: CANlab2023 2 mm
%      gray-matter mask on 2.68 mm data (proj_eBPT_Yoni) 62,664 -> 38,271
%      voxels (-39%); an MNI 91x109x91 mask on the fmriprep 97x115x97 grid
%      7,317 -> 2,342 (-68%).
%   2. Same voxel size on a grid offset by half a voxel (MNI 91x109x91 vs
%      fmriprep 97x115x97, both 2 mm) was not detected, so the mask was not
%      resampled here; apply_mask then resampled it internally and kept
%      every non-zero voxel, which DILATES it (7,317 -> 15,547).
%
% Here compare_space decides (affine and dimensions, not voxel size), and
% the resampled mask is re-binarized at >= 0.5, which keeps its volume
% (7,317 -> 6,871 for the offset case; identical grids are not touched).
%
% :See also:
%   - compare_space, resample_space, apply_mask
%
% -------------------------------------------------------------------------
% plugin_resample_mask_to_data.m         v1.0
% last modified: 2026/12/18
% @lukasvo76, written with Claude Code
% -------------------------------------------------------------------------

doverbose = ~any(strcmpi(varargin, 'noverbose'));
if nargin < 3 || isempty(maskname), maskname = 'mask'; end

mask.dat = double(mask.dat ~= 0 & ~isnan(mask.dat));
nvox_in = nnz(mask.dat);

isdiff = compare_space(mask, dataobj);   % 0 same, 1 different space, 2 no volInfo, 3 same space other voxels
wasresampled = any(isdiff == [1 2]);

if wasresampled
    vs_in = abs(diag(mask.volInfo.mat(1:3, 1:3)))';
    mask = resample_space(mask, dataobj);
    mask.dat = double(mask.dat >= 0.5);
    if doverbose
        fprintf('\n%s resampled to data space (%s mm -> %s mm voxels, re-binarized at >= 0.5): %d -> %d voxels\n\n', ...
            maskname, mat2str(round(vs_in, 2)), mat2str(round(abs(diag(dataobj.volInfo.mat(1:3, 1:3)))', 2)), ...
            nvox_in, nnz(mask.dat));
    end
elseif doverbose
    fprintf('\n%s already in data space: %d voxels\n\n', maskname, nvox_in);
end

end
