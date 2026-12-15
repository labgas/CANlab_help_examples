function mvpa_reg_cov_require_resampling_fix(caller)
% mvpa_reg_cov_require_resampling_fix  Error if CanlabCore predates the seeded-resampling fix.
%
% :Usage:
% ::
%
%     mvpa_reg_cov_require_resampling_fix('c2a bootstrap');
%
% Call before running @predictive_model bootstrap, permutation_test or
% stability_selection on an object whose random_state is SET.
%
% WHY. Before CanlabCore b531ca83 (2026-12-01), fit() re-seeded the global
% random stream with random_state on every call, and the resampling methods
% drew their resamples from that same global stream. With random_state set,
% every resample after the first was therefore identical (after each parfor
% worker's first, in parallel): bootstrap SEs collapsed (inflated z, tiny p),
% permutation nulls were one repeated value, and stability frequencies were
% all 0 or 1. Unseeded objects were not affected. The fix draws each resample
% from its own substream (@predictive_model/private/resample_stream.m), which
% is what this function looks for.
%
% :Inputs:
%
%   **caller:** short label for the error message, e.g. 'c2a bootstrap'.
%
% :See also: mvpa_reg_cov_predictive_model, c2a_second_level_regression

if nargin < 1 || isempty(caller), caller = 'seeded @predictive_model resampling'; end

pm_file = which('predictive_model');
if isempty(pm_file)
    error('%s: @predictive_model is not on the path (CanlabCore).', caller);
end

fix_file = fullfile(fileparts(pm_file), 'private', 'resample_stream.m');
if exist(fix_file, 'file') ~= 2
    error(['%s: the CanlabCore on the path (%s) predates the seeded-resampling fix ' ...
           '(b531ca83, 2026-12-01). With random_state set, every resample after the first ' ...
           'is identical, so bootstrap z/p, permutation nulls and stability frequencies ' ...
           'are wrong. Update CanlabCore (git pull), or leave the seed empty.'], ...
           caller, fileparts(fileparts(pm_file)));
end

end
