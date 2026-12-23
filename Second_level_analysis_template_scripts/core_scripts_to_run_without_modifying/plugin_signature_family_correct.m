function [C, pi0, info] = plugin_signature_family_correct(p, corrections_i_want, suffix)
% plugin_signature_family_correct  Multiple-comparison columns for one family of tests
%
% [C, pi0, info] = plugin_signature_family_correct(p, corrections_i_want, suffix)
%
% Corrects one FAMILY of p-values (one condition or contrast, across the
% signatures tested on it; or one set of NPS subregions) with every method
% named in corrections_i_want, and returns the results as table columns.
% d_signature_responses_generic and h_signature_responses_group_diff both
% call it, so the two reports cannot drift apart in how they correct.
%
% INPUTS
%   p                    vector of p-values; NaN entries are left out of the
%                        family and come back NaN
%   corrections_i_want   cellstr, any of 'BH','Storey','adaptiveFDR','BKY',
%                        'holmSidak' (see below)
%   suffix               appended to every column name, e.g. '_unadj' or
%                        '_adj'; default '' (the NPS subregion tables)
%
% OUTPUTS
%   C      table, numel(p) rows, one column per requested method, in the
%          order of the definitions below (not the order requested)
%   pi0    Storey's pi0 estimate; NaN unless 'Storey' is requested (computed,
%          with LaBGAScore_Storey_FDR's printout, only when asked for)
%   info   LaBGAScore_Storey_FDR's info struct for that estimate
%          (info.reliable false: pi0 not identifiable, q_Storey == q_BH);
%          struct('reliable', true) unless 'Storey' is requested
%
% METHODS (all computed by LaBGAScore_Storey_FDR, one implementation)
%   'BH'          Benjamini-Hochberg linear step-up                  q_BH
%   'Storey'      Storey q-values at the function's OWN default
%                 (DECREASESLOPE since 2026-10-01). NOT pinned here    q_Storey
%   'adaptiveFDR' Benjamini & Hochberg (2000) adaptive step-up       q_adaptiveFDR
%   'BKY'         Benjamini, Krieger & Yekutieli (2006) two-stage    q_BKY
%   'holmSidak'   Holm step-down with Sidak multiplier (FWER)        p_holmSidak
%
% Holm-Sidak is named p_, not q_, on purpose: it is an FWER-adjusted p-value,
% a different quantity from the FDR q-values, not a stricter version of one.
%
% Moved here from h_signature_responses_group_diff v1.1 (2026-12-23), where
% the same table was built inline, so that d v2.0 could share it.
%
% See also: plugin_signature_family_violin, LaBGAScore_Storey_FDR

if nargin < 3 || isempty(suffix), suffix = ''; end
if ischar(corrections_i_want), corrections_i_want = {corrections_i_want}; end

corr_defs = { 'BH',          'bh',             'q_BH'
              'Storey',      '',               'q_Storey'   % '' = follow
                           % LaBGAScore_Storey_FDR's OWN default. Pinning this to 'sas' meant the
                           % q_Storey column kept using the SAS spline after the default changed to
                           % DECREASESLOPE on 2026-10-01, so every signature table in every study
                           % silently kept the superseded estimator - and refreshing the script from
                           % the template did not help, because the pin was in the script. Use 'sas'
                           % explicitly only when reproducing a SAS run is the point.
              'adaptiveFDR', 'adaptivefdr',    'q_adaptiveFDR'
              'BKY',         'bky',            'q_BKY'
              'holmSidak',   'stepdown_sidak', 'p_holmSidak' };

unknown_corr = setdiff(corrections_i_want, corr_defs(:,1));
if ~isempty(unknown_corr)
    error('unknown entry in corrections_i_want: %s. Valid: %s', ...
        strjoin(unknown_corr, ', '), strjoin(corr_defs(:,1)', ', '));
end
wh_corr = find(ismember(corr_defs(:,1), corrections_i_want));

p  = p(:);
ok = ~isnan(p);
C  = table();
for z = 1:numel(wh_corr)
    v = nan(size(p));
    margs = {};
    if ~isempty(corr_defs{wh_corr(z),2}), margs = {'method', corr_defs{wh_corr(z),2}}; end
    if any(ok)
        v(ok) = LaBGAScore_Storey_FDR(p(ok), margs{:}, 'verbose', false);
    end
    C.([corr_defs{wh_corr(z),3} suffix]) = v(:);
end

% pi0 and its verdict are Storey-specific; only meaningful if asked for
pi0 = NaN; info = struct('reliable', true);
if nargout > 1 && ismember('Storey', corrections_i_want) && any(ok)
    [~, pi0, info] = LaBGAScore_Storey_FDR(p(ok));
end

end
