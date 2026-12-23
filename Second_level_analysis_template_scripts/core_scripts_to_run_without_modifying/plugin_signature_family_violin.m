function fh = plugin_signature_family_violin(Y1, Y2, labels, T, varargin)
% plugin_signature_family_violin  Violin panel for one family of signature tests
%
% fh = plugin_signature_family_violin(Y1, Y2, labels, T, 'name', value, ...)
%
% One violin per signature (one-sample, Y2 empty: d_signature_responses_generic)
% or a pair per signature (two groups: h_signature_responses_group_diff), with
% significance marks taken from the correction columns of T. Shared by d and
% h so the two reports look and mark alike.
%
% INPUTS
%   Y1      1 x n cell, the responses per signature (group 1, or the only sample)
%   Y2      1 x n cell for group 2, or [] for a one-sample panel
%   labels  n x 1 cellstr, x tick labels
%   T       table with n rows IN THE SAME ORDER AS Y1, Y2 and labels, carrying
%           the raw p column and the correction columns of
%           plugin_signature_family_correct
%
% OPTIONS
%   'suffix'    suffix of the columns to mark from ('_unadj', '_adj', '');
%               default '_unadj'
%   'p'         raw p-values for the single star; default T.(['p' suffix])
%   'colors'    1 x 2 cell of colors (group 1, group 2); default seaborn_colors(2)
%   'figtitle'  figure tag/name for create_figure; default 'signature family'
%   'title'     axis title; default ''
%   'ylabel'    default 'signature response'
%   'variant'   text appended to the x label in parentheses, e.g. 'adjusted';
%               default '' (none)
%
% MARKS
%   **  the HEADLINE correction is < .05: q_Storey if present, else q_BH,
%       q_adaptiveFDR, q_BKY, p_holmSidak, whichever comes first in T
%   *   raw p < .05 only
%
% Sized by handle (plugin_set_figure_size 'fig'); the caller does
% drawnow, snapnow.
%
% Moved here from h_signature_responses_group_diff v1.1 (2026-12-23). h v1.1
% labelled and marked its violins from the table AFTER sorting it by p, while
% the data were in the original order: the labels and marks could sit on the
% wrong signature's data. T must now come in the same order as the data.
%
% See also: plugin_signature_family_correct, violinplot

suffix = '_unadj'; praw = []; colors = {}; figttl = 'signature family';
ttl = ''; ylab = 'signature response'; variant = '';
for k = 1:2:numel(varargin)
    switch lower(varargin{k})
        case 'suffix',   suffix  = varargin{k+1};
        case 'p',        praw    = varargin{k+1};
        case 'colors',   colors  = varargin{k+1};
        case 'figtitle', figttl  = varargin{k+1};
        case 'title',    ttl     = varargin{k+1};
        case 'ylabel',   ylab    = varargin{k+1};
        case 'variant',  variant = varargin{k+1};
        otherwise, error('plugin_signature_family_violin: unknown option %s', varargin{k});
    end
end
if isempty(praw), praw = T.(['p' suffix]); end
if numel(colors) < 2, colors = seaborn_colors(2); end

nk = numel(Y1);
twogroups = ~isempty(Y2);

fh = create_figure(figttl);

if twogroups
    xg1 = (1:3:3*nk); xg2 = xg1 + 1; xt = xg1 + 0.5;
    violinplot(Y1, 'x', xg1, 'facecolor', colors{1}, 'edgecolor', 'none', ...
               'facealpha', 0.45, 'mc', 'k', 'medc', [.3 .3 .3], 'pointsize', 8, 'plotlegend', 0);
    violinplot(Y2, 'x', xg2, 'facecolor', colors{2}, 'edgecolor', 'none', ...
               'facealpha', 0.45, 'mc', 'k', 'medc', [.3 .3 .3], 'pointsize', 8, 'plotlegend', 0);
    xmax = max(xg2);
else
    xg1 = (1:2:2*nk); xt = xg1;
    violinplot(Y1, 'x', xg1, 'facecolor', colors{1}, 'edgecolor', 'none', ...
               'facealpha', 0.45, 'mc', 'k', 'medc', [.3 .3 .3], 'pointsize', 8, 'plotlegend', 0);
    xmax = max(xg1);
end

% Pad the x-axis. Without this the first violin sits exactly on the axis line
% at x = 1 and is clipped by it, which reads as a missing group rather than as
% a clipped one.
xlim([min(xg1) - 1.5, xmax + 1.5]);

set(gca, 'XTick', xt, 'XTickLabel', labels, 'XTickLabelRotation', 45, 'TickLabelInterpreter', 'none');   % 'Mech_pain', not Mech subscript p
ylabel(ylab);
if ~isempty(ttl), title(ttl, 'FontSize', 14); end
yline(0, ':', 'Color', [.5 .5 .5]);

% Headline correction: the first of these present in T. Hard-coding q_Storey
% would error whenever the user switches it off in corrections_i_want.
headline = '';
for cand = {'q_Storey','q_BH','q_adaptiveFDR','q_BKY','p_holmSidak'}
    if ismember([cand{1} suffix], T.Properties.VariableNames)
        headline = cand{1};
        break
    end
end

yl = ylim; ytxt = yl(2) - 0.03*range(yl);
for k = 1:nk
    star = '';
    if ~isempty(headline) && T.([headline suffix])(k) < .05, star = '**'; end
    if isempty(star) && praw(k) < .05, star = '*'; end
    if ~isempty(star)
        text(xt(k), ytxt, star, 'HorizontalAlignment', 'center', 'FontSize', 16);
    end
end

if isempty(headline)
    xl = '* p < .05';
else
    parts = strsplit(headline, '_');
    xl = sprintf('* p < .05   ** %s_{%s} < .05', parts{1}, strjoin(parts(2:end), '_'));
end
if ~isempty(variant), xl = sprintf('%s   (%s)', xl, variant); end
xlabel(xl, 'Interpreter', 'tex');

plugin_set_figure_size('fig', fh);

end
