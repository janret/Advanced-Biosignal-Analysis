function [p, F, table] = anova(y, group)
% ONE-WAY ANOVA implementation from scratch
% Inputs:
%   y     - dependent variable (Nx1 vector)
%   group - grouping variable (Nx1 vector, categorical or numeric)
%
% Outputs:
%   p     - p-value
%   F     - F-statistic
%   table - ANOVA table (SS, df, MS, F)

% Remove NaNs
validIdx = ~isnan(y);
y = y(validIdx);
group = group(validIdx);

% Identify groups
groups = unique(group);
k = length(groups);        % number of groups
N = length(y);             % total number of observations

% Grand mean
grandMean = mean(y);

% Initialize sums
SS_between = 0;
SS_within = 0;

for i = 1:k
    idx = ismember(group, groups(i));
    yi = y(idx);

    ni = length(yi);
    mi = mean(yi);

    % Between-group sum of squares
    SS_between = SS_between + ni * (mi - grandMean)^2;

    % Within-group sum of squares
    SS_within = SS_within + sum((yi - mi).^2);
end


% Degrees of freedom
df_between = k - 1;
df_within = N - k;

% Mean squares
MS_between = SS_between / df_between;
MS_within = SS_within / df_within;

% F statistic
F = MS_between / MS_within;

% p-value
p = 1 - fcdf(F, df_between, df_within);

% Output table (similar to MATLAB)
table = {
    'Source',        'SS',          'df',           'MS',           'F';
    'Between',       SS_between,    df_between,     MS_between,     F;
    'Within',        SS_within,      df_within,      MS_within,      NaN;
    'Total',         SS_between + SS_within, N-1,    NaN,            NaN
};
end
