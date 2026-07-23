%% Jan Reglà

% 1. Load Data
filename = '01_FunctionAnalysis_data.xlsx';
data = readtable(filename);

group_var = data.ClinicalTreatment;
var_names = {'tSTRIDE', 'tSTANCE', 'tSWING', 'tDBLSTANCE', 'velMEAN'};

% 2. Extract Data Matrix Y
Y = table2array(data(:, var_names));


% 3. Define Groups
groups = unique(group_var);

% 4. Split Data
X1 = Y(strcmp(group_var, groups{1}), :); % Data for Group: Conservative
X2 = Y(strcmp(group_var, groups{2}), :); % Data for Group: TKR Planned

n1 = size(X1, 1);
n2 = size(X2, 1);
p  = size(X1, 2); % Number of variables

% 5. Calculate Means
mean1 = mean(X1);
mean2 = mean(X2);

% 6. Calculate Covariance Matrices
S1 = cov(X1);
S2 = cov(X2);

% 7. Calculate Pooled Covariance Matrix (Sp)
Sp = ((n1 - 1) * S1 + (n2 - 1) * S2) / (n1 + n2 - 2);

% 8. Calculate Hotelling's T^2 Statistic
mean_diff = mean1 - mean2;

T2 = (n1 * n2 / (n1 + n2)) * mean_diff * inv(Sp) * mean_diff';

% 9. Convert to F-statistic
F_stat = ((n1 + n2 - p - 1) / (p * (n1 + n2 - 2))) * T2;

% Degrees of Freedom
df1 = p;
df2 = n1 + n2 - p - 1;

% 10. Calculate p-value
p_val = 1 - fcdf(F_stat, df1, df2);

% 11. Display Results
fprintf('Results:\n');
fprintf('  T-squared Statistic : %.4f\n', T2);
fprintf('  F-Statistic         : %.4f\n', F_stat);
fprintf('  Degrees of Freedom  : (%d, %d)\n', df1, df2);
fprintf('  p-value             : %.4e\n', p_val);

if p_val < 0.05
    fprintf('  Conclusion          : SIGNIFICANT difference between groups.\n');
else
    fprintf('  Conclusion          : NO significant difference between groups.\n');
end

% Verification of Results using built-in function
[d, p_manova] = manova1(Y, group_var);
fprintf('  (Check vs manova1 p-val : %.4e)\n', p_manova);

% The pval obtained with our manual computation was 7.2200e-04, and the one
% obtained with the built-in function for verification was 7.1797e-04,
% which is almost identical.

%% Exercise 6


% 1. UNIVARIATE APPROACH (Laboratory 1 - One-Way ANOVA)
% Methodology:
%   In the previous session, we performed five independent One-Way ANOVAs, 
%   treating each kinematic variable (tSTRIDE, tSTANCE, velMEAN, etc.) as 
%   an isolated metric.
%
% Results & Limitations:
%   While we found significant differences in velocity and stance times, 
%   this "variable-by-variable" approach has a major flaw: it assumes 
%   independence between variables. In biomechanics, gait parameters are 
%   physiologically coupled (e.g., velocity is correlated with stride time). 
%   Testing them separately ignores this correlation and increases the risk 
%   of Type I Error (false positives).


% 2. MULTIVARIATE APPROACH (Laboratory 2 - Hotelling's T^2)
% Methodology:
%   In this session, we implemented Hotelling's T^2 test, which compares 
%   the Mean Vectors of the two groups simultaneously in a 5-dimensional 
%   space.
%
% The Key Difference (Covariance):
%   Unlike the separate ANOVAs, Hotelling's T^2 incorporates the Pooled 
%   Covariance Matrix (Sp) into the calculation.
%   By including Sp, the test accounts for the correlations between 
%   variables. It measures the statistical distance between the groups 
%   based on the joint distribution of the data.

% 3. CONCLUSION
%   The multivariate analysis (Lab 2) is statistically more robust than the 
%   univariate analysis (Lab 1). While Lab 1 told us which specific 
%   variables were different, Lab 2 confirms that the overall biomechanical 
%   profile (the pattern of movement) is significantly different between 
%   Conservative and TKR patients, properly controlling for the 
%   interdependency of the gait parameters.
