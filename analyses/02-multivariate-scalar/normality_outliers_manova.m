%% LAB03 - Multivariate Normality and MANOVA
% Jan Reglà
clear; clc; close all;

%% 1. Verification of normality

filename = '01_FunctionAnalysis_v3_data.xlsx';
data = readtable(filename);

vars = {'tSTRIDE','tSTANCE','tSWING','tDBLSTANCE','velMEAN'};

maxIter  = 10;
kIQR     = 2;      % outlier if outside [Q1 - 2*IQR, Q3 + 2*IQR]
dropFrac = 0.5;    % if would remove >= 50% subjects -> drop variable

dataClean   = data;
removedVars = {};

hasID = ismember('ID', dataClean.Properties.VariableNames);
if hasID
    removedIDs = [];
else
    removedRowIdx = [];
end

j = 1;
while j <= numel(vars)

    v = vars{j};

    % if the variable is not present, skip
    if ~ismember(v, dataClean.Properties.VariableNames)
        j = j + 1;
        continue;
    end

    fprintf('\nProcessing variable: %s\n', v);

    % iterative IQR outlier detection
    tempKeepMask      = true(height(dataClean),1);
    totalToRemoveMask = false(height(dataClean),1);

    for it = 1:maxIter
        x  = dataClean.(v);
        xw = x(tempKeepMask);

        Q1   = prctile(xw,25);
        Q3   = prctile(xw,75);
        IQRv = Q3 - Q1;

        low  = Q1 - kIQR*IQRv;
        high = Q3 + kIQR*IQRv;

        outLocal = (xw < low) | (xw > high);
        nOut = nnz(outLocal);

        fprintf('  Iter %d: outliers found = %d (n=%d)\n', it, nOut, numel(xw));

        if nOut == 0
            break;
        end

        idxKeep = find(tempKeepMask);
        outIdxGlobal = idxKeep(outLocal);

        totalToRemoveMask(outIdxGlobal) = true;
        tempKeepMask(outIdxGlobal)      = false;
    end

    nBefore    = height(dataClean);
    nRemove    = nnz(totalToRemoveMask);
    fracRemove = nRemove / nBefore;

    % drop variable vs remove rows
    if fracRemove >= dropFrac
        fprintf('  → Would remove >=50%% subjects. DROPPING variable: %s\n\n', v);

        dataClean.(v) = [];
        removedVars{end+1} = v; 
        vars(j) = [];          % remove from list, do NOT increment j

    else
       
        if nRemove > 0
            if hasID
                removedIDs = [removedIDs; dataClean.ID(totalToRemoveMask)]; 
            else
                removedRowIdx = [removedRowIdx; find(totalToRemoveMask)];  
            end
            dataClean(totalToRemoveMask,:) = [];
        end

        j = j + 1; 
    end
end

fprintf('\nOUTLIERS\n');
fprintf('Final subjects: %d\n', height(dataClean));
fprintf('Dropped variables:\n');
disp(removedVars');
fprintf('Removed subjects: %d\n', numel(unique(removedIDs)));

% Final boxplots
remainingGait = intersect({'tSTRIDE','tSTANCE','tSWING','tDBLSTANCE','velMEAN'}, ...
                          dataClean.Properties.VariableNames, 'stable');
if ~isempty(remainingGait)
    figure('Color','w');
    for k = 1:numel(remainingGait)
        subplot(2,3,k);
        boxplot(dataClean.(remainingGait{k}));
        title([remainingGait{k}, ' (final)']);
    end
end



%% UNIVARIATE NORMALITY - QQ Correlation Coefficient Test

vars = intersect({'tSTRIDE','tSTANCE','tSWING','tDBLSTANCE','velMEAN'}, ...
                 dataClean.Properties.VariableNames, 'stable');

alpha = 0.05;

fprintf('=====================================\n');
fprintf('UNIVARIATE NORMALITY (QQ correlation)\n');
fprintf('=====================================\n\n');

n = height(dataClean);
fprintf('Sample size n = %d\n', n);

% Critical value from table 
% n around 80 → use n=75 row 
if n >= 75 && n < 100
    r_critical = 0.9838;   % alpha=0.05, n=75
elseif n >= 100 && n < 150
    r_critical = 0.9873;   % n=100
elseif n >= 60 && n < 75
    r_critical = 0.9801;   % n=60
else
    r_critical = 0.95;     % fallback (should not happen normally)
end

fprintf('Critical value (alpha=0.05) = %.4f\n\n', r_critical);

for i = 1:length(vars)

    x = dataClean.(vars{i});
    x = x(~isnan(x));
    x_sorted = sort(x);
    nVar = length(x_sorted);

    % Theoretical normal quantiles
    p = ((1:nVar)' - 0.5)/nVar;
    z = norminv(p,0,1);

    % Correlation coefficient
    r = corr(x_sorted, z);

    % QQ Plot
    figure;
    plot(z, x_sorted,'o')
    hold on
    plot(z, z*std(x_sorted)+mean(x_sorted),'r','LineWidth',2)
    xlabel('Theoretical Quantiles')
    ylabel('Sample Quantiles')
    title(['QQ plot - ', vars{i}])

    % Results
    fprintf('Variable: %s\n', vars{i});
    fprintf('r = %.4f\n', r);

    if r > r_critical
        fprintf('→ Normality NOT rejected\n\n');
    else
        fprintf('→ Normality rejected\n\n');
    end
end


%% MULTIVARIATE OUTLIERS AND NORMALITY (Mahalanobis + Chi-square)

var_names = intersect({'tSTRIDE','tSTANCE','tSWING','velMEAN'}, dataClean.Properties.VariableNames, 'stable');

Y0 = dataClean{:, var_names};
dataMV0 = dataClean;

n0 = size(Y0,1);
p  = size(Y0,2);


fprintf('=====================================\n');
fprintf('MULTIVARIATE OUTLIERS -> MULTIVARIATE NORMALITY\n');
fprintf('Vars: %s\n', strjoin(var_names, ', '));
fprintf('Initial n = %d, p = %d\n', n0, p);
fprintf('=====================================\n');

% 1) MULTIVARIATE OUTLIERS Mahalanobis
mu0 = mean(Y0, 1);
S0  = cov(Y0);
S0_inv = inv(S0);

D2_0 = zeros(n0,1);
for i = 1:n0
    d = Y0(i,:) - mu0;
    D2_0(i) = d * S0_inv * d';
end

alpha_mv = 0.05;              
thr = chi2inv(1 - alpha_mv, p); 1 - alpha;

outlier_idx = find(D2_0 > thr);

fprintf('\nMultivariate outliers\n');
fprintf('alpha = %.4f\n', alpha_mv);
fprintf('Threshold = chi2inv(1-alpha, df=%d) = %.4f\n', p, thr);
fprintf('Outliers found = %d\n', numel(outlier_idx));

if ~isempty(outlier_idx)
    if ismember('ID', dataMV0.Properties.VariableNames)
        fprintf('Outlier IDs: %s\n', num2str(dataMV0.ID(outlier_idx)'));
    else
        fprintf('Outlier row indices (in filtered table): %s\n', num2str(outlier_idx'));
    end
end

% Remove outliers
dataMV = dataMV0;
dataMV(outlier_idx,:) = [];

Y = dataMV{:, var_names};
n = size(Y,1);

fprintf('n after multivariate outlier removal = %d\n', n);

% 2) MULTIVARIATE NORMALITY (QQ plot vs chi-square)

mu = mean(Y, 1);
S  = cov(Y);
S_inv = inv(S);

D2 = zeros(n,1);
for i = 1:n
    d = Y(i,:) - mu;
    D2(i) = d * S_inv * d';
end

prob = ((1:n)' - 0.5)/n;
chi_theoretical = chi2inv(prob, p);

figure('Color','w');
plot(chi_theoretical, sort(D2), 'o');
hold on
plot(chi_theoretical, chi_theoretical, 'r', 'LineWidth', 2);
xlabel('Chi-square theoretical quantiles');
ylabel('Ordered Mahalanobis D^2');
title('Multivariate Normality QQ Plot (after outlier removal)');
r_mv = corr(sort(D2), chi_theoretical);
fprintf('\nMultivariate normality (after cleaning)\n');
fprintf('QQ correlation r = %.4f\n', r_mv);

%% 2 We select tSWING and velMEAN with the highest QQ-plot regression

%% 3) HOTELLING T2 TEST

% Automatic Variable Selection
% We verify which 2 variables have the highest normality (correlation r)
% using the cleaned data

varsAll = {'tSTRIDE','tSTANCE','tSWING','tDBLSTANCE','velMEAN'};
r_values = zeros(length(varsAll), 1);

fprintf('\nVariable Selection for Hotelling T2\n');
for i = 1:length(varsAll)
    vn = varsAll{i};
    if ismember(vn, dataMV.Properties.VariableNames)
        colData = dataMV.(vn);
        % Calculate QQ correlation
        n_samples = length(colData);
        prob = ((1:n_samples)' - 0.5) / n_samples;
        theoretical = norminv(prob);
        sortedData = sort(colData);
        
        % Correlation between theoretical and observed quantiles
        corrMatrix = corrcoef(theoretical, sortedData);
        r_values(i) = corrMatrix(1,2);
        fprintf('%s: r = %.4f\n', vn, r_values(i));
    else
        r_values(i) = -1; % Variable not found
    end
end

% Sort and pick top 2
[~, sortIdx] = sort(r_values, 'descend');
selectedVars = varsAll(sortIdx(1:2));

fprintf('Selected Variables (Highest r): %s and %s\n', selectedVars{1}, selectedVars{2});


% Prepare Groups
% Identify the grouping column (handle spaces/underscores)
if ismember('ClinicalTreatment', dataMV.Properties.VariableNames)
    groupCol = dataMV.ClinicalTreatment;
elseif ismember('Clinical_Treatment', dataMV.Properties.VariableNames)
    groupCol = dataMV.Clinical_Treatment;
else
    groupCol = dataMV.("Clinical Treatment"); % Try original name
end

% Convert to string/cell if it is categorical or numeric, to ensure correct splitting
if iscategorical(groupCol)
    groupCol = cellstr(char(groupCol));
elseif isnumeric(groupCol)
    groupCol = cellstr(string(groupCol));
end

uniqueGroups = unique(groupCol);
% Remove empty groups (if any)
uniqueGroups(cellfun(@isempty, uniqueGroups)) = [];

if numel(uniqueGroups) ~= 2
    error('Hotelling T2 requires exactly 2 groups. Found: %d', numel(uniqueGroups));
end

group1 = uniqueGroups{1};
group2 = uniqueGroups{2};

% Split Data
mask1 = strcmp(groupCol, group1);
mask2 = strcmp(groupCol, group2);

X1 = dataMV{mask1, selectedVars};
X2 = dataMV{mask2, selectedVars};

fprintf('\nHOTELLING T2 TEST\n');
fprintf('Comparison: Group "%s" (n=%d) vs Group "%s" (n=%d)\n', group1, size(X1,1), group2, size(X2,1));

% Run Test
[T2, F_stat, p_val, df] = hotellingT2(X1, X2);

fprintf('Hotelling T2 Statistic: %.4f\n', T2);
fprintf('F-Statistic:            %.4f\n', F_stat);
fprintf('Degrees of Freedom:     [%d, %d]\n', df(1), df(2));
fprintf('P-value:                %.4e\n', p_val);

alpha_t2 = 0.05;
if p_val < alpha_t2
    fprintf('Reject H0 (Significant difference between groups)\n');
else
    fprintf('Fail to reject H0 (No significant difference)\n');
end

% The Hotelling T² test was recomputed using the reduced dataset including 
% only two variables. While the T² statistic decreased compared to Lab 02 
% (14.63 vs 25.33), this is expected due to the reduction in dimensionality
% (p=2 instead of p=5). The F-statistic increased (7.21 vs 4.81), 
% indicating a stronger relative group separation in the reduced 
% variable space.
% Both analyses yielded statistically significant results, 
% confirming a multivariate difference between Conservative and TKR-planned
% groups. Therefore, the conclusion remains unchanged.

%% 4) MANOVA (Two Factors: Clinical Treatment & Age)

Y = dataMV{:, selectedVars};
[n, p] = size(Y);

% Identify Factors
if ismember('AgeGroup', dataMV.Properties.VariableNames)
    ageCol = dataMV.AgeGroup;
else
    ageCol = dataMV.Age;
end

if ismember('ClinicalTreatment', dataMV.Properties.VariableNames)
    treatCol = dataMV.ClinicalTreatment;
elseif ismember('Clinical_Treatment', dataMV.Properties.VariableNames)
    treatCol = dataMV.Clinical_Treatment;
else
    treatCol = dataMV.("Clinical Treatment");
end

Fa_Treat = categorical(treatCol);
Fb_Age   = categorical(ageCol);

% Run MANOVA
Tman = manova_manual(Y, Fa_Treat, Fb_Age);  

% Display MANOVA Table
fprintf('\n============================================================================================================\n');
fprintf('                                          MANOVA RESULTS TABLE\n');
fprintf('                              (n=%d, Dependent Vars: %s, %s)\n', n, selectedVars{1}, selectedVars{2});
fprintf('------------------------------------------------------------------------------------------------------------\n');
fprintf('%-20s | %-12s | %-6s | %-10s | %-9s | %-5s | %-6s | %-10s\n', ...
    'Source of variation','SSP (Det)','dfSS','Wilks','F','df1','df2','p-value');
fprintf('------------------------------------------------------------------------------------------------------------\n');

for r = 1:height(Tman)

    name = Tman.Source_of_variation(r);
    detS = Tman.SSP_Det(r);
    dfSS = Tman.dfSS(r);

    if isnan(Tman.WilksLambda(r))
        fprintf('%-20s | %12.4e | %6d | %10s | %9s | %5s | %6s | %10s\n', ...
            name, detS, dfSS, '-', '-', '-', '-', '-');
    else
        fprintf('%-20s | %12.4e | %6d | %10.4f | %9.4f | %5d | %6.2f | %10.4e\n', ...
            name, detS, dfSS, Tman.WilksLambda(r), Tman.F_Stat(r), ...
            Tman.df1(r), Tman.df2(r), Tman.P_Value(r));
    end

end

fprintf('============================================================================================================\n');



% A two-way MANOVA was performed including Clinical Treatment and Age Group
% as fixed factors and velMEAN and tSWING as dependent variables (n = 74).
% A significant multivariate effect of Clinical Treatment was observed 
% (Wilks' λ = 0.8220, F(2,69) = 7.47, p = 0.00116), indicating a 
% statistically significant difference between treatment groups when the 
% gait variables were analyzed jointly. In contrast, Age Group did not show
% a statistically significant multivariate effect (Wilks' λ = 0.9212, 
% F(2,69) = 2.95, p = 0.0590). Likewise, the Treatment × Age interaction 
% was not statistically significant (Wilks' λ = 0.9480, F(2,69) = 1.89, 
% p = 0.1584), suggesting that the effect of clinical treatment on gait 
% parameters does not differ across age groups.
% Compared to LAB 01, where separate univariate ANOVAs revealed highly
% significant differences between clinical groups for individual gait 
% variables, the present multivariate analysis confirms that the treatment
% effect remains statistically significant when the dependent variables are
% analyzed simultaneously, demonstrating that the observed differences are 
% robust at the multivariate level and not driven by a single isolated variable.