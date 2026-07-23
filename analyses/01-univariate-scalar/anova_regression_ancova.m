%% Jan Reglà

%% 1 - One-Way ANOVA

data = readtable('01_FunctionAnalysis_data.xlsx', 'Sheet', 'RawData');

depVariables = {'tSTRIDE', 'tSTANCE', 'tSWING', 'tDBLSTANCE', 'velMEAN', 'Total_Height'};

group = data.ClinicalTreatment;   % Independent variable

for i = 1:length(depVariables)
    var_name = depVariables{i};
    y = data.(var_name);

    % Self build anova
    [p, F, table] = anova(y, group);

    fprintf('ANOVA results for %s:\n', var_name);
    disp(table);

    % Matlab anova to compare
    [p_matlab, tbl_matlab, ~] = anova1(y, group, 'off');

    fprintf('p-value (custom): %.4f | p-value (MATLAB): %.4f\n\n', p, p_matlab);

    % Store the results in a structured array for further analysis
    results(i).variable = var_name;
    results(i).pValueCustom = p;
    results(i).pValueMatlab = p_matlab;
    results(i).FStatistic = F;
    results(i).table = table;

end

% Taking typical alpha = 0.05: tSTRIDE, tSTANCE, tDBLSTANCE, velMEAN have
% significant results. Total_height & tSWING not.
% Applying a bonferroni correction -> corrected_alpha = original_alpha/6
% corrected_alpha = 0.008333 . The same significant results are obtained.

% ANOVA ASSUMPTIONS
% 1- The independence assumption is satisfied since each observation
% corresponds to a different subject.
% 2- Residuals normality

significantVars = {'tSTRIDE', 'tSTANCE', 'tDBLSTANCE', 'velMEAN', 'Total_Height'};

groups = unique(group);

for v = 1:length(significantVars)

    var_name = significantVars{v};
    y = data.(var_name);

    fprintf('\nChecking assumptions for %s\n', var_name);

    % --- Assumption 2: Normality of residuals (Q-Q plot) ---
    residuals = zeros(size(y));

    for i = 1:length(groups)
        idx = ismember(group, groups(i));
        residuals(idx) = y(idx) - mean(y(idx));
    end

    figure;
    qqplot(residuals);
    title(['Q-Q plot of residuals for ', var_name]);
    grid on;
end

%% 2 - Linear regression with Total Height (manual implementation + validation)

x = data.Total_Height;

depVariables = {'tSTRIDE', 'tSTANCE', 'tSWING', 'tDBLSTANCE', 'velMEAN'};

fprintf('\nLINEAR REGRESSION RESULTS (manual vs MATLAB)\n');
fprintf('---------------------------------------------\n');

for i = 1:length(depVariables)

    var_name = depVariables{i};
    y = data.(var_name);

    % Remove NaNs
    validIdx = ~isnan(x) & ~isnan(y);
    x_valid = x(validIdx);
    y_valid = y(validIdx);

    n = length(x_valid);

    % ---------- Manual regression ----------
    x_bar = mean(x_valid);
    y_bar = mean(y_valid);

    Sxy = sum((x_valid - x_bar) .* (y_valid - y_bar));
    Sxx = sum((x_valid - x_bar).^2);

    beta1 = Sxy / Sxx;           
    beta0 = y_bar - beta1*x_bar;

    y_hat = beta0 + beta1*x_valid;
    residuals = y_valid - y_hat;

    SS_res = sum(residuals.^2);
    SS_tot = sum((y_valid - y_bar).^2);

    R2 = 1 - SS_res / SS_tot;

    sigma2 = SS_res / (n - 2);
    SE_beta1 = sqrt(sigma2 / Sxx);

    t_stat = beta1 / SE_beta1;
    p_value = 2 * (1 - tcdf(abs(t_stat), n - 2));

    % ---------- MATLAB regression (validation only) ----------
    mdl = fitlm(x_valid, y_valid);

    beta1_m = mdl.Coefficients.Estimate(2);
    beta0_m = mdl.Coefficients.Estimate(1);
    p_value_m = mdl.Coefficients.pValue(2);
    R2_m = mdl.Rsquared.Ordinary;

    % ---------- Print comparison ----------
    fprintf('%s:\n', var_name);
    fprintf('  Manual:  beta1 = %.5f | beta0 = %.5f | p = %.5f | R2 = %.5f\n', ...
            beta1, beta0, p_value, R2);
    fprintf('  MATLAB:  beta1 = %.5f | beta0 = %.5f | p = %.5f | R2 = %.5f\n\n', ...
            beta1_m, beta0_m, p_value_m, R2_m);

    % Store results
    regressionResults(i).variable = var_name;

    regressionResults(i).manual.beta0 = beta0;
    regressionResults(i).manual.beta1 = beta1;
    regressionResults(i).manual.pValue = p_value;
    regressionResults(i).manual.R2 = R2;

    regressionResults(i).matlab.beta0 = beta0_m;
    regressionResults(i).matlab.beta1 = beta1_m;
    regressionResults(i).matlab.pValue = p_value_m;
    regressionResults(i).matlab.R2 = R2_m;

    % Optional plot
    figure;
    scatter(x_valid, y_valid, 'filled'); hold on;
    plot(x_valid, y_hat, 'LineWidth', 2);
    xlabel('Total Height');
    ylabel(var_name);
    title(['Regression: ', var_name, ' vs Total Height']);
    legend('Data', 'Manual fit', 'Location', 'best');
    grid on;

end

% Results: tSTANCE, tDBLSTANCE, velMEAN are significally linear correlated
% to total_height. if we apply a bonferroni correction to the significance
% level, then tSTANCE has not significant results anymore.

%% 3 - Checking ANCOVA assumptions

% The ANOVA assumptions was already tested in exercise 1.
% Linear relationship between the dependent variable and the convariates was already tested in exercise 2.

% To check the assumption of homogeneity of regression slopes, we perform
% the following plots:

targetVars = {'velMEAN','tDBLSTANCE','tSTANCE'};

for tv = 1:numel(targetVars)
    targetVarName = targetVars{tv};

    H = data.Total_Height;
    Y = data.(targetVarName);
    G = categorical(data.ClinicalTreatment);

    validIdx = ~isnan(H) & ~isnan(Y) & ~isundefined(G);
    H = H(validIdx); Y = Y(validIdx); G = G(validIdx);

    groupNames = categories(G);
    k = numel(groupNames);

    figure('Name', ['Assumption Check: Slopes - ' targetVarName], 'Color', 'w');
    hold on; colors = lines(k);

    for gi = 1:k
        idx = (G == groupNames{gi});
        gName = string(groupNames{gi});
        x_group = H(idx);
        y_group = Y(idx);

        plot(x_group, y_group, 'o', ...
            'MarkerFaceColor', colors(gi,:), ...
            'MarkerEdgeColor', 'none', ...
            'DisplayName', "Data: " + gName);

        p = polyfit(x_group, y_group, 1);
        x_line = linspace(min(x_group), max(x_group), 100);
        y_line = polyval(p, x_line);

        plot(x_line, y_line, '-', 'LineWidth', 2, 'Color', colors(gi,:), ...
            'DisplayName', "Fit: " + gName + " (slope=" + num2str(p(1),'%.4g') + ")");
    end

    xlabel('Total Height (Covariate)');
    ylabel(targetVarName);
    title("Homogeneity of Slopes (visual): " + targetVarName + " vs Total Height");
    legend('Location', 'best');
    grid on; hold off;
end

% With the results from the plots, tDBLSTANCE, tSTANCE & velMEAN are not
% perfectlly parallel, especially the first two. But to continue with
% ANCOVA procedure we select velMEAN as it has the highest R2, the smallest
% p-value and the nearest to parallel among the three of them.

%% 3 - ANCOVA Analysis
% Define target dependent variables and the covariate
targetVars = {'velMEAN', 'tSTANCE', 'tDBLSTANCE'};
covariate = data.Total_Height;
groupFactor = data.ClinicalTreatment;

fprintf('\nRUNNING ANCOVA MODELS (Manual Implementation)\n');
fprintf('---------------------------------------------\n');

for i = 1:length(targetVars)
    var_name = targetVars{i};
    % The function now automatically prints the ANOVA-style table
    ancovaResults(i).output = ancova_manual(data.(var_name), covariate, groupFactor, var_name);
    ancovaResults(i).variable = var_name;
end

% Validation: Manual ANCOVA vs. MATLAB (anovan)
fprintf('\n====================================================\n');
fprintf('VALIDATION: MANUAL ANCOVA vs MATLAB BUILT-IN\n');
fprintf('====================================================\n');

for i = 1:length(targetVars)
    var_name = targetVars{i};
    y = data.(var_name);
    x = data.Total_Height;
    g = data.ClinicalTreatment;
    
    % 1. Results from your manual function
    res_man = ancovaResults(i).output;
    
    % 2. Results from official MATLAB function (anovan)
    % Replicating data cleaning to ensure identical sample sizes
    valid = ~isnan(y) & ~isnan(x) & ~isundefined(categorical(g));
    y_v = y(valid);
    x_v = x(valid);
    g_v = g(valid);
    
    % 'Continuous', 2 specifies that the second factor (x_v) is a covariate
    % 'Model', 'linear' ensures a no-interaction model (matching your manual code)
    [p_vals, tbl_matlab] = anovan(y_v, {g_v, x_v}, 'Continuous', 2, 'Model', 'linear', 'Display', 'off');
    
    % Extracting values from MATLAB's table:
    % p_vals(1) is the p-value for the Treatment factor
    % tbl_matlab{2, 6} is the F-statistic for the Treatment factor
    p_matlab = p_vals(1);
    F_matlab = tbl_matlab{2, 6};
    
    % --- Print Comparison ---
    fprintf('VARIABLE: %s\n', var_name);
    fprintf('  [MANUAL] F: %8.4f | p-val: %.6f\n', res_man.F_treat, res_man.p_treat);
    fprintf('  [MATLAB] F: %8.4f | p-val: %.6f\n', F_matlab, p_matlab);
    
end

% Normality Check (ANCOVA Residuals)
fprintf('\nGENERATING NORMALITY TESTS FOR RESIDUALS...\n');

for i = 1:length(targetVars)
    var_name = targetVars{i};
    
    % Retrieve residuals from the full model calculated previously
    res_ancova = ancovaResults(i).output.residuals_full;
    
    % Create a new figure for each variable
    figure('Name', ['ANCOVA Normality: ' var_name], 'Color', 'w');
    
    qqplot(res_ancova);
    title(['Q-Q Plot of Residuals: ', var_name]);

end
    
%% 4 - Comparison: ANOVA vs ANCOVA Results

% 1. velMEAN (Velocity)

% ANOVA TABLE (Original):
% Source      | SS       | df | MS       | F        | p-value
% -----------------------------------------------------------------
% Between     | 0.6419   | 1  | 0.6419   | 19.0230  | < 0.0001
% Within      | 2.6659   | 79 | 0.0337   | -        | -
% Total       | 3.3078   | 80 | -        | -        | -
%
% ANCOVA TABLE (Adjusted for Total_Height):
% Source      | SS       | df | MS       | F        | p-value
% -----------------------------------------------------------------
% Between     | 0.4591   | 1  | 0.4591   | 16.7190  | 0.0001
% Within      | 2.1419   | 78 | 0.0275   | -        | -
% Total       | 2.6010   | 80 | -        | -        | -
%
% OBSERVATION: 
% The 'Within' degrees of freedom dropped from 79 to 78 due to the
% covariate. The SS_Within decreased (2.66 -> 2.14), showing that height
% explains variance. However, the Treatment effect (F=16.72) remains very
% strong.

% 2. tSTANCE (Stance Time)

% ANOVA TABLE (Original):
% Source      | SS       | df | MS       | F        | p-value
% -----------------------------------------------------------------
% Between     | 0.1137   | 1  | 0.1137   | 17.1248  | 0.0001
% Within      | 0.5247   | 79 | 0.0066   | -        | -
% Total       | 0.6384   | 80 | -        | -        | -
%
% ANCOVA TABLE (Adjusted for Total_Height):
% Source      | SS       | df | MS       | F        | p-value
% -----------------------------------------------------------------
% Between     | 0.0978   | 1  | 0.0978   | 15.0200  | 0.0002
% Within      | 0.5080   | 78 | 0.0065   | -        | -
% Total       | 0.6058   | 80 | -        | -        | -
%
% OBSERVATION:
% The adjustment for height slightly reduces the F-statistic (17.1 -> 15.0),
% indicating that a small part of the group difference might be related to
% height, but the difference is still highly significant.

% 3. tDBLSTANCE (Double Stance Time)

% ANOVA TABLE (Original):
% Source      | SS       | df | MS       | F        | p-value
% -----------------------------------------------------------------
% Between     | 0.0296   | 1  | 0.0296   | 19.1438  | < 0.0001
% Within      | 0.1220   | 79 | 0.0015   | -        | -
% Total       | 0.1515   | 80 | -        | -        | -
%
% ANCOVA TABLE (Adjusted for Total_Height):
% Source      | SS       | df | MS       | F        | p-value
% -----------------------------------------------------------------
% Between     | 0.0227   | 1  | 0.0227   | 16.5280  | 0.0001
% Within      | 0.1069   | 78 | 0.0014   | -        | -
% Total       | 0.1296   | 80 | -        | -        | -
%
% OBSERVATION:
% The SS_Within reduced significantly (from 0.122 to 0.107), confirming
% the linear regression finding that height affects double stance time.
% Nevertheless, the clinical groups remain statistically distinct.


% FINAL CONCLUSION
% Comparing ANOVA and ANCOVA reveals that while 'Total_Height' is a
% valid covariate (reducing the error variance / SS_Within), it does not 
% eliminate the significance of the Clinical Treatment. The gait differences 
% are primarily driven by the condition (OA vs Treatment), not by the 
% subjects' height.