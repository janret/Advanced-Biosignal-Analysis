function out = ancova_manual(y, x, g, varName)
    % ANCOVA_MANUAL - Performs a manual One-Way ANCOVA (1 covariate, 1 factor)
    % This function calculates the treatment effect adjusted for the covariate.
    % It follows the model: y = b0 + b1*x + sum(group_dummies) + error
    
    if nargin < 4, varName = 'Variable'; end

    % --- Data preparation (force column shapes and double/categorical types) ---
    y = double(y(:));
    x = double(x(:));
    g = categorical(g);

    % --- Data cleaning (remove rows with NaNs or undefined categories) ---
    valid = ~isnan(y) & ~isnan(x) & ~isundefined(g);
    y = y(valid); 
    x = x(valid); 
    g = g(valid);

    N = numel(y);
    groups = categories(g);
    k = numel(groups);

    % --- Design dummy variables (k-1) using the first group as reference ---
    D = zeros(N, k-1);
    for j = 2:k
        D(:, j-1) = double(g == groups{j});
    end

    % --- Design Matrices ---
    X_red  = [ones(N,1), x];      % Reduced model: Intercept + Covariate
    X_full = [ones(N,1), x, D];   % Full model: Intercept + Covariate + Group Dummies

    % --- Ordinary Least Squares (OLS) fit ---
    % Solving the normal equations: (X'X)b = X'y
    b_red  = (X_red'  * X_red)  \ (X_red'  * y);
    b_full = (X_full' * X_full) \ (X_full' * y);

    % --- Calculate Sum of Squares (SS) ---
    % Residuals for both models
    res_red  = y - (X_red * b_red);
    res_full = y - (X_full * b_full);
    
    SSE_red  = sum(res_red.^2);    % Error SS for model without groups
    SSE_full = sum(res_full.^2);   % SS Within (Residual error in ANCOVA)
    
    % SS Between (Treatment effect adjusted for the covariate)
    % It represents the reduction in error when group information is added
    SS_between = SSE_red - SSE_full; 

    % --- Degrees of Freedom (df) and Mean Squares (MS) ---
    df_between = k - 1;
    df_within  = N - size(X_full, 2); % N - (1 intercept + 1 covariate + k-1 dummies)
    
    MS_between = SS_between / df_between;
    MS_within  = SSE_full / df_within;
    
    % --- F-test and p-value calculation ---
    F = MS_between / MS_within;
    p = 1 - fcdf(F, df_between, df_within);

    % --- CREATE RESULTS TABLE (ANOVA style) ---
    ancova_table = {
        'Source',   'SS',           'df',           'MS',           'F',         'Prob>F';
        'Between',  SS_between,     df_between,     MS_between,     F,           p;
        'Within',   SSE_full,       df_within,      MS_within,      NaN,         NaN;
        'Total',    SS_between+SSE_full, N-1,       NaN,            NaN,         NaN
    };

    % --- Display table in console ---
    fprintf('\nANCOVA Results for: %s\n', varName);
    disp(cell2table(ancova_table(2:end,:), 'VariableNames', ancova_table(1,:)));

    % --- Structured Output ---
    out = struct();
    out.table = ancova_table;
    out.F_treat = F;
    out.p_treat = p;
    out.residuals_full = res_full;
    out.beta_full = b_full;
    out.N = N;
    out.groups = groups;
end