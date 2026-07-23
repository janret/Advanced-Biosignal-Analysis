function [T2, F_stat, p_val, df] = hotellingT2(X1, X2)
    % hotellingT2 Performs a two-sample Hotelling's T-squared test.
    %
    % Inputs:
    %   X1, X2 - Data matrices (observations x variables)
    %
    % Outputs:
    %   T2     - Hotelling's T-squared statistic
    %   F_stat - Converted F-statistic
    %   p_val  - The resulting p-value
    %   df     - Degrees of freedom [df1, df2]

    [n1, p] = size(X1);
    [n2, ~] = size(X2);

    % Calculate Means
    mean1 = mean(X1);
    mean2 = mean(X2);
    mean_diff = mean1 - mean2;

    % Calculate Pooled Covariance Matrix (Sp)
    S1 = cov(X1);
    S2 = cov(X2);
    Sp = ((n1 - 1) * S1 + (n2 - 1) * S2) / (n1 + n2 - 2);

    % Calculate Hotelling's T^2 Statistic
    % Note: Use / for linear system solving instead of inv() for better stability
    T2 = (n1 * n2 / (n1 + n2)) * mean_diff * (Sp \ mean_diff');

    % Convert to F-statistic
    df1 = p;
    df2 = n1 + n2 - p - 1;
    F_stat = ((n1 + n2 - p - 1) / (p * (n1 + n2 - 2))) * T2;

    % Calculate p-value
    p_val = 1 - fcdf(F_stat, df1, df2);
    df = [df1, df2];
end