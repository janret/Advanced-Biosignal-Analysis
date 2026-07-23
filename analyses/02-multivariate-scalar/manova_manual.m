function T = manova_manual(Y, treatment, age)
%MANOVA_MANUAL Two-way MANOVA (Treatment, Age, Treatment×Age)
% Returns a table with Wilks' Lambda + F approx + p-value for each effect.

    % Data prep 
    Y = double(Y);
    [N, p] = size(Y);
    treatment = categorical(treatment);
    age       = categorical(age);
    levT = categories(treatment);  a = numel(levT);
    levA = categories(age);        b = numel(levA);
    mu = mean(Y, 1);
    
    % Cell means/sizes
    cellN    = zeros(a, b);
    cellMean = cell(a, b);
    for i = 1:a
        for k = 1:b
            idx = (treatment == levT{i}) & (age == levA{k});
            nk  = sum(idx);
            cellN(i,k) = nk;
            if nk > 0
                cellMean{i,k} = mean(Y(idx, :), 1);
            else
                cellMean{i,k} = nan(1, p);
            end
        end
    end
    
    %  Marginal means (weighted) 
    n_i = sum(cellN, 2);
    n_k = sum(cellN, 1)';
    
    mean_i = nan(a, p);
    for i = 1:a
        acc = zeros(1, p);
        for k = 1:b
            if cellN(i,k) > 0
                acc = acc + cellN(i,k) * cellMean{i,k};
            end
        end
        mean_i(i,:) = acc / n_i(i);
    end
    
    mean_k = nan(b, p);
    for k = 1:b
        acc = zeros(1, p);
        for i = 1:a
            if cellN(i,k) > 0
                acc = acc + cellN(i,k) * cellMean{i,k};
            end
        end
        mean_k(k,:) = acc / n_k(k);
    end
    
    %  Residual SSP (within cells)
    SSP_res = zeros(p, p);
    nonEmptyCells = 0;
    for i = 1:a
        for k = 1:b
            nk = cellN(i,k);
            if nk > 0
                nonEmptyCells = nonEmptyCells + 1;
                idx = (treatment == levT{i}) & (age == levA{k});
                m   = cellMean{i,k};
                Yc  = Y(idx, :) - m;
                SSP_res = SSP_res + (Yc' * Yc);
            end
        end
    end
    
    % SSP for effects 
    SSP_fac1 = zeros(p, p);
    for i = 1:a
        d = mean_i(i,:) - mu;
        SSP_fac1 = SSP_fac1 + n_i(i) * (d' * d);
    end
    
    SSP_fac2 = zeros(p, p);
    for k = 1:b
        d = mean_k(k,:) - mu;
        SSP_fac2 = SSP_fac2 + n_k(k) * (d' * d);
    end
    
    SSP_int = zeros(p, p);
    for i = 1:a
        for k = 1:b
            nk = cellN(i,k);
            if nk > 0
                d = cellMean{i,k} - mean_i(i,:) - mean_k(k,:) + mu;
                SSP_int = SSP_int + nk * (d' * d);
            end
        end
    end
    
    % Total corrected SSP
    Y0 = Y - mu;
    SSP_cor = Y0' * Y0;
    
    % df 
    df_fac1 = a - 1;
    df_fac2 = b - 1;
    df_int  = (a - 1) * (b - 1);
    df_res = N - nonEmptyCells;
    df_tot = N - 1;
    
    
    % Wilks' Lambda: Lambda = |E| / |E + H|
    % Factor 1. Clinical Treatment 
    Lambda1 = det(SSP_res) / det(SSP_res + SSP_fac1);
    Lambda1 = min(max(Lambda1, realmin), 1);
    s1      = min(p, df_fac1);
    df1_1   = p * df_fac1;
    if s1 > 0
        df2_1 = s1 * (df_res - (p - df_fac1 + 1)/2) - (p*df_fac1 - 2)/2;
        y1    = Lambda1^(1/s1);
        F1    = ((1 - y1)/y1) * (df2_1/df1_1);
        pval1 = 1 - fcdf(F1, df1_1, df2_1);
    else
        F1 = NaN; pval1 = NaN; df1_1 = NaN; df2_1 = NaN;
    end
    row1 = table("Clinical Treatment", det(SSP_fac1), df_fac1, Lambda1, F1, df1_1, df2_1, pval1, ...
        'VariableNames', {'Source_of_variation','SSP_Det','dfSS','WilksLambda','F_Stat','df1','df2','P_Value'});
        
    % Factor 2. Age Group
    Lambda2 = det(SSP_res) / det(SSP_res + SSP_fac2);
    Lambda2 = min(max(Lambda2, realmin), 1);
    s2      = min(p, df_fac2);
    df1_2   = p * df_fac2;
    if s2 > 0
        df2_2 = s2 * (df_res - (p - df_fac2 + 1)/2) - (p*df_fac2 - 2)/2;
        y2    = Lambda2^(1/s2);
        F2    = ((1 - y2)/y2) * (df2_2/df1_2);
        pval2 = 1 - fcdf(F2, df1_2, df2_2);
    else
        F2 = NaN; pval2 = NaN; df1_2 = NaN; df2_2 = NaN;
    end
    row2 = table("Age Group", det(SSP_fac2), df_fac2, Lambda2, F2, df1_2, df2_2, pval2, ...
        'VariableNames', {'Source_of_variation','SSP_Det','dfSS','WilksLambda','F_Stat','df1','df2','P_Value'});
        
    % Interaction 
    Lambda3 = det(SSP_res) / det(SSP_res + SSP_int);
    Lambda3 = min(max(Lambda3, realmin), 1);
    s3      = min(p, df_int);
    df1_3   = p * df_int;
    if s3 > 0
        df2_3 = s3 * (df_res - (p - df_int + 1)/2) - (p*df_int - 2)/2;
        y3    = Lambda3^(1/s3);
        F3    = ((1 - y3)/y3) * (df2_3/df1_3);
        pval3 = 1 - fcdf(F3, df1_3, df2_3);
    else
        F3 = NaN; pval3 = NaN; df1_3 = NaN; df2_3 = NaN;
    end
    row3 = table("Treatment x Age", det(SSP_int), df_int, Lambda3, F3, df1_3, df2_3, pval3, ...
        'VariableNames', {'Source_of_variation','SSP_Det','dfSS','WilksLambda','F_Stat','df1','df2','P_Value'});
        
    % Residual + Total rows
    row4 = table("Residual (Error)", det(SSP_res), df_res, NaN, NaN, NaN, NaN, NaN, ...
        'VariableNames', {'Source_of_variation','SSP_Det','dfSS','WilksLambda','F_Stat','df1','df2','P_Value'});
        
    row5 = table("Total (Corrected)", det(SSP_cor), df_tot, NaN, NaN, NaN, NaN, NaN, ...
        'VariableNames', {'Source_of_variation','SSP_Det','dfSS','WilksLambda','F_Stat','df1','df2','P_Value'});
        
    T = [row1; row2; row3; row4; row5];

end