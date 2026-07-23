function out = mixed_anova_manual(Y, G)
% MIXED_ANOVA_MANUAL Manual implementation of Mixed ANOVA (Split-plot)
% Inputs:
%   Y: Matrix (N x b) -> Rows = Subjects, Cols = Time points
%   G: Vector (N x 1) -> Group for each subject
% Outputs:
%   out: Struct containing p-values and the formatted ANOVA table.

    % 1. Dimensions and Preparation
    [N, b] = size(Y);          
    if ~iscategorical(G), G = categorical(G); end
    groups = unique(G);        
    a = length(groups);        
    
    % 2. Calculate Means
    grandMean = mean(Y(:));           
    subjMeans = mean(Y, 2);           
    timeMeans = mean(Y, 1);           
    
    n_i = zeros(a, 1);
    groupMeans = zeros(a, 1);
    cellMeans = zeros(a, b);          
    
    for i = 1:a
        idx = (G == groups(i));
        Y_sub = Y(idx, :);
        n_i(i) = sum(idx);            
        groupMeans(i) = mean(Y_sub(:)); 
        cellMeans(i, :) = mean(Y_sub, 1);
    end

    % 3. Sum of Squares (SS)
    SS_Total = sum((Y(:) - grandMean).^2);
    
    % Between Subjects
    SS_Subj = b * sum((subjMeans - grandMean).^2);
    SS_Group = 0;
    for i = 1:a
        SS_Group = SS_Group + n_i(i) * (groupMeans(i) - grandMean)^2;
    end
    SS_Group = SS_Group * b; 
    SS_ErrorBetween = SS_Subj - SS_Group;
    
    % Within Subjects
    SS_Within = SS_Total - SS_Subj;
    SS_Time = N * sum((timeMeans - grandMean).^2);
    SS_Inter = 0;
    for i = 1:a
        for k = 1:b
            effect = cellMeans(i,k) - groupMeans(i) - timeMeans(k) + grandMean;
            SS_Inter = SS_Inter + n_i(i) * (effect^2);
        end
    end
    SS_ErrorWithin = SS_Within - SS_Time - SS_Inter;

    % 4. Degrees of Freedom (df)
    df_Group = a - 1;
    df_ErrorBetween = N - a;
    df_Time = b - 1;
    df_Inter = (a - 1) * (b - 1);
    df_ErrorWithin = (N - a) * (b - 1);

    % 5. Mean Squares (MS) and F-statistics
    MS_Group = SS_Group / df_Group;
    MS_ErrorBetween = SS_ErrorBetween / df_ErrorBetween;
    F_Group = MS_Group / MS_ErrorBetween;
    
    MS_Time = SS_Time / df_Time;
    MS_Inter = SS_Inter / df_Inter;
    MS_ErrorWithin = SS_ErrorWithin / df_ErrorWithin;
    
    F_Time = MS_Time / MS_ErrorWithin;
    F_Inter = MS_Inter / MS_ErrorWithin;

    % 6. P-values
    p_Group = 1 - fcdf(F_Group, df_Group, df_ErrorBetween);
    p_Time  = 1 - fcdf(F_Time,  df_Time,  df_ErrorWithin);
    p_Inter = 1 - fcdf(F_Inter, df_Inter, df_ErrorWithin);

    % 7. Output
    out.p_Group = p_Group;
    out.p_Time = p_Time;
    out.p_Inter = p_Inter;
    
    % Create formatted table
    RowNames = {'Group'; 'Error(Between)'; 'Time'; 'Interaction'; 'Error(Within)'; 'Total'};
    SS_col = [SS_Group; SS_ErrorBetween; SS_Time; SS_Inter; SS_ErrorWithin; SS_Total];
    df_col = [df_Group; df_ErrorBetween; df_Time; df_Inter; df_ErrorWithin; N*b-1];
    MS_col = [MS_Group; MS_ErrorBetween; MS_Time; MS_Inter; MS_ErrorWithin; NaN];
    F_col  = [F_Group; NaN; F_Time; F_Inter; NaN; NaN];
    P_col  = [p_Group; NaN; p_Time; p_Inter; NaN; NaN];
    
    out.ANOVA_Table = table(SS_col, df_col, MS_col, F_col, P_col, ...
        'RowNames', RowNames, ...
        'VariableNames', {'SS', 'df', 'MS', 'F', 'pValue'});
end