%% Jan Reglà
clear; clc; close all;

%% 1 - One-Way ANOVA (Exercise 1)
% Factor: Clinical Treatment. Variable: Mean across 3 time points.

fileXLSX = "02_ForceAnalysis_data_Repeated.xlsx";
sheetName = "Raw_Data";
try
    T = readtable(fileXLSX, "Sheet", sheetName);
catch
    T = readtable(fileXLSX + " - Raw_Data.csv");
end

% Identify force variables (starting with 'fR')
varNames = string(T.Properties.VariableNames);
forceVars = varNames(startsWith(varNames, "fR"));

% Compute mean per subject (collapse time dimension)
G = groupsummary(T, ["PatientID","GroupName"], "mean", forceVars);
meanForceVars = "mean_" + forceVars;
group = categorical(G.GroupName);

results = table('Size',[numel(meanForceVars) 3], ...
    'VariableTypes',["string","double","double"], ...
    'VariableNames',["Variable","pValue","F"]);
alpha = 0.05;

fprintf('EXERCISE 1: ONE-WAY ANOVA RESULTS\n');
for i = 1:numel(meanForceVars)
    y = G.(meanForceVars(i));
    
    % Call custom anova function
    [p, F, anovaTable] = anova(y, group);
    
    results.Variable(i) = forceVars(i);
    results.pValue(i)   = p;
    results.F(i)        = F;
    
    fprintf("\n--- %s ---\n", forceVars(i));
    disp(anovaTable);
end

results = sortrows(results, "pValue", "ascend");
disp("Summary of Exercise 1 (sorted by p-value):");
disp(results);


%% 2 - Mixed ANOVA (Exercise 2)
% Factors: Time (Repeated) and Clinical Treatment (Between).

fprintf('\n\nEXERCISE 2: MIXED ANOVA RESULTS\n');

% Reload and clean data
data = T; 
warning('off', 'MATLAB:table:ModifiedAndSavedVarnames');
data.Properties.VariableNames = matlab.lang.makeValidName(data.Properties.VariableNames);

% Identify variables again
allVars = data.Properties.VariableNames;
varList = {};
for i = 1:length(allVars)
    name = allVars{i};
    if startsWith(name, 'f') && isnumeric(data.(name))
        varList{end+1} = name;
    end
end

resultsSummary = table('Size',[length(varList), 7], ...
    'VariableTypes', {'string', 'double', 'double', 'double', 'double', 'double', 'double'}, ...
    'VariableNames', {'Variable', 'p_Group', 'p_Time', 'p_Inter', 'Val_pGroup', 'Val_pTime', 'Val_pInter'});

for i = 1:length(varList)
    currentVar = varList{i};
    
    % Preprocess: Convert from Long to Wide format
    wideData = unstack(data(:, {'PatientID', 'GroupName', 'Sample', currentVar}), currentVar, 'Sample');
   
    
    timeCols = setdiff(wideData.Properties.VariableNames, {'PatientID', 'GroupName'});
    timeCols = sort(timeCols); 
    
    Y = table2array(wideData(:, timeCols)); 
    G = categorical(wideData.GroupName);
    
    % Remove incomplete subjects
    idx_valid = ~any(isnan(Y), 2);
    Y = Y(idx_valid, :);
    G = G(idx_valid);
    wideDataValid = wideData(idx_valid, :); 
    
    % Manual Calculation
    res_manual = mixed_anova_manual(Y, G);
    
    % Display Table
    fprintf('\n--- %s ---\n', currentVar);
    disp(res_manual.ANOVA_Table);
    
    % Validation with MATLAB toolboxes
    p_Group_Matlab = NaN; p_Time_Matlab = NaN; p_Inter_Matlab = NaN;
    
    Time = [1; 2; 3];
    withinDesign = table(Time, 'VariableNames', {'Time'});
    modelFormula = sprintf('%s-%s ~ GroupName', timeCols{1}, timeCols{end});
    rm = fitrm(wideDataValid, modelFormula, 'WithinDesign', withinDesign);
    
    ranovaTbl = ranova(rm);
    anovaTbl  = anova(rm);
    
    p_Time_Matlab  = ranovaTbl.pValue(1); 
    p_Inter_Matlab = ranovaTbl.pValue(2); 
    p_Group_Matlab = anovaTbl.pValue(2);  
    
    
    % Store Results
    resultsSummary.Variable(i) = currentVar;
    resultsSummary.p_Group(i) = res_manual.p_Group;
    resultsSummary.p_Time(i)  = res_manual.p_Time;
    resultsSummary.p_Inter(i) = res_manual.p_Inter;
    resultsSummary.Val_pGroup(i) = p_Group_Matlab;
    resultsSummary.Val_pTime(i)  = p_Time_Matlab;
    resultsSummary.Val_pInter(i) = p_Inter_Matlab;
end

disp("Summary of Exercise 2 (p-values):");
disp(resultsSummary(:, {'Variable', 'p_Group', 'p_Time', 'p_Inter'}));


%% 3 - Comparison of Results (Exercise 3)


%  COMPARISON BETWEEN EXERCISE 1 (ONE-WAY) AND EXERCISE 2 (MIXED ANOVA)
% 
% 1. Methodological Consistency (Between-Subjects Effect)
% 
% Comparing the results from Exercise 1 and Exercise 2 reveals that the p-values 
% regarding the "Group" factor (Clinical Treatment) are identical. For instance, 
% variables such as fRGRAPM (p=0.0035) and fRHPIEM (p=0.0435) were found significant 
% in both analyses, while fRGRVEM (p=0.527) was non-significant in both. 
% This occurs because performing a One-Way ANOVA on the subject's average across 
% time points is mathematically equivalent to the "Between-Subjects" test within 
% a Mixed ANOVA. Both methods effectively test whether the overall magnitude of 
% the force differs between the TKR and Conservative groups.
% 
% 2. The Limitation of Averaging
% 
% While the One-Way ANOVA correctly identifies differences in overall magnitude, 
% it fails to capture the dynamic nature of the gait cycle. By averaging the 
% three time samples into a single scalar value, Exercise 1 discards the 
% "Within-Subjects" variance. The Mixed ANOVA in Exercise 2 demonstrates that 
% the Time factor is highly significant for almost all variables (p approx 0), 
% confirming that the forces change drastically during the stance phase.
% 
% 3. Clinical Relevance of the Interaction (Group x Time)
% 
% The most critical finding provided exclusively by the Mixed ANOVA is the 
% Interaction effect. Variables such as fRGRVEM or fRKAPM showed no significant 
% differences in the One-Way ANOVA (meaning the average force is the same for 
% both groups). However, the Mixed ANOVA revealed a highly significant 
% Group x Time interaction.
% 
% This indicates that while the quantity of force is similar, the pattern of 
% application differs significantly between groups. For example, one group may 
% exhibit higher forces at initial contact that decrease later, while the other 
% shows the inverse trend. The One-Way ANOVA fails to detect these differences 
% because the opposing trends cancel each other out when averaged. 
% Therefore, the Mixed ANOVA is essential to understand that clinical treatment 
% affects the STRATEGY of movement rather than just the total load.
