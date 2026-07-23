% Jan Reglà
% LAB05
%% Exercise 1

clear; close all; clc;

% Set this to a single subject's recording file (e.g. a "Before" trial).
filePath = fullfile('path', 'to', 'Data', 'Before', 'N02');

T = readtable(filePath);
X = table2array(T);

t  = X(:,2);
P0 = X(:,15);
P1 = X(:,16);

kneeR = X(:,7);    % right knee flexion
kneeL = X(:,12);   % left knee flexion

figure

subplot(2,1,1)
plot(t,P0,'LineWidth',1.5); hold on
plot(t,P1,'LineWidth',1.5)
grid on
legend('P0','P1')
ylabel('GRF (N)')
title('Vertical GRF')

subplot(2,1,2)
plot(t,kneeR,'LineWidth',1.5); hold on
plot(t,kneeL,'LineWidth',1.5)
grid on
legend('Right knee','Left knee')
ylabel('Knee flexion (deg)')
xlabel('Time (s)')
title('Right vs Left knee')

% P0: right
% P1: left

%% Exercise 2

% Variable selection:
% We selected right hip rotation and lumbar rotation as representative
% variables of global movement synchronization.
%
% Hip rotation reflects lower-limb rotational movement, which is directly
% involved in the exercise execution. Lumbar rotation represents trunk
% rotational behavior and integrates the contribution of both lower limbs.
%
% The coordination between hip and lumbar rotation provides information
% about inter-segmental synchronization between lower limb motion and
% trunk control.

%% Exercise 3

% Set this to a single subject's recording file (e.g. a "Before" trial).
filePath = fullfile('path', 'to', 'Data', 'Before', 'N02');

T = readtable(filePath);
X = table2array(T);

time    = X(:,2);          % Time (s)
hipR    = X(:,6);          % Right hip rotation (deg)
lumbar  = X(:,14);         % Lumbar rotation (deg)

% Remove linear trends and offsets
hipR   = detrend(hipR);
lumbar = detrend(lumbar);

% HILBERT TRANSFORM
% Compute analytic signals
zHip = hilbert(hipR);
zLum = hilbert(lumbar);

% Instantaneous phase extraction
phiHip = angle(zHip);
phiLum = angle(zLum);

% Compute phase difference
dphi = phiHip - phiLum;

% MEAN RESULTANT LENGTH

% Convert phase differences into complex unit vectors
complexVectors = exp(1i * dphi);

% Compute Mean Resultant Length (MRL)
MRL = abs(mean(complexVectors));

% RENORMALIZED MRL

N = length(dphi);
RMRL = (N * MRL - 1) / (N - 1);

fprintf('Mean Resultant Length (MRL)  = %.4f\n', MRL);
fprintf('Renormalized MRL (RMRL)      = %.4f\n\n', RMRL);

figure('Color','w');

% Raw signals
subplot(3,1,1)
plot(time, hipR, 'LineWidth', 1.2); hold on;
plot(time, lumbar, 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('Angle (deg)');
legend('Right hip rotation','Lumbar rotation');
title('Raw signals used for synchronization analysis');

% Instantaneous phase
subplot(3,1,2)
plot(time, phiHip, 'LineWidth', 1.2); hold on;
plot(time, phiLum, 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('Phase (rad)');
legend('\phi_{HipR}','\phi_{Lumbar}');
title('Instantaneous phase (Hilbert transform)');
ylim([-pi pi]);

% Phase difference
subplot(3,1,3)
plot(time, dphi, 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('\Delta\phi (rad)');
title('Phase difference');
ylim([-pi pi]);

%% Exercise 4

% Set this to the root data folder containing the "Before" and "After" subfolders.
rootFolder  = fullfile('path', 'to', 'Data');
beforeFolder = fullfile(rootFolder, "Before");
afterFolder  = fullfile(rootFolder, "After");

B = dir(beforeFolder);
B = B(~[B.isdir]);                 % keep only files

% Subject IDs are like "N02", "N03", ...
subjectIDs = strings(numel(B),1);
for k = 1:numel(B)
    % Extract pattern N + digits from filename
    tok = regexp(B(k).name, 'N\d+', 'match', 'once');
    subjectIDs(k) = string(tok);
end

subjectIDs = unique(subjectIDs);
subjectIDs = subjectIDs(subjectIDs ~= "");   % remove empties
subjectIDs = sort(subjectIDs);

RMRL_before = nan(numel(subjectIDs),1);
RMRL_after  = nan(numel(subjectIDs),1);


for s = 1:numel(subjectIDs)
    sid = subjectIDs(s);

    % BEFORE "Nxx"
    beforeFile = findFileContaining(beforeFolder, sid);

    % AFTER "Nxx" "Post Intervention"
    afterFile  = findFileContaining(afterFolder, sid);

    % Compute RMRL for each condition if file exists
    if beforeFile ~= ""
        RMRL_before(s) = computeRMRL(beforeFile);
    end
    if afterFile ~= ""
        RMRL_after(s)  = computeRMRL(afterFile);
    end
end


results = table(subjectIDs, RMRL_before, RMRL_after, ...
    'VariableNames', {'Subject','RMRL_Before','RMRL_After'});

disp(results);


function filePath = findFileContaining(folderPath, subjectID)
% Find the first file in folderPath whose name contains subjectID (e.g., "N02")

    L = dir(folderPath);
    L = L(~[L.isdir]);

    filePath = "";
    for i = 1:numel(L)
        if contains(L(i).name, subjectID, 'IgnoreCase', true)
            filePath = fullfile(folderPath, L(i).name);
            return
        end
    end
end

function RMRL = computeRMRL(filePath)
% Compute Renormalized Mean Resultant Length (RMRL) using:
% - Right hip rotation (col 6)
% - Lumbar rotation (col 14)
%
% Steps: detrend -> hilbert -> phase -> phase diff -> MRL -> RMRL

    T = readtable(filePath);
    X = table2array(T);

    hipR   = detrend(X(:,6));
    lumbar = detrend(X(:,14));

    phiHip = angle(hilbert(hipR));
    phiLum = angle(hilbert(lumbar));

    dphi = phiHip - phiLum;

    MRL = abs(mean(exp(1i*dphi)));

    N = length(dphi);
    RMRL = (N*MRL - 1) / (N - 1);
end

%% Exercise 5

% Set these to your local data folder and gender lookup file.
rootFolder = fullfile('path', 'to', 'Data');
results = readtable(fullfile(rootFolder,"RMRL_results.csv"));
genderT = readtable(fullfile('path', 'to', 'Gender.xlsx'));


subj_res = string(results{:,1});
subj_gen = replace(string(genderT{:,1}),"NK","N");

[~,loc] = ismember(subj_res, subj_gen);

before = results.RMRL_Before;
after  = results.RMRL_After;

g_txt = string(genderT{loc,2});
gender = zeros(size(g_txt));
gender(g_txt=="Male") = 1;   % 0=Female, 1=Male


Y = [before after];   % n x 2 matrix
n = size(Y,1);

grandMean = mean(Y(:));

% SUMS OF SQUARES

% Total SS
SS_total = sum((Y(:) - grandMean).^2);

% Training effect (within)
mean_training = mean(Y);
SS_training = n * sum((mean_training - grandMean).^2);

% Gender effect (between)
mean_subj = mean(Y,2);

mean_F = mean(mean_subj(gender==0));
mean_M = mean(mean_subj(gender==1));

nF = sum(gender==0);
nM = sum(gender==1);

SS_gender = nF*(mean_F - grandMean)^2 + ...
            nM*(mean_M - grandMean)^2;

% Interaction (Training x Gender) 
mean_F_before = mean(before(gender==0));
mean_F_after  = mean(after(gender==0));

mean_M_before = mean(before(gender==1));
mean_M_after  = mean(after(gender==1));

SS_interaction = ...
nF*((mean_F_before - mean_F - mean_training(1) + grandMean)^2 + ...
    (mean_F_after  - mean_F - mean_training(2) + grandMean)^2) + ...
nM*((mean_M_before - mean_M - mean_training(1) + grandMean)^2 + ...
    (mean_M_after  - mean_M - mean_training(2) + grandMean)^2);

% --- Error ---
SS_error = SS_total - SS_training - SS_gender - SS_interaction;

% DEGREES OF FREEDOM

df_training = 1;
df_gender = 1;
df_interaction = 1;
df_error = 2*n - 4;

% MEAN SQUARES

MS_training = SS_training / df_training;
MS_gender = SS_gender / df_gender;
MS_interaction = SS_interaction / df_interaction;
MS_error = SS_error / df_error;

% F VALUES

F_training = MS_training / MS_error;
F_gender = MS_gender / MS_error;
F_interaction = MS_interaction / MS_error;

% P VALUES

p_training = 1 - fcdf(F_training, df_training, df_error);
p_gender = 1 - fcdf(F_gender, df_gender, df_error);
p_interaction = 1 - fcdf(F_interaction, df_interaction, df_error);


fprintf('\n========== TWO-WAY MIXED ANOVA ==========\n');
fprintf('Source            SS        df        MS        F        p\n');
fprintf('-------------------------------------------------------------\n');
fprintf('Training      %8.5f     %d    %8.5f   %6.3f   %.5f\n', ...
    SS_training, df_training, MS_training, F_training, p_training);
fprintf('Gender        %8.5f     %d    %8.5f   %6.3f   %.5f\n', ...
    SS_gender, df_gender, MS_gender, F_gender, p_gender);
fprintf('Interaction   %8.5f     %d    %8.5f   %6.3f   %.5f\n', ...
    SS_interaction, df_interaction, MS_interaction, F_interaction, p_interaction);
fprintf('Error         %8.5f     %d    %8.5f\n', ...
    SS_error, df_error, MS_error);
fprintf('Total         %8.5f\n', SS_total);

% The analysis assumes normality, independence of observations, homogeneity 
% of variances between genders, and sphericity for the within-subject 
% factor. All assumptions were considered satisfied as required.

% No significant main effect of Training was found, F(1,18) = 0.852, 
% p = 0.368. There was also no significant main effect of Gender, 
% F(1,18) = 1.019, p = 0.326. Furthermore, the Training × Gender interaction 
% was not significant, F(1,18) = 1.280, p = 0.273. These results suggest 
% that synchronization did not significantly change after training and did 
% not differ between genders.