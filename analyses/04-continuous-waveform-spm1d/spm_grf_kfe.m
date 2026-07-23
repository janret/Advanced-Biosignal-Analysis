% Jan Reglà
% LAB04

clear; close all; clc;

% Set this to the folder where the spm1d MATLAB toolbox is installed.
spm1dRoot = fullfile('path', 'to', 'spm1dmatlab');

addpath(genpath(spm1dRoot));
rehash;

if isempty(which('spm1d.stats.ttest2'))
    error('SPM1D not found. Check spm1dRoot path.');
end

%% 1. SPM1D
alpha      = 0.05;     % Significance level
two_tailed = true;     % Two-tailed test
interp     = true;     % Interpolate cluster boundaries

dataDir = pwd;
fileGRF = fullfile(dataDir, 'GRF_Gait_Cycle.xlsx');
fileKFE = fullfile(dataDir, 'KFE_Gait_Cycle.xlsx');

Tgrf = readtable(fileGRF, detectImportOptions(fileGRF,'VariableNamingRule','preserve'));
Tkfe = readtable(fileKFE, detectImportOptions(fileKFE,'VariableNamingRule','preserve'));

group_grf = string(Tgrf{:,2});
group_kfe = string(Tkfe{:,2});

% Extract waveform columns (assumed from column 4 onward)
Ygrf = Tgrf{:,4:end};
Ykfe = Tkfe{:,4:end};

% Define gait cycle axis
xgrf = linspace(0,100,size(Ygrf,2));
xkfe = linspace(0,100,size(Ykfe,2));

% Split groups
Ygrf_con = Ygrf(group_grf=="Conservative",:);
Ygrf_tkr = Ygrf(group_grf=="TKR-planned",:);

Ykfe_con = Ykfe(group_kfe=="Conservative",:);
Ykfe_tkr = Ykfe(group_kfe=="TKR-planned",:);

fprintf('GRF: nCon=%d, nTKR=%d\n', size(Ygrf_con,1), size(Ygrf_tkr,1));
fprintf('KFE: nCon=%d, nTKR=%d\n', size(Ykfe_con,1), size(Ykfe_tkr,1));

% GRF Mean ± SD 

figure('Name','GRF - Mean ± SD','Color','w'); hold on;

mCon = mean(Ygrf_con,1,'omitnan');
sCon = std(Ygrf_con,0,1,'omitnan');

mTkr = mean(Ygrf_tkr,1,'omitnan');
sTkr = std(Ygrf_tkr,0,1,'omitnan');

patch([xgrf fliplr(xgrf)], [mCon-sCon fliplr(mCon+sCon)], ...
      'b','FaceAlpha',0.15,'EdgeColor','none');
plot(xgrf, mCon,'b','LineWidth',2);

patch([xgrf fliplr(xgrf)], [mTkr-sTkr fliplr(mTkr+sTkr)], ...
      'r','FaceAlpha',0.15,'EdgeColor','none');
plot(xgrf, mTkr,'r','LineWidth',2);

xlabel('Gait Cycle (%)');
ylabel('Vertical GRF (a.u.)');
title('GRF Mean ± SD');
legend({'Con SD','Con Mean','TKR SD','TKR Mean'},'Location','best');
grid on; xlim([0 100]);

% KFE Mean ± SD 

figure('Name','KFE - Mean ± SD','Color','w'); hold on;

mCon = mean(Ykfe_con,1,'omitnan');
sCon = std(Ykfe_con,0,1,'omitnan');

mTkr = mean(Ykfe_tkr,1,'omitnan');
sTkr = std(Ykfe_tkr,0,1,'omitnan');

patch([xkfe fliplr(xkfe)], [mCon-sCon fliplr(mCon+sCon)], ...
      'b','FaceAlpha',0.15,'EdgeColor','none');
plot(xkfe, mCon,'b','LineWidth',2);

patch([xkfe fliplr(xkfe)], [mTkr-sTkr fliplr(mTkr+sTkr)], ...
      'r','FaceAlpha',0.15,'EdgeColor','none');
plot(xkfe, mTkr,'r','LineWidth',2);

xlabel('Gait Cycle (%)');
ylabel('Knee Flexion-Extension (deg)');
title('KFE Mean ± SD');
legend({'Con SD','Con Mean','TKR SD','TKR Mean'},'Location','best');
grid on; xlim([0 100]);

% SPM1D requires non-zero variance at every node.

tol = 0;

vA = var(Ygrf_con,0,1,'omitnan');
vB = var(Ygrf_tkr,0,1,'omitnan');
keepGRF = (vA > tol) & (vB > tol);

Ygrf_con2 = Ygrf_con(:,keepGRF);
Ygrf_tkr2 = Ygrf_tkr(:,keepGRF);

vA = var(Ykfe_con,0,1,'omitnan');
vB = var(Ykfe_tkr,0,1,'omitnan');
keepKFE = (vA > tol) & (vB > tol);

Ykfe_con2 = Ykfe_con(:,keepKFE);
Ykfe_tkr2 = Ykfe_tkr(:,keepKFE);

% In the GRF data, both groups exhibited the typical double-peaked pattern
% of normal gait. The Conservative group showed slightly higher first and 
% second peaks compared to the TKR-planned group, particularly during early
%  stance and mid-stance. The variability appeared moderately large in 
% early stance, especially in the Conservative group. Overall, the waveform
%  patterns were similar, with only small amplitude differences between 
% groups.

% For KFE, both groups demonstrated a comparable flexion-extension pattern 
% across the gait cycle. The Conservative group showed slightly greater 
% knee flexion during the swing phase (around 65–80% of the gait cycle). 
% Variability was higher during the peak flexion phase in both groups. 
% Despite these small differences, the general shape and timing of the 
% curves were similar between groups.

%% 2. SPM1D TWO-SAMPLE T-TEST ----------------------
% Balanced samples are NOT required for independent t-tests.

% GRF
spmGRF  = spm1d.stats.ttest2(Ygrf_con2, Ygrf_tkr2);
spmiGRF = spmGRF.inference(alpha,'two_tailed',true,'interp',true);

disp('SPM1D Results: GRF');
disp(spmiGRF);

figure('Name','SPM1D GRF','Color','w');
spmiGRF.plot();
spmiGRF.plot_threshold_label();
spmiGRF.plot_p_values();
title('SPM1D: GRF Conservative vs TKR-planned');

% KFE
spmKFE  = spm1d.stats.ttest2(Ykfe_con2, Ykfe_tkr2);
spmiKFE = spmKFE.inference(alpha,'two_tailed',true,'interp',true);

disp('SPM1D Results: KFE');
disp(spmiKFE);

figure('Name','SPM1D KFE','Color','w');
spmiKFE.plot();
spmiKFE.plot_threshold_label();
spmiKFE.plot_p_values();
title('SPM1D: KFE Conservative vs TKR-planned');

% In the GRF SPM analysis, significant differences were found between the 
% Conservative and TKR-planned groups in several parts of the gait cycle 
% (p < 0.001). The Conservative group showed higher forces during early 
% stance and around the second peak, while differences were also observed 
% in mid-stance. This means that the loading pattern during walking is not 
% the same between groups.

% For KFE, a significant difference was found mainly during the swing phase
% (around 60–75% of the gait cycle, p = 0.004). The Conservative group 
% showed greater knee flexion compared to the TKR-planned group in this 
% phase. In the rest of the gait cycle, no significant differences 
% were detected.

%% 3. TWO-WAY ANOVA

alpha = 0.05;
rng(1);   % Reproducible downsampling


A_grf = categorical(string(Tgrf{:,2}));   % GroupName
B_grf = categorical(string(Tgrf{:,3}));   % Age

A_kfe = categorical(string(Tkfe{:,2}));
B_kfe = categorical(string(Tkfe{:,3}));

% Balance function

function idxKeep = balanceCells(A,B)

    levelsA = categories(A);
    levelsB = categories(B);

    nMin = inf;

    % Find minimum cell size
    for i = 1:numel(levelsA)
        for j = 1:numel(levelsB)
            nij = sum(A==levelsA{i} & B==levelsB{j});
            nMin = min(nMin, nij);
        end
    end

    % Downsample each cell to nMin
    idxKeep = [];
    for i = 1:numel(levelsA)
        for j = 1:numel(levelsB)
            idx = find(A==levelsA{i} & B==levelsB{j});
            idx = idx(randperm(numel(idx), nMin));
            idxKeep = [idxKeep; idx];
        end
    end

    idxKeep = sort(idxKeep);
end


idxG = balanceCells(A_grf, B_grf);

Yg = Ygrf(idxG,:);
Ag = A_grf(idxG);
Bg = B_grf(idxG);

% Remove zero-variance nodes
Yg = Yg(:, var(Yg,0,1,'omitnan') > 0);


idxK = balanceCells(A_kfe, B_kfe);

Yk = Ykfe(idxK,:);
Ak = A_kfe(idxK);
Bk = B_kfe(idxK);

% Remove zero-variance nodes
Yk = Yk(:, var(Yk,0,1,'omitnan') > 0);

% 2-way ANOVA

spmGRF  = spm1d.stats.anova2(Yg, Ag, Bg);
spmiGRF = spmGRF.inference(alpha);

spmKFE  = spm1d.stats.anova2(Yk, Ak, Bk);
spmiKFE = spmKFE.inference(alpha);


figure('Name','ANOVA2 GRF - Effects','Color','w');

for e = 1:3
    subplot(3,1,e);

    sp = spmiGRF(e);   % Extract single effect object
    sp.plot();
    sp.plot_threshold_label();
    sp.plot_p_values();

    if e==1, title('GRF: Main effect of Group'); end
    if e==2, title('GRF: Main effect of Age'); end
    if e==3, title('GRF: Interaction Group × Age'); end
end



figure('Name','ANOVA2 KFE - Effects','Color','w');

for e = 1:3
    subplot(3,1,e);

    sp = spmiKFE(e);
    sp.plot();
    sp.plot_threshold_label();
    sp.plot_p_values();

    if e==1, title('KFE: Main effect of Group'); end
    if e==2, title('KFE: Main effect of Age'); end
    if e==3, title('KFE: Interaction Group × Age'); end
end

% In the two-way ANOVA for GRF, a significant main effect of Group was 
% found in several phases of the gait cycle (p < 0.001), indicating that 
% overall loading patterns differ between the Conservative and TKR-planned 
% groups. However, no significant main effect of Age and no significant 
% Group × Age interaction were observed, meaning that age did not 
% significantly influence GRF and the group differences were consistent 
% across age categories.

% For KFE, a significant main effect of Group was detected during the swing 
% phase (around 60–75% of the gait cycle, p = 0.013), showing that knee 
% flexion differs between groups in this phase. There was no significant 
% main effect of Age and no significant interaction, suggesting that the 
% differences in knee kinematics are mainly due to group and not influenced
% by age.

%% 4. HOTELLING'S T2 TEST

alpha = 0.05;
% Remove zero-variance nodes for both variables

tol = 0;

% Ensure same nodes are valid in both signals
v1_con = var(Ygrf_con,0,1,'omitnan');
v1_tkr = var(Ygrf_tkr,0,1,'omitnan');
v2_con = var(Ykfe_con,0,1,'omitnan');
v2_tkr = var(Ykfe_tkr,0,1,'omitnan');

keepNodes = (v1_con>tol & v1_tkr>tol & v2_con>tol & v2_tkr>tol);

Ygrf_con2 = Ygrf_con(:,keepNodes);
Ygrf_tkr2 = Ygrf_tkr(:,keepNodes);

Ykfe_con2 = Ykfe_con(:,keepNodes);
Ykfe_tkr2 = Ykfe_tkr(:,keepNodes);

% Stack variables along 3rd dimension:
% dimension = [subjects × nodes × variables]

YA = cat(3, Ygrf_con2, Ykfe_con2);
YB = cat(3, Ygrf_tkr2, Ykfe_tkr2);

% HOTELLING'S T2 TEST 

spmT2  = spm1d.stats.hotellings2(YA, YB);
spmiT2 = spmT2.inference(alpha);

disp('===== Hotelling''s T² Results (GRF + KFE) =====');
disp(spmiT2);

figure('Name','Hotelling T2','Color','w');
spmiT2.plot();
spmiT2.plot_threshold_label();
spmiT2.plot_p_values();
title('Hotelling''s T²: Conservative vs TKR-planned (GRF + KFE)');

% In the Hotelling's T² analysis (GRF + KFE together), significant 
% differences were found between the Conservative and TKR-planned groups 
% in several phases of the gait cycle (p < 0.05). Significant clusters 
% appeared during early stance, mid-stance, and especially during late 
% stance/swing (around 55–70%), with p-values ranging from 0.035 to 0.004. 
% This means that when GRF and KFE are analysed jointly, the overall gait 
% pattern differs between groups. Therefore, the multivariate test confirms 
% that the two groups present combined biomechanical differences across 
% important phases of walking.
%% 5. 
% The mean±SD plots (Exercise 1) are useful to visualize trends, but 
% they are not a statistical test, so they can’t tell us if differences 
% are significant across the gait cycle.

% The two-sample SPM t-tests (Exercise 2) are strong for answering a clear 
% question: do the groups differ in GRF? do they differ in KFE? In your 
% results they detected clear significant clusters (GRF in multiple phases, 
% KFE mainly in swing), so they are very informative, but they treat GRF 
% and KFE separately.

% The 2-way ANOVA (Exercise 3) is best when you want to study effects of 
% two factors (Group and Age) and their interaction. In your case, it 
% showed a main Group effect (GRF and KFE) but no Age effect and no 
% interaction, so it mainly confirms that the difference is due to Group 
% and not driven by Age. However, it required balancing (loss of subjects) 
% and it’s not the most direct tool if your main goal is just 
% “compare groups”.

% The Hotelling’s T² (Exercise 4) is the best overall approach here, 
% because it tests GRF + KFE together as a multivariate pattern across 
% the gait cycle. Your plot shows several significant clusters (p < 0.05), 
% meaning the groups differ when we consider the combined biomechanics, not 
% just one variable at a time. This is stronger and more realistic 
% biomechanically (gait differences are often multi-variable), and it 
% avoids multiple separate tests (GRF test + KFE test).