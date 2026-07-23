% ==================================================================
%               SPM - BMD
% ==================================================================
clear all
close all

% Set this to the folder where the spm1d MATLAB toolbox is installed.
spm1dRoot = fullfile('path', 'to', 'spm1dmatlab');
addpath(genpath(spm1dRoot));
% Load all the tables to test
% -----------------------------------------------------------------
%Load Control Cort

load('ControlCort_00.mat');

%Load Fract Cort
load('FractCort_00.mat');





%t-test Cortical 00
%--------------------------------------
%(1) Conduct SPM analysis:
spmBMD       = spm1d.stats.ttest2(ControlCort, FractCort);
spmiBMD      = spmBMD.inference(0.025, 'two_tailed',true, 'interp',true);
disp(spmiBMD)

%(2) Plot:
figure (1)
title("BMD Cortical")
spmiBMD.plot();
spmiBMD.plot_threshold_label();
spmiBMD.plot_p_values();

