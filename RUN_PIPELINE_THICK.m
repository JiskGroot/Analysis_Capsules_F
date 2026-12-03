% RUN_PIPELINE
% Entry point to initialize paths/config and manually run selected analyses.

clearvars;
close all;
clc;

% Repository root (this file is expected at the root).
repoRoot = fileparts(mfilename('fullpath'));

% Add only relevant code folders (avoid data/output directories).
addpath(repoRoot);
addpath(genpath(fullfile(repoRoot, 'analyses_thick_N')));
addpath(genpath(fullfile(repoRoot, 'core')));
addpath(genpath(fullfile(repoRoot, 'utils')));

% Load configuration from config_thick.m
cfg = config_thick(); %#ok<NASGU>
repoRoot = cfg.repoRoot;

% -------------------------------------------------------------------------
% Run options by analysis category (uncomment what you want to execute)
% -------------------------------------------------------------------------

% LINE STIMULI — builds Tall_V1/V4/IT_thick_N.mat for all three areas
run(fullfile(repoRoot, 'analyses_thick_N', 'line_stimuli', 'Line_Stimuli.m'));

thicknessSel = 0;
% run(fullfile(repoRoot, 'analyses_thick_N', 'line_stimuli', 'Analyse_Line_Stimuli.m'));       % V1: SNR, ColorTune, Resp_capsules_N_thick.mat
% run(fullfile(repoRoot, 'analyses_thick_N', 'line_stimuli', 'Analyse_Line_Stimuli_V4.m'));  % V4
% run(fullfile(repoRoot, 'analyses_thick_N', 'line_stimuli', 'Analyse_Line_Stimuli_IT.m'));  % IT

% run(fullfile(repoRoot, 'analyses_thick_N', 'line_stimuli', 'Attention_Line_Stimuli.m'));
% run(fullfile(repoRoot, 'analyses_thick_N', 'line_stimuli', 'Attention_Line_Stimuli_V4.m'));
% run(fullfile(repoRoot, 'analyses_thick_N', 'line_stimuli', 'Attention_Line_Stimuli_IT.m'));

% OUT_colorAtt = Attention_ColorPref_Line_Stimuli(); % interaction between color tuning and attention
% 
% % LATENCY
% run(fullfile(repoRoot, 'analyses_thick_N', 'latency', 'Latency_analysis_SVM.m'));
% % run(fullfile(repoRoot, 'analyses_thick_N', 'latency','Latency_analysis_color.m'));
% % run(fullfile(repoRoot, 'analyses_thick_N', 'latency', 'Latency_analysis_color_integrated.m'));
% % run(fullfile(repoRoot, 'analyses_thick_N', 'latency', 'Latency_analysis_execSVM_fast.m'));
% 
% % DECODING
% % run(fullfile(repoRoot, 'analyses_thick_N', 'decoding', 'Color_SVM.m')); - missing
% % color_tune_chans
% run(fullfile(repoRoot, 'analyses_thick_N', 'decoding', 'Color_decoding_V1.m'));
% % run(fullfile(repoRoot, 'analyses_thick_N', 'decoding', 'time_resolved_SVM.m'));
% 
% % PSTH
% % run(fullfile(repoRoot, 'analyses_thick_N', 'psth', 'PSTH_colorPref_V1.m'));
% run(fullfile(repoRoot, 'analyses_thick_N', 'psth', 'PSTH_colorPref_V1_grayDist.m'));
% 
% % RF OVERLAY
% run(fullfile(repoRoot, 'analyses_thick_N', 'rf_overlay', 'RF_on_stim_V1.m'));
% run(fullfile(repoRoot, 'analyses_thick_N', 'rf_overlay', 'RF_on_stim.m'));
% % run(fullfile(repoRoot, 'analyses_thick_N', 'rf_overlay', 'AlignBitmapsRFs.m'));
% % run(fullfile(repoRoot, 'analyses_thick_N', 'rf_overlay', 'AllRFs_AlignBitmaps.m'));
% 
% % COLOR TUNING
% run(fullfile(repoRoot, 'analyses_thick_N', 'color_tuning', 'ColorTuning_Capsules.m'));
% run(fullfile(repoRoot, 'analyses_thick_N', 'color_tuning', 'color_tuning_cone.m')); % nothign to plot
% 
% % STIMULUS GENERATION
% run(fullfile(repoRoot, 'analyses_thick_N', 'stimulus_generation', 'Eval_RANDTAB.m')); % all repeats identical
% run(fullfile(repoRoot, 'analyses_thick_N', 'stimulus_generation', 'makle_randatab_shapes_compl.m')); % requires toolbox
% 
% % EXPLORATORY
% run(fullfile(repoRoot, 'analyses_thick_N', 'exploratory', 'Find_stimulus_pairs.m'));
% run(fullfile(repoRoot, 'analyses_thick_N', 'exploratory', 'Compare_Paolos_SNR_Color_SNR.m'));
% run(fullfile(repoRoot, 'analyses_thick_N', 'exploratory', 'test_incl_criteria.m'));
% 
% % MOVIE
% thicknessSel = 1;
% run(fullfile(repoRoot, 'analyses_thick_N', 'movie', 'Make_V1_activity_movie.m'));
% run(fullfile(repoRoot, 'analyses_thick_N', 'movie', 'Make_V4_activity_movie_thick_N.m'));
% run(fullfile(repoRoot, 'analyses_thick_N', 'movie', 'Make_IT_activity_movie_thick_N.m'));

