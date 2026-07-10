% RUN_PIPELINE_FIGARO.m
% Entry point for the Figaro (Monkey 2) analysis pipeline.
% Mirrors RUN_PIPELINE.m for Nilson plus Figaro-specific IT/V4/noise-correlation analyses.
%
% Figaro channel layout : V1=1:512, IT=513:832, V4=833:1024
% Figaro session column : ALLMAT(:,10)  (Nilson uses ALLMAT(:,11))
% Figaro arrays         : all available (detected from ALLMAT(:,2))

% RTAB has BMP coords: 

clearvars;
close all;
clc;

repoRoot = fileparts(mfilename('fullpath'));

addpath(repoRoot);
addpath(genpath(fullfile(repoRoot, 'analyses_figaro')));
addpath(genpath(fullfile(repoRoot, 'core')));
addpath(genpath(fullfile(repoRoot, 'utils')));

cfg = config_figaro();
repoRoot = cfg.repoRoot;

% -------------------------------------------------------------------------
% Run options by analysis category (uncomment what you want to execute)
% -------------------------------------------------------------------------

figBase = fullfile(cfg.resultsRoot, 'results', 'fig_figaro');
saveFigs = @(subDir) save_open_figs(fullfile(figBase, subDir));

% LINE STIMULI — V4 (builds Tall_V4_lines_F.mat on first run, skips if exists)
run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Line_Stimuli_V4.m'));
run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Analyse_Line_Stimuli_V4.m'));
saveFigs('V4');
close all

% LINE STIMULI — IT (builds Tall_IT_lines_F.mat on first run, skips if exists)
run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Line_Stimuli_IT.m'));
run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Analyse_Line_Stimuli_IT.m'));
saveFigs('IT');
close all

% LINE STIMULI — V1
run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Line_Stimuli.m'));
run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Analyse_Line_Stimuli.m'));
run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Attention_Line_Stimuli.m'));
OUT_colorAtt = Attention_ColorPref_Line_Stimuli(); % interaction between color tuning and attention
saveFigs('V1');
close all

% LATENCY
run(fullfile(repoRoot, 'analyses_figaro', 'latency', 'Latency_analysis_SVM.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'latency', 'Latency_analysis_color.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'latency', 'Latency_analysis_color_integrated.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'latency', 'Latency_analysis_execSVM_fast.m'));
saveFigs('latency');
close all

% DECODING
% run(fullfile(repoRoot, 'analyses_figaro', 'decoding', 'Color_SVM.m'));
run(fullfile(repoRoot, 'analyses_figaro', 'decoding', 'Color_decoding_V1.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'decoding', 'time_resolved_SVM.m'));
saveFigs('V1');
close all

% PSTH
% run(fullfile(repoRoot, 'analyses_figaro', 'psth', 'PSTH_colorPref_V1.m'));
run(fullfile(repoRoot, 'analyses_figaro', 'psth', 'PSTH_colorPref_V1_grayDist.m'));
saveFigs('V1');
close all

% RF OVERLAY
run(fullfile(repoRoot, 'analyses_figaro', 'rf_overlay', 'RF_on_stim_V1.m'));
run(fullfile(repoRoot, 'analyses_figaro', 'rf_overlay', 'RF_on_stim.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'rf_overlay', 'AlignBitmapsRFs.m'));
run(fullfile(repoRoot, 'analyses_figaro', 'rf_overlay', 'AllRFs_AlignBitmaps.m'));
saveFigs('rf_overlay');
close all

% COLOR TUNING
run(fullfile(repoRoot, 'analyses_figaro', 'color_tuning', 'ColorTuning_Capsules.m'));
% color_tuning_cone.m requires col_tune_chans set by Latency_analysis_color.m —
% uncomment that latency script first, then uncomment the line below.
% run(fullfile(repoRoot, 'analyses_figaro', 'color_tuning', 'color_tuning_cone.m'));
saveFigs('color_tuning');
close all

% STIMULUS GENERATION
run(fullfile(repoRoot, 'analyses_figaro', 'stimulus_generation', 'Eval_RANDTAB.m'));
% makle_randatab_shapes_compl.m is excluded: it calls clear all (destroys workspace)
% and uses hardcoded network paths. Run it standalone if needed.
saveFigs('stimulus_gen');
close all

% EXPLORATORY
run(fullfile(repoRoot, 'analyses_figaro', 'exploratory', 'Find_stimulus_pairs.m'));
run(fullfile(repoRoot, 'analyses_figaro', 'exploratory', 'Compare_Paolos_SNR_Color_SNR.m'));
run(fullfile(repoRoot, 'analyses_figaro', 'exploratory', 'test_incl_criteria.m'));
saveFigs('exploratory');
close all

% MOVIE
run(fullfile(repoRoot, 'analyses_figaro', 'movie', 'make_activity_movie.m'));
run(fullfile(repoRoot, 'analyses_figaro', 'movie', 'make_activity_movie_wrapper_safe.m'));
saveFigs('movie');
