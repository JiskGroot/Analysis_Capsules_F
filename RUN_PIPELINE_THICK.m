% RUN_PIPELINE_THICK
% Entry point for the thick-quartile dataset (Nilson).
% Uses analyses_thick/ for dataset-specific scripts and config_thick()
% for configuration. Does not touch analyses/ or results/ from the
% standard pipeline.

clearvars;
close all;
clc;

repoRoot = fileparts(mfilename('fullpath'));

addpath(repoRoot);
addpath(genpath(fullfile(repoRoot, 'analyses_thick')));
addpath(genpath(fullfile(repoRoot, 'core')));
addpath(genpath(fullfile(repoRoot, 'utils')));

cfg = config_thick(); %#ok<NASGU>
repoRoot = cfg.repoRoot;

%% Analyses
% Geometry of RFs
run(fullfile(repoRoot, 'analyses_thick', 'line_stimuli', 'Line_Stimuli_thick.m'));

% THICKNESS ANALYSIS — activity movies, time courses, attention dprime, attention movies
run(fullfile(repoRoot, 'analyses_thick', 'thick_analysis', 'Analyse_Thick.m'));
