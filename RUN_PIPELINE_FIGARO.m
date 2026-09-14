% RUN_PIPELINE_FIGARO.m
% Entry point for the Figaro (Monkey 2) analysis pipeline.
% Mirrors RUN_PIPELINE.m for Nilson plus Figaro-specific IT/V4/noise-correlation analyses.
%
% Figaro channel layout : V1=1:512, IT=513:832, V4=833:1024
% Figaro session column : ALLMAT(:,10)  (Nilson uses ALLMAT(:,11))
% Figaro arrays         : all available (detected from ALLMAT(:,2))
%
% Figure output layout:
%   results/fig_figaro/V1/  - all V1 figures and movies
%   results/fig_figaro/V4/  - all V4 figures and movies
%   results/fig_figaro/IT/  - all IT figures and movies

clearvars;
close all;
clc;

% mfilename('fullpath') is empty in batch mode, so hardcode the repo root.
repoRoot = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';

addpath(repoRoot);
addpath(genpath(fullfile(repoRoot, 'analyses_figaro')));
addpath(genpath(fullfile(repoRoot, 'core')));
addpath(genpath(fullfile(repoRoot, 'utils')));

cfg = config_figaro();
repoRoot = cfg.repoRoot;

% -------------------------------------------------------------------------
% saveFigs helper: all V1-only sections use the V1 subfolder.
% Region-specific sections call save_open_figs directly with their folder.
% -------------------------------------------------------------------------
saveFigs = @() save_open_figs(cfg.figDirV1);

% =========================================================================
% LINE STIMULI — GEOMETRY TABLES (one per region)
% Each builds the per-stimulus RF geometry table and saves to results/.
% Figures (example RF overlay) are saved immediately to the region folder.
% Region-specific workspace variables are cleared after saving so they
% cannot leak into subsequent analyses.
% =========================================================================

% --- V1 geometry ---
run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Line_Stimuli.m'));
save_open_figs(cfg.figDirV1);
close all
% 
% % --- V4 geometry ---
run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Line_Stimuli_V4.m'));
save_open_figs(cfg.figDirV4);
close all
clear Tall_V4 x_rf y_rf RFrange ExampleStimulus T objSites widthPx monkeySuffix outFile skipBuild
% 
% % --- IT geometry ---
run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Line_Stimuli_IT.m'));
save_open_figs(cfg.figDirIT);
close all
clear Tall_IT x_rf y_rf RFrange ExampleStimulus T objSites widthPx monkeySuffix outFile skipBuild
% 
% % =========================================================================
% % V1 ANALYSIS
% % Analyse_Line_Stimuli.m generates Resp_capsules_F_d12.mat and
% % SNR_capsules_F_d12.mat which V4 and IT analyses load from disk.
% % All V4/IT analysis sections therefore run after this block.
% % =========================================================================
% 
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Analyse_Line_Stimuli.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Attention_Line_Stimuli.m'));
% OUT_colorAtt_V1 = Attention_ColorPref_Line_Stimuli();
% saveFigs();
% close all
% 
% % LATENCY (V1)
% run(fullfile(repoRoot, 'analyses_figaro', 'latency', 'Latency_analysis_SVM.m'));
% % run(fullfile(repoRoot, 'analyses_figaro', 'latency', 'Latency_analysis_color.m'));
% % run(fullfile(repoRoot, 'analyses_figaro', 'latency', 'Latency_analysis_color_integrated.m'));
% % run(fullfile(repoRoot, 'analyses_figaro', 'latency', 'Latency_analysis_execSVM_fast.m'));
% saveFigs();
% close all
% 
% % DECODING (V1)
% % run(fullfile(repoRoot, 'analyses_figaro', 'decoding', 'Color_SVM.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'decoding', 'Color_decoding_V1.m'));
% % run(fullfile(repoRoot, 'analyses_figaro', 'decoding', 'time_resolved_SVM.m'));
% saveFigs();
% close all
% 
% % PSTH (V1)
% % run(fullfile(repoRoot, 'analyses_figaro', 'psth', 'PSTH_colorPref_V1.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'psth', 'PSTH_colorPref_V1_grayDist.m'));
% saveFigs();
% close all
% 
% % RF OVERLAY (V1)
% run(fullfile(repoRoot, 'analyses_figaro', 'rf_overlay', 'RF_on_stim_V1.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'rf_overlay', 'RF_on_stim.m'));
% % run(fullfile(repoRoot, 'analyses_figaro', 'rf_overlay', 'AlignBitmapsRFs.m'));
% % run(fullfile(repoRoot, 'analyses_figaro', 'rf_overlay', 'AllRFs_AlignBitmaps.m')); % requires pure binary bitmaps
% saveFigs();
% close all
% 
% % COLOR TUNING (V1)
% run(fullfile(repoRoot, 'analyses_figaro', 'color_tuning', 'ColorTuning_Capsules.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'color_tuning', 'color_tuning_cone.m'));
% saveFigs();
% close all
% 
% % STIMULUS GENERATION
% run(fullfile(repoRoot, 'analyses_figaro', 'stimulus_generation', 'Eval_RANDTAB.m'));
% % run(fullfile(repoRoot, 'analyses_figaro', 'stimulus_generation', 'makle_randatab_shapes_compl.m')); % requires Mapping Toolbox (circcirc)
% saveFigs();
% close all
% 
% % EXPLORATORY
% run(fullfile(repoRoot, 'analyses_figaro', 'exploratory', 'Find_stimulus_pairs.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'exploratory', 'Compare_Paolos_SNR_Color_SNR.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'exploratory', 'test_incl_criteria.m'));
% saveFigs();
% close all
% 
% % V1 MOVIES (activity + attention post-affine)
run(fullfile(repoRoot, 'analyses_figaro', 'movie', 'Make_V1_activity_movie.m'));
run(fullfile(repoRoot, 'analyses_figaro', 'movie', 'Make_V1_attention_movie.m'));
save_open_figs(cfg.figDirV1);
close all
% 
% % =========================================================================
% % V4 ANALYSIS
% % Depends on Resp_capsules_F_d12.mat generated by Analyse_Line_Stimuli.m.
% % All figures save to cfg.figDirV4 (results/fig_figaro/V4/).
% % =========================================================================
% 
% % SNR screening, GC distribution, RF overlay on example stimulus
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Analyse_Line_Stimuli_V4.m'));
% 
% % Attention index, grouped along_GC analysis, sigmoid fit
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Attention_Line_Stimuli_V4.m'));
% 
% % Color x attention interaction (4-way: best/worst color x attended/non-attended)
% OUT_colorAtt_V4 = Attention_ColorPref_Line_Stimuli_V4();
% 
% % Attention index histogram
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Attention_Histogram_V4.m'));
% 
% % Color tuning index distribution (V4)
% run(fullfile(repoRoot, 'analyses_figaro', 'color_tuning', 'ColorTuning_Capsules_V4.m'));
% 
% % PSTH: response to best/worst color and background (V4)
% run(fullfile(repoRoot, 'analyses_figaro', 'psth', 'PSTH_colorPref_V4.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'psth', 'PSTH_targetColor_V4.m'));
% 
% % Color decoding (V4)
% run(fullfile(repoRoot, 'analyses_figaro', 'decoding', 'Color_decoding_V4.m'));
% 
% % V4 movies (activity + attention post-affine)
run(fullfile(repoRoot, 'analyses_figaro', 'movie', 'Make_V4_activity_movie.m'));
run(fullfile(repoRoot, 'analyses_figaro', 'movie', 'Make_V4_attention_movie.m'));

save_open_figs(cfg.figDirV4);
close all
% 
% % =========================================================================
% % IT ANALYSIS
% % Depends on Resp_capsules_F_d12.mat generated by Analyse_Line_Stimuli.m.
% % All figures save to cfg.figDirIT (results/fig_figaro/IT/).
% % =========================================================================
% 
% % Overall IT responsiveness, GC distribution, RF overlay
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Analyse_Line_Stimuli_IT.m'));
% 
% % Attention index histogram (using RF.m centers)
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Attention_Histogram_IT_RFm.m'));
% 
% % Grouped IT attention by RF eccentricity + sigmoid fits (mirrors V1/V4 GC analysis)
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Attention_Eccentricity_IT_RFm.m'));
% 
% % Color x attention interaction (IT, RF.m-center based)
% OUT_colorAtt_IT = Attention_ColorPref_Line_Stimuli_IT_RFm();
% 
% % Color tuning index distribution (IT, Gaussian RF)
% run(fullfile(repoRoot, 'analyses_figaro', 'color_tuning', 'ColorTuning_Capsules_IT.m'));
% 
% % PSTH: response to best/worst color (IT, RF.m-center based)
% run(fullfile(repoRoot, 'analyses_figaro', 'psth', 'PSTH_colorPref_IT_RFm.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'psth', 'PSTH_targetColor_IT_RFm.m'));
% 
% % Target-color attention tuning: activity by color of the attended target,
% % independent of stimulus location
% OUT_targetColorAtt_IT = Attention_ColorPref_Line_Stimuli_IT_RFm();
% 
% % Color decoding (IT, RF.m-center based)
% run(fullfile(repoRoot, 'analyses_figaro', 'decoding', 'Color_decoding_IT_RFm.m'));
% 
% % IT movies (activity + attention post-affine)
run(fullfile(repoRoot, 'analyses_figaro', 'movie', 'Make_IT_activity_movie.m'));
run(fullfile(repoRoot, 'analyses_figaro', 'movie', 'Make_IT_attention_movie.m'));

% --- IT-specific analyses (Tier 2 from TODO document) ---

% Gaussian RF / pRF occupancy analysis
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'GaussianOccupancy_Tuning_IT.m'));
% 
% % RF comparisons: Gaussian vs RF.m center and size; early vs late RF
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Compare_RFcenter_IT_Gaussian_vs_RFm.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Compare_RFsize_IT_Gaussian_vs_RFm.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Compare_EarlyLate_GaussianRF_IT.m'));
% 
% % Relational attention tuning: direction x distance interaction
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Attention_TargetSide_Tuning_IT.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Attention_TargetSide_DistanceControl_IT.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Show_TargetDirection_Quartets_IT.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Show_TargetDirection_Interaction_IT.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Attention_TargetSide_Timecourse_IT.m'));
% 
% % Other IT tuning: cue position, stimulus orientation, opening angle, centroid
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'CuePosition_Tuning_IT.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'ArrowDirection_Tuning_IT.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'OpeningAngle_Tuning_IT.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'AttendedCentroid_Tuning_IT.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'OccludedCentroid_Tuning_IT.m'));
% 
% save_open_figs(cfg.figDirIT);
% close all

% MOVIE (kept commented out — activity movies are generated per-region above)
% run(fullfile(repoRoot, 'analyses_figaro', 'movie', 'make_activity_movie.m'));
% run(fullfile(repoRoot, 'analyses_figaro', 'movie', 'make_activity_movie_wrapper_safe.m'));
