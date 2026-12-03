function cfg = config_thick()
% config_thick  Configuration for the thick-quartile dataset (Nilson).
%
% Extends the base config() with thick2-specific data files and a
% dedicated output directory so results never overwrite the standard pipeline.

cfg = config();  % inherit machine-specific paths and shared directories

% ---- thick2 data files (Mr Nilson) ----------------------------------------
cfg.normMUAFile = 'ObjAtt_lines_normMUA_thick2.mat';
cfg.trialsFile  = 'ObjAtt_lines_MUA_trials_thick2.mat';
cfg.monkeyDir   = fullfile(cfg.dataRoot, 'Mr Nilson');

% Log file that contains ALLCOORDS for the thick2 session
cfg.tabFile  = 'ObjAtt_lines_monkeyN_thick2_20220215_B1.mat';


% Verify the data files exist before anyone tries to use them.
normMUAPath = fullfile(cfg.monkeyDir, cfg.normMUAFile);
trialsPath  = fullfile(cfg.monkeyDir, cfg.trialsFile);
tabPath     = fullfile(cfg.logsDir,   cfg.tabFile);
if exist(normMUAPath, 'file') ~= 2
    error('config_thick:NormMUANotFound', ...
        'Thick normMUA file not found: %s', normMUAPath);
end
if exist(trialsPath, 'file') ~= 2
    error('config_thick:TrialsNotFound', ...
        'Thick trials file not found: %s', trialsPath);
end
if exist(tabPath, 'file') ~= 2
    error('config_thick:TabFileNotFound', ...
        'Thick ALLCOORDS log not found: %s', tabPath);
end

% ---- Nilson channel layout ----------------------------------------------
cfg.chanV1 = 1:512;
cfg.chanV4 = 513:768;
cfg.chanIT = 769:1024;
cfg.dayCol = 11;        % ALLMAT session column for Nilson
cfg.pixPerDeg = 25.86;  % px/deg of the thick2 sessions (Par.PixPerDeg in every 2022 lines/thick2 log).
                        % Was 44.82 until 2026-11-19: that is the 2024 rig's screen WIDTH in deg
                        % (2*atand(20/48.5)), not px/deg; old outputs kept as *_ppdold / ppd_old/.

% ---- RF file ------------------------------------------------------------
cfg.rfFile = fullfile(cfg.matRoot, 'data', 'data_mat_thick', 'THINGS_RF1s_N.mat');

% ---- dedicated output directories ---------------------------------------
% All thick-pipeline outputs land in results_thick/ to avoid any collision
% with the standard pipeline's results/ directory.
cfg.resultsDir = fullfile(cfg.resultsRoot, 'results_thick');
cfg.matDir     = fullfile(cfg.matRoot,     'data/data_mat_thick');

if ~exist(cfg.resultsDir, 'dir'), mkdir(cfg.resultsDir); end
if ~exist(cfg.matDir,     'dir'), mkdir(cfg.matDir);     end

end
