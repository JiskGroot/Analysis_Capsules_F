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

% Log file that contains ALLCOORDS for the thick2 sessions (20220215).
% The standard pipeline uses 20220201_B1; thick2 was recorded on 20220215.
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

% ---- dedicated output directories -----------------------------------------
% All thick-pipeline outputs land in results_thick/ to avoid any collision
% with the standard pipeline's results/ directory.
cfg.resultsDir = fullfile(cfg.resultsRoot, 'results_thick');
cfg.matDir     = fullfile(cfg.matRoot,     'data/data_mat_thick');

if ~exist(cfg.resultsDir, 'dir'), mkdir(cfg.resultsDir); end
if ~exist(cfg.matDir,     'dir'), mkdir(cfg.matDir);     end

end
