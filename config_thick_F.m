function cfg = config_thick_F()
% config_thick_F  Configuration for the Figaro thick-quartile dataset.
%
% Standalone config (does not inherit from config_figaro) to avoid the
% stimDir validation that config_figaro enforces.
%
% Figaro channel layout:  V1 = 1:512,  IT = 513:832,  V4 = 833:1024
% ALLMAT session column:  dayCol = 10
% ALLMAT col 7 = widthPx,  col 8 = color (1/2)

cfg = struct();
cfgFile = mfilename('fullpath');
cfg.repoRoot = fileparts(cfgFile);

% Machine-specific paths from config_local.m
localCfgPath = fullfile(cfg.repoRoot, 'config_local.m');
if exist(localCfgPath, 'file') == 2
    cfg = config_local(cfg);
else
    error('config_thick_F:LocalConfigMissing', ...
        'Missing config_local.m in repo root.');
end

if ~isfield(cfg, 'dataRoot') || isempty(cfg.dataRoot)
    error('config_thick_F:DataRootMissing', 'config_local.m must set cfg.dataRoot.');
end
if exist(cfg.dataRoot, 'dir') ~= 7
    error('config_thick_F:DataRootNotFound', 'Data root not found: %s', cfg.dataRoot);
end
if ~isfield(cfg, 'resultsRoot') || isempty(cfg.resultsRoot)
    error('config_thick_F:ResultsRootMissing', 'config_local.m must set cfg.resultsRoot.');
end
if ~isfield(cfg, 'matRoot') || isempty(cfg.matRoot)
    cfg.matRoot = cfg.repoRoot;
end

% ---- Figaro thick2 data files -------------------------------------------
cfg.monkeyDir   = fullfile(cfg.dataRoot, 'Figaro');
cfg.normMUAFile = 'ObjAtt_lines_normMUA_thick2.mat';
cfg.trialsFile  = 'ObjAtt_lines_MUA_trials_thick2.mat'; % Changed name from ObjAtt_lines_thick2_MUA_trials

% Log file containing ALLCOORDS for Figaro thick sessions (placed locally).
cfg.logsDir = fullfile(cfg.dataRoot, 'Figaro');
cfg.tabFile = 'ObjAtt_lines_monkeyF_thick2_20240410_B1.mat';

% ---- Figaro channel layout ----------------------------------------------
cfg.chanV1 = 1:512;
cfg.chanIT = 513:832;
cfg.chanV4 = 833:1024;
cfg.dayCol = 10;        % ALLMAT session column for Figaro
cfg.pixPerDeg = 22.85;  % px/deg of the thick2 sessions (Par.PixPerDeg 22.847 in every 2024 lines/thick2 log).
                        % Was 38.05 until 2026-11-19: that is the 58-cm THINGS rig's screen WIDTH in deg
                        % (2*atand(20/58)), not px/deg; old outputs kept as *_ppdold / ppd_old/.

% ---- RF file ------------------------------------------------------------
cfg.priorDir = fullfile(cfg.dataRoot, 'data_mat');
cfg.rfFile   = fullfile(cfg.priorDir, 'THINGS_RF1s_F.mat');

% ---- Validate files -----------------------------------------------------
checkFiles = { ...
    fullfile(cfg.monkeyDir, cfg.normMUAFile), ...
    fullfile(cfg.monkeyDir, cfg.trialsFile), ...
    fullfile(cfg.logsDir,   cfg.tabFile), ...
    cfg.rfFile };
for k = 1:numel(checkFiles)
    if exist(checkFiles{k}, 'file') ~= 2
        error('config_thick_F:FileMissing', 'Required file not found:\n  %s', checkFiles{k});
    end
end

% ---- Output directories -------------------------------------------------
cfg.resultsDir = fullfile(cfg.resultsRoot, 'results_thick_F');
cfg.matDir     = fullfile(cfg.matRoot,     'data', 'data_mat_thick_F');
cfg.figDir     = fullfile(cfg.resultsDir,  'fig_thick_F');
cfg.figDirV1   = fullfile(cfg.figDir, 'V1');
cfg.figDirV4   = fullfile(cfg.figDir, 'V4');
cfg.figDirIT   = fullfile(cfg.figDir, 'IT');

for d = {cfg.resultsDir, cfg.matDir, cfg.figDir, cfg.figDirV1, cfg.figDirV4, cfg.figDirIT}
    if ~exist(d{1}, 'dir'), mkdir(d{1}); end
end

end
