% Line_Stimuli.m — Figaro thick pipeline
% Builds per-stimulus RF geometry tables for V1, V4, and IT.
%
% Outputs (saved to cfg.matDir):
%   Tall_V1_thick_F.mat  — Tall_V1 + metadata
%   Tall_V4_thick_F.mat  — Tall_V4 + metadata
%   Tall_IT_thick_F.mat  — Tall_IT + metadata
%
% Called by: RUN_PIPELINE_thick.m
% Leaves in workspace for downstream scripts: m1, m2, ALLMAT, tb, ALLTAB, ALLCOORDS
%
% ALLMAT column layout (Figaro thick2):
%   1  stimNum   2  array   3  cones   4  attention (2=ON)
%   5  direction 6  angle   7  widthPx 8  color (1/2)
%   9  correct   11 session (dayCol)
%
% Figaro channel layout: V1 = 1:512,  IT = 513:832,  V4 = 833:1024

ExampleStimulus = 19;
MakeExamplePlot = true;
ForceRebuild    = true;

monkeySuffix = "F";
monkeyFame   = "F";

cfg = config_thick_F();
cd(cfg.repoRoot);

% Load geometry
Sgeo      = load(fullfile(cfg.logsDir, cfg.tabFile));
ALLCOORDS = Sgeo.ALLCOORDS;

% Load trial and normMUA files (m1/m2 stay in workspace for Analyse_Line_Stimuli.m)
m1     = matfile(fullfile(cfg.monkeyDir, cfg.normMUAFile));
m2     = matfile(fullfile(cfg.monkeyDir, cfg.trialsFile));
ALLMAT = m2.ALLMAT;
tb     = double(m2.tb);  tb = tb(:)';

% Build ALLTAB from ALLMAT (widthPx = col 7, color = col 8; no RANDTAB used)
[~, firstOcc] = unique(ALLMAT(:, 1));
nStim         = max(ALLMAT(:, 1));
ALLTAB        = zeros(nStim, 8);
ALLTAB(ALLMAT(firstOcc, 1), 7) = ALLMAT(firstOcc, 7);
ALLTAB(ALLMAT(firstOcc, 1), 8) = ALLMAT(firstOcc, 8);

% Load RF centers (THINGS pixel offsets from fixation — no pixPerDeg conversion)
rfData   = load(cfg.rfFile, 'all_centrex', 'all_centrey');
x_rf_all = rfData.all_centrex(:);
y_rf_all = rfData.all_centrey(:);
N_rf     = numel(x_rf_all);

% Clip channel ranges to available RF data
V1range = cfg.chanV1;
V4range = cfg.chanV4; 
ITrange = cfg.chanIT; 

fprintf('Loaded RF data for monkey %s: %d sites total.\n', monkeyFame, N_rf);
fprintf('Using indices: V1=%d, V4=%d, IT=%d\n', numel(V1range), numel(V4range), numel(ITrange));

RFs   % plot RF rectangles by area (runs in caller workspace; resets cfg via config_thick_F())

%% -------- V1 --------
outFileV1   = fullfile(cfg.matDir, sprintf('Tall_V1_thick_%s.mat', char(monkeySuffix)));
skipBuildV1 = exist(outFileV1, 'file') == 2 && ~ForceRebuild;

RFrange = V1range;
x_rf    = x_rf_all(RFrange);
y_rf    = y_rf_all(RFrange);

fprintf('Using %d V1 sites for monkey %s.\n', numel(RFrange), monkeyFame);

stimNum = ExampleStimulus;
T = rf_table_target_distractor(ALLCOORDS, ALLTAB, stimNum, x_rf, y_rf);
T.assignment(isnan(T.x_px) | isnan(T.y_px)) = "NaN";
T = add_arm_projection_metrics(T, ALLCOORDS, ALLTAB, stimNum);
T = add_polar_about_s(T, ALLCOORDS, stimNum, 'OnlyBackground', true);
T = add_arc_about_s_edges(T, ALLCOORDS, ALLTAB, stimNum);
[T, widthPx] = add_GC_normalization(T, ALLTAB, stimNum); %#ok<NASGU>

fprintf(['V1 example stim %d: target=%d, distractor=%d, background=%d, ' ...
         'overlap=%d\n'], ...
    stimNum, ...
    nnz(T.assignment == "target"), ...
    nnz(T.assignment == "distractor"), ...
    nnz(T.assignment == "background"), ...
    nnz(T.overlap));

if MakeExamplePlot
    objSites = T.RF(T.inBounds);
    h = plot_stim_with_RFs(ALLCOORDS, ALLTAB, stimNum, x_rf(objSites), y_rf(objSites)); %#ok<NASGU>
    title(sprintf('V1 RF centers on stim %d — Figaro thick', stimNum));
end

if skipBuildV1
    fprintf('Skipping full V1 geometry build (output exists):\n  %s\n', outFileV1);
    fprintf('Set ForceRebuild = true to rebuild Tall_V1.\n');
    load(outFileV1, 'Tall_V1');
else
    fprintf('Building Tall_V1 for %d stimuli (%d V1 sites)...\n', nStim, numel(RFrange));
    Tall_V1 = build_all_stim_tables(ALLCOORDS, ALLTAB, x_rf, y_rf);
    save(outFileV1, 'Tall_V1', 'ALLCOORDS', 'ALLTAB', 'monkeyFame', 'RFrange', '-v7.3');
    fprintf('Saved V1 geometry table -> %s\n', outFileV1);
end

%% -------- V4 --------
outFileV4   = fullfile(cfg.matDir, sprintf('Tall_V4_thick_%s.mat', char(monkeySuffix)));
skipBuildV4 = exist(outFileV4, 'file') == 2 && ~ForceRebuild;

RFrange = V4range;
if isempty(RFrange)
    error('Line_Stimuli:NoV4Sites', 'No V4 site indices available for monkey %s.', monkeyFame);
end
x_rf = x_rf_all(RFrange);
y_rf = y_rf_all(RFrange);

fprintf('Using %d V4 sites for monkey %s.\n', numel(RFrange), monkeyFame);

stimNum = ExampleStimulus;
T = rf_table_target_distractor(ALLCOORDS, ALLTAB, stimNum, x_rf, y_rf);
T.assignment(isnan(T.x_px) | isnan(T.y_px)) = "NaN";
T = add_arm_projection_metrics(T, ALLCOORDS, ALLTAB, stimNum);
T = add_polar_about_s(T, ALLCOORDS, stimNum, 'OnlyBackground', true);
T = add_arc_about_s_edges(T, ALLCOORDS, ALLTAB, stimNum);
[T, widthPx] = add_GC_normalization(T, ALLTAB, stimNum); %#ok<NASGU>

fprintf(['V4 example stim %d: target=%d, distractor=%d, background=%d, ' ...
         'overlap=%d\n'], ...
    stimNum, ...
    nnz(T.assignment == "target"), ...
    nnz(T.assignment == "distractor"), ...
    nnz(T.assignment == "background"), ...
    nnz(T.overlap));

if MakeExamplePlot
    isObj    = T.inBounds;
    objSites = T.RF(isObj);
    h = plot_stim_with_RFs(ALLCOORDS, ALLTAB, stimNum, x_rf(objSites), y_rf(objSites)); %#ok<NASGU>
    title(sprintf('V4 object-assigned RF centers on stim %d — Figaro thick', stimNum));
end

if skipBuildV4
    fprintf('Skipping full V4 geometry build (output exists):\n  %s\n', outFileV4);
    fprintf('Set ForceRebuild = true to rebuild Tall_V4.\n');
    load(outFileV4, 'Tall_V4');
else
    fprintf('Building Tall_V4 for %d stimuli (%d V4 sites)...\n', nStim, numel(RFrange));
    Tall_V4 = build_all_stim_tables(ALLCOORDS, ALLTAB, x_rf, y_rf);
    save(outFileV4, 'Tall_V4', 'ALLCOORDS', 'ALLTAB', 'monkeyFame', 'RFrange', '-v7.3');
    fprintf('Saved V4 geometry table -> %s\n', outFileV4);
end

%% -------- IT --------
outFileIT   = fullfile(cfg.matDir, sprintf('Tall_IT_thick_%s.mat', char(monkeySuffix)));
skipBuildIT = exist(outFileIT, 'file') == 2 && ~ForceRebuild;

RFrange = ITrange;
if isempty(RFrange)
    error('Line_Stimuli:NoITSites', 'No IT site indices available for monkey %s.', monkeyFame);
end
x_rf = x_rf_all(RFrange);
y_rf = y_rf_all(RFrange);

fprintf('Using %d IT sites for monkey %s.\n', numel(RFrange), monkeyFame);

stimNum = ExampleStimulus;
T = rf_table_target_distractor(ALLCOORDS, ALLTAB, stimNum, x_rf, y_rf);
T.assignment(isnan(T.x_px) | isnan(T.y_px)) = "NaN";
T = add_arm_projection_metrics(T, ALLCOORDS, ALLTAB, stimNum);
T = add_polar_about_s(T, ALLCOORDS, stimNum, 'OnlyBackground', true);
T = add_arc_about_s_edges(T, ALLCOORDS, ALLTAB, stimNum);
[T, widthPx] = add_GC_normalization(T, ALLTAB, stimNum); %#ok<NASGU>

fprintf(['IT example stim %d: target=%d, distractor=%d, background=%d, ' ...
         'overlap=%d\n'], ...
    stimNum, ...
    nnz(T.assignment == "target"), ...
    nnz(T.assignment == "distractor"), ...
    nnz(T.assignment == "background"), ...
    nnz(T.overlap));

if MakeExamplePlot
    objSites = T.RF(T.inBounds);
    h = plot_stim_with_RFs(ALLCOORDS, ALLTAB, stimNum, x_rf(objSites), y_rf(objSites)); %#ok<NASGU>
    title(sprintf('IT RF centers on stim %d — Figaro thick', stimNum));
end

if skipBuildIT
    fprintf('Skipping full IT geometry build (output exists):\n  %s\n', outFileIT);
    fprintf('Set ForceRebuild = true to rebuild Tall_IT.\n');
    load(outFileIT, 'Tall_IT');
else
    fprintf('Building Tall_IT for %d stimuli (%d IT sites)...\n', nStim, numel(RFrange));
    Tall_IT = build_all_stim_tables(ALLCOORDS, ALLTAB, x_rf, y_rf);
    save(outFileIT, 'Tall_IT', 'ALLCOORDS', 'ALLTAB', 'monkeyFame', 'RFrange', '-v7.3');
    fprintf('Saved IT geometry table -> %s\n', outFileIT);
end
