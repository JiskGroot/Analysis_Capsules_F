% Build stimulus-aligned RF geometry tables for IT sites in the line task.
% Mirrors the V4 setup in Line_Stimuli_V4.m, but keeps IT as a separate
% entry point so the existing V1/V4 workflows stay unchanged.
%
% Updated to match the analyses_figaro version:
%   - Explicit RFDataset selector (THINGS / sn_contour / sn_gaussian)
%   - Area ranges and monkey parameters set inline (no RFs script dependency)
%   - RTAB384 aliased as ALLTAB so the save is compatible with attentional_field_analysis_N
%   - Output written to cfg.matDir (not cfg.resultsDir)
%   - RFDataset saved alongside the geometry table
%   - IT range clipped to available channel count
%   - MakeExamplePlot filters by T.inBounds

% 'THINGS'      : THINGS dataset (pixel offsets from fixation)
% 'sn_contour'  : Sparse-noise contour RF (visual degrees → converted to pixels)
% 'sn_gaussian' : Sparse-noise Gaussian RF (visual degrees → converted to pixels)
RFDataset = 'THINGS';

Monkey = 1; % 1 for Nilson, 2 for Figaro
TabFile = "ObjAtt_lines_monkeyN_20220201_B1";
ExampleStimulus = 68;
MakeExamplePlot = true;
ForceRebuild = true;

cfg = config();
repoRoot = cfg.repoRoot;
logDir = cfg.logsDir;

if Monkey == 1
    monkeySuffix = "N";
    MonkeyName   = "N";
    V1 = 1:512; V4 = 513:768; IT = 769:1024;
    pixPerDeg  = 25.86;   % lines session logs (was 44.82 = screen width in deg)
    thingsFile = fullfile(cfg.matDir, 'THINGS_RF1s_N.mat');
    snFile     = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\maureen_mapping\20250131_monkeyN_sparsenoise_RF.mat';
elseif Monkey == 2
    monkeySuffix = "F";
    MonkeyName   = "F";
    V1 = 1:512; IT = 513:832; V4 = 833:1024;
    pixPerDeg  = 22.85;   % lines session logs (was 38.05 = screen width in deg)
    thingsFile = fullfile(cfg.matDir, 'THINGS_RF1s_F.mat');
    snFile     = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\maureen_mapping\20240607_monkeyF_sparsenoise_RF.mat';
else
    error('Line_Stimuli_IT_N:InvalidMonkey', ...
        'Monkey must be 1 (Nilson) or 2 (Figaro).');
end

outFile = fullfile(cfg.matDir, sprintf('Tall_IT_lines_%s.mat', char(monkeySuffix)));
skipBuild = exist(outFile, 'file') == 2 && ~ForceRebuild;

cd(repoRoot);
load(fullfile(logDir, TabFile));      % loads ALLCOORDS
load(fullfile(logDir, 'RTAB384.mat'));
ALLTAB = RTAB384;   % alias so downstream scripts and saves use the standard name

%% ---- Load RF centers (pixel offsets from fixation) ----
switch RFDataset
    case 'THINGS'
        rfData   = load(thingsFile, 'all_centrex', 'all_centrey');
        x_rf_all = rfData.all_centrex(:);
        y_rf_all = rfData.all_centrey(:);
    case 'sn_contour'
        S        = load(snFile, 'RF');
        x_rf_all = S.RF.centerx(:)        * S.RF.pixperdeg;
        y_rf_all = S.RF.centery(:)        * S.RF.pixperdeg;
    case 'sn_gaussian'
        S        = load(snFile, 'RF');
        x_rf_all = S.RF.gauss_centerx(:) * S.RF.pixperdeg;
        y_rf_all = S.RF.gauss_centery(:) * S.RF.pixperdeg;
    otherwise
        error('Line_Stimuli_IT_N:UnknownRFDataset', 'Unknown RFDataset: %s', RFDataset);
end
N = numel(x_rf_all);
IT = IT(IT <= N);   % clip to available channels

RFrange = IT;
if isempty(RFrange)
    error('Line_Stimuli_IT_N:NoITSites', ...
        'No IT site indices are available for monkey %d.', Monkey);
end

x_rf = x_rf_all(RFrange);
y_rf = y_rf_all(RFrange);

fprintf('Using %d IT sites for monkey %s.\n', numel(RFrange), MonkeyName);

% Example single-stimulus geometry table for quick inspection.
stimNum = ExampleStimulus;
T = rf_table_target_distractor(ALLCOORDS, ALLTAB, stimNum, x_rf, y_rf);
idxNaN = isnan(T.x_px) | isnan(T.y_px);
T.assignment(idxNaN) = "NaN";
T = add_arm_projection_metrics(T, ALLCOORDS, stimNum);
T = add_polar_about_s(T, ALLCOORDS, stimNum, 'OnlyBackground', true);
T = add_arc_about_s_edges(T, ALLCOORDS, ALLTAB, stimNum);
[T, widthPx] = add_GC_normalization(T, ALLTAB, stimNum); %#ok<NASGU>

fprintf(['Example stim %d: target=%d, distractor=%d, background=%d, ' ...
         'overlap=%d\n'], ...
    stimNum, ...
    nnz(T.assignment == "target"), ...
    nnz(T.assignment == "distractor"), ...
    nnz(T.assignment == "background"), ...
    nnz(T.overlap));

if MakeExamplePlot
    isObj = (T.assignment == "target" | T.assignment == "distractor") & T.inBounds;
    objSites = T.RF(isObj);
    h = plot_stim_with_RFs(ALLCOORDS, ALLTAB, stimNum, x_rf(objSites), y_rf(objSites)); %#ok<NASGU>
    title(sprintf('IT object-assigned RF centers on stim %d', stimNum));
end

% Build the full per-stimulus geometry table for all line-task stimuli.
if skipBuild
    fprintf('Skipping full IT geometry build because output already exists:\n%s\n', outFile);
    fprintf('Set ForceRebuild = true to rebuild Tall_IT.\n');
    return;
end

Tall_IT = build_all_stim_tables(ALLCOORDS, ALLTAB, x_rf, y_rf);

save(outFile, 'Tall_IT', 'ALLCOORDS', 'ALLTAB', 'Monkey', 'MonkeyName', ...
    'RFrange', 'TabFile', 'RFDataset', '-v7.3');

fprintf('Saved IT geometry table to %s\n', outFile);
