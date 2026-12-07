% Render a visually driven V1 activity movie for the line-task stimulus set.
%
% Mirrors Make_V4_activity_movie.m for V1 channels (1:512).
% Unlike V4/IT, Tall_V1_lines_F.mat does not embed ALLCOORDS or ALLTAB,
% so those are loaded from the log directory directly.
%
% ===== movie_v2 copy (2026-10-13). The original in analyses_figaro/movie/ is unchanged. =====
% Changes for the Figaro lines set (216 stimuli = 18 layouts x target x colour x 3 exact repeats):
%   - stimulus groups come from the geometry (lines_quartets_F): one group per layout
%     (12 stimuli, target x colour crossed), so the 3 repeats of each image are pooled
%     instead of entering as 3 separate quartets / pairs;
%   - responses can be day-corrected (build_resp_daycorr_F.m; UseDayCorrected);
%   - outputs go to results/fig_figaro/movie_v2[_daycorr]/<area>/ and caches to
%     results/movie_v2_cache[_daycorr]/, so nothing from the old movies is overwritten.
%   The growth-cone projection is kept: in this set the RFs span 1-13 widths from the
%   junction and nothing projects beyond the tip of example stimulus 38 (L/w = 14).

Monkey = 2;              % 1 = Nilson, 2 = Figaro
UseDayCorrected = true;  % movie_v2: day-corrected responses (build_resp_daycorr_F.m)
UseLayoutGroups = true;  % movie_v2: geometry-based layout groups, repeats pooled
ExampleStimulus = 37;   % stimulus that defines the canonical projection frame for the movie
SNRthr = 0.50;           % minimum onset SNR for the primary visually driven site set
pTDthr = 0.05;          % p-value threshold for attention-modulation rescue
NminMatched = 20;       % minimum matched T/D trial weight after color balancing for attention rescue
MinObjectStim = 1;      % site must fall on target/distractor in at least this many stimuli
UseExpandedSelection = true; % true: onset OR attention sites, false: onset-only sites
OnlyOnObjects = false;  % true: render only target/distractor points, false: include background RFs too
MarkerSize = 5;         % scatter marker size in the movie frames
ForceRender = true;    % if false, skip rendering when the output movie already exists

cfg = config_figaro();

if Monkey == 1
    monkeySuffix = "N";
    tabFile = '';
    error('Make_V1_activity_movie:NilsonNotConfigured', ...
        'Set tabFile for Nilson before running this script.');
elseif Monkey == 2
    monkeySuffix = "F";
    tabFile = "ObjAtt_lines_monkeyF_20240402_B1";
    tallFile = 'Tall_V1_lines_F.mat';
    resp3binFile = 'SNR_capsules_F_d12.mat';
    respMovieFile = 'Resp_capsules_F_d12.mat';
else
    error('Make_V1_activity_movie:InvalidMonkey', ...
        'Monkey must be 1 (Nilson) or 2 (Figaro).');
end

% ---- movie_v2 settings ----
addpath(fullfile(cfg.repoRoot, 'analyses_figaro', 'movie_v2'));
if UseDayCorrected
    resp3binFile = strrep(resp3binFile, '.mat', '_daycorr.mat');
    respMovieFile = strrep(respMovieFile, '.mat', '_daycorr.mat');
    v2Name = 'movie_v2_daycorr';
else
    v2Name = 'movie_v2';
end
outDirV2 = fullfile(cfg.resultsDir, 'fig_figaro', v2Name, 'V1');
cacheDirV2 = fullfile(cfg.resultsDir, [strrep(v2Name, 'movie_v2', 'movie_v2_cache')]);
if ~exist('C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\clean_vids', 'dir'), mkdir(outDirV2); end
if ~exist(cacheDirV2, 'dir'), mkdir(cacheDirV2); end
Qlines = lines_quartets_F(cfg);
if UseLayoutGroups
    % one group per layout x target arm: 3 repeats x 2 colours with identical geometry
    stimGroupsV2 = {};
    for g = 1:numel(Qlines)
        stimGroupsV2{end+1} = Qlines(g).stims(Qlines(g).targetFig); %#ok<SAGROW>
        stimGroupsV2{end+1} = Qlines(g).stims(~Qlines(g).targetFig); %#ok<SAGROW>
    end
else
    stimGroupsV2 = {};   % original i <-> i+4 colour pairs
end

outFile = fullfile('C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\clean_vids', ...
    sprintf('V1_activity_movie_%s_stim%03d_snr0p50_clean.mp4', char(monkeySuffix), ExampleStimulus));

if exist(outFile, 'file') == 2 && ~ForceRender
    fprintf('Skipping V1 movie render because output already exists:\n%s\n', outFile);
    fprintf('Set ForceRender = true to re-render the movie.\n');
    return;
end

tallPath = fullfile(cfg.matDir, tallFile);
resp3binPath = fullfile(cfg.matDir, resp3binFile);
respMoviePath = fullfile(cfg.matDir, respMovieFile);

assert(exist(tallPath, 'file') == 2, ...
    'Missing %s. Run Line_Stimuli.m first.', tallPath);
assert(exist(resp3binPath, 'file') == 2, ...
    'Missing %s. Run Analyse_Line_Stimuli.m first.', resp3binPath);
assert(exist(respMoviePath, 'file') == 2, ...
    'Missing %s. Create the high-resolution response summary first.', respMoviePath);

% Load V1 geometry table.
Stall = load(tallPath);
assert(isfield(Stall, 'Tall_V1') && isstruct(Stall.Tall_V1), ...
    '%s must contain struct Tall_V1.', tallFile);
Tall_V1 = Stall.Tall_V1;

% Tall_V1_lines_F.mat does not embed ALLCOORDS / ALLTAB (unlike V4/IT geometry files),
% so load them from the log directory as Analyse_Line_Stimuli.m does.
Sgeo = load(fullfile(cfg.logsDir, char(tabFile)));
assert(isfield(Sgeo, 'ALLCOORDS'), 'Tab file %s must contain ALLCOORDS.', char(tabFile));
ALLCOORDS = Sgeo.ALLCOORDS;
Srtab = load(fullfile(cfg.logsDir, 'RANDTAB_lines_monkeyF_BMP.mat'));
assert(isfield(Srtab, 'ALLTAB'), 'RANDTAB_lines_monkeyF_BMP.mat must contain ALLTAB.');
ALLTAB = Srtab.ALLTAB;

RFrange = (1:512).';
nV1 = numel(RFrange);
siteRows = RFrange;

% Count how many stimuli each site has a target/distractor RF assignment for.
nTargetStim = zeros(nV1, 1);
nDistrStim  = zeros(nV1, 1);
for stim = 1:numel(Tall_V1)
    T = Tall_V1(stim).T;
    assign = string(T.assignment(siteRows));
    nTargetStim = nTargetStim + (assign == "target");
    nDistrStim  = nDistrStim  + (assign == "distractor");
end
nObjectStim = nTargetStim + nDistrStim;
hasObjectRF = nObjectStim >= MinObjectStim;

% 3-bin responses for site screening and normalization.
R3_full = load_capsules_struct_exclusion_aware(resp3binPath, monkeySuffix, 'cfg', cfg);
R3 = R3_full;
R3.meanAct    = R3_full.meanAct(RFrange, :, :);
R3.meanSqAct  = R3_full.meanSqAct(RFrange, :, :);
if ismatrix(R3_full.nTrials) && size(R3_full.nTrials,1) >= max(RFrange)
    R3.nTrials = R3_full.nTrials(RFrange, :);
else
    R3.nTrials = R3_full.nTrials;
end

SNR = compute_snr_per_color_sites(R3, Tall_V1, siteRows, 'Verbose', false);
SNRmat = [SNR.yellowEarly(siteRows), SNR.yellowLate(siteRows), ...
          SNR.purpleEarly(siteRows), SNR.purpleLate(siteRows)];
[bestSNR, ~] = max(SNRmat, [], 2, 'omitnan');

optsTD = struct('v1Sites', siteRows, 'timeIdx', 3, 'excludeOverlap', true, 'verbose', false);
OUTtd = attention_modulation_V1_3bin(R3, Tall_V1, SNR, optsTD);

matchedN = OUTtd.wY + OUTtd.wP;
isOnsetDriven = hasObjectRF & isfinite(bestSNR) & (bestSNR > SNRthr);
isAttentionMod = hasObjectRF & isfinite(OUTtd.pValueTD) & ...
    (OUTtd.pValueTD < pTDthr) & (matchedN >= NminMatched);

keepSitesPrimary = find(isOnsetDriven);
keepSitesExpanded = find(isOnsetDriven | isAttentionMod);

if UseExpandedSelection
    siteIdx = keepSitesExpanded;
    selectionLabel = 'onset OR attention';
else
    siteIdx = keepSitesPrimary;
    selectionLabel = 'onset only';
end

assert(~isempty(siteIdx), ...
    'No V1 sites passed the requested selection (%s).', selectionLabel);

fprintf('Rendering V1 movie for monkey %s\n', char(monkeySuffix));
fprintf('Example stimulus: %d\n', ExampleStimulus);
fprintf('Selection: %s (%d sites)\n', selectionLabel, numel(siteIdx));
fprintf('OnlyOnObjects: %d\n', OnlyOnObjects);
fprintf('Output: %s\n', outFile);

% High-resolution response struct for movie frames.
R_resp_full = load_capsules_struct_exclusion_aware(respMoviePath, monkeySuffix, 'cfg', cfg);
R_resp = R_resp_full;
R_resp.meanAct    = R_resp_full.meanAct(RFrange, :, :);
R_resp.meanSqAct  = R_resp_full.meanSqAct(RFrange, :, :);
if ismatrix(R_resp_full.nTrials) && size(R_resp_full.nTrials,1) >= max(RFrange)
    R_resp.nTrials = R_resp_full.nTrials(RFrange, :);
else
    R_resp.nTrials = R_resp_full.nTrials;
end

make_activity_movie_clean(outFile, @plot_projected_activity_lines_v2, struct('SigmaPx', 25, 'Title', 'Figaro V1', 'SynthOnObject', true, 'CacheFile', 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\clean_vids\cache\F_V1_act_points.mat', 'CacheOnly', 0), ...
    Tall_V1, ALLCOORDS, ALLTAB, ExampleStimulus, R_resp, SNR, ...
    'UseOnlyV1', false, ...
    'OnlyOnObjects', OnlyOnObjects, ...
    'SiteIdx', siteIdx, ...
    'StimGroups', stimGroupsV2, ...
    'MarkerSize', MarkerSize);
