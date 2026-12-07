% Render a V1 attention-effect movie for the line-task stimulus set.
%
% Mirrors Make_V4_attention_movie.m for V1 channels (1:512).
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
ExampleStimulus = 38;   % canonical projection frame for the movie
TimeIdx3 = 3;           % late window in the 3-bin summary
pTDthr = 0.05;          % hard significance threshold for site inclusion
ExcludeOverlap = true;  % match the V1 attention analysis
RespMovieTag = 'd12';   % use 20 ms bins for the time-resolved movie (Figaro uses d12)
FrameRate = 10;         % movie frame rate
Quality = 95;           % MPEG-4 writer quality
PlotMarkerSize = 8;     % match V4 movie marker size
PlotAlpha = 0.30;       % constant marker alpha above threshold
PlotBgColor = [0.5 0.5 0.5];
PlotCLow = [0.50 0.50 0.50];
PlotCHigh = [0.85 0.05 0.05];
HotScale = true;
ColorHotMaxFactor = 8.0;
HardAlphaCutoff = true;
PrepK = 500;
PrepKList = [10 50 80 200 500 1000];
PreEndMs = 0;
PostStartMs = 300;
PreQuantilePct = 99.98;
AlphaFloorPct = 80;
CMaxPostPct = 95;
SiteInclusionMode = 'visual'; % 'significant' or 'visual'
VisualSNRthr = 0.70;
UseSiteWeights = true;
SiteWeightMode = 'dprime'; % 'reliability' or 'dprime'
GroupWeightLambda = 1e-6;
GroupWeightUseNmatch = true;
GroupWeightClipPct = 95;
ReusePostAffine = true;  % load saved post-affine export when available
ForceRender = false;     % if false, skip when the output movie already exists

cfg = config_figaro();

if Monkey == 1
    monkeySuffix = "N";
    tabFile = '';
    error('Make_V1_attention_movie:NilsonNotConfigured', ...
        'Set tabFile for Nilson before running this script.');
elseif Monkey == 2
    monkeySuffix = "F";
    tabFile = "ObjAtt_lines_monkeyF_20240402_B1";
    tallFile = 'Tall_V1_lines_F.mat';
    resp3binFile = 'SNR_capsules_F_d12.mat';
    respMovieFile = sprintf('Resp_capsules_F_%s.mat', RespMovieTag);
else
    error('Make_V1_attention_movie:InvalidMonkey', ...
        'Monkey must be 1 (Nilson) or 2 (Figaro).');
end

siteInclusionMode = lower(string(SiteInclusionMode));
siteWeightMode = lower(string(SiteWeightMode));
assert(any(siteInclusionMode == ["significant","visual"]), ...
    'SiteInclusionMode must be ''significant'' or ''visual''.');
assert(any(siteWeightMode == ["reliability","dprime"]), ...
    'SiteWeightMode must be ''reliability'' or ''dprime''.');

selectionTagSuffix = '';
if siteInclusionMode ~= "significant" || siteWeightMode ~= "reliability"
    modeParts = strings(0,1);
    if siteInclusionMode == "visual"
        snrTag = strrep(sprintf('%.2f', VisualSNRthr), '.', 'p');
        modeParts(end+1) = "allvis"; %#ok<SAGROW>
        modeParts(end+1) = "snr" + string(snrTag); %#ok<SAGROW>
    end
    if siteWeightMode == "dprime"
        modeParts(end+1) = "wdprime"; %#ok<SAGROW>
    elseif siteWeightMode == "reliability" && siteInclusionMode ~= "significant"
        modeParts(end+1) = "wreliability"; %#ok<SAGROW>
    end
    selectionTagSuffix = ['_' char(strjoin(modeParts, '_'))];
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
if ~exist(outDirV2, 'dir'), mkdir(outDirV2); end
if ~exist(cacheDirV2, 'dir'), mkdir(cacheDirV2); end
Qlines = lines_quartets_F(cfg);
if UseLayoutGroups
    quartetMembersV2 = vertcat(Qlines.stims);   % [18 x 12]
    % pooling the 3 repeats leaves 1/3 of the points, so K shrinks by 3 to keep the
    % same spatial smoothing scale as the original movie
    PrepK = max(1, round(PrepK / 3));
    PrepKList = unique([max(1, round(PrepKList / 3)), PrepK]);
else
    quartetMembersV2 = [];  % original [1 2 5 6] / [3 4 7 8]
end

tallPath = fullfile(cfg.matDir, tallFile);
resp3binPath = fullfile(cfg.matDir, resp3binFile);
respMoviePath = fullfile(cfg.matDir, respMovieFile);
outValuesFile = fullfile(cacheDirV2, ...
    sprintf('post_affine_delta_points_allbins_V1_%s_stim%03d_%s%s.mat', ...
    char(monkeySuffix), ExampleStimulus, RespMovieTag, selectionTagSuffix));
prepNoiseFile = fullfile(cacheDirV2, ...
    sprintf('knn_noise_signal_prep_V1_%s_stim%03d_%s%s.mat', ...
    char(monkeySuffix), ExampleStimulus, RespMovieTag, selectionTagSuffix));
outMovie = fullfile(outDirV2, ...
    sprintf('V1_attentiondiff_movie_postaffine_%s_K%d_%s_stim%03d%s.mp4', ...
    char(monkeySuffix), PrepK, RespMovieTag, ExampleStimulus, selectionTagSuffix));

if exist(outMovie, 'file') == 2 && ~ForceRender
    fprintf('Skipping V1 attention movie because output already exists:\n%s\n', outMovie);
    fprintf('Set ForceRender = true to re-render it.\n');
    return;
end

assert(exist(tallPath, 'file') == 2, ...
    'Missing %s. Run Line_Stimuli.m first.', tallPath);
assert(exist(resp3binPath, 'file') == 2, ...
    'Missing %s. Run Analyse_Line_Stimuli.m first.', resp3binPath);
assert(exist(respMoviePath, 'file') == 2, ...
    'Missing %s. Need the %s response file for the time-resolved movie.', respMoviePath, RespMovieTag);

% Load V1 geometry table.
Stall = load(tallPath);
assert(isfield(Stall, 'Tall_V1') && isstruct(Stall.Tall_V1), ...
    '%s must contain struct Tall_V1.', tallFile);
Tall_V1 = Stall.Tall_V1;

% Tall_V1_lines_F.mat does not embed ALLCOORDS / ALLTAB (unlike V4/IT files),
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

R3_full = load_capsules_struct_exclusion_aware(resp3binPath, monkeySuffix, 'cfg', cfg);
R3dec = R3_full;
R3dec.meanAct    = R3_full.meanAct(RFrange, :, :);
R3dec.meanSqAct  = R3_full.meanSqAct(RFrange, :, :);
if ismatrix(R3_full.nTrials) && size(R3_full.nTrials,1) >= max(RFrange)
    R3dec.nTrials = R3_full.nTrials(RFrange, :);
else
    R3dec.nTrials = R3_full.nTrials;
end

SNRnorm = compute_snr_per_color_sites(R3dec, Tall_V1, siteRows, 'Verbose', false);
optsTD = struct('v1Sites', siteRows, 'timeIdx', TimeIdx3, ...
    'excludeOverlap', ExcludeOverlap, 'verbose', false, 'epsDen', 1e-6);
OUT3 = attention_modulation_V1_3bin(R3dec, Tall_V1, SNRnorm, optsTD);

snrFields = {'yellowEarly','yellowLate','purpleEarly','purpleLate'};
SNRmatAll = nan(nV1, numel(snrFields));
for k = 1:numel(snrFields)
    assert(isfield(SNRnorm, snrFields{k}), ...
        'SNR normalization struct missing field %s.', snrFields{k});
    v = double(SNRnorm.(snrFields{k})(:));
    assert(numel(v) >= nV1, ...
        'SNR field %s has only %d values; need at least %d.', snrFields{k}, numel(v), nV1);
    SNRmatAll(:,k) = v(1:nV1);
end
bestSNRAll = max(SNRmatAll, [], 2, 'omitnan');

isSig = isfinite(OUT3.pValueTD) & (OUT3.pValueTD < pTDthr);
isVis = isfinite(bestSNRAll) & (bestSNRAll > VisualSNRthr);
switch char(siteInclusionMode)
    case 'significant'
        selectedSiteByIndex = isSig;
        selectedSiteLabel = sprintf('significant sites (pTD < %.3f)', pTDthr);
    case 'visual'
        selectedSiteByIndex = isVis;
        selectedSiteLabel = sprintf('visually responsive sites (bestSNR > %.2f)', VisualSNRthr);
end
fprintf('V1 attention movie mask: significant %d / %d sites with pTD < %.3f\n', ...
    nnz(isSig), nV1, pTDthr);
fprintf('Site inclusion mode: %s | kept %d / %d sites\n', ...
    selectedSiteLabel, nnz(selectedSiteByIndex), nV1);
assert(any(selectedSiteByIndex), 'No V1 sites passed the selected inclusion gate (%s).', ...
    selectedSiteLabel);

siteWeightsByIndex = [];
if UseSiteWeights
    switch char(siteWeightMode)
        case 'reliability'
            assert(all(isfield(OUT3, {'muT','muD','varT','varD'})), ...
                'OUT3 must contain muT/muD/varT/varD for reliability weighting.');
            dSite = double(OUT3.muT(:) - OUT3.muD(:));
            varSite = 0.5 * (double(OUT3.varT(:)) + double(OUT3.varD(:)));
            varSite(~isfinite(varSite) | varSite < 0) = 0;
            den = sqrt(varSite + max(GroupWeightLambda, 0));
            den(~isfinite(den) | den <= 0) = NaN;
            siteWeightsByIndex = abs(dSite) ./ den;
        case 'dprime'
            assert(isfield(OUT3, 'dprime'), ...
                'OUT3 must contain dprime for dprime weighting.');
            siteWeightsByIndex = abs(double(OUT3.dprime(:)));
    end

    applyNmatchWeight = GroupWeightUseNmatch && siteWeightMode ~= "dprime";
    if applyNmatchWeight
        assert(all(isfield(OUT3, {'wY','wP'})), ...
            'OUT3 must contain wY/wP when GroupWeightUseNmatch=true.');
        nMatch = double(OUT3.wY(:) + OUT3.wP(:));
        nMatch(~isfinite(nMatch) | nMatch < 0) = 0;
        siteWeightsByIndex = siteWeightsByIndex .* sqrt(nMatch);
    end

    siteWeightsByIndex(~isfinite(siteWeightsByIndex) | siteWeightsByIndex < 0) = 0;
    siteWeightsByIndex(~selectedSiteByIndex) = 0;

    wPos = siteWeightsByIndex(siteWeightsByIndex > 0);
    if ~isempty(wPos) && isfinite(GroupWeightClipPct) && ...
            GroupWeightClipPct > 0 && GroupWeightClipPct < 100
        wCap = prctile(wPos, GroupWeightClipPct);
        if isfinite(wCap) && wCap > 0
            siteWeightsByIndex = min(siteWeightsByIndex, wCap);
        end
    end

    wPos = siteWeightsByIndex(siteWeightsByIndex > 0);
    if isempty(wPos)
        warning(['V1 attention movie requested weighted KNN averaging but no positive ' ...
                 'site weights were obtained. Falling back to unweighted averaging.']);
        siteWeightsByIndex = [];
    else
        fprintf(['Fixed site weights (%s) ready: nPos=%d | min/median/max=%.6g / %.6g / %.6g | ' ...
                 'clip p%.2f\n'], ...
            char(siteWeightMode), numel(wPos), min(wPos), median(wPos), max(wPos), ...
            GroupWeightClipPct);
    end
end

Rmovie_full = load_capsules_struct_exclusion_aware(respMoviePath, monkeySuffix, 'cfg', cfg);
Rmovie = Rmovie_full;
Rmovie.meanAct   = Rmovie_full.meanAct(RFrange, :, :);
Rmovie.meanSqAct = Rmovie_full.meanSqAct(RFrange, :, :);
if ismatrix(Rmovie_full.nTrials) && size(Rmovie_full.nTrials,1) >= max(RFrange)
    Rmovie.nTrials = Rmovie_full.nTrials(RFrange, :);
else
    Rmovie.nTrials = Rmovie_full.nTrials;
end

assert(isfield(Rmovie, 'timeWindows') && size(Rmovie.timeWindows, 2) == 2, ...
    '%s must contain R.timeWindows as [nBins x 2].', respMovieFile);
assert(size(Rmovie.timeWindows, 1) > 3, ...
    '%s must contain many short windows for movie rendering.', respMovieFile);
fprintf('Preparing V1 attention movie with %d %s frames for monkey %s\n', ...
    size(Rmovie.timeWindows, 1), RespMovieTag, char(monkeySuffix));

OUT_postAffine = [];
if ReusePostAffine && exist(outValuesFile, 'file') == 2
    Svals = load(outValuesFile);
    if isfield(Svals, 'OUT') && isstruct(Svals.OUT)
        OUT_postAffine = Svals.OUT;
    elseif isfield(Svals, 'D') && isstruct(Svals.D)
        OUT_postAffine = Svals.D;
    end
end

if isempty(OUT_postAffine)
    OUT_postAffine = compute_projected_delta_points_lines_v2( ...
        ExampleStimulus, Tall_V1, ALLCOORDS, ALLTAB, Rmovie, SNRnorm, ...
        'siteRange', siteRows, ...
        'excludeOverlap', ExcludeOverlap, ...
        'stimIdx', 1:numel(Tall_V1), ...
        'quartetMembers', quartetMembersV2, ...
        'sigSiteMask', selectedSiteByIndex, ...
        'saveFile', outValuesFile, ...
        'verbose', true);
    fprintf('Saved V1 post-affine values to: %s\n', outValuesFile);
else
    fprintf('Loaded V1 post-affine values from: %s\n', outValuesFile);
end

PREP_NOISE = analyze_knn_noise_signal_thresholds( ...
    OUT_postAffine, Tall_V1, ...
    'KList', PrepKList, ...
    'preEndMs', PreEndMs, ...
    'postStartMs', PostStartMs, ...
    'preQuantilePct', PreQuantilePct, ...
    'alphaFloorPct', AlphaFloorPct, ...
    'cMaxPostPct', CMaxPostPct, ...
    'kRef', PrepK, ...
    'enforceK', true, ...
    'siteWeightsByIndex', siteWeightsByIndex, ...
    'makePlot', true, ...
    'verbose', true, ...
    'saveFile', prepNoiseFile);

Tprep = PREP_NOISE.summary;
rowK = find(Tprep.K == PrepK, 1, 'first');
assert(~isempty(rowK), ...
    'Requested prep K=%d not found in the noise/signal summary.', PrepK);

Kuse = double(Tprep.K(rowK));
thrUse = double(Tprep.thresholdPreQ(rowK));
assert(isfinite(thrUse) && thrUse > 0, ...
    'Invalid thresholdPreQ at K=%d in prep summary.', Kuse);
cMaxUse = double(Tprep.cMaxSuggest(rowK));
if ~isfinite(cMaxUse) || cMaxUse <= 0
    cMaxUse = [];
end

fprintf(['Rendering V1 post-affine attention movie | K=%d | threshold=%.6g | ' ...
         'cMax=%s\n'], Kuse, thrUse, mat2str(cMaxUse));

MOV = make_post_affine_attention_movie( ...
    outMovie, ExampleStimulus, ALLCOORDS, ALLTAB, OUT_postAffine, ...
    'K', Kuse, ...
    'siteWeightsByIndex', siteWeightsByIndex, ...
    'alphaFullAt', thrUse, ...
    'colorRedAt', thrUse, ...
    'cMaxFixed', cMaxUse, ...
    'markerSize', PlotMarkerSize, ...
    'alpha', PlotAlpha, ...
    'bgColor', PlotBgColor, ...
    'cLow', PlotCLow, ...
    'cHigh', PlotCHigh, ...
    'hotScale', HotScale, ...
    'colorHotMaxFactor', ColorHotMaxFactor, ...
    'hardAlphaCutoff', HardAlphaCutoff, ...
    'timeLabelRef', 'start', ...
    'stimOnsetMs', 0, ...
    'frameRate', FrameRate, ...
    'quality', Quality, ...
    'enforceK', false, ...
    'verbose', true);

fprintf('Saved post-affine V1 attention movie to: %s\n', MOV.outMovie);
