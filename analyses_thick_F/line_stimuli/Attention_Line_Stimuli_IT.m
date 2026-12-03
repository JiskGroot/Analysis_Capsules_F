% Attention_Line_Stimuli_IT.m — Figaro thick dataset
% Grouped IT attention analysis on the thick line-task stimulus set.
%
% Mirrors the grouped along_GC path from Attention_Line_Stimuli_V4.m
% but operates on IT sites (RFrange = cfg.chanIT = 769:1024).
% Site inclusion uses visual SNR (lower default threshold than V4).
%
% Prerequisites: Line_Stimuli.m         (builds Tall_IT_thick_F.mat)
%                Analyse_Line_Stimuli.m  (builds SNR_capsules_F_thick.mat,
%                                         Resp_capsules_F_thick.mat)

%% Thickness filter
% Restricts all analyses to stimuli of one thickness tier (ALLTAB col 7).
%   0 = all thicknesses pooled (default)
%   1 = thin   (lowest third of unique widthPx values)
%   2 = medium (middle third)
%   3 = thick  (highest third)
if ~exist('thicknessSel', 'var')
    thicknessSel = 0;
end

%% Run switches
RUN_GROUP_POLYGON_PREP        = true;
RUN_GROUP_POLYGON_STILLS      = true;
RUN_GROUP_POLYGON_MOVIE       = true;
RUN_GROUP_POLYGON_TIMESERIES  = true;
RUN_GROUP_POLYGON_SIGMOID_FIT = true;

%% Central parameters
% Canonical example stimulus per tier (38 = IT canonical for pooled).
switch thicknessSel
    case 0,  ExampleStimulus = 38;
    case 1,  ExampleStimulus = 1;
    case 2,  ExampleStimulus = 12;
    case 3,  ExampleStimulus = 17;
    otherwise, error('thicknessSel must be 0, 1, 2, or 3.');
end
TimeIdx3                    = 3;          % late window in the 3-bin summary
pThresh                     = 0.05;
ExcludeOverlap              = true;
TargetWin                   = [300 320];  % ms, post-stim grouped still
TargetWinPre                = [-100 -80]; % ms, pre-stim grouped still
GroupN                      = 8;
GroupPolygonShrink          = 0.8;
PreEndMs                    = 0;
PostStartMs                 = 300;
GroupPreQuantilePct         = 99.98;
GroupCMaxPostPct            = 95;
SiteInclusionMode           = 'visual';   % 'significant' or 'visual'
VisualSNRthr                = 0.20;       % lower than V4 — IT responses tend to be smaller
UseSiteWeights              = true;
SiteWeightMode              = 'dprime';   % 'reliability' or 'dprime'
GroupWeightLambda           = 1e-6;
GroupWeightUseNmatch        = true;
GroupWeightClipPct          = 95;
GroupWeightMin              = 0;
PlotAlpha                   = 0.30;
PlotBgColor                 = [0.5 0.5 0.5];
PlotCLow                    = [0.50 0.50 0.50];
PlotCHigh                   = [0.85 0.05 0.05];
HotScale                    = true;
ColorHotMaxFactor           = 8.0;
HardAlphaCutoff             = true;
GroupTraceMode              = 'overlay';
GroupTraceSmoothW           = 3;
GroupTraceHalfMaxFrac       = 0.5;
GroupTraceHalfSearchStartMs = 0;
GroupTraceShowHalfMarkers   = true;
GroupTraceHalfMarkerSize    = 7;
GroupSigmoidFitStartMs      = 0;
GroupSigmoidFitEndMs        = 500;
GroupSigmoidSmoothW         = 3;
GroupSigmoidUseAbs          = false;
GroupSigmoidMinTau          = 5;
GroupSigmoidMaxTau          = 400;
GroupSigmoidInitTau         = 40;
GroupSigmoidShowT50         = true;
GroupSigmoidT50MarkerSize   = 7;
GroupSigmoidRegressionX     = 'alongMid';
GroupSigmoidExcludeHighestXRegression = false;
GroupingVar                 = 'along_GC'; % 'along_GC' (default) or 'along_norm'
FrameRate                   = 10;
Quality                     = 95;
ReusePostAffine             = true;
ReuseGrouped                = true;

% Per-thickness analysis uses arm-length normalised position so that
% proximal/distal zones span the same [0,1] range regardless of arm width.
if thicknessSel > 0
    GroupingVar            = 'along_norm';
    GroupSigmoidUseAbs     = true;
    GroupSigmoidFitStartMs = 50;
    GroupSigmoidSmoothW    = 5;
end

cfg          = config_thick_F();
monkeySuffix = "F";
tallFile     = 'Tall_IT_thick_F.mat';
resp3binFile = 'SNR_capsules_F_thick.mat';
respMovieFile = 'Resp_capsules_F_thick.mat';

siteInclusionMode = lower(string(SiteInclusionMode));
siteWeightMode    = lower(string(SiteWeightMode));
assert(any(siteInclusionMode == ["significant","visual"]), ...
    'SiteInclusionMode must be ''significant'' or ''visual''.');
assert(any(siteWeightMode == ["reliability","dprime"]), ...
    'SiteWeightMode must be ''reliability'' or ''dprime''.');

selectionTagSuffix = '';
if siteInclusionMode ~= "significant" || siteWeightMode ~= "reliability"
    modeParts = strings(0,1);
    if siteInclusionMode == "visual"
        snrTag = strrep(sprintf('%.2f', VisualSNRthr), '.', 'p');
        modeParts(end+1) = "allvis";               %#ok<SAGROW>
        modeParts(end+1) = "snr" + string(snrTag); %#ok<SAGROW>
    end
    if siteWeightMode == "dprime"
        modeParts(end+1) = "wdprime"; %#ok<SAGROW>
    elseif siteWeightMode == "reliability" && siteInclusionMode ~= "significant"
        modeParts(end+1) = "wreliability"; %#ok<SAGROW>
    end
    selectionTagSuffix = ['_' char(strjoin(modeParts, '_'))];
end

if thicknessSel == 0
    thicknessTag = '';
else
    thicknessTag = sprintf('_t%d', thicknessSel);
end

groupingVarTag = '';
if ~strcmpi(GroupingVar, 'along_GC')
    groupingVarTag = ['_' lower(regexprep(char(GroupingVar), '[^A-Za-z0-9]', ''))];
end

tallPath      = fullfile(cfg.matDir, tallFile);
resp3binPath  = fullfile(cfg.matDir, resp3binFile);
respMoviePath = fullfile(cfg.matDir, respMovieFile);

outValuesFile = fullfile(cfg.resultsDir, ...
    sprintf('post_affine_delta_points_allbins_IT_N_stim%03d_thick%s%s.mat', ...
    ExampleStimulus, selectionTagSuffix, thicknessTag));
groupedFile = fullfile(cfg.resultsDir, ...
    sprintf('grouped_alonggc_polygons_IT_N_stim%03d_N%d_thick%s%s%s.mat', ...
    ExampleStimulus, GroupN, selectionTagSuffix, thicknessTag, groupingVarTag));
outMovieGrouped = fullfile(cfg.resultsDir, ...
    sprintf('IT_N_attentiondiff_groupedpolygons_N%d_thick_stim%03d%s%s.mp4', ...
    GroupN, ExampleStimulus, selectionTagSuffix, thicknessTag));

assert(exist(tallPath,      'file') == 2, 'Missing %s. Run Line_Stimuli.m first.', tallPath);
assert(exist(resp3binPath,  'file') == 2, 'Missing %s. Run Analyse_Line_Stimuli.m first.', resp3binPath);
assert(exist(respMoviePath, 'file') == 2, 'Missing %s. Run Analyse_Line_Stimuli.m first.', respMoviePath);

Sgeo = load(tallPath);
assert(isfield(Sgeo, 'Tall_IT') && isstruct(Sgeo.Tall_IT), ...
    '%s must contain struct Tall_IT.', tallFile);
assert(isfield(Sgeo, 'ALLCOORDS') && isfield(Sgeo, 'ALLTAB') && isfield(Sgeo, 'RFrange'), ...
    '%s must contain Tall_IT, ALLCOORDS, ALLTAB, and RFrange.', tallFile);

Tall_IT   = Sgeo.Tall_IT;
ALLCOORDS = Sgeo.ALLCOORDS;
ALLTAB    = Sgeo.ALLTAB;
RFrange   = Sgeo.RFrange(:);
nIT       = numel(RFrange);
siteRows  = (1:nIT).';
nStim     = numel(Tall_IT);

%% Thickness stimulus selection
allWidths_tmp    = ALLTAB(1:nStim, 7);
uniqueWidths_tmp = sort(unique(allWidths_tmp(allWidths_tmp > 0)));
nWidths_tmp      = numel(uniqueWidths_tmp);
stim_thickness_tmp = zeros(nStim, 1);
for wi_tmp = 1:nWidths_tmp
    stim_thickness_tmp(allWidths_tmp == uniqueWidths_tmp(wi_tmp)) = wi_tmp;
end

if thicknessSel == 0
    selectedStimIdx = (1:nStim)';
    fprintf('Thickness filter: all pooled (%d stimuli, %d unique widths: %s px)\n', ...
        nStim, nWidths_tmp, mat2str(uniqueWidths_tmp));
else
    assert(nWidths_tmp >= 3 && mod(nWidths_tmp, 3) == 0, ...
        'Expected a number of unique widths divisible by 3, got %d.', nWidths_tmp);
    nPerTier_tmp  = nWidths_tmp / 3;
    tierLow_tmp   = (thicknessSel - 1) * nPerTier_tmp + 1;
    tierHigh_tmp  = thicknessSel * nPerTier_tmp;
    tierNames_tmp = {'thin','medium','thick'};
    selectedStimIdx = find(stim_thickness_tmp >= tierLow_tmp & stim_thickness_tmp <= tierHigh_tmp);
    assert(~isempty(selectedStimIdx), 'No stimuli found for thicknessSel=%d.', thicknessSel);
    fprintf('Thickness filter: tier %d (%s) — %d / %d stimuli | width ranks %d-%d of %d\n', ...
        thicknessSel, tierNames_tmp{thicknessSel}, numel(selectedStimIdx), nStim, ...
        tierLow_tmp, tierHigh_tmp, nWidths_tmp);
end
clear allWidths_tmp uniqueWidths_tmp nWidths_tmp stim_thickness_tmp wi_tmp ...
      nPerTier_tmp tierLow_tmp tierHigh_tmp tierNames_tmp

%% Load 3-bin response + normalization and get baseline OUT3
S_r3    = load(resp3binPath, 'R');
R3_full = S_r3.R;
R3dec   = R3_full;
R3dec.meanAct   = R3_full.meanAct(RFrange, :, :);
R3dec.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
if ismatrix(R3_full.nTrials) && size(R3_full.nTrials,1) >= max(RFrange)
    R3dec.nTrials = R3_full.nTrials(RFrange, :);
else
    R3dec.nTrials = R3_full.nTrials;
end

SNRnorm = compute_snr_per_color_sites(R3dec, Tall_IT, siteRows, 'Verbose', false);
opts3 = struct('v1Sites', siteRows, 'timeIdx', TimeIdx3, ...
    'excludeOverlap', ExcludeOverlap, 'verbose', false, 'epsDen', 1e-6);
OUT3 = attention_modulation_V1_3bin(R3dec, Tall_IT, SNRnorm, opts3);

snrFields = {'yellowEarly','yellowLate','purpleEarly','purpleLate'};
SNRmatAll = nan(nIT, numel(snrFields));
for k = 1:numel(snrFields)
    assert(isfield(SNRnorm, snrFields{k}), ...
        'SNR normalization struct missing field %s.', snrFields{k});
    v = double(SNRnorm.(snrFields{k})(:));
    assert(numel(v) >= nIT, ...
        'SNR normalization field %s has only %d values; need at least %d.', ...
        snrFields{k}, numel(v), nIT);
    SNRmatAll(:,k) = v(1:nIT);
end
bestSNRAll = max(SNRmatAll, [], 2, 'omitnan');

sigSiteByIndex = isfinite(OUT3.pValueTD(:)) & (OUT3.pValueTD(:) < pThresh);
visSiteByIndex = isfinite(bestSNRAll) & (bestSNRAll > VisualSNRthr);
selectedSiteByIndex = sigSiteByIndex;
selectedSiteLabel = sprintf('significant sites (pTD < %.3f)', pThresh);
switch char(siteInclusionMode)
    case 'significant'
        selectedSiteByIndex = sigSiteByIndex;
    case 'visual'
        selectedSiteByIndex = visSiteByIndex;
        selectedSiteLabel = sprintf('visually responsive sites (bestSNR > %.2f)', VisualSNRthr);
end
fprintf('IT thick grouped attention mask: significant %d / %d sites with pTD < %.3f\n', ...
    nnz(sigSiteByIndex), nIT, pThresh);
fprintf('Site inclusion mode: %s | kept %d / %d sites\n', ...
    selectedSiteLabel, nnz(selectedSiteByIndex), nIT);
assert(any(selectedSiteByIndex), 'No IT sites passed the selected inclusion gate.');

siteWeightsByIndex = [];
if UseSiteWeights
    switch char(siteWeightMode)
        case 'reliability'
            assert(all(isfield(OUT3, {'muT','muD','varT','varD'})), ...
                'OUT3 must contain muT/muD/varT/varD for site weighting.');
            dSite   = double(OUT3.muT(:) - OUT3.muD(:));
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

    applyNmatchWeight = GroupWeightUseNmatch;
    if siteWeightMode == "dprime"
        applyNmatchWeight = false;
    end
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
    if isfinite(GroupWeightMin) && GroupWeightMin > 0
        pos = siteWeightsByIndex > 0;
        siteWeightsByIndex(pos) = max(siteWeightsByIndex(pos), GroupWeightMin);
    end

    wPos = siteWeightsByIndex(siteWeightsByIndex > 0);
    if isempty(wPos)
        warning(['IT thick grouped attention: no positive site weights. ' ...
                 'Falling back to unweighted grouped means.']);
        siteWeightsByIndex = [];
    else
        fprintf(['Fixed site weights (%s) ready: nPos=%d | min/median/max=%.6g / %.6g / %.6g | ' ...
                 'clip p%.2f\n'], ...
            char(siteWeightMode), numel(wPos), min(wPos), median(wPos), max(wPos), GroupWeightClipPct);
    end
end

%% Load high-resolution response bins
S_movie     = load(respMoviePath, 'R');
Rmovie_full = S_movie.R;
Rmovie      = Rmovie_full;
Rmovie.meanAct   = Rmovie_full.meanAct(RFrange, :, :);
Rmovie.meanSqAct = Rmovie_full.meanSqAct(RFrange, :, :);
if ismatrix(Rmovie_full.nTrials) && size(Rmovie_full.nTrials,1) >= max(RFrange)
    Rmovie.nTrials = Rmovie_full.nTrials(RFrange, :);
else
    Rmovie.nTrials = Rmovie_full.nTrials;
end

assert(isfield(Rmovie, 'timeWindows') && size(Rmovie.timeWindows,2) == 2, ...
    '%s must contain R.timeWindows as [nBins x 2].', respMovieFile);
assert(size(Rmovie.timeWindows,1) > 3, ...
    '%s must contain many short windows for grouped analysis.', respMovieFile);

[~, timeIdxTarget] = min(sum(abs(Rmovie.timeWindows - TargetWin),2));
winTarget = double(Rmovie.timeWindows(timeIdxTarget,:));
[~, timeIdxPre] = min(sum(abs(Rmovie.timeWindows - TargetWinPre),2));
winPre = double(Rmovie.timeWindows(timeIdxPre,:));

%% Post-affine export for all bins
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
    OUT_postAffine = compute_projected_delta_points_allbins( ...
        ExampleStimulus, Tall_IT, ALLCOORDS, ALLTAB, Rmovie, SNRnorm, ...
        'siteRange',     siteRows, ...
        'excludeOverlap', ExcludeOverlap, ...
        'stimIdx',        selectedStimIdx(:)', ...
        'sigSiteMask',    selectedSiteByIndex, ...
        'saveFile',       outValuesFile, ...
        'verbose',        true);
    fprintf('Saved IT thick post-affine values to: %s\n', outValuesFile);
else
    fprintf('Loaded IT thick post-affine values from: %s\n', outValuesFile);
end

%% Grouped along_GC polygon prep
GGROUP = [];
if ReuseGrouped && exist(groupedFile, 'file') == 2
    Sg = load(groupedFile);
    if isfield(Sg, 'G') && isstruct(Sg.G)
        GGROUP = Sg.G;
    end
end

if RUN_GROUP_POLYGON_PREP || isempty(GGROUP)
    weightsForGrouping = [];
    if UseSiteWeights
        weightsForGrouping = siteWeightsByIndex;
    end

    GGROUP = build_grouped_alonggc_polygons_allbins( ...
        OUT_postAffine, Tall_IT, ...
        'nGroups',            GroupN, ...
        'sigSiteByIndex',     selectedSiteByIndex, ...
        'siteWeightsByIndex', weightsForGrouping, ...
        'preEndMs',           PreEndMs, ...
        'postStartMs',        PostStartMs, ...
        'preQuantilePct',     GroupPreQuantilePct, ...
        'cMaxPostPct',        GroupCMaxPostPct, ...
        'polygonShrink',      GroupPolygonShrink, ...
        'groupingVar',        GroupingVar, ...
        'saveFile',           groupedFile, ...
        'verbose',            true);

    fprintf('Saved IT thick grouped along_GC polygons to: %s\n', groupedFile);
else
    fprintf('Loaded IT thick grouped along_GC polygons from: %s\n', groupedFile);
end

if isfield(GGROUP, 'groupSummary') && istable(GGROUP.groupSummary)
    disp(GGROUP.groupSummary(:, {'groupIdx','nComb','alongMin','alongMax'}));
end

%% Grouped polygon stills (pre/post)
if RUN_GROUP_POLYGON_STILLS
    assert(isfield(GGROUP, 'groupMeanSigned') && isfield(GGROUP, 'timeWindows') && ...
        isfield(GGROUP, 'groupPolygons'), 'Grouped struct missing required fields.');

    twGrp = double(GGROUP.timeWindows);
    [~, timeIdxTargetG] = min(sum(abs(twGrp - winTarget),2));
    [~, timeIdxPreG]    = min(sum(abs(twGrp - winPre),2));
    winTargetG = twGrp(timeIdxTargetG,:);
    winPreG    = twGrp(timeIdxPreG,:);

    thrGrp  = [];
    cMaxGrp = [];
    if isfield(GGROUP, 'calibration') && isstruct(GGROUP.calibration)
        if isfield(GGROUP.calibration, 'thresholdPreQ'), thrGrp  = double(GGROUP.calibration.thresholdPreQ); end
        if isfield(GGROUP.calibration, 'cMaxSuggest'),   cMaxGrp = double(GGROUP.calibration.cMaxSuggest);   end
    end
    if ~isfinite(thrGrp)  || thrGrp  <= 0, thrGrp  = 0.2; end
    if ~isfinite(cMaxGrp) || cMaxGrp <= 0, cMaxGrp = [];   end

    hGroupTarget = plot_grouped_alonggc_polygon_frame( ...
        ExampleStimulus, ALLCOORDS, ALLTAB, GGROUP, timeIdxTargetG, ...
        'alphaFullAt', thrGrp, 'colorRedAt', thrGrp, 'cMaxFixed', cMaxGrp, ...
        'alpha', 1, 'bgColor', PlotBgColor, 'cLow', PlotCLow, 'cHigh', PlotCHigh, ...
        'hotScale', HotScale, 'colorHotMaxFactor', ColorHotMaxFactor, ...
        'hardAlphaCutoff', HardAlphaCutoff, 'timeLabelRef', 'start', ...
        'showStimulus', (winTargetG(1) >= 0));
    figure(hGroupTarget.fig);
    set(hGroupTarget.fig, 'Name', sprintf('IT thick grouped polygons N=%d | post-stim', GroupN), ...
        'NumberTitle', 'off');
    title(hGroupTarget.ax, sprintf('IT thick grouped polygons (N=%d) | [%d %d] ms | stim %d', ...
        GroupN, winTargetG(1), winTargetG(2), ExampleStimulus), 'Color', 'w');

    hGroupPre = plot_grouped_alonggc_polygon_frame( ...
        ExampleStimulus, ALLCOORDS, ALLTAB, GGROUP, timeIdxPreG, ...
        'alphaFullAt', thrGrp, 'colorRedAt', thrGrp, 'cMaxFixed', cMaxGrp, ...
        'alpha', 1, 'bgColor', PlotBgColor, 'cLow', PlotCLow, 'cHigh', PlotCHigh, ...
        'hotScale', HotScale, 'colorHotMaxFactor', ColorHotMaxFactor, ...
        'hardAlphaCutoff', HardAlphaCutoff, 'timeLabelRef', 'start', ...
        'showStimulus', (winPreG(1) >= 0));
    figure(hGroupPre.fig);
    set(hGroupPre.fig, 'Name', sprintf('IT thick grouped polygons N=%d | pre-stim', GroupN), ...
        'NumberTitle', 'off');
    title(hGroupPre.ax, sprintf('IT thick grouped polygons (N=%d) | [%d %d] ms | stim %d', ...
        GroupN, winPreG(1), winPreG(2), ExampleStimulus), 'Color', 'w');

    fprintf(['Grouped stills (N=%d): pre >thr %.2f%%, post >thr %.2f%% | ' ...
             'pre routes T:%d D:%d, post routes T:%d D:%d\n'], ...
        GroupN, 100*hGroupPre.fracAboveThreshold, 100*hGroupTarget.fracAboveThreshold, ...
        hGroupPre.nTargetGroups, hGroupPre.nDistrGroups, ...
        hGroupTarget.nTargetGroups, hGroupTarget.nDistrGroups);
end

%% Grouped polygon movie rendering
if RUN_GROUP_POLYGON_MOVIE
    thrGrp  = [];
    cMaxGrp = [];
    if isfield(GGROUP, 'calibration') && isstruct(GGROUP.calibration)
        if isfield(GGROUP.calibration, 'thresholdPreQ'), thrGrp  = double(GGROUP.calibration.thresholdPreQ); end
        if isfield(GGROUP.calibration, 'cMaxSuggest'),   cMaxGrp = double(GGROUP.calibration.cMaxSuggest);   end
    end
    if ~isfinite(thrGrp)  || thrGrp  <= 0, thrGrp  = 0.2; end
    if ~isfinite(cMaxGrp) || cMaxGrp <= 0, cMaxGrp = [];   end

    MOV_GROUP = make_grouped_alonggc_polygon_movie( ...
        outMovieGrouped, ExampleStimulus, ALLCOORDS, ALLTAB, GGROUP, ...
        'alphaFullAt', thrGrp, 'colorRedAt', thrGrp, 'cMaxFixed', cMaxGrp, ...
        'alpha', PlotAlpha, 'bgColor', PlotBgColor, 'cLow', PlotCLow, 'cHigh', PlotCHigh, ...
        'hotScale', HotScale, 'colorHotMaxFactor', ColorHotMaxFactor, ...
        'hardAlphaCutoff', HardAlphaCutoff, 'timeLabelRef', 'start', ...
        'stimOnsetMs', 0, 'frameRate', FrameRate, 'quality', Quality, 'verbose', true);
    fprintf('Saved IT thick grouped polygon movie to: %s\n', MOV_GROUP.outMovie);
end

%% Grouped activity time-series by along_GC group
if RUN_GROUP_POLYGON_TIMESERIES
    hTrace = plot_grouped_alonggc_timeseries( ...
        GGROUP, ...
        'plotMode', GroupTraceMode, 'timeRef', 'center', 'onsetMs', 0, ...
        'cmapName', 'parula', 'lineWidth', 1.8, ...
        'smoothW',             GroupTraceSmoothW, ...
        'halfMaxFrac',         GroupTraceHalfMaxFrac, ...
        'halfMaxSearchStartMs', GroupTraceHalfSearchStartMs, ...
        'showHalfMaxMarkers',  GroupTraceShowHalfMarkers, ...
        'halfMaxMarkerSize',   GroupTraceHalfMarkerSize);
    set(hTrace.fig, 'Name', sprintf('IT thick grouped activity traces N=%d', GroupN), ...
        'NumberTitle', 'off');
    if isfield(hTrace, 'summary') && istable(hTrace.summary)
        disp(hTrace.summary(:, {'groupIdx','tHalf','yHalf','yMaxSmooth'}));
    end
end

%% Shared-slope sigmoid fits for grouped traces
if RUN_GROUP_POLYGON_SIGMOID_FIT
    FITS = fit_grouped_alonggc_sigmoid_sharedslope( ...
        GGROUP, ...
        'timeRef',   'center', ...
        'fitStartMs', GroupSigmoidFitStartMs, ...
        'fitEndMs',   GroupSigmoidFitEndMs, ...
        'smoothW',    GroupSigmoidSmoothW, ...
        'useAbs',     GroupSigmoidUseAbs, ...
        'minTau',     GroupSigmoidMinTau, ...
        'maxTau',     GroupSigmoidMaxTau, ...
        'initTau',    GroupSigmoidInitTau, ...
        'plotMode',   'overlay', 'cmapName', 'parula', 'lineWidth', 1.8, ...
        'showT50Markers',  GroupSigmoidShowT50, ...
        't50MarkerSize',   GroupSigmoidT50MarkerSize, ...
        'showT50Regression', true, ...
        'regressionX',     GroupSigmoidRegressionX, ...
        'excludeHighestXFromRegression', GroupSigmoidExcludeHighestXRegression, ...
        'onsetMs', 0, 'verbose', true);
    if ~isempty(FITS.fig)
        set(FITS.fig, 'Name', sprintf('IT thick grouped sigmoid fits N=%d', GroupN), ...
            'NumberTitle', 'off');
    end
    if isfield(FITS, 'figRegression') && ~isempty(FITS.figRegression)
        set(FITS.figRegression, 'Name', ...
            sprintf('IT thick grouped t50 regression N=%d', GroupN), 'NumberTitle', 'off');
    end
    disp(FITS.summary(:, {'groupIdx','A','t50','t50SE','tauShared','rmse','nFitPoints','status'}));
end

ITGrouped = struct();
ITGrouped.monkeySuffix       = monkeySuffix;
ITGrouped.thicknessSel       = thicknessSel;
ITGrouped.selectedStimIdx    = selectedStimIdx;
ITGrouped.groupingVar        = GroupingVar;
ITGrouped.RFrange            = RFrange;
ITGrouped.OUT3               = OUT3;
ITGrouped.sigSiteByIndex     = sigSiteByIndex;
ITGrouped.visSiteByIndex     = visSiteByIndex;
ITGrouped.selectedSiteByIndex = selectedSiteByIndex;
ITGrouped.selectedSiteLabel  = selectedSiteLabel;
ITGrouped.siteWeightsByIndex = siteWeightsByIndex;
ITGrouped.OUT_postAffine     = OUT_postAffine;
ITGrouped.GGROUP             = GGROUP;
ITGrouped.groupedFile        = groupedFile;
if exist('FITS', 'var')
    ITGrouped.FITS = FITS;
end
