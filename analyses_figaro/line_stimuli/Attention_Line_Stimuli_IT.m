% Attention_Line_Stimuli_IT
% Grouped IT attention analysis on the line-task stimulus set (Figaro only).
%
% Mirrors the grouped along_GC path from Attention_Line_Stimuli.m and
% Attention_Line_Stimuli_V4.m:
%   - site selection from a shared mask (visually responsive by default)
%   - post-affine signed T-D values from 20 ms response bins
%   - equal-count grouping of valid (site, quartet) combinations by along_GC
%   - grouped time-series and shared-slope sigmoid fits
%   - mean target / distractor response profiles per group

%% Run switches
RUN_GROUP_POLYGON_PREP          = true;
RUN_GROUP_POLYGON_TIMESERIES    = true;
RUN_GROUP_POLYGON_SIGMOID_FIT   = true;
RUN_GROUP_POLYGON_TD_PROFILES   = true;

%% Central parameters
ExampleStimulus     = 38;       % canonical projection frame
TimeIdx3            = 3;        % late window in the 3-bin summary
pThresh             = 0.05;     % hard significance threshold
ExcludeOverlap      = true;     % match V1/V4 attention analysis
RespMovieTag        = 'd12';    % high-resolution response bins
TargetWin           = [300 320];   % ms, post-stim reference window
TargetWinPre        = [-100 -80];  % ms, pre-stim reference window
GroupN              = 8;        % number of equal-count along_GC groups
GroupPolygonShrink  = 0.8;      % boundary() shrink factor
PreEndMs            = 0;        % pre bins satisfy end <= this time
PostStartMs         = 300;      % post bins satisfy start >= this time
GroupPreQuantilePct = 99.98;    % grouped threshold from pre-stim absolute values
GroupCMaxPostPct    = 95;       % grouped color max from post-stim absolute values
SiteInclusionMode   = 'visual'; % 'significant' or 'visual'
VisualSNRthr        = 0.70;     % used when SiteInclusionMode='visual'
UseSiteWeights      = true;
SiteWeightMode      = 'dprime'; % 'reliability' or 'dprime'
GroupWeightLambda   = 1e-6;     % stabilizer in reliability denominator
GroupWeightUseNmatch = true;    % multiply by sqrt(wY + wP)
GroupWeightClipPct  = 95;       % cap extreme site weights
GroupWeightMin      = 0;        % optional floor on positive weights (0 = disabled)
GroupTraceSmoothW   = 3;        % moving-average bins for time-series overlay
GroupTraceHalfMaxFrac        = 0.5;
GroupTraceHalfSearchStartMs  = 0;
GroupTraceShowHalfMarkers    = true;
GroupTraceHalfMarkerSize     = 7;
GroupSigmoidFitStartMs  = 0;   % shared-slope sigmoid fit window (ms)
GroupSigmoidFitEndMs    = 500;
GroupSigmoidSmoothW     = 3;
GroupSigmoidUseAbs      = false;
GroupSigmoidMinTau      = 5;
GroupSigmoidMaxTau      = 400;
GroupSigmoidInitTau     = 40;
GroupSigmoidShowT50     = true;
GroupSigmoidT50MarkerSize    = 7;
GroupSigmoidRegressionX = 'alongMid';  % 'alongMid' | 'groupIdx' | 'nComb'
GroupSigmoidExcludeHighestXRegression = false;
GroupTDProfileSmoothW   = 3;   % moving-average bins for T/D profile plot
ReusePostAffine = true;        % reuse saved post-affine export when available
ReuseGrouped    = true;        % reuse saved grouped output when available

cfg          = config_figaro();
monkeySuffix = "F";
tallFile     = 'Tall_IT_lines_F.mat';
resp3binFile = 'SNR_capsules_F_d12.mat';
respMovieFile = sprintf('Resp_capsules_F_%s.mat', RespMovieTag);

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

tallPath      = fullfile(cfg.matDir, tallFile);
resp3binPath  = fullfile(cfg.matDir, resp3binFile);
respMoviePath = fullfile(cfg.matDir, respMovieFile);
outValuesFile = fullfile(cfg.resultsDir, ...
    sprintf('post_affine_delta_points_allbins_IT_%s_stim%03d_%s%s.mat', ...
    char(monkeySuffix), ExampleStimulus, RespMovieTag, selectionTagSuffix));
groupedFile   = fullfile(cfg.resultsDir, ...
    sprintf('grouped_alonggc_polygons_IT_%s_stim%03d_N%d_%s%s.mat', ...
    char(monkeySuffix), ExampleStimulus, GroupN, RespMovieTag, selectionTagSuffix));

assert(exist(tallPath, 'file') == 2, ...
    'Missing %s. Run Line_Stimuli_IT.m first.', tallPath);
assert(exist(resp3binPath, 'file') == 2, ...
    'Missing %s. Need the 3-bin response summary.', resp3binPath);
assert(exist(respMoviePath, 'file') == 2, ...
    'Missing %s. Need the %s response file for grouped analysis.', respMoviePath, RespMovieTag);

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
hasSessionExclusions = ~isempty(site_session_exclusions(monkeySuffix));

%% Load 3-bin response + normalization
R3_full = load_capsules_struct_exclusion_aware(resp3binPath, monkeySuffix, 'cfg', cfg);
R3dec   = R3_full;
R3dec.meanAct   = R3_full.meanAct(RFrange, :, :);
R3dec.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
if ismatrix(R3_full.nTrials) && size(R3_full.nTrials,1) >= max(RFrange)
    R3dec.nTrials = R3_full.nTrials(RFrange, :);
else
    R3dec.nTrials = R3_full.nTrials;
end

SNRnorm = compute_snr_per_color_sites(R3dec, Tall_IT, siteRows, 'Verbose', false);
opts3   = struct('v1Sites', siteRows, 'timeIdx', TimeIdx3, ...
    'excludeOverlap', ExcludeOverlap, 'verbose', false, 'epsDen', 1e-6);
OUT3    = attention_modulation_V1_3bin(R3dec, Tall_IT, SNRnorm, opts3);

snrFields  = {'yellowEarly','yellowLate','purpleEarly','purpleLate'};
SNRmatAll  = nan(nIT, numel(snrFields));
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

sigSiteByIndex  = isfinite(OUT3.pValueTD(:)) & (OUT3.pValueTD(:) < pThresh);
visSiteByIndex  = isfinite(bestSNRAll) & (bestSNRAll > VisualSNRthr);
selectedSiteByIndex = sigSiteByIndex;
selectedSiteLabel   = sprintf('significant sites (pTD < %.3f)', pThresh);
switch char(siteInclusionMode)
    case 'significant'
        selectedSiteByIndex = sigSiteByIndex;
    case 'visual'
        selectedSiteByIndex = visSiteByIndex;
        selectedSiteLabel   = sprintf('visually responsive sites (bestSNR > %.2f)', VisualSNRthr);
end
fprintf('IT grouped attention mask: %d / %d significant | %d / %d visual\n', ...
    nnz(sigSiteByIndex), nIT, nnz(visSiteByIndex), nIT);
fprintf('Site inclusion mode: %s | kept %d / %d sites\n', ...
    selectedSiteLabel, nnz(selectedSiteByIndex), nIT);
assert(any(selectedSiteByIndex), 'No IT sites passed the selected inclusion gate.');

% GC1 crossing correction (optional; controlled by calling script).
% Set GCcorr_IT=true, GCcorrPct_IT, and GCcorrFile_IT in the caller workspace
% before run()-ing this script. When absent the block is a no-op.
gcCorrTag = '';
if exist('GCcorr_IT','var') && GCcorr_IT && ...
        exist('GCcorrFile_IT','var') && ~isempty(GCcorrFile_IT)
    if ~exist('GCcorrPct_IT','var'), GCcorrPct_IT = 70; end
    Sd_gc  = load(GCcorrFile_IT);
    cd_gc  = Sd_gc.GC1delta.IT.comboDelta(:);
    ok_gc  = isfinite(cd_gc);
    thr_gc = prctile(cd_gc(ok_gc), GCcorrPct_IT);
    exclLocal_gc = Sd_gc.GC1delta.IT.siteIdxLocal(cd_gc >= thr_gc & ok_gc);
    selectedSiteByIndex(exclLocal_gc) = false;
    gcCorrTag = sprintf('_gc%dpct', GCcorrPct_IT);
    fprintf('GCcorr IT-F: excluded %d G1 sites (top %.0f%% T-D delta); %d sites remain\n', ...
        numel(exclLocal_gc), 100-GCcorrPct_IT, nnz(selectedSiteByIndex));
    assert(any(selectedSiteByIndex), 'No IT sites remain after GCcorr exclusion.');
end
% Append gcCorrTag to file paths before first use (outValuesFile used at line ~245)
outValuesFile = [outValuesFile(1:end-4) gcCorrTag '.mat'];
groupedFile   = [groupedFile(1:end-4)   gcCorrTag '.mat'];

siteWeightsByIndex = [];
if UseSiteWeights
    switch char(siteWeightMode)
        case 'reliability'
            assert(all(isfield(OUT3, {'muT','muD','varT','varD'})), ...
                'OUT3 must contain muT/muD/varT/varD for site weighting.');
            dSite   = double(OUT3.muT(:) - OUT3.muD(:));
            varSite = 0.5 * (double(OUT3.varT(:)) + double(OUT3.varD(:)));
            varSite(~isfinite(varSite) | varSite < 0) = 0;
            den     = sqrt(varSite + max(GroupWeightLambda, 0));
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
        warning(['IT grouped attention requested site weighting but no positive ' ...
                 'site weights were obtained. Falling back to unweighted grouped means.']);
        siteWeightsByIndex = [];
    else
        fprintf(['Fixed site weights (%s) ready: nPos=%d | min/median/max=%.6g / %.6g / %.6g | ' ...
                 'clip p%.2f\n'], ...
            char(siteWeightMode), numel(wPos), min(wPos), median(wPos), max(wPos), GroupWeightClipPct);
    end
end

%% Load high-resolution response bins (decimated to IT channels)
Rmovie_full = load_capsules_struct_exclusion_aware(respMoviePath, monkeySuffix, 'cfg', cfg);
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

[~, timeIdxTarget] = min(sum(abs(Rmovie.timeWindows - TargetWin),   2));
[~, timeIdxPre]    = min(sum(abs(Rmovie.timeWindows - TargetWinPre), 2));

%% Post-affine projected T-D values for all bins
OUT_postAffine = [];
if ReusePostAffine && exist(outValuesFile, 'file') == 2
    Svals = load(outValuesFile);
    if     isfield(Svals, 'OUT'), OUT_postAffine = Svals.OUT;
    elseif isfield(Svals, 'D'),   OUT_postAffine = Svals.D;
    end
end

if isempty(OUT_postAffine)
    OUT_postAffine = compute_projected_delta_points_allbins( ...
        ExampleStimulus, Tall_IT, ALLCOORDS, ALLTAB, Rmovie, SNRnorm, ...
        'siteRange',    siteRows, ...
        'excludeOverlap', ExcludeOverlap, ...
        'stimIdx',      1:numel(Tall_IT), ...
        'sigSiteMask',  selectedSiteByIndex, ...
        'saveFile',     outValuesFile, ...
        'verbose',      true);
    fprintf('Saved IT post-affine values to: %s\n', outValuesFile);
else
    fprintf('Loaded IT post-affine values from: %s\n', outValuesFile);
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
        'saveFile',           groupedFile, ...
        'verbose',            true);

    fprintf('Saved grouped along_GC polygons to: %s\n', groupedFile);
else
    fprintf('Loaded grouped along_GC polygons from: %s\n', groupedFile);
end

if isfield(GGROUP, 'groupSummary') && istable(GGROUP.groupSummary)
    disp(GGROUP.groupSummary(:, {'groupIdx','nComb','alongMin','alongMax'}));
end

%% Grouped activity time-series
if RUN_GROUP_POLYGON_TIMESERIES
    hTrace = plot_grouped_alonggc_timeseries( ...
        GGROUP, ...
        'plotMode',              'overlay', ...
        'timeRef',               'center', ...
        'onsetMs',               0, ...
        'cmapName',              'parula', ...
        'lineWidth',             1.8, ...
        'smoothW',               GroupTraceSmoothW, ...
        'halfMaxFrac',           GroupTraceHalfMaxFrac, ...
        'halfMaxSearchStartMs',  GroupTraceHalfSearchStartMs, ...
        'showHalfMaxMarkers',    GroupTraceShowHalfMarkers, ...
        'halfMaxMarkerSize',     GroupTraceHalfMarkerSize);
    set(hTrace.fig, 'Name', sprintf('IT grouped activity traces N=%d', GroupN), ...
        'NumberTitle', 'off');
    if isfield(hTrace, 'summary') && istable(hTrace.summary)
        disp(hTrace.summary(:, {'groupIdx','tHalf','yHalf','yMaxSmooth'}));
    end
end

%% Shared-slope sigmoid fits for grouped traces
if RUN_GROUP_POLYGON_SIGMOID_FIT
    FITS = fit_grouped_alonggc_sigmoid_sharedslope( ...
        GGROUP, ...
        'timeRef',          'center', ...
        'fitStartMs',       GroupSigmoidFitStartMs, ...
        'fitEndMs',         GroupSigmoidFitEndMs, ...
        'smoothW',          GroupSigmoidSmoothW, ...
        'useAbs',           GroupSigmoidUseAbs, ...
        'minTau',           GroupSigmoidMinTau, ...
        'maxTau',           GroupSigmoidMaxTau, ...
        'initTau',          GroupSigmoidInitTau, ...
        'plotMode',         'overlay', ...
        'cmapName',         'parula', ...
        'lineWidth',        1.8, ...
        'showT50Markers',   GroupSigmoidShowT50, ...
        't50MarkerSize',    GroupSigmoidT50MarkerSize, ...
        'showT50Regression', true, ...
        'regressionX',      GroupSigmoidRegressionX, ...
        'excludeHighestXFromRegression', GroupSigmoidExcludeHighestXRegression, ...
        'onsetMs',          0, ...
        'verbose',          true);
    if ~isempty(FITS.fig)
        set(FITS.fig, 'Name', sprintf('IT grouped sigmoid fits N=%d', GroupN), ...
            'NumberTitle', 'off');
    end
    if isfield(FITS, 'figRegression') && ~isempty(FITS.figRegression)
        set(FITS.figRegression, 'Name', sprintf('IT grouped t50 regression N=%d', GroupN), ...
            'NumberTitle', 'off');
    end
    disp(FITS.summary(:, {'groupIdx','A','t50','t50SE','tauShared','rmse','nFitPoints','status'}));
end

%% Target / distractor response profiles per growth-cone group
if RUN_GROUP_POLYGON_TD_PROFILES
    TDPROF = plot_grouped_gc_td_profiles( ...
        GGROUP, Rmovie, Tall_IT, SNRnorm, ...
        'smoothW',        GroupTDProfileSmoothW, ...
        'stimOnsetMs',    0, ...
        'timeRef',        'center', ...
        'excludeOverlap', ExcludeOverlap, ...
        'useSiteWeights', UseSiteWeights, ...
        'areaLabel',      sprintf('IT monkey%s', monkeySuffix), ...
        'verbose',        true);
    set(TDPROF.fig, 'Name', sprintf('IT-%s T/D profiles by GC group N=%d', monkeySuffix, GroupN), ...
        'NumberTitle', 'off');
end

%% Collect results
ITGrouped = struct();
ITGrouped.monkeySuffix        = monkeySuffix;
ITGrouped.RFrange             = RFrange;
ITGrouped.OUT3                = OUT3;
ITGrouped.sigSiteByIndex      = sigSiteByIndex;
ITGrouped.visSiteByIndex      = visSiteByIndex;
ITGrouped.selectedSiteByIndex = selectedSiteByIndex;
ITGrouped.selectedSiteLabel   = selectedSiteLabel;
ITGrouped.siteWeightsByIndex  = siteWeightsByIndex;
ITGrouped.OUT_postAffine      = OUT_postAffine;
ITGrouped.GGROUP              = GGROUP;
ITGrouped.groupedFile         = groupedFile;
if exist('FITS',   'var'), ITGrouped.FITS   = FITS;   end
if exist('TDPROF', 'var'), ITGrouped.TDPROF = TDPROF; end
