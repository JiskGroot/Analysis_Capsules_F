% Render a visually driven IT activity movie for the line-task stimulus set.
%
% Uses the same projection and coloring path as the V1/V4 movie wrapper, but
% localizes the response and normalization structs to IT rows and uses a
% quartet-based responsiveness mask by default.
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
ExampleStimulus = 37;    % stimulus that defines the canonical projection frame for the movie
SNRthr = 0.20;
MinObjectStim = 0;       % site must fall on target/distractor in at least this many stimuli
RespThr = 0;           % quartet-responsiveness threshold in spontaneous-SD units
TopKQuartets = 5;        % responsiveness score uses mean abs(response) of the top-k quartets
UseQuartetResponsive = false; % true: use quartet-responsive mask, false: use all object-assigned IT sites
OnlyOnObjects = false;   % true: render only target/distractor points, false: include projected background RFs too
MarkerSize = 5;          % scatter marker size in the movie frames
ForceRender = true;     % if false, skip rendering when the output movie already exists

cfg = config_figaro();

if Monkey == 1
    monkeySuffix = "N";
    tallFile = 'Tall_IT_lines_N.mat';
    resp3binFile = 'SNR_capsules_N_d12.mat';
    respMovieFile = 'Resp_capsules_N_d12.mat';
elseif Monkey == 2
    monkeySuffix = "F";
    tallFile = 'Tall_IT_lines_F.mat';
    resp3binFile = 'SNR_capsules_F_d12.mat';
    respMovieFile = 'Resp_capsules_F_d12.mat';
else
    error('Make_IT_activity_movie:InvalidMonkey', ...
        'Monkey must be 1 (Nilson) or 2 (Figaro).');
end

if UseQuartetResponsive
    selectionSuffix = sprintf('top%d_%.2f', TopKQuartets, RespThr);
else
    selectionSuffix = 'allobj';
end
selectionSuffix = strrep(selectionSuffix, '.', 'p');

% ---- movie_v2 settings ----
addpath(fullfile(cfg.repoRoot, 'analyses_figaro', 'movie_v2'));
if UseDayCorrected
    resp3binFile = strrep(resp3binFile, '.mat', '_daycorr.mat');
    respMovieFile = strrep(respMovieFile, '.mat', '_daycorr.mat');
    v2Name = 'movie_v2_daycorr';
else
    v2Name = 'movie_v2';
end
outDirV2 = fullfile(cfg.resultsDir, 'fig_figaro', v2Name, 'IT');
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
    sprintf('IT_activity_movie_%s_stim%03d_%s_snr0p20_clean.mp4', ...
    char(monkeySuffix), ExampleStimulus, selectionSuffix));

if exist(outFile, 'file') == 2 && ~ForceRender
    fprintf('Skipping IT movie render because output already exists:\n%s\n', outFile);
    fprintf('Set ForceRender = true to re-render the movie.\n');
    return;
end

tallPath = fullfile(cfg.matDir, tallFile);
resp3binPath = fullfile(cfg.matDir, resp3binFile);
respMoviePath = fullfile(cfg.matDir, respMovieFile);

assert(exist(tallPath, 'file') == 2, ...
    'Missing %s. Run Line_Stimuli_IT.m first.', tallPath);
assert(exist(resp3binPath, 'file') == 2, ...
    'Missing %s. Create the 3-bin response summary first.', resp3binPath);
assert(exist(respMoviePath, 'file') == 2, ...
    'Missing %s. Create the high-resolution response summary first.', respMoviePath);

Sgeo = load(tallPath);
assert(isfield(Sgeo, 'Tall_IT') && isstruct(Sgeo.Tall_IT), ...
    '%s must contain struct Tall_IT.', tallFile);
assert(isfield(Sgeo, 'ALLCOORDS') && isfield(Sgeo, 'ALLTAB') && isfield(Sgeo, 'RFrange'), ...
    '%s must contain Tall_IT, ALLCOORDS, ALLTAB, and RFrange.', tallFile);

Tall_IT = Sgeo.Tall_IT;
ALLCOORDS = Sgeo.ALLCOORDS;
ALLTAB = Sgeo.ALLTAB;
RFrange = Sgeo.RFrange(:);

nIT = numel(RFrange);
siteRows = (1:nIT).';

stimNums = arrayfun(@(x) x.stimNum, Tall_IT(:));
[stimNumsSorted, ordStim] = sort(stimNums(:));
assert(all(stimNumsSorted(:).' == 1:numel(Tall_IT)), ...
    'Tall_IT.stimNum must cover 1..%d exactly.', numel(Tall_IT));
Tall_IT = Tall_IT(ordStim);
nStim = numel(Tall_IT);

% Geometry summary needed for site-selection logic.
nTargetStim = zeros(nIT,1);
nDistrStim  = zeros(nIT,1);
for stim = 1:nStim
    T = Tall_IT(stim).T;
    assign = string(T.assignment(siteRows));
    nTargetStim = nTargetStim + (assign == "target");
    nDistrStim  = nDistrStim  + (assign == "distractor");
end
nObjectStim = nTargetStim + nDistrStim;
hasObjectRF = nObjectStim >= MinObjectStim;

% 3-bin responses for site screening and normalization.
R3_full = load_capsules_struct_exclusion_aware(resp3binPath, monkeySuffix, 'cfg', cfg);
R3 = R3_full;
R3.meanAct = R3_full.meanAct(RFrange, :, :);
R3.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
if ismatrix(R3_full.nTrials) && size(R3_full.nTrials,1) >= max(RFrange)
    R3.nTrials = R3_full.nTrials(RFrange, :);
else
    R3.nTrials = R3_full.nTrials;
end

assert(size(R3.meanAct,1) == nIT, 'Localized IT response rows do not match Tall_IT.');
assert(size(R3.meanAct,2) == nStim, 'Localized IT response stimuli do not match Tall_IT.');

SNR = compute_snr_per_color_sites(R3, Tall_IT, siteRows, 'Verbose', false);
SNRmat = [SNR.yellowEarly(siteRows), SNR.yellowLate(siteRows), ...
          SNR.purpleEarly(siteRows), SNR.purpleLate(siteRows)];
[bestSNR, ~] = max(SNRmat, [], 2, 'omitnan');
muSpont = SNR.muSpont(siteRows);
sdSpont = SNR.sdSpont(siteRows);

% Build quartet-based responsiveness scores.
nQuartets = floor(nStim / 8) * 2;
quartetMembers = zeros(nQuartets, 4);
q = 0;
for base = 0:8:(nStim - 8)
    q = q + 1;
    quartetMembers(q,:) = base + [1 2 5 6];
    q = q + 1;
    quartetMembers(q,:) = base + [3 4 7 8];
end

if isvector(R3.nTrials)
    nTrialsAll = double(R3.nTrials(:));
    perSiteTrials = false;
else
    perSiteTrials = true;
end

muQuartetEarly = nan(nIT, nQuartets);
muQuartetLate  = nan(nIT, nQuartets);

for iSite = 1:nIT
    if perSiteTrials
        nTrSite = double(R3.nTrials(iSite, :)).';
    else
        nTrSite = nTrialsAll;
    end

    rEarly = squeeze(R3.meanAct(iSite,:,2)).';
    rLate  = squeeze(R3.meanAct(iSite,:,3)).';

    for qIdx = 1:nQuartets
        stimQ = quartetMembers(qIdx,:);
        nTrQ = nTrSite(stimQ);

        rEarlyQ = rEarly(stimQ);
        idxEarly = isfinite(rEarlyQ) & isfinite(nTrQ) & (nTrQ > 0);
        if any(idxEarly)
            muQuartetEarly(iSite, qIdx) = sum(nTrQ(idxEarly) .* rEarlyQ(idxEarly)) / sum(nTrQ(idxEarly));
        end

        rLateQ = rLate(stimQ);
        idxLate = isfinite(rLateQ) & isfinite(nTrQ) & (nTrQ > 0);
        if any(idxLate)
            muQuartetLate(iSite, qIdx) = sum(nTrQ(idxLate) .* rLateQ(idxLate)) / sum(nTrQ(idxLate));
        end
    end
end

signedQuartetEarly = bsxfun(@rdivide, bsxfun(@minus, muQuartetEarly, muSpont), sdSpont);
signedQuartetLate  = bsxfun(@rdivide, bsxfun(@minus, muQuartetLate,  muSpont), sdSpont);
badNoise = ~isfinite(sdSpont) | (sdSpont <= 0);
signedQuartetEarly(badNoise, :) = NaN;
signedQuartetLate(badNoise, :) = NaN;

topKAbsQuartetEarly = nan(nIT,1);
topKAbsQuartetLate = nan(nIT,1);
for iSite = 1:nIT
    valsEarly = abs(signedQuartetEarly(iSite, :));
    valsEarly = valsEarly(isfinite(valsEarly));
    if ~isempty(valsEarly)
        valsEarly = sort(valsEarly, 'descend');
        kEarly = min(TopKQuartets, numel(valsEarly));
        topKAbsQuartetEarly(iSite) = mean(valsEarly(1:kEarly));
    end

    valsLate = abs(signedQuartetLate(iSite, :));
    valsLate = valsLate(isfinite(valsLate));
    if ~isempty(valsLate)
        valsLate = sort(valsLate, 'descend');
        kLate = min(TopKQuartets, numel(valsLate));
        topKAbsQuartetLate(iSite) = mean(valsLate(1:kLate));
    end
end

quartetRespScore = max(topKAbsQuartetEarly, topKAbsQuartetLate);
isResponsiveQuartet = hasObjectRF & isfinite(quartetRespScore) & (quartetRespScore > RespThr);

if UseQuartetResponsive
    siteIdx = find(isResponsiveQuartet);
    selectionLabel = sprintf('top-%d quartet-responsive (>%0.2f)', TopKQuartets, RespThr);
else
    siteIdx = find(hasObjectRF);
    selectionLabel = sprintf('all object-assigned (>= %d object stim)', MinObjectStim);
end
siteIdx = siteIdx(bestSNR(siteIdx) > SNRthr); % check SNR thr
assert(~isempty(siteIdx), ...
    'No IT sites passed the requested selection (%s).', selectionLabel);

fprintf('Rendering IT movie for monkey %s\n', char(monkeySuffix));
fprintf('Example stimulus: %d\n', ExampleStimulus);
fprintf('Selection: %s (%d sites)\n', selectionLabel, numel(siteIdx));
fprintf('OnlyOnObjects: %d\n', OnlyOnObjects);
fprintf('Output: %s\n', outFile);

% High-resolution response struct for movie frames.
Sresp = load(respMoviePath);
assert(isfield(Sresp, 'R') && isstruct(Sresp.R), ...
    '%s must contain struct R.', respMovieFile);
R_resp_full = Sresp.R;
R_resp = R_resp_full;
R_resp.meanAct = R_resp_full.meanAct(RFrange, :, :);
R_resp.meanSqAct = R_resp_full.meanSqAct(RFrange, :, :);
if ismatrix(R_resp_full.nTrials) && size(R_resp_full.nTrials,1) >= max(RFrange)
    R_resp.nTrials = R_resp_full.nTrials(RFrange, :);
else
    R_resp.nTrials = R_resp_full.nTrials;
end

make_activity_movie_clean(outFile, @plot_projected_activity_lines_v2, struct('SigmaPx', 40, 'Title', 'Figaro IT', 'SynthOnObject', true, 'CacheFile', 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\clean_vids\cache\F_IT_act_points.mat', 'CacheOnly', 0), ...
    Tall_IT, ALLCOORDS, ALLTAB, ExampleStimulus, R_resp, SNR, ...
    'UseOnlyV1', false, ...
    'OnlyOnObjects', OnlyOnObjects, ...
    'SiteIdx', siteIdx, ...
    'StimGroups', stimGroupsV2, ...
    'MarkerSize', MarkerSize);
