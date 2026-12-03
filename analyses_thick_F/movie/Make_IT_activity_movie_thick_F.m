% Make_IT_activity_movie_thick_F.m — Figaro thick dataset
% Render a visually driven IT activity movie for the thick line-task stimulus set.
%
% Uses the same projection and coloring path as Make_V1_activity_movie.m but
% localizes responses to IT rows (RFrange loaded from Tall_IT_thick_F.mat).
% Site selection uses a quartet-based responsiveness score.
%
% Prerequisites: Line_Stimuli.m         (builds Tall_IT_thick_F.mat)
%                Analyse_Line_Stimuli.m  (builds SNR_capsules_F_thick.mat,
%                                         Resp_capsules_F_thick.mat)

ExampleStimulus      = 17;    % stim 17 = thick-tier example; 38 = canonical
MinObjectStim        = 1;     % site must fall on target/distractor in at least this many stimuli
RespThr              = 0.7;   % quartet-responsiveness threshold in spontaneous-SD units
TopKQuartets         = 5;     % responsiveness score uses mean abs(response) of the top-k quartets
UseQuartetResponsive = true;  % true: quartet-responsive mask; false: all object-assigned IT sites
OnlyOnObjects        = false; % true: only target/distractor points; false: include background
MarkerSize           = 5;
ForceRender          = true;

cfg          = config_thick_F();
monkeySuffix = "F";
tallFile      = 'Tall_IT_thick_F.mat';
snr3binFile   = 'SNR_capsules_F_thick.mat';
respMovieFile = 'Resp_capsules_F_thick.mat';

if UseQuartetResponsive
    selectionSuffix = sprintf('top%d_%.2f', TopKQuartets, RespThr);
else
    selectionSuffix = 'allobj';
end
selectionSuffix = strrep(selectionSuffix, '.', 'p');

outFile = fullfile(cfg.resultsDir, ...
    sprintf('IT_N_activity_movie_stim%03d_%s.mp4', ExampleStimulus, selectionSuffix));

if exist(outFile, 'file') == 2 && ~ForceRender
    fprintf('Skipping render (output already exists). Set ForceRender=true to re-render.\n  %s\n', outFile);
    return;
end

tallPath      = fullfile(cfg.matDir, tallFile);
snr3binPath   = fullfile(cfg.matDir, snr3binFile);
respMoviePath = fullfile(cfg.matDir, respMovieFile);

assert(exist(tallPath,      'file') == 2, 'Missing %s. Run Line_Stimuli.m first.', tallPath);
assert(exist(snr3binPath,   'file') == 2, 'Missing %s. Run Analyse_Line_Stimuli.m first.', snr3binPath);
assert(exist(respMoviePath, 'file') == 2, 'Missing %s. Run Analyse_Line_Stimuli.m first.', respMoviePath);

Sgeo = load(tallPath);
assert(isfield(Sgeo, 'Tall_IT') && isstruct(Sgeo.Tall_IT), ...
    '%s must contain struct Tall_IT.', tallFile);
assert(isfield(Sgeo, 'ALLCOORDS') && isfield(Sgeo, 'ALLTAB') && isfield(Sgeo, 'RFrange'), ...
    '%s must contain ALLCOORDS, ALLTAB, and RFrange.', tallFile);

Tall_IT   = Sgeo.Tall_IT;
ALLCOORDS = Sgeo.ALLCOORDS;
ALLTAB    = Sgeo.ALLTAB;
RFrange   = Sgeo.RFrange(:);
nIT       = numel(RFrange);
siteRows  = (1:nIT).';

stimNums = arrayfun(@(x) x.stimNum, Tall_IT(:));
[stimNumsSorted, ordStim] = sort(stimNums(:));
assert(all(stimNumsSorted(:).' == 1:numel(Tall_IT)), ...
    'Tall_IT.stimNum must cover 1..%d exactly.', numel(Tall_IT));
Tall_IT = Tall_IT(ordStim);
nStim   = numel(Tall_IT);

% Geometry summary for site-selection logic.
nTargetStim = zeros(nIT,1);
nDistrStim  = zeros(nIT,1);
for stim = 1:nStim
    T      = Tall_IT(stim).T;
    assign = string(T.assignment(siteRows));
    nTargetStim = nTargetStim + (assign == "target");
    nDistrStim  = nDistrStim  + (assign == "distractor");
end
nObjectStim = nTargetStim + nDistrStim;
hasObjectRF = nObjectStim >= MinObjectStim;

% 3-bin responses for site screening and normalization.
S_r3    = load(snr3binPath, 'R');
R3_full = S_r3.R;
R3      = R3_full;
R3.meanAct   = R3_full.meanAct(RFrange, :, :);
R3.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
if ismatrix(R3_full.nTrials) && size(R3_full.nTrials,1) >= max(RFrange)
    R3.nTrials = R3_full.nTrials(RFrange, :);
else
    R3.nTrials = R3_full.nTrials;
end

assert(size(R3.meanAct,1) == nIT,   'Localized IT response rows do not match Tall_IT.');
assert(size(R3.meanAct,2) == nStim, 'Localized IT response stimuli do not match Tall_IT.');

SNR     = compute_snr_per_color_sites(R3, Tall_IT, siteRows, 'Verbose', false);
muSpont = SNR.muSpont(siteRows);
sdSpont = SNR.sdSpont(siteRows);

% Build quartet-based responsiveness scores.
nQuartets      = floor(nStim / 8) * 2;
quartetMembers = zeros(nQuartets, 4);
q = 0;
for base = 0:8:(nStim - 8)
    q = q + 1;  quartetMembers(q,:) = base + [1 2 5 6];
    q = q + 1;  quartetMembers(q,:) = base + [3 4 7 8];
end

if isvector(R3.nTrials)
    nTrialsAll    = double(R3.nTrials(:));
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
        stimQ  = quartetMembers(qIdx,:);
        nTrQ   = nTrSite(stimQ);
        rEarlyQ = rEarly(stimQ);
        rLateQ  = rLate(stimQ);
        idxE = isfinite(rEarlyQ) & isfinite(nTrQ) & (nTrQ > 0);
        idxL = isfinite(rLateQ)  & isfinite(nTrQ) & (nTrQ > 0);
        if any(idxE)
            muQuartetEarly(iSite, qIdx) = sum(nTrQ(idxE) .* rEarlyQ(idxE)) / sum(nTrQ(idxE));
        end
        if any(idxL)
            muQuartetLate(iSite, qIdx) = sum(nTrQ(idxL) .* rLateQ(idxL)) / sum(nTrQ(idxL));
        end
    end
end

badNoise = ~isfinite(sdSpont) | (sdSpont <= 0);
signedQuartetEarly = bsxfun(@rdivide, bsxfun(@minus, muQuartetEarly, muSpont), sdSpont);
signedQuartetLate  = bsxfun(@rdivide, bsxfun(@minus, muQuartetLate,  muSpont), sdSpont);
signedQuartetEarly(badNoise, :) = NaN;
signedQuartetLate(badNoise,  :) = NaN;

topKAbsQuartetEarly = nan(nIT,1);
topKAbsQuartetLate  = nan(nIT,1);
for iSite = 1:nIT
    vE = abs(signedQuartetEarly(iSite, :)); vE = vE(isfinite(vE));
    if ~isempty(vE)
        vE = sort(vE, 'descend');
        topKAbsQuartetEarly(iSite) = mean(vE(1:min(TopKQuartets, numel(vE))));
    end
    vL = abs(signedQuartetLate(iSite, :)); vL = vL(isfinite(vL));
    if ~isempty(vL)
        vL = sort(vL, 'descend');
        topKAbsQuartetLate(iSite) = mean(vL(1:min(TopKQuartets, numel(vL))));
    end
end

quartetRespScore    = max(topKAbsQuartetEarly, topKAbsQuartetLate);
isResponsiveQuartet = hasObjectRF & isfinite(quartetRespScore) & (quartetRespScore > RespThr);

if UseQuartetResponsive
    siteIdx        = find(isResponsiveQuartet);
    selectionLabel = sprintf('top-%d quartet-responsive (>%.2f)', TopKQuartets, RespThr);
else
    siteIdx        = find(hasObjectRF);
    selectionLabel = sprintf('all object-assigned (>=%d object stim)', MinObjectStim);
end

assert(~isempty(siteIdx), ...
    'No IT sites passed the requested selection (%s).', selectionLabel);

fprintf('Rendering IT activity movie — Figaro thick\n');
fprintf('  Example stimulus : %d\n', ExampleStimulus);
fprintf('  Site selection   : %s (%d sites)\n', selectionLabel, numel(siteIdx));
fprintf('  OnlyOnObjects    : %d\n', OnlyOnObjects);
fprintf('  Output           : %s\n', outFile);

% High-resolution response struct for movie frames.
S_resp      = load(respMoviePath, 'R');
R_resp_full = S_resp.R;
R_resp      = R_resp_full;
R_resp.meanAct   = R_resp_full.meanAct(RFrange, :, :);
R_resp.meanSqAct = R_resp_full.meanSqAct(RFrange, :, :);
if ismatrix(R_resp_full.nTrials) && size(R_resp_full.nTrials,1) >= max(RFrange)
    R_resp.nTrials = R_resp_full.nTrials(RFrange, :);
else
    R_resp.nTrials = R_resp_full.nTrials;
end

make_activity_movie_wrapper_safe(outFile, ...
    Tall_IT, ALLCOORDS, ALLTAB, ExampleStimulus, R_resp, SNR, ...
    'UseOnlyV1',    false, ...
    'OnlyOnObjects', OnlyOnObjects, ...
    'SiteIdx',      siteIdx, ...
    'MarkerSize',   MarkerSize);
