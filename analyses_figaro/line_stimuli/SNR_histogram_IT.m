% SNR_histogram_IT.m
%
% SNR distribution histogram for IT neurons, analogous to the V1/V4
% onset-screening histograms in Analyse_Line_Stimuli.m and
% Analyse_Line_Stimuli_V4.m.
%
% Two independent options control how the per-site SNR is estimated:
%
%   USE_BEST_COLOR_ONLY  (true / false)
%       true  – per-site SNR is the maximum across the yellow and purple
%               stimulus conditions (V1/V4 style).  When USE_TOP_QUARTETS
%               is false this is numerically identical to the V1/V4 result.
%       false – colour-independent: trials from both colours are pooled
%               before the normalised response is computed.
%
%   USE_TOP_QUARTETS  (true / false)
%       false – SNR is estimated from the full stimulus set (V1/V4 style).
%       true  – only the best TopQuartetPct% of quartets (ranked by
%               absolute response) contribute to each site's SNR estimate.
%               Useful for IT neurons, which tend to respond to a small
%               subset of object configurations.

%% ── PARAMETERS ──────────────────────────────────────────────────────────────
% Defaults are only applied when a variable is not already set in the
% caller's workspace, so wrapper scripts can override them via `run`.
if ~exist('Monkey',              'var'), Monkey              = 2;     end  % 1 = Nilson | 2 = Figaro
if ~exist('USE_BEST_COLOR_ONLY', 'var'), USE_BEST_COLOR_ONLY = true;  end  % true → best of yellow/purple; false → colour-independent
if ~exist('USE_TOP_QUARTETS',    'var'), USE_TOP_QUARTETS    = false; end  % true → restrict to top TopQuartetPct% of quartets
if ~exist('TopQuartetPct',       'var'), TopQuartetPct       = 10;    end  % % of quartets retained (only when USE_TOP_QUARTETS = true)
if ~exist('SNRthr',              'var'), SNRthr              = 0.7;   end  % reference threshold marked on the histogram
if ~exist('SaveMask',            'var'), SaveMask            = true;  end  % true → save IT_SNR_mask_<suffix>.mat to cfg.matDir

%% ── SETUP ───────────────────────────────────────────────────────────────────
cfg = config_figaro();

switch Monkey
    case 1
        monkeySuffix = "N";
        tallFile     = 'Tall_IT_lines_N.mat';
        resp3binFile = 'SNR_capsules_N_d12.mat';
    case 2
        monkeySuffix = "F";
        tallFile     = 'Tall_IT_lines_F.mat';
        resp3binFile = 'SNR_capsules_F_d12.mat';
    otherwise
        error('SNR_histogram_IT:InvalidMonkey', ...
            'Monkey must be 1 (Nilson) or 2 (Figaro).');
end

tallPath     = fullfile(cfg.matDir, tallFile);
resp3binPath = fullfile(cfg.matDir, resp3binFile);

assert(exist(tallPath,     'file') == 2, ...
    'Missing %s — run Line_Stimuli_IT.m first.', tallPath);
assert(exist(resp3binPath, 'file') == 2, ...
    'Missing %s — create the 3-bin response summary first.', resp3binPath);

%% ── LOAD GEOMETRY ───────────────────────────────────────────────────────────
Sgeo = load(tallPath);
assert(isfield(Sgeo, 'Tall_IT') && isstruct(Sgeo.Tall_IT), ...
    '%s must contain struct Tall_IT.', tallFile);
assert(isfield(Sgeo, 'RFrange') && ~isempty(Sgeo.RFrange), ...
    '%s must contain non-empty RFrange.', tallFile);

Tall_IT  = Sgeo.Tall_IT;
RFrange  = Sgeo.RFrange(:);
nIT      = numel(RFrange);
siteRows = (1:nIT).';

% Sort Tall_IT by stimNum (guard against unsorted files).
stimNums = arrayfun(@(x) x.stimNum, Tall_IT(:));
[stimNumsSorted, ordStim] = sort(stimNums(:));
assert(all(stimNumsSorted(:).' == 1:numel(Tall_IT)), ...
    'Tall_IT.stimNum must cover 1..%d exactly.', numel(Tall_IT));
Tall_IT = Tall_IT(ordStim);
nStim   = numel(Tall_IT);

%% ── LOAD RESPONSE DATA ──────────────────────────────────────────────────────
R3_full = load_capsules_struct_exclusion_aware(resp3binPath, monkeySuffix, 'cfg', cfg);
R3 = R3_full;
R3.meanAct   = R3_full.meanAct(RFrange, :, :);
R3.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
if ismatrix(R3_full.nTrials) && size(R3_full.nTrials, 1) >= max(RFrange)
    R3.nTrials = R3_full.nTrials(RFrange, :);
else
    R3.nTrials = R3_full.nTrials;
end

assert(size(R3.meanAct, 1) == nIT,   'Localised IT response rows do not match Tall_IT.');
assert(size(R3.meanAct, 2) == nStim, 'Localised IT response stimuli do not match Tall_IT.');

%% ── SPONTANEOUS NOISE ───────────────────────────────────────────────────────
% Noise is always estimated from ALL trials (both colours, all stimuli).
SNR      = compute_snr_per_color_sites(R3, Tall_IT, siteRows, 'Verbose', false);
muSpont  = SNR.muSpont(siteRows);
sdSpont  = SNR.sdSpont(siteRows);
badNoise = ~isfinite(sdSpont) | (sdSpont <= 0);

%% ── TRIAL COUNT HELPER ──────────────────────────────────────────────────────
% Returns a [nStim × 1] column of trial counts for a given local site index.
if isvector(R3.nTrials)
    nTrialsGlobal = double(R3.nTrials(:));
    get_nTrials   = @(~) nTrialsGlobal;
else
    get_nTrials = @(iSite) double(R3.nTrials(iSite, :).');
end

%% ── QUARTET MEMBERSHIP ───────────────────────────────────────────────────────
% Each block of 8 consecutive stimuli yields 2 quartets:
%   quartet A: positions 1,2,5,6 in the block
%   quartet B: positions 3,4,7,8 in the block
nQuartets      = floor(nStim / 8) * 2;
quartetMembers = zeros(nQuartets, 4);
q = 0;
for base = 0 : 8 : (nStim - 8)
    q = q + 1;  quartetMembers(q, :) = base + [1 2 5 6];
    q = q + 1;  quartetMembers(q, :) = base + [3 4 7 8];
end

% Number of quartets retained when USE_TOP_QUARTETS is true.
nKeep = max(1, round(nQuartets * TopQuartetPct / 100));

%% ── COLOUR LABEL MATRIX ──────────────────────────────────────────────────────
% isYellow(iSite, s) = true when stimulus s presents a yellow arm in site
% iSite's RF.  Only built when needed (per-quartet + colour-specific path).
if USE_BEST_COLOR_ONLY && USE_TOP_QUARTETS
    isYellow = false(nIT, nStim);
    isPurple = false(nIT, nStim);
    for s = 1:nStim
        T    = Tall_IT(s).T;
        labs = strtrim(string(T.center_color(siteRows)));
        isYellow(:, s) = (labs == "yellowArm");
        isPurple(:, s) = (labs == "purple");
    end
end

%% ── COMPUTE BEST SNR PER SITE ────────────────────────────────────────────────

if ~USE_TOP_QUARTETS && USE_BEST_COLOR_ONLY
    % ── Case 1: all stimuli, best colour ─────────────────────────────────────
    % Numerically identical to the V1/V4 onset-screening histogram.
    SNRmat  = [SNR.yellowEarly(siteRows), SNR.yellowLate(siteRows), ...
               SNR.purpleEarly(siteRows), SNR.purpleLate(siteRows)];
    bestSNR = max(SNRmat, [], 2, 'omitnan');

elseif ~USE_TOP_QUARTETS && ~USE_BEST_COLOR_ONLY
    % ── Case 2: all stimuli, colour-independent ───────────────────────────────
    % Pool trials from both colours before normalising by spontaneous noise.
    muAllEarly = nan(nIT, 1);
    muAllLate  = nan(nIT, 1);
    for iSite = 1:nIT
        nTr  = get_nTrials(iSite);
        rE   = squeeze(R3.meanAct(iSite, :, 2));  rE = rE(:);
        rL   = squeeze(R3.meanAct(iSite, :, 3));  rL = rL(:);
        idxE = isfinite(rE) & isfinite(nTr) & (nTr > 0);
        idxL = isfinite(rL) & isfinite(nTr) & (nTr > 0);
        if any(idxE)
            muAllEarly(iSite) = sum(nTr(idxE) .* rE(idxE)) / sum(nTr(idxE));
        end
        if any(idxL)
            muAllLate(iSite)  = sum(nTr(idxL) .* rL(idxL)) / sum(nTr(idxL));
        end
    end
    sigE    = (muAllEarly - muSpont) ./ sdSpont;
    sigL    = (muAllLate  - muSpont) ./ sdSpont;
    sigE(badNoise) = NaN;
    sigL(badNoise) = NaN;
    bestSNR = max([sigE, sigL], [], 2, 'omitnan');

else
    % ── Cases 3 & 4: per-quartet estimation ──────────────────────────────────
    % For each site and each quartet compute a signed SNR score, then
    % average the top nKeep quartets to give a stable per-site estimate.
    %
    % Score definition:
    %   USE_BEST_COLOR_ONLY → max(yellowEarly, yellowLate, purpleEarly, purpleLate)
    %   colour-independent  → max(allEarly, allLate)
    quartetScore = nan(nIT, nQuartets);

    for iSite = 1:nIT
        if badNoise(iSite), continue; end
        nTr = get_nTrials(iSite);
        mu0 = muSpont(iSite);
        sd0 = sdSpont(iSite);

        for qIdx = 1:nQuartets
            stimQ = quartetMembers(qIdx, :);           % [1×4] stimulus indices
            rE    = squeeze(R3.meanAct(iSite, stimQ, 2));  rE = rE(:);  % [4×1]
            rL    = squeeze(R3.meanAct(iSite, stimQ, 3));  rL = rL(:);  % [4×1]
            nTrQ  = nTr(stimQ(:));                     % [4×1]

            if USE_BEST_COLOR_ONLY
                yQ = isYellow(iSite, stimQ).';  % [4×1] logical
                pQ = isPurple(iSite, stimQ).';  % [4×1] logical
                vals = nan(1, 4);  % [yellowEarly  yellowLate  purpleEarly  purpleLate]

                idxYE = yQ & isfinite(rE) & (nTrQ > 0);
                if any(idxYE)
                    vals(1) = (sum(nTrQ(idxYE).*rE(idxYE))/sum(nTrQ(idxYE)) - mu0) / sd0;
                end
                idxYL = yQ & isfinite(rL) & (nTrQ > 0);
                if any(idxYL)
                    vals(2) = (sum(nTrQ(idxYL).*rL(idxYL))/sum(nTrQ(idxYL)) - mu0) / sd0;
                end
                idxPE = pQ & isfinite(rE) & (nTrQ > 0);
                if any(idxPE)
                    vals(3) = (sum(nTrQ(idxPE).*rE(idxPE))/sum(nTrQ(idxPE)) - mu0) / sd0;
                end
                idxPL = pQ & isfinite(rL) & (nTrQ > 0);
                if any(idxPL)
                    vals(4) = (sum(nTrQ(idxPL).*rL(idxPL))/sum(nTrQ(idxPL)) - mu0) / sd0;
                end
                quartetScore(iSite, qIdx) = max(vals, [], 'omitnan');

            else
                vals = nan(1, 2);  % [allEarly  allLate]
                idxE = isfinite(rE) & (nTrQ > 0);
                idxL = isfinite(rL) & (nTrQ > 0);
                if any(idxE)
                    vals(1) = (sum(nTrQ(idxE).*rE(idxE))/sum(nTrQ(idxE)) - mu0) / sd0;
                end
                if any(idxL)
                    vals(2) = (sum(nTrQ(idxL).*rL(idxL))/sum(nTrQ(idxL)) - mu0) / sd0;
                end
                quartetScore(iSite, qIdx) = max(vals, [], 'omitnan');
            end
        end
    end

    % Per-site aggregation: rank quartets by |score|, keep top nKeep,
    % average their signed scores.
    bestSNR = nan(nIT, 1);
    for iSite = 1:nIT
        scores = quartetScore(iSite, :);
        finIdx = find(isfinite(scores));
        if isempty(finIdx), continue; end
        k        = min(nKeep, numel(finIdx));
        [~, ord] = sort(abs(scores(finIdx)), 'descend');
        topIdx   = finIdx(ord(1:k));
        bestSNR(iSite) = mean(scores(topIdx));
    end
end

bestSNR(badNoise) = NaN;

%% ── SUMMARY ──────────────────────────────────────────────────────────────────
nFinite   = sum(isfinite(bestSNR));
nAboveThr = sum(isfinite(bestSNR) & (bestSNR > SNRthr));

if USE_BEST_COLOR_ONLY
    colorLabel = 'best colour (yellow / purple)';
else
    colorLabel = 'colour-independent';
end

if USE_TOP_QUARTETS
    quartetLabel = sprintf('top %g%% of %d quartets (n=%d kept)', ...
        TopQuartetPct, nQuartets, nKeep);
else
    quartetLabel = 'all stimuli';
end

fprintf('\nIT SNR histogram — monkey %s\n', char(monkeySuffix));
fprintf('  Colour mode  : %s\n', colorLabel);
fprintf('  Quartets     : %s\n', quartetLabel);
fprintf('  Finite SNR   : %d / %d sites\n', nFinite, nIT);
fprintf('  Above threshold (SNR > %.2f) : %d / %d\n', SNRthr, nAboveThr, nFinite);

%% ── HISTOGRAM ────────────────────────────────────────────────────────────────
x = bestSNR(isfinite(bestSNR));

titleStr = sprintf('IT max SNR per site (%s, N=%d)  |  %s  |  %s', ...
    char(monkeySuffix), nFinite, colorLabel, quartetLabel);

figure;
histogram(x, 30, 'FaceColor', [0.25 0.55 0.75], 'EdgeColor', 'none');
hold on;
xline(SNRthr, '--r', sprintf('SNR = %.2f', SNRthr), ...
    'LabelVerticalAlignment', 'bottom', 'LineWidth', 1.2);
xlabel('Best SNR per IT site');
ylabel('N sites');
title(titleStr, 'Interpreter', 'none');
grid on;

if USE_BEST_COLOR_ONLY, colorTag = 'bestcolor'; else, colorTag = 'colorindep'; end
if USE_TOP_QUARTETS, quartetTag = sprintf('top%gpct', TopQuartetPct); else, quartetTag = 'allstim'; end

outDir = fullfile(cfg.figDir, 'IT');
if ~exist(outDir, 'dir'), mkdir(outDir); end
outFile = fullfile(outDir, sprintf('SNR_histogram_IT_%s_%s_%s.png', ...
    char(monkeySuffix), colorTag, quartetTag));
set(gcf, 'Units', 'inches');
curPos = get(gcf, 'Position');
targetW = max(curPos(3), 14);
if curPos(3) < targetW
    set(gcf, 'Position', [curPos(1), curPos(2), targetW, curPos(4) * (targetW / curPos(3))]);
    drawnow('nocallbacks');
end
exportgraphics(gcf, outFile, 'Resolution', 300);
fprintf('Figure saved: %s\n', outFile);

%% ── SAVE SNR MASK ────────────────────────────────────────────────────────────
if SaveMask
    keepSites = find(isfinite(bestSNR) & (bestSNR > SNRthr));
    SNR_params = struct( ...
        'USE_BEST_COLOR_ONLY', USE_BEST_COLOR_ONLY, ...
        'USE_TOP_QUARTETS',    USE_TOP_QUARTETS, ...
        'TopQuartetPct',       TopQuartetPct, ...
        'SNRthr',              SNRthr, ...
        'monkeySuffix',        char(monkeySuffix));
    maskPath = fullfile(cfg.matDir, sprintf('IT_SNR_mask_%s.mat', char(monkeySuffix)));
    save(maskPath, 'bestSNR', 'keepSites', 'RFrange', 'SNR_params');
    fprintf('IT SNR mask saved: %s  (%d / %d sites above %.2f)\n', ...
        maskPath, numel(keepSites), nIT, SNRthr);
end
