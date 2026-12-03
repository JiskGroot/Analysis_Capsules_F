% plot_td_heatmap_along_width.m
% 2D heatmap of T-D attention modulation as a function of
%   x-axis : along position (px, proximal → distal)
%   y-axis : stimulus width (px, continuous — not 3 tiers)
%
% Two panels:
%   Left  : peak T-D amplitude in response window
%   Right : time of peak T-D (simple latency proxy)
% Plus a third panel showing observation count per cell for quality.
%
% Prerequisites: same as plot_activity_along_norm.m

%% ---- Configuration ---------------------------------------------------------
AREA            = 'V1';    % 'V1', 'V4', or 'IT'
N_ALONG         = 5;       % along-position bins  (x-axis)
N_W             = 9;       % stimulus-width bins  (y-axis)
SMOOTH_W        = 3;       % moving-average (bins) before peak extraction
EXCLUDE_OVERLAP = true;
SNR_THR         = 0.5;
PEAK_TRANGE     = [50, 350];  % ms: window to search for peak T-D
MIN_PAIRS       = 10;         % min (site×stim) observations to show a cell

%% ---- Load data -------------------------------------------------------------
cfg = config_thick_F();

switch upper(AREA)
    case 'V1'
        tallFile = 'Tall_V1_thick_F.mat';
        Sgeo     = load(fullfile(cfg.matDir, tallFile));
        Tall     = Sgeo.Tall_V1;
        ALLTAB   = Sgeo.ALLTAB;
        loadRows = cfg.chanV1(:);
        siteRows = (1:numel(loadRows)).';
    case 'V4'
        tallFile = 'Tall_V4_thick_F.mat';
        Sgeo     = load(fullfile(cfg.matDir, tallFile));
        Tall     = Sgeo.Tall_V4;
        ALLTAB   = Sgeo.ALLTAB;
        loadRows = Sgeo.RFrange(:);
        siteRows = (1:numel(loadRows)).';
    case 'IT'
        tallFile = 'Tall_IT_thick_F.mat';
        Sgeo     = load(fullfile(cfg.matDir, tallFile));
        Tall     = Sgeo.Tall_IT;
        ALLTAB   = Sgeo.ALLTAB;
        loadRows = Sgeo.RFrange(:);
        siteRows = (1:numel(loadRows)).';
    otherwise
        error('AREA must be ''V1'', ''V4'', or ''IT''.');
end

nSites = numel(siteRows);
nStim  = numel(Tall);
fprintf('Area: %s | %d sites | %d stimuli\n', AREA, nSites, nStim);

S_r3    = load(fullfile(cfg.matDir, 'SNR_capsules_F_thick.mat'), 'R');
R3_full = S_r3.R;
R3      = R3_full;
R3.meanAct   = R3_full.meanAct(loadRows, :, :);
R3.meanSqAct = R3_full.meanSqAct(loadRows, :, :);
if ismatrix(R3_full.nTrials) && size(R3_full.nTrials,1) >= max(loadRows)
    R3.nTrials = R3_full.nTrials(loadRows, :);
else
    R3.nTrials = R3_full.nTrials;
end

SNR = compute_snr_per_color_sites(R3, Tall, siteRows, 'Verbose', false);

S_resp  = load(fullfile(cfg.matDir, 'Resp_capsules_F_thick.mat'), 'R');
R_full  = S_resp.R;
R_resp  = R_full;
R_resp.meanAct   = R_full.meanAct(loadRows, :, :);
R_resp.meanSqAct = R_full.meanSqAct(loadRows, :, :);
if ismatrix(R_full.nTrials) && size(R_full.nTrials,1) >= max(loadRows)
    R_resp.nTrials = R_full.nTrials(loadRows, :);
else
    R_resp.nTrials = R_full.nTrials;
end

nBins    = size(R_resp.meanAct, 3);
tCenters = mean(R_resp.timeWindows, 2);

%% ---- Per-site normalization ------------------------------------------------
muSpont = double(SNR.muSpont(siteRows));
muTop   = max([double(SNR.muYellowEarly(siteRows)), double(SNR.muYellowLate(siteRows)), ...
               double(SNR.muPurpleEarly(siteRows)), double(SNR.muPurpleLate(siteRows))], [], 2);
sc      = muTop - muSpont;
sc(~isfinite(sc) | sc <= 0) = 1e-9;

snrMat   = max([double(SNR.yellowEarly(siteRows)), double(SNR.yellowLate(siteRows)), ...
                double(SNR.purpleEarly(siteRows)), double(SNR.purpleLate(siteRows))], [], 2, 'omitnan');
siteMask = isfinite(snrMat) & (snrMat >= SNR_THR);
fprintf('Sites passing SNR >= %.2f: %d / %d\n', SNR_THR, nnz(siteMask), nSites);

muS3d  = reshape(muSpont, nSites, 1, 1);
sc3d   = reshape(sc,      nSites, 1, 1);
R_norm = (double(R_resp.meanAct) - muS3d) ./ sc3d;

%% ---- Width bins (continuous — not tiers) -----------------------------------
allWidths = ALLTAB(1:nStim, 7);
stimW     = allWidths;   % width per stimulus (px)

% Quantile edges over all stimulus widths > 0
validW  = stimW(stimW > 0);
wEdges  = quantile(validW, linspace(0, 1, N_W + 1));
wEdges(end) = wEdges(end) * 1.001;
wMids   = (wEdges(1:end-1) + wEdges(2:end)) / 2;

wBin = zeros(nStim, 1);
for wb = 1:N_W
    if wb < N_W
        wBin(stimW >= wEdges(wb) & stimW < wEdges(wb+1)) = wb;
    else
        wBin(stimW >= wEdges(wb) & stimW <= wEdges(wb+1)) = wb;
    end
end
fprintf('Width bin edges (px): %s\n', mat2str(round(wEdges, 1)));

%% ---- Along-position matrices -----------------------------------------------
along_mat  = nan(nSites, nStim, 'single');
assign_mat = zeros(nSites, nStim, 'uint8');

for stim = 1:nStim
    T   = Tall(stim).T;
    asg = string(T.assignment(siteRows));
    isT = (asg == "target")     & siteMask;
    isD = (asg == "distractor") & siteMask;
    if EXCLUDE_OVERLAP && ismember('overlap', T.Properties.VariableNames)
        ov = T.overlap(siteRows) ~= 0;
        isT = isT & ~ov;
        isD = isD & ~ov;
    end
    if ismember('along', T.Properties.VariableNames)
        an = single(T.along(siteRows));
        an(~isfinite(an) | an < 0) = NaN;
        along_mat(isT, stim) = an(isT);
        along_mat(isD, stim) = an(isD);
    end
    assign_mat(isT, stim) = 1;
    assign_mat(isD, stim) = 2;
end

if ~any(isfinite(along_mat(:)))
    error('along column not found. Run add_arm_projection_metrics first.');
end

%% ---- Along bins ------------------------------------------------------------
validAlong = along_mat(isfinite(along_mat));
gcEdges    = quantile(validAlong, linspace(0, 1, N_ALONG + 1));
gcEdges(end) = gcEdges(end) * 1.001;
gcMids     = (gcEdges(1:end-1) + gcEdges(2:end)) / 2;
fprintf('Along bin edges (px): %s\n', mat2str(round(gcEdges, 1)));

%% ---- Compute peak T-D per (width bin × along bin) -------------------------
R_flat   = reshape(R_norm, nSites * nStim, nBins);
peakMask = tCenters >= PEAK_TRANGE(1) & tCenters <= PEAK_TRANGE(2);
tPeak    = tCenters(peakMask);

peakAmp  = nan(N_W, N_ALONG);
peakTime = nan(N_W, N_ALONG);
nObs     = zeros(N_W, N_ALONG);

for wb = 1:N_W
    stimInW = find(wBin == wb);
    for ga = 1:N_ALONG
        if ga < N_ALONG
            inAlong = along_mat >= gcEdges(ga) & along_mat < gcEdges(ga+1);
        else
            inAlong = along_mat >= gcEdges(ga) & along_mat <= gcEdges(ga+1);
        end
        inCell = false(nSites, nStim);
        inCell(:, stimInW) = inAlong(:, stimInW);

        maskT = inCell & (assign_mat == 1);
        maskD = inCell & (assign_mat == 2);
        nT = nnz(maskT);  nD = nnz(maskD);
        nObs(wb, ga) = nT + nD;

        if nT == 0 || nD == 0 || nObs(wb, ga) < MIN_PAIRS, continue; end

        trT = mean(R_flat(find(maskT(:)), :), 1, 'omitnan');
        trD = mean(R_flat(find(maskD(:)), :), 1, 'omitnan');
        trDelta = trT - trD;

        if SMOOTH_W > 1
            trDelta = movmean(trDelta, SMOOTH_W, 'omitnan');
        end

        deltaWin = trDelta(peakMask);
        [pkVal, pkIdx] = max(deltaWin, [], 'omitnan');
        if isfinite(pkVal)
            peakAmp(wb, ga)  = pkVal;
            peakTime(wb, ga) = tPeak(pkIdx);
        end
    end
end

%% ---- Plot ------------------------------------------------------------------
fig = figure('Name', sprintf('%s T-D heatmap: along × width', AREA), ...
    'Color', 'w', 'Units', 'normalized', 'Position', [0.03 0.1 0.92 0.72]);

xTickVals = 1:N_ALONG;
yTickVals = 1:N_W;
xTickLbls = arrayfun(@(g) sprintf('%.0f', gcMids(g)), xTickVals, 'UniformOutput', false);
yTickLbls = arrayfun(@(w) sprintf('%.0f', wMids(w)),  yTickVals, 'UniformOutput', false);

% ---- Panel 1: peak amplitude ----
ax1 = subplot(1, 3, 1);
ampData = peakAmp;
ampData(nObs < MIN_PAIRS) = NaN;
imagesc(ax1, ampData);
colormap(ax1, 'hot');
cb1 = colorbar(ax1);
cb1.Label.String = 'Peak T-D (norm. act.)';
clim(ax1, [0, max(ampData(:), [], 'omitnan')]);
set(ax1, 'XTick', xTickVals, 'XTickLabel', xTickLbls, ...
         'YTick', yTickVals, 'YTickLabel', yTickLbls);
xlabel(ax1, 'Along position (px)');
ylabel(ax1, 'Stimulus width (px)');
title(ax1, 'Peak T-D amplitude');
axis(ax1, 'xy');

% Contour overlay
hold(ax1, 'on');
contour(ax1, ~isnan(ampData) .* ampData, 4, 'w-', 'LineWidth', 0.8);

% ---- Panel 2: time of peak ----
ax2 = subplot(1, 3, 2);
timeData = peakTime;
timeData(nObs < MIN_PAIRS) = NaN;
imagesc(ax2, timeData);
colormap(ax2, flipud(parula(256)));
cb2 = colorbar(ax2);
cb2.Label.String = 'Time of peak T-D (ms)';
tLim = [min(timeData(:), [], 'omitnan'), max(timeData(:), [], 'omitnan')];
if diff(tLim) > 0, clim(ax2, tLim); end
set(ax2, 'XTick', xTickVals, 'XTickLabel', xTickLbls, ...
         'YTick', yTickVals, 'YTickLabel', yTickLbls);
xlabel(ax2, 'Along position (px)');
ylabel(ax2, 'Stimulus width (px)');
title(ax2, 'Time of peak T-D (earlier = darker)');
axis(ax2, 'xy');

hold(ax2, 'on');
contour(ax2, ~isnan(timeData) .* timeData, 4, 'w-', 'LineWidth', 0.8);

% ---- Panel 3: observation count ----
ax3 = subplot(1, 3, 3);
obsData = double(nObs);
obsData(nObs < MIN_PAIRS) = NaN;
imagesc(ax3, obsData);
colormap(ax3, gray(256));
cb3 = colorbar(ax3);
cb3.Label.String = 'N (site × stim pairs)';
set(ax3, 'XTick', xTickVals, 'XTickLabel', xTickLbls, ...
         'YTick', yTickVals, 'YTickLabel', yTickLbls);
xlabel(ax3, 'Along position (px)');
ylabel(ax3, 'Stimulus width (px)');
title(ax3, 'Observation count');
axis(ax3, 'xy');

% Cell count annotation on obs panel
for wb = 1:N_W
    for ga = 1:N_ALONG
        text(ax3, ga, wb, sprintf('%d', nObs(wb,ga)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'FontSize', 7, 'Color', 'r');
    end
end

sgtitle(fig, sprintf('%s — T-D attention modulation: along position × stimulus width  (SNR \\geq %.2f)', ...
    AREA, SNR_THR), 'FontSize', 11);

%% ---- Save ------------------------------------------------------------------
outFig = fullfile(cfg.resultsDir, sprintf('td_heatmap_along_width_%s_snr%s.png', ...
    AREA, strrep(sprintf('%.2f', SNR_THR), '.', 'p')));
exportgraphics(fig, outFig, 'Resolution', 150);
fprintf('Saved: %s\n', outFig);
