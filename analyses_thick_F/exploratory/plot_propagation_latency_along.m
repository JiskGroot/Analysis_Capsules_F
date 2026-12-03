% plot_propagation_latency_along.m
% Fits a sigmoid to the mean T-D trace per (thickness tier, along-position bin)
% and extracts the onset latency.  Plots latency vs. along position per tier
% to estimate and compare attentional propagation speed across thicknesses.
%
% Top rows : T-D trace + sigmoid fit per bin (quality check)
% Bottom   : latency vs. along position summary with linear speed estimate
%
% Prerequisites: same as plot_activity_along_norm.m

%% ---- Configuration ---------------------------------------------------------
AREA            = 'V1';    % 'V1', 'V4', or 'IT'
N_GC            = 3;       % number of along-position bins
MIN_ALONG_PX    = 0;      % minimum along-position (px) to include; bins span [MIN_ALONG_PX, max]
SMOOTH_W        = 1;       % moving-average smoothing (bins) before fitting
EXCLUDE_OVERLAP = true;
SNR_THR         = 0.5;
FIT_TRANGE      = [-200, 500];  % ms: window used for sigmoid fit
MIN_PAIRS       = 20;         % min (site×stim) observations to attempt fit
MIN_R2          = 0.4;        % minimum R² to accept latency estimate
pThresh = 0.05;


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
opts3 = struct('v1Sites', siteRows, 'timeIdx', 3, ...
    'excludeOverlap', EXCLUDE_OVERLAP, 'verbose', false, 'epsDen', 1e-6);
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

%% ---- Thickness tiers -------------------------------------------------------
allWidths    = ALLTAB(1:nStim, 7);
uniqueWidths = sort(unique(allWidths(allWidths > 0)));
nWidths      = numel(uniqueWidths);
assert(nWidths >= 3 && mod(nWidths, 3) == 0, ...
    'Expected widths divisible by 3, got %d.', nWidths);
nPerTier = nWidths / 3;
tierVec  = zeros(nStim, 1);
for wi = 1:nWidths
    tierVec(allWidths == uniqueWidths(wi)) = ceil(wi / nPerTier);
end
tierNames = {'thin','medium','thick'};
tierWidthRange = zeros(3, 2);
for ti = 1:3
    wIdx = (ti-1)*nPerTier + (1:nPerTier);
    tierWidthRange(ti, :) = [uniqueWidths(wIdx(1)), uniqueWidths(wIdx(end))];
end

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
        an(~isfinite(an) | an < MIN_ALONG_PX) = NaN;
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
gcEdges    = quantile(validAlong, linspace(0, 1, N_GC + 1));
gcEdges(end) = gcEdges(end) * 1.001;
gcMids     = (gcEdges(1:end-1) + gcEdges(2:end)) / 2;
fprintf('Along bins (px): %s\n', mat2str(round(gcEdges, 1)));

OUT3 = attention_modulation_V1_3bin(R3, Tall, SNR, opts3);
sig_site_TD = OUT3.pValueTD < pThresh;
%% ---- Mean T-D traces -------------------------------------------------------
R_flat    = reshape(R_norm, nSites * nStim, nBins);
nPairs    = zeros(3, N_GC, 2);
meanTrace = nan(3, N_GC, 2, nBins);

for t = 1:3
    stimInTier = find(tierVec == t);
    for g = 1:N_GC
        if g < N_GC
            inGC = along_mat >= gcEdges(g) & along_mat < gcEdges(g+1);
        else
            inGC = along_mat >= gcEdges(g) & along_mat <= gcEdges(g+1);
        end
        inGC_tier = false(nSites, nStim);
        inGC_tier(:, stimInTier) = inGC(:, stimInTier);
        for asg = 1:2
            mask = inGC_tier & (assign_mat == asg) & sig_site_TD;
            nPairs(t, g, asg) = nnz(mask);
            if nPairs(t, g, asg) == 0, continue; end
            meanTrace(t, g, asg, :) = mean(R_flat(find(mask(:)), :), 1, 'omitnan');
        end
    end
end

if SMOOTH_W > 1
    for t = 1:3
        for g = 1:N_GC
            for asg = 1:2
                tr = squeeze(meanTrace(t, g, asg, :));
                if any(isfinite(tr))
                    meanTrace(t, g, asg, :) = movmean(tr, SMOOTH_W, 'omitnan');
                end
            end
        end
    end
end

%% ---- Sigmoid fitting -------------------------------------------------------
% Model: A / (1 + exp(-(t - t0) / tau))
% Parameters p = [A, t0, tau]
% Baseline (-200 to 0 ms) is subtracted before fitting so y0 is fixed at 0.
% t0 is the inflection point (onset latency estimate)
sigmoidFun = @(p, t) p(1) ./ (1 + exp(-(t - p(2)) / p(3)));

baseMask = tCenters >= -200 & tCenters <= 0;
fitMask  = tCenters >= FIT_TRANGE(1) & tCenters <= FIT_TRANGE(2);
tFit     = tCenters(fitMask);
latency  = nan(3, N_GC);
r2_fit   = nan(3, N_GC);
fitParms = nan(3, N_GC, 3);

opts = optimset('Display', 'off', 'TolFun', 1e-10, 'TolX', 1e-10, 'MaxFunEvals', 4000);
lb   = [0,   FIT_TRANGE(1),  5];
ub   = [3,   FIT_TRANGE(2),  200];

for t = 1:3
    for g = 1:N_GC
        if (nPairs(t,g,1) + nPairs(t,g,2)) < MIN_PAIRS, continue; end

        trDelta = squeeze(meanTrace(t, g, 1, :)) - squeeze(meanTrace(t, g, 2, :));
        baseBL  = mean(trDelta(baseMask), 'omitnan');
        if ~isfinite(baseBL), baseBL = 0; end
        trDelta = trDelta - baseBL;
        yFit = trDelta(fitMask);
        if sum(isfinite(yFit)) < 6, continue; end

        ampEst    = max(max(yFit, [], 'omitnan'), 0.01);
        aboveHalf = find(yFit > 0.5 * ampEst, 1, 'first');
        if ~isempty(aboveHalf)
            t0Est = tFit(aboveHalf);
        else
            t0Est = mean(FIT_TRANGE);
        end

        p0 = [ampEst, t0Est, 30];
        try
            [pFit, ssRes] = lsqcurvefit(sigmoidFun, p0, tFit, yFit, lb, ub, opts);
            ssTot = sum((yFit - mean(yFit, 'omitnan')).^2, 'omitnan');
            r2 = 1 - ssRes / max(ssTot, 1e-12);
            if r2 >= MIN_R2 && pFit(1) > 0
                latency(t, g)     = pFit(2);
                r2_fit(t, g)      = r2;
                fitParms(t, g, :) = pFit;
            end
        catch
        end
    end
end

fprintf('\nLatency estimates (ms):\n');
for t = 1:3
    fprintf('  %s:', tierNames{t});
    for g = 1:N_GC
        if isfinite(latency(t,g))
            fprintf('  bin%d=%.0f(R²=%.2f)', g, latency(t,g), r2_fit(t,g));
        else
            fprintf('  bin%d=--', g);
        end
    end
    fprintf('\n');
end

%% ---- Linear speed estimate (slope = ms/px, speed = 1/slope px/ms) ---------
gcUnitSize = mean(diff(gcEdges));   % average bin width in px (= one GC unit)
speedPxMs  = nan(3, 1);
slopeMsPx  = nan(3, 1);
slopePerGC = nan(3, 1);
for t = 1:3
    validG = find(isfinite(latency(t, :)));
    if numel(validG) >= 2
        p = polyfit(gcMids(validG)', latency(t, validG)', 1);
        slopeMsPx(t)  = p(1);
        speedPxMs(t)  = 1 / p(1);
        slopePerGC(t) = p(1) * gcUnitSize;
    end
end

%% ---- Plot ------------------------------------------------------------------
colTier  = [0.78 0.78 0.78;
    0.42 0.42 0.42;
    0.05 0.05 0.05];

fig = figure('Name', sprintf('%s propagation latency along arm', AREA), ...
    'Color', 'w', 'Units', 'normalized', 'Position', [0.02 0.04 0.95 0.92]);

% y-axis limits shared across all along-bin panels
dv = squeeze(meanTrace(:,:,1,:)) - squeeze(meanTrace(:,:,2,:));
dv = dv(:);
dLim = [prctile(dv(isfinite(dv)), 2), prctile(dv(isfinite(dv)), 98)];
if ~all(isfinite(dLim)) || diff(dLim) < 0.01, dLim = [-0.2 0.8]; end
dLim = dLim + [-0.1 0.1] * diff(dLim);

textYstep = 0.05;   % normalized y spacing between per-tier labels
textYtop  = 0.97;

% ---- Row 1: one subplot per along bin, all tiers overlaid ----
for g = 1:N_GC
    sp = subplot(2, N_GC, g);
    hold(sp, 'on');
    xline(sp, 0, 'k:', 'LineWidth', 0.8, 'HandleVisibility', 'off');
    yline(sp, 0, '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.5, 'HandleVisibility', 'off');

    for t = 1:3
        col = colTier(t,:);

        trDelta = squeeze(meanTrace(t, g, 1, :)) - squeeze(meanTrace(t, g, 2, :));
        baseBL  = mean(trDelta(baseMask), 'omitnan');
        if isfinite(baseBL), trDelta = trDelta - baseBL; end
        if any(isfinite(trDelta))
            plot(sp, tCenters, trDelta, '-', 'Color', [col, 0.2], 'LineWidth', 1.4, ...
                'HandleVisibility', 'off');
        end

        yTxt = textYtop - (t-1) * textYstep;
        if isfinite(latency(t, g))
            tPlot = linspace(FIT_TRANGE(1), FIT_TRANGE(2), 300)';
            yPlot = sigmoidFun(squeeze(fitParms(t, g, :)), tPlot);
            plot(sp, tPlot, yPlot, '-', 'Color', col, 'LineWidth', 2.0, ...
                'DisplayName', tierNames{t});
            xline(sp, latency(t, g), '--', 'Color', col, 'LineWidth', 1.0, ...
                'HandleVisibility', 'off');
            text(sp, 0.04, yTxt, ...
                sprintf('%s: %.0f ms  R²=%.2f', tierNames{t}, latency(t,g), r2_fit(t,g)), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', ...
                'FontSize', 7, 'FontWeight', 'bold', 'Color', col);
        else
            text(sp, 0.04, yTxt, sprintf('%s: no fit', tierNames{t}), ...
                'Units', 'normalized', 'VerticalAlignment', 'top', ...
                'FontSize', 7, 'Color', [0.6 0.6 0.6]);
        end
    end

    ylim(sp, dLim);
    xlim(sp, [tCenters(1) tCenters(end)]);
    title(sp, sprintf('%.0f–%.0f px', gcEdges(g), gcEdges(g+1)), 'FontSize', 9);
    if g == 1
        ylabel(sp, sprintf('%s  T-D norm. act.', AREA), 'FontSize', 9);
        legend(sp, 'Location', 'southeast', 'Box', 'off', 'FontSize', 8);
    end
    grid(sp, 'on');  box(sp, 'off');
    set(sp, 'FontSize', 8);
end

% ---- Row 2: latency vs. along position (spans all columns) ----
sp_lat = subplot(2, N_GC, (N_GC + 1):(2*N_GC));
hold(sp_lat, 'on');

for t = 1:3
    validG = find(isfinite(latency(t, :)));
    if isempty(validG), continue; end

    if isfinite(slopePerGC(t))
        lbl = sprintf('%s  —  %.1f ms/GC', tierNames{t}, slopePerGC(t));
    else
        lbl = tierNames{t};
    end
    plot(sp_lat, gcMids(validG), latency(t, validG), 'o', ...
        'Color', colTier(t,:), 'MarkerFaceColor', colTier(t,:), ...
        'MarkerSize', 7, 'DisplayName', lbl);

    if numel(validG) >= 2
        p = polyfit(gcMids(validG)', latency(t, validG)', 1);
        xLine = linspace(gcEdges(1), gcEdges(end), 200);
        plot(sp_lat, xLine, polyval(p, xLine), '--', ...
            'Color', colTier(t,:), 'LineWidth', 1.2, 'HandleVisibility', 'off');
    end
end

xlabel(sp_lat, 'Along position (px)', 'FontSize', 10);
ylabel(sp_lat, 'T-D onset latency (ms)', 'FontSize', 10);
legend(sp_lat, 'Location', 'northwest', 'FontSize', 9);
grid(sp_lat, 'on');  box(sp_lat, 'off');
set(sp_lat, 'FontSize', 9);

sgtitle(fig, sprintf('%s — attentional propagation latency vs. along position', AREA), ...
    'FontSize', 11);

%% ---- Save ------------------------------------------------------------------
outFig = fullfile(cfg.resultsDir, sprintf('propagation_latency_%s_snr%s.png', ...
    AREA, strrep(sprintf('%.2f', SNR_THR), '.', 'p')));
exportgraphics(fig, outFig, 'Resolution', 150);
fprintf('Saved: %s\n', outFig);
