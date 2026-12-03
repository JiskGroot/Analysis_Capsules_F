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
if ~exist('AREA',            'var'), AREA            = 'IT';          end
if ~exist('N_GC',            'var'), N_GC            = 3;             end
if ~exist('MIN_ALONG_PX',    'var'), MIN_ALONG_PX    = 150;           end
if ~exist('SMOOTH_W',        'var'), SMOOTH_W        = 1;             end
if ~exist('EXCLUDE_OVERLAP', 'var'), EXCLUDE_OVERLAP = true;          end
if ~exist('SNR_THR',         'var'), SNR_THR         = 0.7;           end
if ~exist('FIT_TRANGE',      'var'), FIT_TRANGE      = [-200, 500];   end
if ~exist('MIN_PAIRS',       'var'), MIN_PAIRS       = 20;            end
if ~exist('MIN_R2',          'var'), MIN_R2          = 0.4;           end
if ~exist('pThresh',         'var'), pThresh         = 0.05;          end


%% ---- Load data -------------------------------------------------------------
cfg = config_thick();

switch upper(AREA)
    case 'V1'
        tallFile = 'Tall_V1_thick_N.mat';
        Sgeo     = load(fullfile(cfg.matDir, tallFile));
        Tall     = Sgeo.Tall_V1;
        ALLTAB   = Sgeo.ALLTAB;
        loadRows = cfg.chanV1(:);
        siteRows = (1:numel(loadRows)).';
    case 'V4'
        tallFile = 'Tall_V4_thick_N.mat';
        Sgeo     = load(fullfile(cfg.matDir, tallFile));
        Tall     = Sgeo.Tall_V4;
        ALLTAB   = Sgeo.ALLTAB;
        loadRows = Sgeo.RFrange(:);
        siteRows = (1:numel(loadRows)).';
    case 'IT'
        tallFile = 'Tall_IT_thick_N.mat';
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

S_r3    = load(fullfile(cfg.matDir, 'SNR_capsules_N_thick.mat'), 'R');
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

S_resp  = load(fullfile(cfg.matDir, 'Resp_capsules_N_thick.mat'), 'R');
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

%% ---- Plot (publication quality — ref style) --------------------------------
colAttn = [0.18 0.72 0.33];   % green  – matches activity plot "attended"
colTier = [0.72 0.72 0.72;    % thin   – light gray
           0.40 0.40 0.40;    % medium – mid gray
           0.05 0.05 0.05];   % thick  – near black

LW  = 1.6;
LWr = 0.5;
FSt = 7;
FSl = 8;

fig = figure('Color','w','Units','centimeters','Position',[2 2 18 14]);
set(fig, 'DefaultAxesFontName','Arial', 'DefaultTextFontName','Arial');

tl = tiledlayout(fig, 2, N_GC, 'TileSpacing','compact', 'Padding','compact');

dv_all = squeeze(meanTrace(:,:,1,:)) - squeeze(meanTrace(:,:,2,:));
dv_vec = dv_all(:);
dLim   = [prctile(dv_vec(isfinite(dv_vec)),1), prctile(dv_vec(isfinite(dv_vec)),99)];
if ~all(isfinite(dLim)) || diff(dLim) < 0.01, dLim = [-0.05 0.30]; end
% Band below the data for stacked latency markers; headroom above for R² text
dRange = diff(dLim);
bandH  = 0.30 * dRange;
arrowRowY = dLim(1) - bandH * [0.20 0.50 0.80];   % thin / medium / thick rows
dDataTop = dLim(2);
dLim   = [dLim(1) - bandH, dLim(2) + 0.30*dRange];
dStep  = 0.05 * max(1, round(dRange / 0.25));
dTick  = 0:dStep:dLim(2);

textYstep = 0.07;
textYtop  = 0.96;

% ---- Row 1: T-D traces with sigmoid fits per along bin --------------------
axTop = gobjects(1, N_GC);
for g = 1:N_GC
    ax = nexttile(tl);
    axTop(g) = ax;
    hold(ax,'on');
    xlim(ax, [tCenters(1) tCenters(end)]);

    % Onset line stops at the data top so it does not cross the R² labels
    plot(ax, [0 0], [dLim(1) dDataTop], '--', 'Color',[0.60 0.60 0.60], 'LineWidth',0.8, ...
        'HandleVisibility','off');
    yline(ax, 0, '-',  'Color',[0.82 0.82 0.82], 'LineWidth',LWr, 'HandleVisibility','off');

    for t = 1:3
        col = colTier(t,:);
        trDelta = squeeze(meanTrace(t,g,1,:)) - squeeze(meanTrace(t,g,2,:));
        baseBL  = mean(trDelta(baseMask), 'omitnan');
        if isfinite(baseBL), trDelta = trDelta - baseBL; end

        % Raw trace (faint)
        if any(isfinite(trDelta))
            plot(ax, tCenters, trDelta, '-', 'Color',[col 0.20], 'LineWidth',1.0, ...
                'HandleVisibility','off');
        end

        % Sigmoid fit (bold) + onset line
        yTxt = textYtop - (t-1)*textYstep;
        if isfinite(latency(t,g))
            tPlot = linspace(FIT_TRANGE(1), FIT_TRANGE(2), 300)';
            yPlot = sigmoidFun(squeeze(fitParms(t,g,:)), tPlot);
            plot(ax, tPlot, yPlot, '-', 'Color',col, 'LineWidth',LW, ...
                'HandleVisibility','off');
            plot(ax, latency(t,g)*[1 1], [arrowRowY(t) dDataTop], ':', 'Color',col, ...
                'LineWidth',0.6, 'HandleVisibility','off');

            % Latency arrow (tier colour) with ms label to its right
            scatter(ax, latency(t,g), arrowRowY(t), 22, col, '^', 'filled', ...
                'HandleVisibility','off');
            text(ax, latency(t,g) + 0.02*diff(xlim(ax)), arrowRowY(t), ...
                sprintf('%.0f ms', round(latency(t,g))), ...
                'HorizontalAlignment','left', 'VerticalAlignment','middle', ...
                'FontSize',6.5, 'Color',col, 'FontWeight','bold');

            text(ax, 0.04, yTxt, ...
                sprintf('%s  R^2 = %.2f', tierNames{t}, r2_fit(t,g)), ...
                'Units','normalized', 'VerticalAlignment','top', ...
                'FontSize',6.5, 'Color',col);
        else
            text(ax, 0.04, yTxt, sprintf('%s  n.s.', tierNames{t}), ...
                'Units','normalized', 'VerticalAlignment','top', ...
                'FontSize',6.5, 'Color',[0.65 0.65 0.65]);
        end
    end

    ylim(ax, dLim);
    ax.YTick = dTick;
    title(ax, sprintf('Along %.0f\x2013%.0f px', gcEdges(g), gcEdges(g+1)), ...
        'FontSize',FSl, 'FontWeight','normal', 'Color',[0.30 0.30 0.30]);
    if g == 1
        ylabel(ax, sprintf('%s  Attended \x2013 Distractor\nNorm. activity', AREA), 'FontSize',FSl);
    end
    xlabel(ax, 'Time (ms)', 'FontSize',FSl);
    ax.TickDir    = 'out';
    ax.TickLength = [0.015 0.015];
    ax.Box        = 'off';
    ax.LineWidth  = 0.5;
    ax.FontSize   = FSt;
end

% ---- Row 2: latency vs. along position (spans all columns) ----------------
sp_lat = nexttile(tl, N_GC+1, [1 N_GC]);
hold(sp_lat,'on');

for t = 1:3
    validG = find(isfinite(latency(t,:)));
    if isempty(validG), continue; end

    if isfinite(slopePerGC(t))
        lbl = sprintf('%s  (%.1f ms / bin)', tierNames{t}, slopePerGC(t));
    else
        lbl = sprintf('%s  (%d\x2013%d px)', tierNames{t}, ...
            round(tierWidthRange(t,1)), round(tierWidthRange(t,2)));
    end

    % Filled circles sized by R² quality
    szVec = 30 + 30 * r2_fit(t, validG);   % bigger = better fit
    scatter(sp_lat, gcMids(validG), latency(t,validG), szVec, colTier(t,:), ...
        'filled', 'DisplayName', lbl, 'LineWidth', 0.5, 'MarkerEdgeColor','w');

    if numel(validG) >= 2
        p     = polyfit(gcMids(validG)', latency(t,validG)', 1);
        xLine = linspace(gcEdges(1), gcEdges(end), 200);
        plot(sp_lat, xLine, polyval(p,xLine), '--', ...
            'Color',colTier(t,:), 'LineWidth',1.2, 'HandleVisibility','off');
    end
end

xlabel(sp_lat, 'Along position (px)',        'FontSize',FSl);
ylabel(sp_lat, ['Attended' char(8211) 'Distractor onset latency (ms)'], 'FontSize',FSl);
legend(sp_lat, 'Location','northwest', 'Box','off', 'FontSize',7);
xlim(sp_lat, [gcEdges(1) gcEdges(end)] + [-0.03 0.03]*(gcEdges(end)-gcEdges(1)));
sp_lat.TickDir    = 'out';
sp_lat.TickLength = [0.015 0.015];
sp_lat.Box        = 'off';
sp_lat.LineWidth  = 0.5;
sp_lat.FontSize   = FSt;

title(tl, sprintf('%s  —  Attentional propagation latency vs. along position', AREA), ...
    'FontSize',10, 'FontWeight','bold');

%% ---- Export ----------------------------------------------------------------
outBase = fullfile(cfg.resultsDir, sprintf('propagation_latency_%s_snr%s', ...
    AREA, strrep(sprintf('%.2f', SNR_THR), '.', 'p')));

exportgraphics(fig, [outBase '.pdf'], 'ContentType','vector', 'BackgroundColor','white');
exportgraphics(fig, [outBase '.png'], 'Resolution',300, 'BackgroundColor','white');
fprintf('Saved: %s.pdf / .png\n', outBase);
