% plot_activity_along_norm.m
% Average normalised activity (target vs distractor) per thickness tier and
% along_norm group (proximal-to-distal position on the arm).
%
% Figure layout: rows = thin / medium / thick, columns = GC groups 1..N_GC
%   Blue  = mean activity when the site is assigned to the TARGET arm
%   Red   = mean activity when the site is assigned to the DISTRACTOR arm
%
% Prerequisites: Line_Stimuli.m, Analyse_Line_Stimuli.m (builds Tall_* and
%                SNR/Resp capsules files).

%% ---- Configuration ---------------------------------------------------------
if ~exist('AREA',            'var'), AREA            = 'V1';  end
if ~exist('N_GC',            'var'), N_GC            = 3;     end
if ~exist('SMOOTH_W',        'var'), SMOOTH_W        = 3;     end
if ~exist('EXCLUDE_OVERLAP', 'var'), EXCLUDE_OVERLAP = true;  end
if ~exist('SNR_THR',         'var'), SNR_THR         = 0.7;   end

%% ---- Load data -------------------------------------------------------------
cfg = config_thick();

switch upper(AREA)
    case 'V1'
        tallFile = 'Tall_V1_thick_N.mat';
        Sgeo     = load(fullfile(cfg.matDir, tallFile));
        Tall     = Sgeo.Tall_V1;
        ALLCOORDS = Sgeo.ALLCOORDS; %#ok<NASGU>
        ALLTAB   = Sgeo.ALLTAB;
        loadRows = cfg.chanV1(:);        % rows into full R_resp
        siteRows = (1:numel(loadRows)).';% local row indices into Tall table
    case 'V4'
        tallFile = 'Tall_V4_thick_N.mat';
        Sgeo     = load(fullfile(cfg.matDir, tallFile));
        Tall     = Sgeo.Tall_V4;
        ALLCOORDS = Sgeo.ALLCOORDS; %#ok<NASGU>
        ALLTAB   = Sgeo.ALLTAB;
        loadRows = Sgeo.RFrange(:);
        siteRows = (1:numel(loadRows)).';
    case 'IT'
        tallFile = 'Tall_IT_thick_N.mat';
        Sgeo     = load(fullfile(cfg.matDir, tallFile));
        Tall     = Sgeo.Tall_IT;
        ALLCOORDS = Sgeo.ALLCOORDS; %#ok<NASGU>
        ALLTAB   = Sgeo.ALLTAB;
        loadRows = Sgeo.RFrange(:);
        siteRows = (1:numel(loadRows)).';
    otherwise
        error('AREA must be ''V1'', ''V4'', or ''IT''.');
end

nSites = numel(siteRows);
nStim  = numel(Tall);

fprintf('Area: %s | %d sites | %d stimuli\n', AREA, nSites, nStim);

% 3-bin responses for SNR / site screening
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

% High-resolution responses for time-series
S_resp      = load(fullfile(cfg.matDir, 'Resp_capsules_N_thick.mat'), 'R');
R_full      = S_resp.R;
R_resp      = R_full;
R_resp.meanAct   = R_full.meanAct(loadRows, :, :);
R_resp.meanSqAct = R_full.meanSqAct(loadRows, :, :);
if ismatrix(R_full.nTrials) && size(R_full.nTrials,1) >= max(loadRows)
    R_resp.nTrials = R_full.nTrials(loadRows, :);
else
    R_resp.nTrials = R_full.nTrials;
end

nBins    = size(R_resp.meanAct, 3);
tCenters = mean(R_resp.timeWindows, 2);   % bin midpoints (ms)

%% ---- Per-site normalization ------------------------------------------------
muSpont = double(SNR.muSpont(siteRows));
muTop   = max([double(SNR.muYellowEarly(siteRows)), double(SNR.muYellowLate(siteRows)), ...
               double(SNR.muPurpleEarly(siteRows)), double(SNR.muPurpleLate(siteRows))], [], 2);
sc      = muTop - muSpont;
sc(~isfinite(sc) | sc <= 0) = 1e-9;

% SNR-based site mask
snrMat  = max([double(SNR.yellowEarly(siteRows)), double(SNR.yellowLate(siteRows)), ...
               double(SNR.purpleEarly(siteRows)), double(SNR.purpleLate(siteRows))], [], 2, 'omitnan');
siteMask = isfinite(snrMat) & (snrMat >= SNR_THR);
fprintf('Sites passing SNR >= %.2f: %d / %d\n', SNR_THR, nnz(siteMask), nSites);

% Normalise full response array: (act - muSpont) / scale  →  [nSites×nStim×nBins]
muS3d = reshape(muSpont, nSites, 1, 1);
sc3d  = reshape(sc,      nSites, 1, 1);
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

%% ---- Build along_norm and assignment matrices ------------------------------
% along_mat(s,stim): along_norm for local site s in stimulus stim (NaN if not on arm)
% assign_mat(s,stim): 1=target, 2=distractor, 0=other
along_mat  = nan(nSites, nStim, 'single');
assign_mat = zeros(nSites, nStim, 'uint8');

hasAlongNorm = false;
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
        hasAlongNorm = true;
        an = single(T.along(siteRows));
        an(~isfinite(an) | an < 0) = NaN;
        along_mat(isT, stim) = an(isT);
        along_mat(isD, stim) = an(isD);
    end

    assign_mat(isT, stim) = 1;
    assign_mat(isD, stim) = 2;
end

if ~hasAlongNorm
    error('along column not found in Tall tables. Run add_arm_projection_metrics first.');
end

%% ---- GC group edges (equal-count quantile bins over valid along_GC values) -
validAlong = along_mat(isfinite(along_mat));
gcEdges    = quantile(validAlong, linspace(0, 1, N_GC + 1));
gcEdges(end) = gcEdges(end) * 1.001;  % ensure last value is included
gcMids  = (gcEdges(1:end-1) + gcEdges(2:end)) / 2;

fprintf('GC group edges (along px): %s\n', mat2str(round(gcEdges, 1)));

%% ---- Compute mean activity per (tier, GC group, assignment) ----------------
% meanAct{tier}(gc, bin, asg)  where asg: 1=target, 2=distractor
nPairs = zeros(3, N_GC, 2);  % pair counts for annotation

% Flatten R_norm to [nSites*nStim, nBins] for vectorised indexing
R_flat = reshape(R_norm, nSites * nStim, nBins);  % [nSites*nStim × nBins]

meanTrace = nan(3, N_GC, 2, nBins);  % [tier × gc × asg × bins]
semTrace  = nan(3, N_GC, 2, nBins);  % SEM across site-stim pairs

for t = 1:3
    stimInTier = find(tierVec == t);
    for g = 1:N_GC
        % Build logical mask [nSites × nStim] restricted to this tier's stimuli
        if g < N_GC
            inGC = along_mat >= gcEdges(g) & along_mat < gcEdges(g+1);
        else
            inGC = along_mat >= gcEdges(g) & along_mat <= gcEdges(g+1);
        end

        % Zero out stimuli not in this tier
        inGC_tier = false(nSites, nStim);
        inGC_tier(:, stimInTier) = inGC(:, stimInTier);

        for asg = 1:2
            pairMask = inGC_tier & (assign_mat == asg);
            nP = nnz(pairMask);
            nPairs(t, g, asg) = nP;
            if nP == 0
                continue;
            end
            flatIdx = find(pairMask(:));
            meanTrace(t, g, asg, :) = mean(R_flat(flatIdx, :), 1, 'omitnan');
            semTrace( t, g, asg, :) = std( R_flat(flatIdx, :), 0, 1, 'omitnan') ./ sqrt(nP);
        end
    end
end

%% ---- Smooth traces ---------------------------------------------------------
if SMOOTH_W > 1
    for t = 1:3
        for g = 1:N_GC
            for asg = 1:2
                tr = squeeze(meanTrace(t, g, asg, :));
                se = squeeze(semTrace(t,  g, asg, :));
                if any(isfinite(tr))
                    meanTrace(t, g, asg, :) = movmean(tr, SMOOTH_W, 'omitnan');
                    semTrace( t, g, asg, :) = movmean(se, SMOOTH_W, 'omitnan');
                end
            end
        end
    end
end

%% ---- Plot (publication quality — ref style) --------------------------------
% Colors matching reference: green = attended/target, purple = distractor
colT    = [0.18 0.72 0.33];   % attended  – vivid green
colD    = [0.55 0.28 0.72];   % distractor – purple
colTier = [0.72 0.72 0.72;    % thin   – light gray
           0.40 0.40 0.40;    % medium – mid gray
           0.05 0.05 0.05];   % thick  – near black

LW  = 1.6;    % data line width
LWr = 0.5;    % reference line width
FSt = 7;      % tick-label font size
FSl = 8;      % axis-label font size
% Shared y range across all data panels so tiers/positions are comparable;
% upper limit follows the data so response peaks are never clipped.
yTopData = max(meanTrace(:) + semTrace(:), [], 'omitnan');
if ~isfinite(yTopData) || yTopData < 1, yTopData = 1; end
yLim  = [-0.15, ceil(yTopData*1.05*10)/10];
yTick = 0:0.5:yLim(2);

% Journal figure: 18 x 22 cm
fig = figure('Color','w','Units','centimeters','Position',[2 2 18 22]);
set(fig, 'DefaultAxesFontName','Arial', 'DefaultTextFontName','Arial');

tl = tiledlayout(fig, 4, N_GC, 'TileSpacing','compact', 'Padding','compact');

axData  = gobjects(3, N_GC);
axDelta = gobjects(1, N_GC);

% ---- Rows 1-3: Attended vs Distractor per tier x along bin ----------------
for t = 1:3
    for g = 1:N_GC
        ax = nexttile(tl);
        axData(t,g) = ax;
        hold(ax,'on');

        % Stimulus onset dashed line
        xline(ax, 0, '--', 'Color',[0.60 0.60 0.60], 'LineWidth',0.8, 'HandleVisibility','off');
        yline(ax, 0, '-',  'Color',[0.82 0.82 0.82], 'LineWidth',LWr, 'HandleVisibility','off');

        % "Stimulus onset" rotated label — top-left panel only
        if g == 1 && t == 1
            text(ax, -5, yLim(2)*0.82, 'Stimulus onset', ...
                'FontSize',6, 'Color',[0.55 0.55 0.55], ...
                'Rotation',90, 'HorizontalAlignment','center', ...
                'VerticalAlignment','bottom', 'HandleVisibility','off');
        end

        trD  = squeeze(meanTrace(t,g,2,:));
        seD  = squeeze(semTrace( t,g,2,:));
        trT  = squeeze(meanTrace(t,g,1,:));
        seT  = squeeze(semTrace( t,g,1,:));

        % Distractor: SEM band then mean line
        if any(isfinite(trD))
            tfill = [tCenters(:); flipud(tCenters(:))];
            yfill = [(trD(:)+seD(:)); flipud(trD(:)-seD(:))];
            ok = isfinite(tfill) & isfinite(yfill);
            if sum(ok) > 4
                fill(ax, tfill(ok), yfill(ok), colD, 'FaceAlpha',0.18, ...
                    'EdgeColor','none', 'HandleVisibility','off');
            end
            plot(ax, tCenters, trD, '-', 'Color',colD, 'LineWidth',LW);
        end
        % Attended: SEM band then mean line (on top)
        if any(isfinite(trT))
            tfill = [tCenters(:); flipud(tCenters(:))];
            yfill = [(trT(:)+seT(:)); flipud(trT(:)-seT(:))];
            ok = isfinite(tfill) & isfinite(yfill);
            if sum(ok) > 4
                fill(ax, tfill(ok), yfill(ok), colT, 'FaceAlpha',0.18, ...
                    'EdgeColor','none', 'HandleVisibility','off');
            end
            plot(ax, tCenters, trT, '-', 'Color',colT, 'LineWidth',LW);
        end

        ylim(ax, yLim);
        xlim(ax, [tCenters(1) tCenters(end)]);
        ax.YTick = yTick;

        % Column header (top row only)
        if t == 1
            title(ax, sprintf('%.0f\x2013%.0f px along arm', gcEdges(g), gcEdges(g+1)), ...
                'FontSize',FSl, 'FontWeight','normal', 'Color',[0.30 0.30 0.30]);
        end

        % y-label (left column only)
        if g == 1
            ylabel(ax, sprintf('%s  |  %s  (%d\x2013%d px)\nNormalised activity', ...
                AREA, tierNames{t}, round(tierWidthRange(t,1)), round(tierWidthRange(t,2))), ...
                'FontSize',FSl);
        end

        % Time tick labels only on the delta row below
        ax.XTickLabel = {};

        % N annotation
        nTot = nPairs(t,g,1) + nPairs(t,g,2);
        text(ax, 0.97, 0.96, sprintf('N = %d', nTot), ...
            'Units','normalized', 'HorizontalAlignment','right', ...
            'VerticalAlignment','top', 'FontSize',6, 'Color',[0.50 0.50 0.50]);

        % Clean axis style
        ax.TickDir    = 'out';
        ax.TickLength = [0.015 0.015];
        ax.Box        = 'off';
        ax.LineWidth  = 0.5;
        ax.FontSize   = FSt;
    end
end

% Direct labels instead of a legend box (top-right panel, under the N label)
text(axData(1,N_GC), 0.97, 0.86, 'Attended', 'Units','normalized', ...
    'HorizontalAlignment','right', 'VerticalAlignment','top', 'FontSize',7, 'Color',colT);
text(axData(1,N_GC), 0.97, 0.78, 'Distractor', 'Units','normalized', ...
    'HorizontalAlignment','right', 'VerticalAlignment','top', 'FontSize',7, 'Color',colD);

% ---- Row 4: T-D difference per thickness tier + latency arrows ---------------
dv_vec = squeeze(meanTrace(:,:,1,:) - meanTrace(:,:,2,:));
dv_vec = dv_vec(:);
dLim   = [prctile(dv_vec(isfinite(dv_vec)),1), prctile(dv_vec(isfinite(dv_vec)),99)];
if ~all(isfinite(dLim)) || diff(dLim) < 0.01, dLim = [-0.05 0.30]; end
% Reserve a band below the data for the stacked latency markers
dRange = diff(dLim);
bandH  = 0.38 * dRange;
arrowRowY = dLim(1) - bandH * [0.18 0.48 0.78];   % thin / medium / thick rows
dLim   = [dLim(1) - bandH, dLim(2) + 0.08*dRange];
dStep  = 0.05 * max(1, round(dRange / 0.25));
dTick  = 0:dStep:dLim(2);

for g = 1:N_GC
    ax = nexttile(tl);
    axDelta(g) = ax;
    hold(ax,'on');
    xlim(ax, [tCenters(1) tCenters(end)]);

    xline(ax, 0, '--', 'Color',[0.60 0.60 0.60], 'LineWidth',0.8, 'HandleVisibility','off');
    yline(ax, 0, '-',  'Color',[0.82 0.82 0.82], 'LineWidth',LWr, 'HandleVisibility','off');

    % Plot each tier's T-D trace (grayscale) and annotate onset
    for t = 1:3
        trDelta = squeeze(meanTrace(t,g,1,:)) - squeeze(meanTrace(t,g,2,:));
        if ~any(isfinite(trDelta)), continue; end

        col = colTier(t,:);
        plot(ax, tCenters, trDelta, '-', 'Color',col, 'LineWidth',LW, ...
            'HandleVisibility','off');

        % Onset: first post-stimulus bin where the baseline-corrected T-D
        % exceeds 20 % of its peak and stays there for N_SUSTAIN bins.
        % Skipped when the peak is not clearly above baseline noise.
        N_SUSTAIN = 5;
        preMask  = tCenters < 0;
        postMask = tCenters > 0;
        trBL  = trDelta - mean(trDelta(preMask), 'omitnan');
        sdBL  = std(trBL(preMask), 'omitnan');
        peakD = max(trBL(postMask), [], 'omitnan');
        if isfinite(peakD) && peakD > 0.04 && peakD > 3*sdBL
            above = postMask(:) & trBL(:) > 0.20*peakD;
            run_  = movsum(double(above), [0 N_SUSTAIN-1], 'Endpoints','fill');
            crossBin = find(run_ == N_SUSTAIN, 1, 'first');
            if ~isempty(crossBin)
                latMs = tCenters(crossBin);
                % Upward arrow with ms label to its right; one row per tier
                scatter(ax, latMs, arrowRowY(t), 22, col, '^', 'filled', ...
                    'HandleVisibility','off');
                text(ax, latMs + 0.02*diff(xlim(ax)), arrowRowY(t), ...
                    sprintf('%.0f ms', latMs), ...
                    'HorizontalAlignment','left', 'VerticalAlignment','middle', ...
                    'FontSize',6.5, 'Color',col, 'FontWeight','bold');
            end
        end
    end

    ylim(ax, dLim);
    xlim(ax, [tCenters(1) tCenters(end)]);
    ax.YTick = dTick;
    xlabel(ax, 'Time (ms)', 'FontSize',FSl);
    if g == 1
        ylabel(ax, sprintf('%s  Attended \x2013 Distractor\nNorm. activity', AREA), 'FontSize',FSl);
    end

    ax.TickDir    = 'out';
    ax.TickLength = [0.015 0.015];
    ax.Box        = 'off';
    ax.LineWidth  = 0.5;
    ax.FontSize   = FSt;
end

% Tier legend on first delta panel (pre-stimulus corner is empty there;
% late-time traces fill the corners of the other panels)
hTier = gobjects(1,3);
for t = 1:3
    lbl = sprintf('%s  (%d\x2013%d px)', tierNames{t}, ...
        round(tierWidthRange(t,1)), round(tierWidthRange(t,2)));
    hTier(t) = plot(axDelta(1), nan,nan, '-', 'Color',colTier(t,:), 'LineWidth',LW, 'DisplayName',lbl);
end
lgT = legend(axDelta(1), hTier, 'Location','northwest', 'Box','off', 'FontSize',6.5);
lgT.ItemTokenSize = [12 8];

title(tl, sprintf('%s  —  Normalised activity by thickness tier \x00D7 along position', AREA), ...
    'FontSize',10, 'FontWeight','bold');

fprintf('Done. %s: 3 tiers x %d along groups + delta row.\n', AREA, N_GC);

%% ---- Export ----------------------------------------------------------------
outBase = fullfile(cfg.resultsDir, sprintf('activity_along_%s_snr%s', ...
    AREA, strrep(sprintf('%.2f', SNR_THR), '.', 'p')));

exportgraphics(fig, [outBase '.pdf'], 'ContentType','vector', 'BackgroundColor','white');
exportgraphics(fig, [outBase '.png'], 'Resolution',300, 'BackgroundColor','white');
fprintf('Saved: %s.pdf / .png\n', outBase);