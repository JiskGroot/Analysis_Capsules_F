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
AREA            = 'V1';   % 'V1', 'V4', or 'IT'
N_GC            = 3;      % number of along position groups (columns)
SMOOTH_W        = 3;      % moving-average width over time bins (1 = off)
EXCLUDE_OVERLAP = true;   % ignore sites whose RF overlaps the other arm
SNR_THR         = 0.5;    % minimum per-site SNR to include (0 = include all)

%% ---- Load data -------------------------------------------------------------
cfg = config_thick_F();

switch upper(AREA)
    case 'V1'
        tallFile = 'Tall_V1_thick_F.mat';
        Sgeo     = load(fullfile(cfg.matDir, tallFile));
        Tall     = Sgeo.Tall_V1;
        ALLCOORDS = Sgeo.ALLCOORDS; %#ok<NASGU>
        ALLTAB   = Sgeo.ALLTAB;
        loadRows = cfg.chanV1(:);        % rows into full R_resp
        siteRows = (1:numel(loadRows)).';% local row indices into Tall table
    case 'V4'
        tallFile = 'Tall_V4_thick_F.mat';
        Sgeo     = load(fullfile(cfg.matDir, tallFile));
        Tall     = Sgeo.Tall_V4;
        ALLCOORDS = Sgeo.ALLCOORDS; %#ok<NASGU>
        ALLTAB   = Sgeo.ALLTAB;
        loadRows = Sgeo.RFrange(:);
        siteRows = (1:numel(loadRows)).';
    case 'IT'
        tallFile = 'Tall_IT_thick_F.mat';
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

% High-resolution responses for time-series
S_resp      = load(fullfile(cfg.matDir, 'Resp_capsules_F_thick.mat'), 'R');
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
        end
    end
end

%% ---- Smooth traces ---------------------------------------------------------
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

%% ---- Plot ------------------------------------------------------------------
colT = [0.15 0.35 0.85];  % blue — target
colD = [0.85 0.15 0.10];  % red  — distractor

fig = figure('Name', sprintf('%s activity by thickness tier and along_norm group', AREA), ...
    'Color', 'w', 'Units', 'normalized', 'Position', [0.02 0.05 0.95 0.85]);

yAll = meanTrace(:);
yLim = [prctile(yAll(isfinite(yAll)), 1), prctile(yAll(isfinite(yAll)), 99)];
if ~all(isfinite(yLim)) || diff(yLim) < 0.01
    yLim = [-0.5 2];
end
yLim = yLim + [-0.05 0.05] * diff(yLim);
yLim = [-0.5 1.3]
for t = 1:3
    for g = 1:N_GC
        sp = subplot(4, N_GC, (t-1)*N_GC + g);
        hold(sp, 'on');

        % Stimulus onset line
        xline(sp, 0, 'k:', 'LineWidth', 0.8, 'HandleVisibility', 'off');

        trT = squeeze(meanTrace(t, g, 1, :));
        trD = squeeze(meanTrace(t, g, 2, :));

        if any(isfinite(trT))
            plot(sp, tCenters, trT, '-', 'Color', colT, 'LineWidth', 1.6);
        end
        if any(isfinite(trD))
            plot(sp, tCenters, trD, '-', 'Color', colD, 'LineWidth', 1.6);
        end
        ylim(sp, yLim);
        xlim(sp, [tCenters(1) tCenters(end)]);

        % Labels
        if t == 1
            title(sp, sprintf('%.0f–%.0f px', gcEdges(g), gcEdges(g+1)), 'FontSize', 8);
        end
        if g == 1
            ylabel(sp, sprintf('%s\n%s (%d–%d px)\nnorm. act.', ...
                AREA, tierNames{t}, round(tierWidthRange(t,1)), round(tierWidthRange(t,2))), 'FontSize', 7);
        end

        % Pair count annotation
        nT = nPairs(t, g, 1);
        nD = nPairs(t, g, 2);
        text(sp, 0.97, 0.97, sprintf('T:%d D:%d', nT, nD), ...
            'Units', 'normalized', 'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'top', 'FontSize', 6, 'Color', [0.3 0.3 0.3]);

        grid(sp, 'on');  box(sp, 'off');
        set(sp, 'FontSize', 7);
    end
end

% T/D legend on top-right panel
sp_leg = subplot(4, N_GC, N_GC);
hT = plot(nan, nan, '-', 'Color', colT, 'LineWidth', 1.6, 'Parent', sp_leg);
hD = plot(nan, nan, '-', 'Color', colD, 'LineWidth', 1.6, 'Parent', sp_leg);
legend(sp_leg, [hT hD], {'Target','Distractor'}, 'Location', 'northwest', 'FontSize', 8);

%% ---- Delta row (row 4): T-D per thickness tier, gray gradient ---------------
colTier = [0.78 0.78 0.78;   % thin   — light gray
           0.42 0.42 0.42;   % medium — mid gray
           0.05 0.05 0.05];  % thick  — near black

dv = squeeze(meanTrace(:,:,1,:)) - squeeze(meanTrace(:,:,2,:));
dv = dv(:);
dLim = [prctile(dv(isfinite(dv)), 2), prctile(dv(isfinite(dv)), 98)];
if ~all(isfinite(dLim)) || diff(dLim) < 0.01
    dLim = [-0.3 0.8];
end
dLim = dLim + [-0.1 0.1] * diff(dLim);

for g = 1:N_GC
    sp = subplot(4, N_GC, 3*N_GC + g);
    hold(sp, 'on');
    xline(sp, 0, 'k:', 'LineWidth', 0.8, 'HandleVisibility', 'off');
    yline(sp, 0, '-', 'Color', [0.65 0.65 0.65], 'LineWidth', 0.6, 'HandleVisibility', 'off');
    for t = 1:3
        trDelta = squeeze(meanTrace(t, g, 1, :)) - squeeze(meanTrace(t, g, 2, :));
        if any(isfinite(trDelta))
            plot(sp, tCenters, trDelta, '-', 'Color', colTier(t,:), 'LineWidth', 1.4);
        end
    end
    ylim(sp, dLim);
    xlim(sp, [tCenters(1) tCenters(end)]);
    xlabel(sp, 'Time (ms)', 'FontSize', 7);
    if g == 1
        ylabel(sp, sprintf('%s\nT - D\nnorm. act.', AREA), 'FontSize', 7);
    end
    if g == N_GC
        hThin  = plot(nan, nan, '-', 'Color', colTier(1,:), 'LineWidth', 1.4, 'Parent', sp);
        hMed   = plot(nan, nan, '-', 'Color', colTier(2,:), 'LineWidth', 1.4, 'Parent', sp);
        hThick = plot(nan, nan, '-', 'Color', colTier(3,:), 'LineWidth', 1.4, 'Parent', sp);
        legend(sp, [hThin hMed hThick], ...
            {sprintf('thin (%d–%d px)',   round(tierWidthRange(1,1)), round(tierWidthRange(1,2))), ...
             sprintf('medium (%d–%d px)', round(tierWidthRange(2,1)), round(tierWidthRange(2,2))), ...
             sprintf('thick (%d–%d px)',  round(tierWidthRange(3,1)), round(tierWidthRange(3,2)))}, ...
            'Location', 'northwest', 'FontSize', 7);
    end
    grid(sp, 'on');  box(sp, 'off');
    set(sp, 'FontSize', 7);
end

sgtitle(fig, sprintf('%s — mean normalised activity by tier × along position (N=%d groups, smooth=%d bins)', ...
    AREA, N_GC, SMOOTH_W), 'FontSize', 10);

fprintf('Done. Figure: %s, 3 tiers × %d along groups + delta row.\n', AREA, N_GC);

outFig = fullfile(cfg.resultsDir, sprintf('activity_along_%s_snr%s.png', ...
    AREA, strrep(sprintf('%.2f', SNR_THR), '.', 'p')));
exportgraphics(fig, outFig, 'Resolution', 150);
fprintf('Saved: %s\n', outFig);