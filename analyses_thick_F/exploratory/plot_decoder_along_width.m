% plot_decoder_along_width.m
% Nearest-centroid decoder: predict (width tier × along-position bin) class
% from each site's normalised activity time series.
%
% Cross-validation holds out full stimuli (not individual site-obs) so the
% test set reflects truly unseen stimuli.  Classes are balanced by
% subsampling to the smallest class in every training fold.
%
% Figure:
%   Left  : 15×15 confusion matrix (rows = true, cols = predicted),
%           normalised per row; classes ordered (thin-a1..a5, med-a1..a5,
%           thick-a1..a5) so confusion across width groups is immediately visible.
%   Right : per-class accuracy bar chart with chance line.
%
% Prerequisites: same as plot_activity_along_norm.m

%% ---- Configuration ---------------------------------------------------------
AREA            = 'V4';    % 'V1', 'V4', or 'IT'
N_GC            = 5;       % along-position bins
SMOOTH_W        = 3;       % time-bin smoothing before feature extraction
EXCLUDE_OVERLAP = true;
SNR_THR         = 0.5;
FEAT_TRANGE     = [-50, 350];  % ms: time window used as features
N_FOLDS         = 5;           % cross-validation folds
N_REPEAT        = 20;          % repeated CV (re-randomise folds each time)
RNG_SEED        = 42;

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

%% ---- Per-site normalisation ------------------------------------------------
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

if SMOOTH_W > 1
    R_norm = movmean(R_norm, SMOOTH_W, 3, 'omitnan');
end

%% ---- Thickness tiers -------------------------------------------------------
allWidths    = ALLTAB(1:nStim, 7);
uniqueWidths = sort(unique(allWidths(allWidths > 0)));
nWidths      = numel(uniqueWidths);
assert(nWidths >= 3 && mod(nWidths, 3) == 0, ...
    'Expected widths divisible by 3, got %d.', nWidths);
nPerTier   = nWidths / 3;
width_tier = zeros(nStim, 1);
for wi = 1:nWidths
    width_tier(allWidths == uniqueWidths(wi)) = ceil(wi / nPerTier);
end
tierNames = {'thin','medium','thick'};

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

%% ---- Along bins ------------------------------------------------------------
validAlong = along_mat(isfinite(along_mat));
gcEdges    = quantile(validAlong, linspace(0, 1, N_GC + 1));
gcEdges(end) = gcEdges(end) * 1.001;
gcMids     = (gcEdges(1:end-1) + gcEdges(2:end)) / 2;
fprintf('Along bin edges (px): %s\n', mat2str(round(gcEdges, 1)));

%% ---- Build along-bin matrix ------------------------------------------------
gBin_mat = zeros(nSites, nStim, 'uint8');
for g = 1:N_GC
    if g < N_GC
        inBin = along_mat >= gcEdges(g) & along_mat < gcEdges(g+1);
    else
        inBin = along_mat >= gcEdges(g) & along_mat <= gcEdges(g+1);
    end
    gBin_mat(inBin) = uint8(g);
end

%% ---- Build observation matrix ----------------------------------------------
% Combined class label: (width_tier-1)*N_GC + along_bin  [1..N_CLASSES]
N_CLASSES  = 3 * N_GC;
wt_mat     = repmat(uint8(width_tier)', nSites, 1);   % [nSites × nStim]
label_mat  = uint8((wt_mat - 1)) * uint8(N_GC) + gBin_mat;
label_mat(wt_mat == 0 | gBin_mat == 0 | assign_mat == 0) = 0;

[siteIdx_v, stimIdx_v] = find(label_mat > 0);
labels_v = label_mat(sub2ind([nSites, nStim], siteIdx_v, stimIdx_v));
stimOf_v = uint16(stimIdx_v);

% Extract feature vectors via linear indexing (fast, no inner loop over obs)
featMask   = tCenters >= FEAT_TRANGE(1) & tCenters <= FEAT_TRANGE(2);
featBinIdx = find(featMask);
nFeat      = numel(featBinIdx);
nV         = numel(siteIdx_v);

obs = zeros(nV, nFeat, 'single');
for fb = 1:nFeat
    linIdx = siteIdx_v + (stimIdx_v - 1)*nSites + (featBinIdx(fb) - 1)*nSites*nStim;
    obs(:, fb) = R_norm(linIdx);
end

% Drop observations with any NaN feature
validFeat = all(isfinite(obs), 2);
obs      = obs(validFeat, :);
labels_v = labels_v(validFeat);
stimOf_v = stimOf_v(validFeat);
fprintf('Total observations: %d  |  classes: %d  |  features: %d\n', ...
    size(obs,1), N_CLASSES, nFeat);

%% ---- Repeated stratified cross-validation ----------------------------------
% Nearest-centroid classifier with per-fold class balancing.
rng(RNG_SEED);
confMat_accum = zeros(N_CLASSES, N_CLASSES);
chance = 1 / N_CLASSES;

fprintf('Running %d × %d-fold CV...\n', N_REPEAT, N_FOLDS);
for rep = 1:N_REPEAT
    % Assign stimuli to folds, stratified by width tier
    stimFold = zeros(nStim, 1);
    for t = 1:3
        idx = find(width_tier == t);
        f   = mod(randperm(numel(idx)) - 1, N_FOLDS) + 1;
        stimFold(idx) = f;
    end

    for fold = 1:N_FOLDS
        trainStimSet = find(stimFold ~= fold);
        testStimSet  = find(stimFold == fold);

        trainMask = ismember(double(stimOf_v), trainStimSet);
        testMask  = ismember(double(stimOf_v), testStimSet);

        X_tr = obs(trainMask, :);
        y_tr = labels_v(trainMask);
        X_te = obs(testMask, :);
        y_te = labels_v(testMask);

        % Balance: subsample each class to the minimum class count
        classCounts = histcounts(y_tr, 1:N_CLASSES+1);
        minN = min(classCounts(classCounts > 0));

        trainIdx = [];
        for c = 1:N_CLASSES
            cIdx = find(y_tr == c);
            if isempty(cIdx), continue; end
            n = min(numel(cIdx), minN);
            trainIdx = [trainIdx; cIdx(randperm(numel(cIdx), n))]; %#ok<AGROW>
        end

        X_tr = X_tr(trainIdx, :);
        y_tr = y_tr(trainIdx);

        % Compute class centroids [N_CLASSES × nFeat]
        centroids  = nan(N_CLASSES, nFeat);
        validClass = false(N_CLASSES, 1);
        for c = 1:N_CLASSES
            cMask = y_tr == c;
            if ~any(cMask), continue; end
            centroids(c, :) = mean(X_tr(cMask, :), 1);
            validClass(c)   = true;
        end

        % Predict via nearest centroid (vectorised distance)
        X_sq = sum(X_te.^2, 2);                          % [nTest × 1]
        C_sq = sum(centroids.^2, 2, 'omitnan')';         % [1 × N_CLASSES]
        XC   = X_te * centroids';                         % [nTest × N_CLASSES]
        d    = X_sq + C_sq - 2*XC;
        d(:, ~validClass) = Inf;
        [~, pred] = min(d, [], 2);

        % Accumulate confusion matrix
        for i = 1:numel(y_te)
            ct = y_te(i);
            cp = pred(i);
            if ct >= 1 && ct <= N_CLASSES && cp >= 1 && cp <= N_CLASSES
                confMat_accum(ct, cp) = confMat_accum(ct, cp) + 1;
            end
        end
    end
end

% Row-normalise to get hit rates
rowSums    = sum(confMat_accum, 2);
confMat_nr = confMat_accum ./ max(rowSums, 1);
overallAcc = mean(diag(confMat_nr));
fprintf('Overall accuracy: %.1f%%  (chance: %.1f%%)\n', ...
    overallAcc*100, chance*100);

%% ---- Class labels for axes -------------------------------------------------
% Order: (thin,a1..a5), (medium,a1..a5), (thick,a1..a5)
tierShort  = {'thin','med','thick'};
classNames = cell(N_CLASSES, 1);
for t = 1:3
    for g = 1:N_GC
        c = (t-1)*N_GC + g;
        classNames{c} = sprintf('%s-a%d', tierShort{t}, g);
    end
end

%% ---- Plot ------------------------------------------------------------------
fig = figure('Name', sprintf('%s decoder: width × along', AREA), ...
    'Color', 'w', 'Units', 'normalized', 'Position', [0.02 0.05 0.95 0.82]);

% Colour for confusion matrix: white=0, deep blue=1
cmapCM = [linspace(1,0.05,256)', linspace(1,0.25,256)', linspace(1,0.85,256)'];

% ---- Left panel: confusion matrix ----
ax1 = subplot(1, 3, 1:2);
imagesc(ax1, confMat_nr);
colormap(ax1, cmapCM);
clim(ax1, [0, 1]);
cb = colorbar(ax1);
cb.Label.String = 'Fraction predicted (row-normalised)';

% Diagonal overlay (accuracy)
hold(ax1, 'on');
for c = 1:N_CLASSES
    rectangle(ax1, 'Position', [c-0.5, c-0.5, 1, 1], ...
        'EdgeColor', [1 0.4 0], 'LineWidth', 0.8);
end

% Separating lines between width groups
for b = 1:2
    xline(ax1, b*N_GC + 0.5, 'w-', 'LineWidth', 2);
    yline(ax1, b*N_GC + 0.5, 'w-', 'LineWidth', 2);
end

set(ax1, 'XTick', 1:N_CLASSES, 'XTickLabel', classNames, ...
         'YTick', 1:N_CLASSES, 'YTickLabel', classNames, ...
         'TickLabelInterpreter', 'none', 'FontSize', 7);
xtickangle(ax1, 45);
xlabel(ax1, 'Predicted class',  'FontSize', 9);
ylabel(ax1, 'True class',       'FontSize', 9);
title(ax1, sprintf('%s  —  confusion matrix  (overall acc. %.1f%%, chance %.1f%%)', ...
    AREA, overallAcc*100, chance*100), 'FontSize', 9);
axis(ax1, 'square');

% Width-group labels on axes
tierColours = [0.78 0.78 0.78; 0.42 0.42 0.42; 0.05 0.05 0.05];
for t = 1:3
    midC = (t-1)*N_GC + ceil(N_GC/2);
    text(ax1, midC, N_CLASSES + 1.8, tierShort{t}, ...
        'HorizontalAlignment', 'center', 'FontSize', 8, ...
        'FontWeight', 'bold', 'Color', tierColours(t,:), 'Clipping', 'off');
    text(ax1, -1.8, midC, tierShort{t}, ...
        'HorizontalAlignment', 'center', 'FontSize', 8, ...
        'FontWeight', 'bold', 'Color', tierColours(t,:), 'Rotation', 90, 'Clipping', 'off');
end

% ---- Right panel: per-class accuracy ----
ax2 = subplot(1, 3, 3);
hold(ax2, 'on');

classAcc = diag(confMat_nr) * 100;
barColours = zeros(N_CLASSES, 3);
for t = 1:3
    barColours((t-1)*N_GC + (1:N_GC), :) = repmat(tierColours(t,:), N_GC, 1);
end

for c = 1:N_CLASSES
    bar(ax2, c, classAcc(c), 'FaceColor', barColours(c,:), 'EdgeColor', 'none');
end
yline(ax2, chance*100, 'r--', 'LineWidth', 1.2, 'DisplayName', 'Chance');

set(ax2, 'XTick', 1:N_CLASSES, 'XTickLabel', classNames, ...
         'TickLabelInterpreter', 'none', 'FontSize', 7);
xtickangle(ax2, 45);
ylabel(ax2, 'Accuracy (%)', 'FontSize', 9);
title(ax2, 'Per-class accuracy', 'FontSize', 9);
ylim(ax2, [0, max(max(classAcc)+5, chance*100*2)]);

% Vertical separators
for b = 1:2
    xline(ax2, b*N_GC + 0.5, 'k-', 'LineWidth', 1.0, 'HandleVisibility', 'off');
end
legend(ax2, 'Chance', 'Location', 'northwest', 'FontSize', 8);
grid(ax2, 'on');  box(ax2, 'off');

sgtitle(fig, sprintf('%s — nearest-centroid decoder  (%d×%d-fold CV, SNR≥%.2f, balanced classes)', ...
    AREA, N_REPEAT, N_FOLDS, SNR_THR), 'FontSize', 10);

%% ---- Save ------------------------------------------------------------------
outFig = fullfile(cfg.resultsDir, sprintf('decoder_along_width_%s_snr%s.png', ...
    AREA, strrep(sprintf('%.2f', SNR_THR), '.', 'p')));
exportgraphics(fig, outFig, 'Resolution', 150);
fprintf('Saved: %s\n', outFig);
