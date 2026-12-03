function inspect_allmat_thick()
% inspect_allmat_thick  Report and plot the angle × widthPx structure of
% the thick2 stimulus set.
%
% ALLMAT column layout:
%   [stimNum, array, cones, attention, direction, angle, widthPx, color]
%     col 1     2      3       4          5         6       7       8
%
% Each unique stimNum corresponds to one physical capsule stimulus drawn at
% a specific orientation (angle) and width (widthPx).  The same stimNum can
% appear many times in ALLMAT (once per trial), so we first reduce to unique
% stimNums and pull the canonical angle/width for each.

cfg = config_thick_F();
trialsPath = fullfile(cfg.monkeyDir, cfg.trialsFile);
fprintf('Loading %s ...\n', trialsPath);
m = matfile(trialsPath);
ALLMAT = m.ALLMAT;   % lazy load — only reads what we access

% Load stimulus geometry
tabPath   = fullfile(cfg.logsDir, cfg.tabFile);
fprintf('Loading ALLCOORDS from %s ...\n', tabPath);
Sgeo      = load(tabPath, 'ALLCOORDS');
ALLCOORDS = Sgeo.ALLCOORDS;

nStim        = numel(unique(ALLMAT(:,1))); % num stim
uWidths      = numel(unique(ALLMAT(:, 7))); % num widths

% --- reduce to unique stimuli --------------------------------------------
[~, firstOcc] = unique(ALLMAT(:, 1));   % one row per unique stimNum
stimNums = double(ALLMAT(firstOcc, 1));
widthPx = ALLMAT(firstOcc, 7);
uwidthPx = unique(widthPx);

% check angle of stim
stim_angle = nan(nStim, 1);
for stim_n = 1:nStim
    stim = stimNums(stim_n);
    s = ALLCOORDS.(sprintf('stim_%d', stim)).s;
    t_fig = ALLCOORDS.(sprintf('stim_%d', stim)).t_fig;
    t_back = ALLCOORDS.(sprintf('stim_%d', stim)).t_back;
    vt_fig = t_fig - s;
    vt_back = t_back - s;

    % unit vectors so both arms have equal weight regardless of length
    vt_fig_hat = vt_fig / norm(vt_fig);
    vt_back_hat = vt_back / norm(vt_back);

    % bisector points in the midline direction
    bisector = vt_fig_hat + vt_back_hat;

    stim_angle(stim) = mod(rad2deg(atan2(bisector(2), bisector(1))), 360);
end

% --- check factorial structure -------------------------------------------
% For each unique width, how many unique angles appear?
fprintf('\n  Angles per width (%d widths shown):\n', numel(uwidthPx));
for wi = 1:uWidths
    nA = numel(unique(stim_angle(widthPx == uwidthPx(wi))));
    fprintf('    widthPx = %6.2f  ->  %d angles\n', uwidthPx(wi), nA);
end

% For each unique angle, how many unique widths?
uAngR    = unique(stim_angle);
fprintf('\n  Width per Angle (%d angles shown):\n', numel(uAngR));

for ai = 1:numel(uAngR)
    nW = numel(unique(widthPx(stim_angle == uAngR(ai))));
    fprintf('    angle = %.2f deg  ->  %d widths\n', uAngR(ai), nW);
end

% Check whether width and angle are statistically independent
corrCoeff = corr(stim_angle, widthPx, 'type', 'Spearman');
fprintf('\n  Spearman corr(angle, widthPx) = %.3f\n', corrCoeff);

% --- plot ----------------------------------------------------------------
figure('Name', 'Thick2 stimulus structure', 'NumberTitle', 'off', ...
    'Position', [100 100 900 400]);

subplot(1, 2, 1);
scatter(stim_angle, widthPx, 20, 'filled', 'MarkerFaceAlpha', 0.4);
xlabel('Orientation (deg)');
ylabel('Width (px)');
title('Angle vs Width — all unique stimuli');
grid on;

subplot(1, 2, 2);
histogram(widthPx, 30);
xlabel('Width (px)');
ylabel('Count');
title(sprintf('Width distribution  (n=%d unique widths)', uWidths));


% =========================================================================
% Figure 2: visual coverage — tier assignment, orientation bias
% =========================================================================

% Reduce to 9 unique configurations (one representative row per unique width)
[~, uIdx2]   = unique(widthPx);
wUniq        = widthPx(uIdx2);
stimNumsUniq = stimNums(uIdx2);

% Compute geometric midline orientation from ALLCOORDS.
% Midline = direction from s (junction point) to midpoint of t_fig and t_back tips.
% Normalized to [0, 180) because orientation is π-periodic.
geoOrient = nan(numel(stimNumsUniq), 1);
for ii = 1:numel(stimNumsUniq)
    fn = sprintf('stim_%d', stimNumsUniq(ii));
    if ~isfield(ALLCOORDS, fn), continue; end
    sP    = double(ALLCOORDS.(fn).s(:)');
    tFig  = double(ALLCOORDS.(fn).t_fig(:)');
    tBack = double(ALLCOORDS.(fn).t_back(:)');
    midPt = (tFig + tBack) / 2;
    theta = atan2d(midPt(2) - sP(2), midPt(1) - sP(1));
    geoOrient(ii) = mod(theta, 180);
end
fprintf('  Geometric midline orientation: range %.1f – %.1f deg\n', ...
    min(geoOrient), max(geoOrient));

% Tier assignments: sort configs by widthPx and split into thirds
tercileEdges = quantile(wUniq, [1/3 2/3]);
tierIdx      = ones(numel(wUniq), 1);
tierIdx(wUniq > tercileEdges(1)) = 2;
tierIdx(wUniq > tercileEdges(2)) = 3;
angRadUniq   = geoOrient * (pi / 180);   % → radians for polar axes

corrGeo = corr(geoOrient, wUniq, 'type', 'Spearman');
fprintf('  Spearman corr(geoOrient, widthPx) = %.3f\n', corrGeo);

tierColors = [0.25 0.55 0.95;   % thin   — blue
    0.30 0.75 0.40;   % medium — green
    0.90 0.35 0.25];  % thick  — red
tierNames  = {'Thin', 'Medium', 'Thick'};

fig2 = figure('Name', 'Stimulus coverage (visual)', 'NumberTitle', 'off', ...
    'Position', [70 70 1200 860]);

% -- Panel 1 (top-left): polar scatter
%    Angle = orientation direction, radius = width.
%    Each config mirrored at +π because orientation is π-periodic.
axDummy = subplot(2, 2, 1);
pos1    = axDummy.Position;
delete(axDummy);
pax = polaraxes('Position', pos1);
hold(pax, 'on');
hTier = gobjects(3, 1);
for t = 3:-1:1   % plot thick first so thin renders on top
    sel      = tierIdx == t;
    thetaMir = [angRadUniq(sel); angRadUniq(sel) + pi];
    rhoMir   = [wUniq(sel);      wUniq(sel)];
    hTier(t) = polarscatter(pax, thetaMir, rhoMir, 65, tierColors(t,:), ...
        'filled', 'MarkerFaceAlpha', 0.75);
end
pax.ThetaDir          = 'counterclockwise';
pax.ThetaZeroLocation = 'right';
pax.ThetaLim          = [0 360];
pax.ThetaTick         = 0:30:330;
pax.RLim  = [0  max(wUniq) * 1.2];
title(pax, 'Midline orientation \times Width [px radius]  (mirrored)');
legend(pax, hTier, tierNames, 'Location', 'southoutside', 'Orientation', 'horizontal');

% -- Panel 2 (top-right): cartesian scatter, tier colors, boundary lines
ax2 = subplot(2, 2, 2);
hold(ax2, 'on');
hSc2 = gobjects(3, 1);
for t = 3:-1:1
    sel     = tierIdx == t;
    hSc2(t) = scatter(ax2, geoOrient(sel), wUniq(sel), 75, tierColors(t,:), ...
        'filled', 'MarkerFaceAlpha', 0.85);
end
yline(ax2, tercileEdges(1), '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2, ...
    'HandleVisibility', 'off');
yline(ax2, tercileEdges(2), '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2, ...
    'HandleVisibility', 'off');
xlabel(ax2, 'Midline orientation (deg)');
ylabel(ax2, 'Width (px)');
title(ax2, sprintf('Midline orient. vs Width  (Spearman \\rho = %.2f)', corrGeo));
legend(ax2, hSc2, tierNames, 'Location', 'northeast');
grid(ax2, 'on'); box(ax2, 'on');

% -- Panel 3 (bottom-left): stacked orientation histogram per tier
ax3 = subplot(2, 2, 3);
nBins      = 8;
binEdges   = linspace(0, 180, nBins + 1);   % full orientation half-space
binCenters = (binEdges(1:end-1) + binEdges(2:end)) / 2;
cntMat     = zeros(nBins, 3);
for t = 1:3
    cntMat(:, t) = histcounts(geoOrient(tierIdx == t), binEdges)';
end
b = bar(ax3, binCenters, cntMat, 'stacked', 'BarWidth', 0.9);
for t = 1:3
    b(t).FaceColor = tierColors(t,:);
    b(t).FaceAlpha = 0.85;
    b(t).EdgeColor = 'none';
end
xlabel(ax3, 'Midline orientation (deg)');
ylabel(ax3, 'Count');
title(ax3, 'Midline orientation distribution per tier');
legend(ax3, b, tierNames, 'Location', 'northeast');
grid(ax3, 'on'); box(ax3, 'on');

% -- Panel 4 (bottom-right): jitter strip + mean line per tier
ax4 = subplot(2, 2, 4);
hold(ax4, 'on');
rng(42);   % reproducible jitter seed
for t = 1:3
    sel  = tierIdx == t;
    xJit = t + 0.3 * (rand(sum(sel), 1) - 0.5);
    scatter(ax4, xJit, wUniq(sel), 65, tierColors(t,:), ...
        'filled', 'MarkerFaceAlpha', 0.8);
    mW = mean(wUniq(sel));
    plot(ax4, [t-0.28 t+0.28], [mW mW], '-', ...
        'Color', max(tierColors(t,:) * 0.6, 0), 'LineWidth', 3);
end
yline(ax4, tercileEdges(1), '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2);
yline(ax4, tercileEdges(2), '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2);
xlim(ax4, [0.5 3.5]);
xticks(ax4, 1:3);
xticklabels(ax4, tierNames);
ylabel(ax4, 'Width (px)');
title(ax4, 'Width per tier  (line = mean)');
grid(ax4, 'on'); box(ax4, 'on');

sgtitle(fig2, sprintf('Stimulus coverage — %d unique configs  (%d per tier)', ...
    numel(wUniq), sum(tierIdx == 1)), 'FontWeight', 'bold');

% =========================================================================
% Figure 3: stimulus coverage + RF hit counts, one panel per area
% =========================================================================
W = 1024;  H = 768;
[Ypx, Xpx] = ndgrid(1:H, 1:W);

% Build pixel coverage map (image coords)
countMap = zeros(H, W, 'uint16');
for stim_n = 1:nStim
    stim = stimNums(stim_n);
    fn   = sprintf('stim_%d', stim);
    if ~isfield(ALLCOORDS, fn), continue; end
    s      = double(ALLCOORDS.(fn).s(:)');
    t_fig  = double(ALLCOORDS.(fn).t_fig(:)');
    t_back = double(ALLCOORDS.(fn).t_back(:)');
    r      = double(widthPx(stim_n)) / 2;
    s_i     = [s(1)+W/2,      H/2-s(2)    ];
    tfig_i  = [t_fig(1)+W/2,  H/2-t_fig(2)];
    tback_i = [t_back(1)+W/2, H/2-t_back(2)];
    armMask = local_arm_mask(Xpx, Ypx, s_i, tfig_i, r) | ...
              local_arm_mask(Xpx, Ypx, s_i, tback_i, r);
    countMap = countMap + uint16(armMask);
end
pctCovered = 100 * nnz(countMap) / (H * W);

% Load RF centres (visual coords, same pixel space as ALLCOORDS)
rfData   = load(cfg.rfFile, 'all_centrex', 'all_centrey');
x_rf_all = rfData.all_centrex(:);
y_rf_all = rfData.all_centrey(:);
nRF_all  = numel(x_rf_all);

% Count how many stimuli each RF centre falls inside
hitCount = zeros(nRF_all, 1);
for stim_n = 1:nStim
    stim = stimNums(stim_n);
    fn   = sprintf('stim_%d', stim);
    if ~isfield(ALLCOORDS, fn), continue; end
    s      = double(ALLCOORDS.(fn).s(:)');
    t_fig  = double(ALLCOORDS.(fn).t_fig(:)');
    t_back = double(ALLCOORDS.(fn).t_back(:)');
    r      = double(widthPx(stim_n)) / 2;
    dFig  = local_dist_to_seg(x_rf_all, y_rf_all, s, t_fig);
    dBack = local_dist_to_seg(x_rf_all, y_rf_all, s, t_back);
    hitCount = hitCount + double(min(dFig, dBack) <= r);
end

% Shared red overlay
maxCount = double(max(countMap(:)));
if maxCount > 0
    alphaMap = 0.15 + 0.65 * (double(countMap) / maxCount);
    alphaMap(countMap == 0) = 0;
else
    alphaMap = zeros(H, W);
end
redLayer = zeros(H, W, 3);
redLayer(:,:,1) = 1.0;
redLayer(:,:,2) = 0.55;
redLayer(:,:,3) = 0.55;

areaNames  = {'V1', 'V4', 'IT'};
areaRanges = {cfg.chanV1, cfg.chanV4, cfg.chanIT};

offsets = [60 60; 100 100; 140 140];   % stagger figures so they don't stack

for ai = 1:3
    fig = figure('Name', sprintf('RF coverage — %s — Figaro thick', areaNames{ai}), ...
        'NumberTitle', 'off', 'Color', 'w', ...
        'Position', [offsets(ai,1) offsets(ai,2) 1100 800]);
    ax = axes(fig);
    hold(ax, 'on');

    % White background then red stimulus overlay
    image(ax, 'XData', [1 W], 'YData', [1 H], 'CData', ones(H, W, 3));
    image(ax, 'XData', [1 W], 'YData', [1 H], 'CData', redLayer, 'AlphaData', alphaMap);

    % RF dots for this area
    rfIdx = areaRanges{ai};
    rfIdx = rfIdx(rfIdx <= nRF_all);
    xImg  = x_rf_all(rfIdx) + W/2;
    yImg  = H/2 - y_rf_all(rfIdx);
    hits  = hitCount(rfIdx);

    % White (0 hits) → dark blue (max hits)
    maxHits = max(hits);
    nC     = 256;
    tC     = linspace(0, 1, nC)';
    cmap   = [1-tC, 1-0.9*tC, 1-0.35*tC];   % white → [0, 0.1, 0.65]
    colormap(ax, cmap);
    clim(ax, [0, max(maxHits, 1)]);

    scatter(ax, xImg, yImg, 22, hits, 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.5);

    cb = colorbar(ax);
    cb.Label.String = 'Stimuli in RF';

    % Fixation cross
    plot(ax, W/2, H/2, '+k', 'MarkerSize', 10, 'LineWidth', 1.5);

    axis(ax, 'image');
    ax.YDir = 'reverse';
    xlim(ax, [1 W]);  ylim(ax, [1 H]);
    xlabel(ax, 'Horizontal (px)');
    ylabel(ax, 'Vertical (px)');
    title(ax, sprintf('%s  —  %d RFs  |  max hits: %d  |  %.1f%% screen covered  —  Figaro thick', ...
        areaNames{ai}, numel(rfIdx), maxHits, pctCovered), 'FontSize', 11);
    set(ax, 'Box', 'on', 'TickDir', 'out');
    hold(ax, 'off');

    outFile = fullfile(cfg.resultsDir, ...
        sprintf('stimulus_RF_coverage_%s_thick_F.png', areaNames{ai}));
    exportgraphics(fig, outFile, 'Resolution', 150);
    fprintf('Saved: %s\n', outFile);
end

end

% -------------------------------------------------------------------------
function mask = local_arm_mask(Xpx, Ypx, A, B, r)
% Logical H×W mask: pixels within distance r of segment A→B (image coords).
AB   = B - A;
len2 = AB(1)^2 + AB(2)^2;
if len2 < 1
    mask = (Xpx-A(1)).^2 + (Ypx-A(2)).^2 <= r^2;
    return
end
t     = max(0, min(1, ((Xpx-A(1))*AB(1) + (Ypx-A(2))*AB(2)) / len2));
dist2 = (Xpx-A(1)-t*AB(1)).^2 + (Ypx-A(2)-t*AB(2)).^2;
mask  = dist2 <= r^2;
end

% -------------------------------------------------------------------------
function d = local_dist_to_seg(x, y, A, B)
% Distance from each point (x(i),y(i)) to segment A→B (visual coords).
AB   = B - A;
len2 = AB(1)^2 + AB(2)^2;
if len2 < 1
    d = sqrt((x-A(1)).^2 + (y-A(2)).^2);
    return
end
t = max(0, min(1, ((x-A(1))*AB(1) + (y-A(2))*AB(2)) / len2));
d = sqrt((x-A(1)-t*AB(1)).^2 + (y-A(2)-t*AB(2)).^2);
end
