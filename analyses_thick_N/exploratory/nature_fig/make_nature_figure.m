% make_nature_figure.m
% Main figure (183 mm, Nature double column) + two Extended Data figures for
% the object-width x distance-from-junction attention analysis (monkey N).
%
%   Fig. 1   a  task schematic       -> left blank here, drawn by nature_layout.jsx
%            b  V1 attended vs distractor responses per object width
%            c  normalized attentional modulation, widths overlaid (V1, V4, IT)
%            d  modulation latency vs distance from junction (V1, V4, IT)
%            e  modulation latency per object width and area
%   ED 1     attended vs distractor responses, V4 and IT
%   ED 2     modulation per distance bin, area x width
%
% Data come from build_nature_cache.m (run it first, or set REBUILD = true).
% Set MONKEY = 'F' before running for monkey F (default 'N').
% Output (results_thick/ or results_thick_F/): nature_fig1_raw.pdf,
% nature_ED1.pdf, nature_ED2.pdf (exact page size, vector), 300 dpi PNG
% previews, and nature_fig_meta.js (stimulus geometry for nature_layout.jsx).

if ~exist('REBUILD', 'var'), REBUILD = false; end
if ~exist('MONKEY',  'var'), MONKEY  = 'N';   end
% OUT_SUFFIX = '_array': array-only, day-balanced variant (cache and outputs
% get the suffix, the original figures are left untouched)
if ~exist('OUT_SUFFIX', 'var'), OUT_SUFFIX = ''; end

if strcmpi(MONKEY, 'F'), cfg = config_thick_F(); else, cfg = config_thick(); end
cacheFile = fullfile(cfg.resultsDir, ['nature_fig_cache' OUT_SUFFIX '.mat']);
if REBUILD || ~exist(cacheFile, 'file')
    CACHE_NAME = ['nature_fig_cache' OUT_SUFFIX '.mat'];
    ARRAY_ONLY = strcmp(OUT_SUFFIX, '_array');
    DAYBAL     = any(strcmp(OUT_SUFFIX, {'_daybal', '_rfov'}));
    RFOV       = strcmp(OUT_SUFFIX, '_rfov');
    build_nature_cache;
end
S    = load(cacheFile);
DATA = S.DATA;
areas = {'V1', 'V4', 'IT'};

%% ---- Style ------------------------------------------------------------------
ST.colT    = [46 184 84] / 255;     % attended
ST.colD    = [140 71 184] / 255;    % distractor
ST.colTier = [184 184 184; 102 102 102; 13 13 13] / 255;
ST.edgeTier = [120 120 120; 60 60 60; 0 0 0] / 255;   % marker outlines
ST.tierName = {'Thin', 'Medium', 'Thick'};
ST.colBin  = [158 202 225; 66 146 198; 8 69 148] / 255;  % near / mid / far
ST.fsTick  = 6;
ST.fsLab   = 7;
ST.fsAnn   = 6;
ST.lwAx    = 0.5;
ST.lwData  = 1.0;
ST.xlimT   = [-100 500];
ST.ref     = [0.6 0.6 0.6];

V1 = DATA.V1;
tierLbl = cell(1, 3);
for t = 1:3
    tierLbl{t} = sprintf('%s (%.1f%s%.1f%s)', ST.tierName{t}, ...
        V1.tierWidthDeg(t,1), char(8211), V1.tierWidthDeg(t,2), char(176));
end

%% =============================================================================
%  FIGURE 1
%  =============================================================================
W = 183; H = 148;
fig = new_fig(W, H);

colX = [74 110 146];  colW = 33;          % b / c columns

% ---- b: V1 responses per width ----------------------------------------------
yTopB = 8; hB = 27;
yMaxB = 0;
for t = 1:3, yMaxB = max(yMaxB, max([V1.resp(t).muT; V1.resp(t).muD])); end
if ~isfinite(yMaxB), yMaxB = 1; end
yLimB = [-0.15, ceil(yMaxB * 1.12 * 5) / 5];
for t = 1:3
    ax = mm_axes(fig, colX(t), yTopB, colW, hB, H);
    plot_response(ax, V1, t, ST, yLimB, t == 1);
    title(ax, tierLbl{t}, 'FontSize', ST.fsLab, 'FontWeight', 'normal');
    if t == 1
        ylabel(ax, 'Normalized response', 'FontSize', ST.fsLab);
    else
        ax.YTickLabel = {};
    end
    xlabel(ax, 'Time (ms)', 'FontSize', ST.fsLab);
end

% ---- c: normalized modulation, widths overlaid, per area ---------------------
yTopC = 54; hC = 27;
for ai = 1:3
    D  = DATA.(areas{ai});
    ax = mm_axes(fig, colX(ai), yTopC, colW, hC, H);
    plot_norm_modulation(ax, D, ST, ai == 1);
    title(ax, areas{ai}, 'FontSize', ST.fsLab, 'FontWeight', 'bold');
    if ai == 1
        ylabel(ax, {'Attentional modulation', '(normalized)'}, 'FontSize', ST.fsLab);
    else
        ax.YTickLabel = {};
    end
    xlabel(ax, 'Time (ms)', 'FontSize', ST.fsLab);
end

if any(strcmp(OUT_SUFFIX, {'_daybal', '_rfov'}))
    % ---- d: distance from the junction is matched across widths ------------------
    yTopD = 101; hD = 32;
    ax = mm_axes(fig, 14, yTopD, 38, hD, H);
    plot_distance_matched(ax, DATA, areas, ST);
    % ---- e: within-site latency differences between widths ------------------------
    ax = mm_axes(fig, 70, yTopD, 40, hD, H);
    plot_latency_diff(ax, DATA, areas, ST);
else
    % ---- d: latency vs distance ---------------------------------------------------
    yTopD = 101; hD = 32;
    dX = [13 48 83]; dW = 29;
    latLim = latency_limits(DATA, areas);
    for ai = 1:3
        D  = DATA.(areas{ai});
        ax = mm_axes(fig, dX(ai), yTopD, dW, hD, H);
        plot_latency_distance(ax, D, ST, latLim);
        title(ax, areas{ai}, 'FontSize', ST.fsLab, 'FontWeight', 'bold');
        if ai == 1
            ylabel(ax, 'Modulation latency (ms)', 'FontSize', ST.fsLab);
        else
            ax.YTickLabel = {};
        end
        if ai == 2
            xlabel(ax, ['Distance from junction (' char(176) ')'], 'FontSize', ST.fsLab);
        end
    end
end

% ---- e: latency per width and area ---------------------------------------------
ax = mm_axes(fig, 130, yTopD, 49, hD, H);
plot_latency_width(ax, DATA, areas, ST, tierLbl);

export_exact(fig, fullfile(cfg.resultsDir, ['nature_fig1_raw' OUT_SUFFIX]), W, H);

%% =============================================================================
%  EXTENDED DATA 1: responses in V4 and IT
%  =============================================================================
W = 183; H = 82;
fig = new_fig(W, H);
edX = [18 72 126]; edW = 48;
rowTop = [8 47]; rowH = 26;
for ri = 1:2
    D = DATA.(areas{ri + 1});
    yMax = 0;
    for t = 1:3, yMax = max(yMax, max([D.resp(t).muT; D.resp(t).muD])); end
    if ~isfinite(yMax), yMax = 1; end
    yLim = [-0.15, ceil(yMax * 1.12 * 5) / 5];
    for t = 1:3
        ax = mm_axes(fig, edX(t), rowTop(ri), edW, rowH, H);
        plot_response(ax, D, t, ST, yLim, ri == 1 && t == 1);
        if ri == 1
            title(ax, tierLbl{t}, 'FontSize', ST.fsLab, 'FontWeight', 'normal');
        end
        if t == 1
            ylabel(ax, {areas{ri + 1}, 'Normalized response'}, 'FontSize', ST.fsLab);
        else
            ax.YTickLabel = {};
        end
        if ri == 2, xlabel(ax, 'Time (ms)', 'FontSize', ST.fsLab); end
    end
end
export_exact(fig, fullfile(cfg.resultsDir, ['nature_ED1' OUT_SUFFIX]), W, H);

%% =============================================================================
%  EXTENDED DATA 2: modulation per distance bin (area x width)
%  =============================================================================
W = 183; H = 128;
fig = new_fig(W, H);
rowTop = [9 50 91]; rowH = 28;
for ai = 1:3
    D = DATA.(areas{ai});
    for t = 1:3
        ax = mm_axes(fig, edX(t), rowTop(ai), edW, rowH, H);
        plot_bin_modulation(ax, D, t, ST, t == 3);   % bin edges differ per area
        if ai == 1
            title(ax, tierLbl{t}, 'FontSize', ST.fsLab, 'FontWeight', 'normal');
        end
        if t == 1
            ylabel(ax, {areas{ai}, 'Modulation (normalized)'}, 'FontSize', ST.fsLab);
        else
            ax.YTickLabel = {};
        end
        if ai == 3, xlabel(ax, 'Time (ms)', 'FontSize', ST.fsLab); end
    end
end
export_exact(fig, fullfile(cfg.resultsDir, ['nature_ED2' OUT_SUFFIX]), W, H);

% ---- Geometry for the Illustrator schematic (panel a) ------------------------
% JS object literal, read by nature_layout.jsx; non-ASCII as \u escapes.
rngStr = cell(1, 3);
for t = 1:3
    rngStr{t} = sprintf('"%.1f\\u2013%.1f\\u00B0"', V1.tierWidthDeg(t,1), V1.tierWidthDeg(t,2));
end
fid = fopen(fullfile(cfg.resultsDir, ['nature_fig_meta' OUT_SUFFIX '.js']), 'w');
fprintf(fid, '({ monkey: "%s", pxPerDeg: %.4f, armLenDeg: %.3f, armAngleDeg: %.2f, wPx: [%.1f, %.1f, %.1f], rng: [%s, %s, %s] })\n', ...
    upper(MONKEY), V1.ppd, V1.armLenDeg, V1.armAngleDeg, V1.tierWidthPxMid, rngStr{:});
fclose(fid);

fprintf('Figures written to %s\n', cfg.resultsDir);

%% =============================================================================
%  Local functions
%  =============================================================================
function fig = new_fig(W, H)
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W/10 H/10], ...
    'Renderer', 'painters', 'InvertHardcopy', 'off');
set(fig, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', ...
    'DefaultAxesFontSize', 6, 'DefaultTextFontSize', 6);
end

function ax = mm_axes(fig, x, yTop, w, h, H)
% Axes placed by its top-left corner in mm from the figure's top-left.
ax = axes(fig, 'Units', 'centimeters', 'Position', [x, H - yTop - h, w, h] / 10);
hold(ax, 'on');
ax.FontName   = 'Arial';
ax.FontSize   = 6;
ax.TickDir    = 'out';
ax.TickLength = [0.025 0.025];
ax.LineWidth  = 0.5;
ax.Box        = 'off';
ax.XColor     = [0.15 0.15 0.15];
ax.YColor     = [0.15 0.15 0.15];
ax.Layer      = 'top';
ax.Color      = 'none';
end

function plot_response(ax, D, t, ST, yLim, labelTraces)
r  = D.resp(t);
tt = D.tC;
mT = movmean(r.muT, 3);
mD = movmean(r.muD, 3);
plot(ax, [0 0], yLim, '--', 'Color', ST.ref, 'LineWidth', 0.5);
fill(ax, [tt; flipud(tt)], [mT; flipud(mD)], ST.colT, 'FaceAlpha', 0.25, 'EdgeColor', 'none');
plot(ax, tt, mD, '-', 'Color', ST.colD, 'LineWidth', ST.lwData);
plot(ax, tt, mT, '-', 'Color', ST.colT, 'LineWidth', ST.lwData);
% Significance bar (paired t-test across sites, FDR < 0.05)
ySig = yLim(2) - 0.04 * diff(yLim);
draw_runs(ax, tt, r.sigBin, ySig, [0.2 0.2 0.2], 1.2);
% Modulation onset: centre of the first significant 10-ms bin, labelled
% just below the start of the bar
iOn = find(r.sigBin, 1);
if ~isempty(iOn)
    xOn = tt(iOn);
    plot(ax, xOn * [1 1], ySig - [0.005 0.035] * diff(yLim), '-', ...
        'Color', [0.2 0.2 0.2], 'LineWidth', 0.5);
    text(ax, xOn, ySig - 0.045 * diff(yLim), sprintf('%.0f ms', xOn), ...
        'FontSize', 5, 'Color', [0.2 0.2 0.2], ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
end
xlim(ax, ST.xlimT);
ylim(ax, yLim);
ax.XTick = 0:200:400;
ax.YTick = 0:0.5:yLim(2);
% n in the lower right: the sustained response keeps that corner free, while
% the top right holds the significance bar and onset label.
text(ax, 0.98, 0.06, sprintf('n = %d', r.nSite), 'Units', 'normalized', ...
    'HorizontalAlignment', 'right', 'FontSize', ST.fsAnn, 'Color', [0.4 0.4 0.4]);
if labelTraces
    text(ax, -95, ySig, 'A > D', 'FontSize', 5, 'Color', [0.2 0.2 0.2], ...
        'VerticalAlignment', 'middle');
    % trace labels stacked above the n label
    text(ax, 0.98, 0.26, 'Attended', 'Units', 'normalized', 'Color', ST.colT, ...
        'FontSize', ST.fsAnn, 'HorizontalAlignment', 'right');
    text(ax, 0.98, 0.16, 'Distractor', 'Units', 'normalized', 'Color', ST.colD, ...
        'FontSize', ST.fsAnn, 'HorizontalAlignment', 'right');
    text(ax, -8, yLim(1) + 0.55*diff(yLim), 'Stimulus onset', 'Rotation', 90, ...
        'FontSize', 5, 'Color', ST.ref, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom');
end
end

function plot_norm_modulation(ax, D, ST, showLegend)
% A - D modulation pooled over distance, divided by the fitted amplitude.
tt   = D.tC;
yLim = [-0.62 1.3];
plot(ax, [0 0], [yLim(1) 1.05], '--', 'Color', ST.ref, 'LineWidth', 0.5);
plot(ax, ST.xlimT, [0 0], '-', 'Color', [0.85 0.85 0.85], 'LineWidth', 0.5);
sigmoid = @(p, x) 1 ./ (1 + exp(-(x - p(2)) / p(3)));
rowY = [-0.22 -0.36 -0.50];
hL = gobjects(1, 3);
for t = 1:3
    col = ST.colTier(t, :);
    p   = squeeze(D.prmP(t, 1, :));
    if ~all(isfinite(p)), continue; end
    raw = movmean(squeeze(D.deltaP(t, 1, :)) / p(1), 3);
    plot(ax, tt, raw, '-', 'Color', lighten(col, 0.55), 'LineWidth', 0.5);
    hL(t) = plot(ax, tt, sigmoid(p, tt), '-', 'Color', col, 'LineWidth', 1.2);
    % latency with bootstrap 95% CI
    ci = D.latPCI(:, t);
    plot(ax, ci, rowY(t) * [1 1], '-', 'Color', col, 'LineWidth', 1.0);
    plot(ax, D.latP(t), rowY(t), 'o', 'MarkerSize', 2.6, 'MarkerFaceColor', col, ...
        'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.3);
    text(ax, ci(2) + 12, rowY(t), sprintf('%.0f', D.latP(t)), 'FontSize', 5, ...
        'Color', ST.edgeTier(t, :), 'VerticalAlignment', 'middle');
end
xlim(ax, ST.xlimT);
ylim(ax, yLim);
ax.XTick = 0:200:400;
ax.YTick = [0 0.5 1];
nLbl = sprintf('n = %d sites', D.nSitesSig);
if isfield(D, 'fallbackAll') && D.fallbackAll, nLbl = [nLbl ' (all resp.)']; end
text(ax, 0.02, 0.98, nLbl, 'Units', 'normalized', ...
    'VerticalAlignment', 'top', 'FontSize', ST.fsAnn, 'Color', [0.4 0.4 0.4]);
no_data_note(ax, D, ST);
if showLegend && any(isfinite(D.latP))
    text(ax, -95, -0.36, 'Latency (ms)', 'FontSize', 5, 'Color', [0.4 0.4 0.4], ...
        'VerticalAlignment', 'middle');
end
end

function plot_bin_modulation(ax, D, t, ST, showLegend)
tt   = D.tC;
yLim = [-0.62 1.3];
plot(ax, [0 0], [yLim(1) 1.05], '--', 'Color', ST.ref, 'LineWidth', 0.5);
plot(ax, ST.xlimT, [0 0], '-', 'Color', [0.85 0.85 0.85], 'LineWidth', 0.5);
sigmoid = @(p, x) 1 ./ (1 + exp(-(x - p(2)) / p(3)));
nG   = size(D.lat, 2);
rowY = linspace(-0.20, -0.54, nG);
hL   = gobjects(1, nG);
colB = bin_colors(nG);
for g = 1:nG
    col = colB(g, :);
    p   = squeeze(D.prm(t, g, :));
    lbl = sprintf('%.1f%s%.1f%s', D.gcEdgesDeg(g), char(8211), D.gcEdgesDeg(g+1), char(176));
    if ~all(isfinite(p))
        hL(g) = plot(ax, nan, nan, '-', 'Color', col, 'LineWidth', 1.2, ...
            'DisplayName', [lbl ' (no reliable fit)']);
        continue;
    end
    raw = movmean(squeeze(D.delta(t, g, :)) / p(1), 3);
    plot(ax, tt, raw, '-', 'Color', lighten(col, 0.55), 'LineWidth', 0.5, 'HandleVisibility', 'off');
    hL(g) = plot(ax, tt, sigmoid(p, tt), '-', 'Color', col, 'LineWidth', 1.2, 'DisplayName', lbl);
    ci = squeeze(D.latCI(:, t, g));
    plot(ax, ci, rowY(g) * [1 1], '-', 'Color', col, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    plot(ax, D.lat(t, g), rowY(g), 'o', 'MarkerSize', 2.6, 'MarkerFaceColor', col, ...
        'MarkerEdgeColor', col * 0.7, 'LineWidth', 0.3, 'HandleVisibility', 'off');
end
xlim(ax, ST.xlimT);
ylim(ax, yLim);
ax.XTick = 0:200:400;
ax.YTick = [0 0.5 1];
if isfinite(D.slope(t))
    s = sprintf('%.0f ms/%s [%.0f, %.0f]', D.slope(t), char(176), D.slopeCI(1, t), D.slopeCI(2, t));
else
    s = 'slope n/a';
end
text(ax, 0.02, 0.98, s, 'Units', 'normalized', 'VerticalAlignment', 'top', ...
    'FontSize', ST.fsAnn, 'Color', [0.3 0.3 0.3]);
no_data_note(ax, D, ST);
if showLegend
    lg = legend(ax, hL, 'Location', 'southeast', 'Box', 'off', 'FontSize', 5);
    lg.ItemTokenSize = [8 6];
    title(lg, 'Distance from junction', 'FontSize', 5, 'FontWeight', 'normal');
end
end

function plot_latency_distance(ax, D, ST, latLim)
off = [-0.04 0 0.04];                    % small x jitter per width (deg)
xAll = D.xDeg(isfinite(D.xDeg));
if isempty(xAll), xAll = [2 5]; end
xR   = [min(xAll) max(xAll)] + [-0.25 0.25];
for t = 1:3
    ok = isfinite(D.lat(t, :));
    if ~any(ok), continue; end
    x  = D.xDeg(t, ok) + off(t);
    y  = D.lat(t, ok);
    ci = squeeze(D.latCI(:, t, ok));
    if nnz(ok) >= 2
        p  = polyfit(D.xDeg(t, ok), y, 1);
        xs = [min(D.xDeg(t, ok)) max(D.xDeg(t, ok))];
        plot(ax, xs, polyval(p, xs), '-', 'Color', lighten(ST.colTier(t, :), 0.3), 'LineWidth', 0.6);
    end
    for k = 1:numel(x)
        plot(ax, [x(k) x(k)], ci(:, k), '-', 'Color', ST.colTier(t, :), 'LineWidth', 0.6);
    end
    plot(ax, x, y, 'o', 'MarkerSize', 3, 'MarkerFaceColor', ST.colTier(t, :), ...
        'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.3);
end
xlim(ax, xR);
ylim(ax, latLim);
no_data_note(ax, D, ST);
stp = 0.5;
if diff(xR) > 2.5, stp = 1; end
if diff(xR) > 5,   stp = 2; end
ax.XTick = ceil(xR(1)/stp)*stp : stp : floor(xR(2)/stp)*stp;
end

function plot_distance_matched(ax, DATA, areas, ST)
% Median and IQR of the distance from the junction of the latency pairs, per
% width and area: the design matches distance across widths.
off = [-0.22 0 0.22];
for ai = 1:numel(areas)
    D = DATA.(areas{ai});
    for t = 1:3
        q = D.alongTierDeg(t, :);
        if ~all(isfinite(q)), continue; end
        y = ai + off(t);
        plot(ax, q([1 3]), [y y], '-', 'Color', ST.colTier(t, :), 'LineWidth', 0.9);
        plot(ax, q(2), y, 'o', 'MarkerSize', 3, 'MarkerFaceColor', ST.colTier(t, :), ...
            'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.3);
    end
end
ax.YDir = 'reverse';  ylim(ax, [0.5 numel(areas) + 0.5]);
ax.YTick = 1:numel(areas);  ax.YTickLabel = areas;
xl = xlim(ax);  xlim(ax, [floor(xl(1)), ceil(xl(2))]);
xlabel(ax, ['Distance from junction (' char(176) ')'], 'FontSize', ST.fsLab);
title(ax, 'Matched distance', 'FontSize', ST.fsLab, 'FontWeight', 'normal');
text(ax, 0.98, 0.02, 'median, IQR', 'Units', 'normalized', 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', 'FontSize', 5, 'Color', [0.4 0.4 0.4]);
end

function plot_latency_diff(ax, DATA, areas, ST)
% Within-site latency differences with bootstrap 95% CI (site resampling,
% widths paired): thin - thick (dark) and thin - medium (light).
off = [-0.13 0.13];
fld = {'thinThick', 'thinMedium'};  col = [ST.colTier(3, :); ST.colTier(2, :)];
plot(ax, [0.5 numel(areas) + 0.5], [0 0], '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5);
yAll = 0;
for ai = 1:numel(areas)
    D = DATA.(areas{ai});
    if ~isfield(D, 'latDiff'), continue; end
    for k = 1:2
        v = D.latDiff.(fld{k});
        if ~all(isfinite(v)), continue; end
        x = ai + off(k);
        plot(ax, [x x], v(2:3), '-', 'Color', col(k, :), 'LineWidth', 0.9);
        plot(ax, x, v(1), 'o', 'MarkerSize', 3.2, 'MarkerFaceColor', col(k, :), ...
            'MarkerEdgeColor', [0 0 0], 'LineWidth', 0.3);
        yAll = [yAll, v]; %#ok<AGROW>
    end
    if ~all(isfinite(D.latDiff.thinThick))
        text(ax, ai, 0, sprintf('n = %d', D.nSitesSig), 'FontSize', 5, 'Color', [0.5 0.5 0.5], ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
end
yl = [min(yAll), max(yAll)];  pad = 0.12 * max(diff(yl), 50);
ylim(ax, [min(-20, yl(1) - pad), yl(2) + pad]);
xlim(ax, [0.5 numel(areas) + 0.5]);  ax.XTick = 1:numel(areas);  ax.XTickLabel = areas;
ylabel(ax, 'Latency difference (ms)', 'FontSize', ST.fsLab);
title(ax, 'Within site', 'FontSize', ST.fsLab, 'FontWeight', 'normal');
text(ax, 0.03, 0.97, 'Thin - thick', 'Units', 'normalized', 'Color', [0 0 0], 'FontSize', 5, 'VerticalAlignment', 'top');
text(ax, 0.03, 0.88, 'Thin - medium', 'Units', 'normalized', 'Color', ST.colTier(2, :), 'FontSize', 5, 'VerticalAlignment', 'top');
end

function plot_latency_width(ax, DATA, areas, ST, tierLbl)
off = [-0.22 0 0.22];
yAll = [];
for ai = 1:3
    D = DATA.(areas{ai});
    x = ai + off;
    plot(ax, x, D.latP, '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.5);
    for t = 1:3
        plot(ax, x(t) * [1 1], D.latPCI(:, t), '-', 'Color', ST.colTier(t, :), 'LineWidth', 0.8);
        plot(ax, x(t), D.latP(t), 'o', 'MarkerSize', 3.6, 'MarkerFaceColor', ST.colTier(t, :), ...
            'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.3);
    end
    yAll = [yAll; D.latPCI(:)]; %#ok<AGROW>
end
yAll = yAll(isfinite(yAll));
if isempty(yAll), yAll = [150; 300]; end
yLim = [floor(min(yAll) / 50) * 50, ceil(max(yAll) * 1.12 / 50) * 50];
% latencies censored at the fit bound: open triangle at the top, "> 500"
for ai = 1:3
    D = DATA.(areas{ai});
    if ~isfield(D, 'latCensored'), continue; end
    for t = find(D.latCensored(:))'
        x = ai + off(t);  yC = yLim(2) - 0.06 * diff(yLim);
        plot(ax, x, yC, '^', 'MarkerSize', 3.6, 'MarkerFaceColor', 'w', ...
            'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.6);
        text(ax, x, yC - 0.05 * diff(yLim), sprintf('>%d', D.P.FIT_TRANGE(2)), 'FontSize', 4.5, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Color', ST.edgeTier(t, :));
    end
end
for ai = 1:3
    D = DATA.(areas{ai});
    if ~isfinite(D.latP(1)) || ~isfinite(D.latP(3))
        if isfield(D, 'latCensored') && any(D.latCensored([1 3]))
            continue;                                   % shown as "> 500" above
        end
        if isfield(D, 'tooFewSites') && D.tooFewSites
            s = sprintf('n = %d', D.nSitesSig);
        else
            s = 'no fit';
        end
        text(ax, ai, yLim(1) + 0.08 * diff(yLim), s, 'FontSize', 5, ...
            'Color', [0.5 0.5 0.5], 'HorizontalAlignment', 'center');
        continue;
    end
    yB = max(D.latPCI(:)) + 0.05 * diff(yLim);
    plot(ax, ai + [off(1) off(1) off(3) off(3)], yB + [-0.015 0 0 -0.015] * diff(yLim), ...
        '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 0.5);
    text(ax, ai, yB + 0.005 * diff(yLim), p_stars(D.pLat.thinThick, D.P.N_BOOT), 'FontSize', ST.fsAnn, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end
xlim(ax, [0.5 3.5 + 1.15]);
ylim(ax, yLim);
ax.XTick = 1:3;
ax.XTickLabel = areas;
ylabel(ax, 'Modulation latency (ms)', 'FontSize', ST.fsLab);
% legend (manual, to the right of the data; widths are given in panel a)
text(ax, 3.68, yLim(2) - 0.02 * diff(yLim), 'Object width', 'FontSize', ST.fsAnn, ...
    'VerticalAlignment', 'top');
for t = 1:3
    yy = yLim(2) - (0.17 + 0.10 * (t - 1)) * diff(yLim);
    plot(ax, 3.78, yy, 'o', 'MarkerSize', 3.6, 'MarkerFaceColor', ST.colTier(t, :), ...
        'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.3);
    text(ax, 3.92, yy, ST.tierName{t}, 'FontSize', ST.fsAnn, 'VerticalAlignment', 'middle');
end
text(ax, 3.68, yLim(1) + 0.04 * diff(yLim), {'Thin vs thick,', 'bootstrap'}, ...
    'FontSize', 5, 'Color', [0.4 0.4 0.4], 'VerticalAlignment', 'bottom');
end

function lim = latency_limits(DATA, areas)
v = [];
for ai = 1:numel(areas)
    D = DATA.(areas{ai});
    v = [v; D.lat(:); reshape(D.latCI, [], 1)]; %#ok<AGROW>
end
v = v(isfinite(v));
if isempty(v), v = [150; 300]; end
lim = [floor(min(v) / 50) * 50, ceil(max(v) / 50) * 50];
end

function draw_runs(ax, tt, mask, y, col, lw)
mask = mask(:)';
d = diff([0 mask 0]);
on = find(d == 1); offI = find(d == -1) - 1;
dt = median(diff(tt)) / 2;
for k = 1:numel(on)
    plot(ax, [tt(on(k)) - dt, tt(offI(k)) + dt], [y y], '-', 'Color', col, 'LineWidth', lw);
end
end

function s = p_stars(p, nBoot)
% p at the bootstrap floor (no resample crossed zero) counts as the top tier.
if ~isfinite(p),    s = 'n/a';
elseif p <= max(0.001, 1.1 / nBoot), s = '***';   % 1.1: floor is 1/(successful fits)
elseif p < 0.01,    s = '**';
elseif p < 0.05,    s = '*';
else,               s = 'n.s.';
end
end

function no_data_note(ax, D, ST)
% Centred note when an area has too few modulated sites for latency estimates.
if isfield(D, 'tooFewSites') && D.tooFewSites
    text(ax, 0.5, 0.5, {'Too few modulated', sprintf('sites (n = %d)', D.nSitesSig)}, ...
        'Units', 'normalized', 'HorizontalAlignment', 'center', ...
        'FontSize', ST.fsAnn, 'Color', [0.45 0.45 0.45]);
end
end

function C = bin_colors(n)
% Sequential blues, near (light) to far (dark), for n distance bins.
lo = [158 202 225] / 255;  hi = [8 48 107] / 255;
f  = linspace(0, 1, n)';
C  = lo + f .* (hi - lo);
end

function c = lighten(c, f)
c = 1 - (1 - c) * (1 - f);
end

function export_exact(fig, base, W, H)
% Vector PDF at exactly W x H mm (no tight cropping), plus PNG preview.
fig.PaperUnits    = 'centimeters';
fig.PaperSize     = [W H] / 10;
fig.PaperPosition = [0 0 W H] / 10;
print(fig, [base '.pdf'], '-dpdf', '-vector');
print(fig, [base '.png'], '-dpng', '-r300');
fprintf('Saved %s.pdf/.png\n', base);
end
