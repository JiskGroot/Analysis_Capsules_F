function en_movie_summary_N(enFile, MM, stillCentres, outDir, rowValues, fileTag)
%EN_MOVIE_SUMMARY_N Overview figure for the decoder-weight movies.
%   Top: per-bin CV accuracy and nonzero weights; per-frame correlation
%   between the sliding-average weights and the sliding-average T - D.
%   Bottom: stills, T - D vs decoder weight, V1 and V4.

S = load(enFile, 'EN');
EN = S.EN;
areas = {'V1', 'V4', 'IT'};
areas = areas(isfield(EN, areas));
nA = numel(areas);
col = struct('V1', [0.15 0.35 0.65], 'V4', [0.80 0.40 0.10], 'IT', [0.20 0.60 0.30]);
tBin = mean(EN.binWin, 2);
tMA = mean(EN.maWin, 2);
monkeyName = 'Nilson';
if contains(enFile, '_F_'), monkeyName = 'Figaro'; end

% layout in pixels: top row of line plots, then 2 rows of stills per area
topPx = 360; rowPx = 215;
H = topPx + 2 * nA * rowPx + 60;
fig = figure('Color', 'w', 'Position', [40 40 1500 H], 'Visible', 'off');
topY = (H - 250) / H; topH = 200 / H;

% accuracy
ax = axes(fig, 'Position', [0.05 topY 0.27 topH]); hold(ax, 'on');
for a = 1:nA
    R = EN.(areas{a});
    plot(ax, tBin, 100 * R.accInSample, '-', 'Color', col.(areas{a}), 'LineWidth', 1.5);
end
yline(ax, 50, 'Color', [0.7 0.7 0.7]);
xline(ax, 0, 'Color', [0.7 0.7 0.7]);
legend(ax, areas, 'Location', 'northwest', 'Box', 'off');
xlabel(ax, 'Time (ms, bin centre)'); ylabel(ax, 'In-sample T/D accuracy (%)');
title(ax, sprintf('Per-bin decoder (%d ms bins, fixed \\alpha/\\lambda)', EN.binMs));
styleAx(ax);

% nonzero weights
ax = axes(fig, 'Position', [0.38 topY 0.27 topH]); hold(ax, 'on');
for a = 1:nA
    R = EN.(areas{a});
    plot(ax, tBin, R.nNonzero, '-', 'Color', col.(areas{a}), 'LineWidth', 1.5);
    nAny = sum(any(R.Braw(:, 1:end) ~= 0, 2));
    fprintf('%s: %d / %d sites ever nonzero\n', areas{a}, nAny, size(R.Braw, 1));
end
xline(ax, 0, 'Color', [0.7 0.7 0.7]);
legend(ax, cellfun(@(x) sprintf('%s (of %d)', x, size(EN.(x).Braw, 1)), areas, ...
    'UniformOutput', false), 'Location', 'northwest', 'Box', 'off');
xlabel(ax, 'Time (ms, bin centre)'); ylabel(ax, 'Nonzero weights');
title(ax, 'Sites selected per bin');
styleAx(ax);

% similarity of weight map and T-D map
ax = axes(fig, 'Position', [0.71 topY 0.27 topH]); hold(ax, 'on');
for a = 1:nA
    R = EN.(areas{a});
    nF = size(R.maStd, 2);
    r = nan(1, nF);
    for f = 1:nF
        td = mean(R.tdBin(:, f:f + EN.maBins - 1), 2, 'omitnan');
        w = R.maStd(:, f);
        if any(w ~= 0)
            r(f) = corr(w, td, 'rows', 'complete');
        end
    end
    plot(ax, tMA, r, '-', 'Color', col.(areas{a}), 'LineWidth', 1.5);
end
yline(ax, 0, 'Color', [0.7 0.7 0.7]);
xline(ax, 0, 'Color', [0.7 0.7 0.7]);
legend(ax, areas, 'Location', 'northwest', 'Box', 'off');
xlabel(ax, sprintf('Time (ms, centre of %d-ms window)', EN.maBins * EN.binMs));
ylabel(ax, 'r(weight, T - D) across sites');
title(ax, 'How much the weight map follows T - D');
styleAx(ax);

% stills
nC = numel(stillCentres);
if nargin < 5 || isempty(rowValues), rowValues = {'td', 'weight'}; end
if nargin < 6, fileTag = ''; end
rowsDef = cell(2 * nA, 2);
for a = 1:nA
    rowsDef(2 * a - 1, :) = {areas{a}, rowValues{1}};
    rowsDef(2 * a, :) = {areas{a}, rowValues{2}};
end
rowName = struct('td', 'T - D', 'weight', 'decoder weight', 'tdq', 'T - D (site x quartet)', ...
    'contrib', 'contribution');
refM = MM.V1.(rowValues{2});
cellW = 0.94 / nC;
cellH = (rowPx - 12) / H;
for r = 1:2 * nA
    area = rowsDef{r, 1};
    M = MM.(area).(rowsDef{r, 2});
    for c = 1:nC
        [~, f] = min(abs(tMA - stillCentres(c)));
        h = plot_post_affine_knn_frame(M.ExampleStimulus, M.ALLCOORDS, M.RTAB384, ...
            M.OUT.bins(f), 'K', M.K, 'alphaFullAt', M.threshold, ...
            'colorRedAt', M.redAt, 'cMaxFixed', M.cMax, 'markerSize', 8, ...
            'alpha', 0.30, 'bgColor', [0.5 0.5 0.5], 'cLow', [0.5 0.5 0.5], ...
            'cHigh', [0.85 0.05 0.05], 'hotScale', true, 'colorHotMaxFactor', 8, ...
            'hardAlphaCutoff', true, 'timeWindow', [], ...
            'showStimulus', EN.maWin(f, 1) >= 0, 'enforceK', false);
        set(h.fig, 'Position', [50 50 512 384]);
        fr = getframe(h.fig);
        close(h.fig);
        ax = axes(fig, 'Position', [0.04 + (c - 1) * cellW, (H - topPx - r * rowPx) / H, ...
            cellW * 0.98, cellH]);
        image(ax, fr.cdata);
        axis(ax, 'image', 'off');
        if r == 1
            title(ax, sprintf('%d-%d ms', EN.maWin(f, 1), EN.maWin(f, 2)), 'FontSize', 10);
        end
        if c == 1
            text(ax, -0.04, 0.5, sprintf('%s\n%s', area, rowName.(rowsDef{r, 2})), ...
                'Units', 'normalized', 'HorizontalAlignment', 'right', ...
                'FontSize', 10, 'FontWeight', 'bold');
        end
    end
end

if isfield(EN, 'hyper') && strcmp(EN.hyper, 'cv')
    hyperTxt = sprintf(['Pieter''s CV-selected elastic net (V1 \\alpha %.2g, \\lambda %.3g; ' ...
        'V4 \\alpha %.2g, \\lambda %.3g; one-SE rule, 300-500 ms)'], ...
        EN.V1.alpha, EN.V1.lambda, EN.V4.alpha, EN.V4.lambda);
else
    lamTxt = strjoin(cellfun(@(x) sprintf('%s %.3g', x, EN.(x).lambda), areas, ...
        'UniformOutput', false), ', ');
    hyperTxt = sprintf(['Pieter''s in-sample elastic net (\\alpha %.2g; \\lambda %s ' ...
        '= max in-sample accuracy at 300-500 ms)'], EN.V1.alpha, lamTxt);
end
annotation(fig, 'textbox', [0.04 0.005 0.94 45 / H], 'EdgeColor', 'none', 'FontSize', 9, ...
    'String', sprintf([monkeyName ' lines, per-bin fits on all trials (train = test). %s ' ...
    'refit per %d-ms bin; weights averaged over %d bins ' ...
    '(%d ms sliding window). Same projection onto stim 38, KNN K = %s, threshold/colour scale ' ...
    'per row (visible above pre-stimulus p99.98; colour scale %s).'], ...
    hyperTxt, EN.binMs, EN.maBins, EN.maBins * EN.binMs, ...
    strjoin(cellfun(@(x) sprintf('%s %d', x, MM.(x).(rowValues{2}).K), areas, 'UniformOutput', false), ', '), ...
    refM.scale));

[~, tag] = fileparts(enFile);
scaleTag = '';
if strcmp(refM.scale, 'late'), scaleTag = '_latescale'; end
outPng = fullfile(outDir, [strrep(tag, 'en_timeresolved', 'summary') fileTag scaleTag '.png']);
print(fig, outPng, '-dpng', '-r130');
close(fig);
fprintf('Saved %s\n', outPng);
end

function styleAx(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 9);
end
