%% it_rf_size_ecc_N.m
% Monkey N: RF size against RF eccentricity for every channel (THINGS fits),
% the standard way to compare RF size between areas: RF size grows with
% eccentricity in every area, so arrays at the same stage should share one
% line and later stages lie above it.
%   left : all channels, V1 (arrays 1-8) grey, arrays 9-16 coloured as in the
%          photo / Blackrock sheet; lines = linear fits for V1 and for the
%          V4 pool (arrays 9-12); big markers = array medians
%   right: the same as a ratio: each channel's RF size divided by the V4-pool
%          fit at its eccentricity (1x = V4-like)
% Selection as in analyses/exploratory/RFs.m (finite, widths > 0, |x|,|y| <= 200 px).
% px -> deg at 28.9 px/deg (THINGS session).
% SRC = 'sn': Maureen's sparse-noise RFs (load_rf_N.m; size = FWHM; fit r^2 >= RS_MIN).
% Output: results/dataset_pooling/it_profile/it_rf_size_ecc_N<tag>.png / .pdf

if ~exist('PPD', 'var'), PPD = 28.9; end
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
FIG = [ROOT 'results\dataset_pooling\it_profile'];
REG = {'V1/V2','V1/V2','V1','V1','V1','V1','V1','V1','IT/V4','IT/V4','V4','IT/V4','IT','IT','IT','IT'};
COL = containers.Map({'V4', 'IT/V4', 'IT'}, {[0.05 0.55 0.95], [0.10 0.70 0.25], [0.95 0.50 0.00]});
ACOL = containers.Map({'V4', 'IT'}, {[0.25 0.20 0.60], [0.65 0.10 0.15]});   % our analysis split
ANA = {'V4', 'V4', 'V4', 'V4', 'IT', 'IT', 'IT', 'IT'};
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');

if ~exist('SRC', 'var'), SRC = 'things'; end                      % 'things' | 'sn' (Maureen's sparse noise)
if ~exist('RS_MIN', 'var'), RS_MIN = 0.5; end
RF = load_rf_N(SRC, 'PPD', PPD, 'RS_MIN', RS_MIN);
keep = RF.keep; ecc = abs(RF.c); sz = RF.sz;
arr = ceil((1:1024)' / 64);
XMAX = 7; if strcmpi(SRC, 'sn'), XMAX = 12; end
v1 = keep & arr <= 8; v4 = keep & arr >= 9 & arr <= 12;
b1 = [ones(sum(v1), 1) ecc(v1)] \ sz(v1); b4 = [ones(sum(v4), 1) ecc(v4)] \ sz(v4);
fprintf('V1 fit: size = %.2f + %.2f * ecc (n %d); V4 pool fit: size = %.2f + %.2f * ecc (n %d)\n', b1, sum(v1), b4, sum(v4));
ratio = sz ./ (b4(1) + b4(2) * ecc);

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 18 8.6], 'Visible', 'off');
% left: size vs eccentricity
ax = axes(fig, 'Units', 'centimeters', 'Position', [1.5 1.7 7.4 6.0]); hold(ax, 'on');
scatter(ax, ecc(v1), sz(v1), 5, [0.6 0.6 0.6], 'filled', 'MarkerFaceAlpha', 0.35, 'DisplayName', 'V1 (A1-8)');
ex = linspace(0, XMAX, 50);
plot(ax, ex, b1(1) + b1(2) * ex, '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 1, 'HandleVisibility', 'off');
plot(ax, ex, b4(1) + b4(2) * ex, '--', 'Color', [0.05 0.40 0.75], 'LineWidth', 1, 'HandleVisibility', 'off');
for a = 9:16
    s = keep & arr == a; cc = COL(REG{a});
    scatter(ax, ecc(s), sz(s), 7, cc, 'filled', 'MarkerFaceAlpha', 0.4, 'HandleVisibility', 'off');
end
for a = 9:16
    s = keep & arr == a; cc = COL(REG{a});
    plot(ax, median(ecc(s)), median(sz(s)), 'o', 'MarkerFaceColor', cc, 'MarkerEdgeColor', ACOL(ANA{a - 8}), 'MarkerSize', 8, 'LineWidth', 2, 'HandleVisibility', 'off');
    text(ax, median(ecc(s)) + 0.2, median(sz(s)) + 0.35, sprintf('A%d', a), 'FontSize', 7, 'FontWeight', 'bold', 'Color', cc * 0.75);
end
text(ax, XMAX - 0.1, b1(1) + b1(2) * (XMAX - 0.1), 'V1 fit', 'FontSize', 6, 'Color', [0.4 0.4 0.4], 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
text(ax, XMAX - 0.05, b4(1) + b4(2) * (XMAX - 0.05) - 0.4, 'V4-pool fit (A9-12)', 'FontSize', 6, 'Color', [0.05 0.40 0.75], 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
set(ax, 'FontSize', 7, 'TickDir', 'out', 'Box', 'off', 'XLim', [0 XMAX], 'YLim', [0 max(18, ceil(prctile(sz(keep & arr >= 9), 99)))]);
xlabel(ax, 'RF eccentricity (deg)'); ylabel(ax, 'RF size (deg)');
title(ax, 'RF size vs eccentricity (dots = channels, circles = array medians)', 'FontSize', 7, 'FontWeight', 'bold');
text(ax, 0.02, 0.98, {'fill = Blackrock sheet (blue V4, green IT/V4, orange IT)', '\color[rgb]{0.25 0.20 0.60}edge indigo = analysis V4\color{black}, \color[rgb]{0.65 0.10 0.15}edge red = analysis IT'}, 'Units', 'normalized', 'FontSize', 5.8, 'VerticalAlignment', 'top');
text(ax, -0.15, 1.07, 'A', 'Units', 'normalized', 'FontSize', 11, 'FontWeight', 'bold');
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [0.3 0.0 17.5 0.45], 'EdgeColor', 'none', 'FontSize', 6, 'String', ['RFs: ' RF.label], 'Color', [0.35 0.35 0.35]);

% right: ratio to V4 at the same eccentricity
ax = axes(fig, 'Units', 'centimeters', 'Position', [10.6 2.0 7.0 5.7]); hold(ax, 'on'); rng(1);
yline(ax, 1, ':', 'Color', [0.5 0.5 0.5]);
for j = 1:8
    a = 8 + j; s = keep & arr == a; cc = COL(REG{a});
    scatter(ax, j + (rand(sum(s), 1) - 0.5) * 0.4, ratio(s), 6, cc, 'filled', 'MarkerFaceAlpha', 0.35);
    plot(ax, [j - 0.3 j + 0.3], [1 1] * median(ratio(s)), '-', 'Color', cc * 0.65, 'LineWidth', 2);
    text(ax, j, median(ratio(s)) * 1.25, sprintf('%.1f×', median(ratio(s))), 'FontSize', 6, 'HorizontalAlignment', 'center', 'Color', cc * 0.6);
end
set(ax, 'FontSize', 7, 'TickDir', 'out', 'Box', 'off', 'XTick', 1:8, 'XTickLabel', "A" + string(9:16), 'XLim', [0.4 8.6], ...
    'YScale', 'log', 'YTick', [0.25 0.5 1 2 4 8], 'YTickLabel', {'¼×', '½×', '1×', '2×', '4×', '8×'}, 'YLim', [0.2 8]);
xline(ax, 4.5, ':', 'Color', [0.6 0.6 0.6]);
yb = 0.2 / 1.7;
plot(ax, [0.7 4.3], [yb yb], '-', 'Color', ACOL('V4'), 'LineWidth', 2.5, 'Clipping', 'off');
plot(ax, [4.7 8.3], [yb yb], '-', 'Color', ACOL('IT'), 'LineWidth', 2.5, 'Clipping', 'off');
text(ax, 2.5, yb, 'analysis V4', 'FontSize', 6, 'FontWeight', 'bold', 'Color', ACOL('V4'), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
text(ax, 6.5, yb, 'analysis IT', 'FontSize', 6, 'FontWeight', 'bold', 'Color', ACOL('IT'), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
ylabel(ax, 'RF size / V4 size at same eccentricity');
title(ax, 'Size relative to the V4-pool fit (bar = median)', 'FontSize', 7, 'FontWeight', 'bold');
text(ax, -0.17, 1.07, 'B', 'Units', 'normalized', 'FontSize', 11, 'FontWeight', 'bold');
exportgraphics(fig, fullfile(FIG, ['it_rf_size_ecc_N' RF.tag '.png']), 'Resolution', 300);
exportgraphics(fig, fullfile(FIG, ['it_rf_size_ecc_N' RF.tag '.pdf']), 'ContentType', 'vector');
close(fig);
for a = 9:16, s = keep & arr == a; fprintf('A%d: median ratio to V4 fit %.2f\n', a, median(ratio(s))); end
