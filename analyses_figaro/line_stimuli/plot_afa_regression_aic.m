function plot_afa_regression_aic(resultsDir, deg, figDir)
% plot_afa_regression_aic  Summary plots for the attentional-field regression AIC analysis.
%   requiers attentional_field_analysis_ (*F/N)
%   plot_afa_regression_aic(resultsDir, deg, figDir)
%
%   deg    : x_deg filter used when saving .mat files (default 30)
%   figDir : directory to save PNG figures (default resultsDir)

if nargin < 2 || isempty(deg),    deg    = 30;         end
if nargin < 3 || isempty(figDir), figDir = resultsDir; end

fileN = fullfile(resultsDir, sprintf('afa_regression_aic_N_%ddeg.mat', deg));
fileF = fullfile(resultsDir, sprintf('afa_regression_aic_F_%ddeg.mat', deg));

hasN = exist(fileN, 'file') == 2;
hasF = exist(fileF, 'file') == 2;
assert(hasN || hasF, 'No result files found in:\n  %s\n(deg=%d)', resultsDir, deg);

RN = []; RF = [];
if hasN, RN = load(fileN, 'RESULTS').RESULTS; fprintf('Loaded N: %d units\n', numel(RN)); end
if hasF, RF = load(fileF, 'RESULTS').RESULTS; fprintf('Loaded F: %d units\n', numel(RF)); end

colN = [0.18 0.47 0.71];
colF = [0.85 0.33 0.10];
colM = [0.49 0.18 0.56];

if hasN, save_fig(plot_monkey_summary(RN, 'Nilson', colN), figDir, sprintf('fig_afa_aic_AFA_Regression_AIC___Nilson_%ddeg', deg)); end
if hasF, save_fig(plot_merged_summary_single(RF, 'Figaro', colF), figDir, sprintf('fig_afa_aic_AFA_Regression_AIC___Figaro_%ddeg', deg)); end
if hasN && hasF, save_fig(plot_merged_summary(RN, RF, colN, colF, colM), figDir, sprintf('fig_afa_aic_AFA_Regression_AIC___Merged_%ddeg', deg)); end

if hasN, save_fig(plot_split_summary(RN,       'Nilson',          colN), figDir, sprintf('fig_afa_aic_AFA_Regression_AIC___Split___Nilson_%ddeg', deg)); end
if hasF, save_fig(plot_split_summary(RF,       'Figaro',          colF), figDir, sprintf('fig_afa_aic_AFA_Regression_AIC___Split___Figaro_%ddeg', deg)); end
if hasN && hasF, save_fig(plot_split_summary([RN RF], 'Nilson + Figaro', colM), figDir, sprintf('fig_afa_aic_AFA_Regression_AIC___Split___Nilson___Figaro_%ddeg', deg)); end

end

function save_fig(fig, figDir, name)
if isempty(fig) || ~isvalid(fig), return; end
drawnow;
print(fig, fullfile(figDir, [name '.png']), '-dpng', '-r150');
fprintf('Saved: %s\n', fullfile(figDir, [name '.png']));
end

% =========================================================================
function fig = plot_merged_summary_single(RESULTS, monkeyName, col)
fig = plot_monkey_summary(RESULTS, monkeyName, col);
end

% =========================================================================
function fig = plot_monkey_summary(RESULTS, monkeyName, col)

sb    = logical([RESULTS.separateBetter]);
n     = numel(RESULTS);
nSep  = sum(sb);
nComb = n - nSep;

colBlue = [0.35 0.65 0.95];
colRed  = [0.88 0.20 0.18];
colComb = [0.10 0.10 0.10];

[xf, yLims] = prep_plot_data(RESULTS);
[xT_all, yTc_all, xA_all, yAc_all] = get_scatter_data(RESULTS);
slopes_t = [RESULTS.slope_t]; ints_t = [RESULTS.intercept_t];
slopes_a = [RESULTS.slope_a]; ints_a = [RESULTS.intercept_a];
slopes_c = [RESULTS.slope_c]; ints_c = [RESULTS.intercept_c];

fig = figure('Color', 'w', 'NumberTitle', 'off', ...
    'Name', sprintf('AFA Regression AIC — %s', monkeyName), ...
    'Position', [50 80 1700 430]);

ax1 = subplot(1, 4, 1, 'Parent', fig);
draw_bar_panel(ax1, nSep, nComb, n, col, monkeyName);

ax2 = subplot(1, 4, 2, 'Parent', fig);
draw_condition_panel(ax2, xf, slopes_t, ints_t, xT_all, yTc_all, colBlue, 'Toward preferred', yLims);

ax3 = subplot(1, 4, 3, 'Parent', fig);
draw_condition_panel(ax3, xf, slopes_a, ints_a, xA_all, yAc_all, colRed, 'Away from preferred', yLims);

ax4 = subplot(1, 4, 4, 'Parent', fig);
draw_combined_panel(ax4, xf, slopes_t, ints_t, slopes_a, ints_a, slopes_c, ints_c, ...
    xT_all, yTc_all, xA_all, yAc_all, colBlue, colRed, colComb, yLims);

sgtitle(fig, sprintf('Attentional field — regression AIC — %s', monkeyName), ...
    'FontSize', 12, 'FontWeight', 'bold');
end

% =========================================================================
function fig = plot_merged_summary(RN, RF, colN, colF, colM)

nN   = numel(RN); nF = numel(RF);
sb_N = logical([RN.separateBetter]);
sb_F = logical([RF.separateBetter]);

colBlue = [0.35 0.65 0.95];
colRed  = [0.88 0.20 0.18];
colComb = [0.10 0.10 0.10];

RALL = [RN, RF];
[xf, yLims] = prep_plot_data(RALL);
[xT_all, yTc_all, xA_all, yAc_all] = get_scatter_data(RALL);
slopes_t = [RALL.slope_t]; ints_t = [RALL.intercept_t];
slopes_a = [RALL.slope_a]; ints_a = [RALL.intercept_a];
slopes_c = [RALL.slope_c]; ints_c = [RALL.intercept_c];

fig = figure('Color', 'w', 'NumberTitle', 'off', ...
    'Name', 'AFA Regression AIC — Merged', 'Position', [80 80 1700 430]);

ax1 = subplot(1, 4, 1, 'Parent', fig);
counts = [sum(sb_N) sum(~sb_N); sum(sb_F) sum(~sb_F)];
hb = bar(ax1, counts, 'grouped', 'BarWidth', 0.7);
hb(1).FaceColor = colN;              hb(1).EdgeColor = 'none';
hb(2).FaceColor = [0.78 0.78 0.78]; hb(2).EdgeColor = 'none';
set(ax1, 'XTick', [1 2], 'XTickLabel', {'Nilson', 'Figaro'});
ylabel(ax1, 'Number of units');
legend(ax1, {'Separate better', 'Combined better'}, ...
    'Location', 'northeast', 'Box', 'off', 'FontSize', 8);
title(ax1, sprintf('AIC model winner  (N=%d, F=%d)', nN, nF), ...
    'FontSize', 10, 'FontWeight', 'bold');
yTop = max(counts(:)) * 1.18;
ylim(ax1, [0 yTop]); box(ax1, 'off');
nPerMonkey = [nN nF];
for k = 1:2
    text(ax1, hb(1).XEndPoints(k), counts(k,1) + yTop*0.02, ...
        sprintf('%.0f%%', 100*counts(k,1)/nPerMonkey(k)), ...
        'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', colN);
    text(ax1, hb(2).XEndPoints(k), counts(k,2) + yTop*0.02, ...
        sprintf('%.0f%%', 100*counts(k,2)/nPerMonkey(k)), ...
        'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', [0.4 0.4 0.4]);
end

ax2 = subplot(1, 4, 2, 'Parent', fig);
draw_condition_panel(ax2, xf, slopes_t, ints_t, xT_all, yTc_all, colBlue, 'Toward preferred', yLims);

ax3 = subplot(1, 4, 3, 'Parent', fig);
draw_condition_panel(ax3, xf, slopes_a, ints_a, xA_all, yAc_all, colRed, 'Away from preferred', yLims);

ax4 = subplot(1, 4, 4, 'Parent', fig);
draw_combined_panel(ax4, xf, slopes_t, ints_t, slopes_a, ints_a, slopes_c, ints_c, ...
    xT_all, yTc_all, xA_all, yAc_all, colBlue, colRed, colComb, yLims);

sgtitle(fig, 'Attentional field — regression AIC — Nilson + Figaro', ...
    'FontSize', 12, 'FontWeight', 'bold');
end

% =========================================================================
function fig = plot_split_summary(RESULTS, label, col)

sb  = logical([RESULTS.separateBetter]);
R_s = RESULTS(sb);
R_c = RESULTS(~sb);

fig = [];
if isempty(R_s) || isempty(R_c)
    fprintf('Split figure skipped for %s: one group is empty.\n', label);
    return;
end

colBlue = [0.35 0.65 0.95];
colRed  = [0.88 0.20 0.18];
colComb = [0.10 0.10 0.10];

[xf, yLims] = prep_plot_data(RESULTS);   % shared axes from full population

rowGroups  = {R_s, R_c};
rowHeaders = {sprintf('Separate better  (n = %d)', numel(R_s)), ...
              sprintf('Combined better  (n = %d)', numel(R_c))};

fig = figure('Color', 'w', 'NumberTitle', 'off', ...
    'Name', sprintf('AFA Regression AIC — Split — %s', label), ...
    'Position', [50 50 1300 680]);

for row = 1:2
    R = rowGroups{row};
    [xT_r, yTc_r, xA_r, yAc_r] = get_scatter_data(R);
    slopes_t = [R.slope_t]; ints_t = [R.intercept_t];
    slopes_a = [R.slope_a]; ints_a = [R.intercept_a];
    slopes_c = [R.slope_c]; ints_c = [R.intercept_c];

    ax1 = subplot(2, 3, (row-1)*3 + 1, 'Parent', fig);
    draw_condition_panel(ax1, xf, slopes_t, ints_t, xT_r, yTc_r, colBlue, 'Toward preferred', yLims);
    title(ax1, sprintf('Toward preferred\n%s', rowHeaders{row}), 'FontSize', 9, 'FontWeight', 'bold');

    ax2 = subplot(2, 3, (row-1)*3 + 2, 'Parent', fig);
    draw_condition_panel(ax2, xf, slopes_a, ints_a, xA_r, yAc_r, colRed, 'Away from preferred', yLims);
    title(ax2, sprintf('Away from preferred\n%s', rowHeaders{row}), 'FontSize', 9, 'FontWeight', 'bold');

    ax3 = subplot(2, 3, (row-1)*3 + 3, 'Parent', fig);
    draw_combined_panel(ax3, xf, slopes_t, ints_t, slopes_a, ints_a, slopes_c, ints_c, ...
        xT_r, yTc_r, xA_r, yAc_r, colBlue, colRed, colComb, yLims);
    title(ax3, sprintf('Combined\n%s', rowHeaders{row}), 'FontSize', 9, 'FontWeight', 'bold');
end

sgtitle(fig, sprintf('Attentional field — regression AIC split — %s', label), ...
    'FontSize', 12, 'FontWeight', 'bold');
end

% =========================================================================
function [xf, yLims] = prep_plot_data(RESULTS)
xAll = [];
for i = 1:numel(RESULTS)
    xAll = [xAll; RESULTS(i).xT(:); RESULTS(i).xA(:)];
end
xLo = prctile(xAll, 2);
xHi = prctile(xAll, 98);
xf  = linspace(xLo, xHi, 120)';

% y limits: regression line endpoints + centered scatter, robust percentiles
yVals = [];
for i = 1:numel(RESULTS)
    xe = [xf(1); xf(end)];
    yVals = [yVals; ...
        RESULTS(i).slope_t * xe + RESULTS(i).intercept_t; ...
        RESULTS(i).slope_a * xe + RESULTS(i).intercept_a; ...
        RESULTS(i).slope_c * xe + RESULTS(i).intercept_c];
end
[~, yTc, ~, yAc] = get_scatter_data(RESULTS);
yVals = [yVals; yTc; yAc];
yLo   = prctile(yVals, 5);
yHi   = prctile(yVals, 95);
pad   = (yHi - yLo) * 0.15;
yLims = [yLo - pad, yHi + pad];
end

% =========================================================================
function [xT_all, yTc_all, xA_all, yAc_all] = get_scatter_data(RESULTS)
% Pool positions and mean-center each unit's responses within condition.
xT_all = []; yTc_all = [];
xA_all = []; yAc_all = [];
for i = 1:numel(RESULTS)
    xT_all  = [xT_all;  RESULTS(i).xT(:)];
    yTc_all = [yTc_all; RESULTS(i).yT(:) - mean(RESULTS(i).yT, 'omitnan')];
    xA_all  = [xA_all;  RESULTS(i).xA(:)];
    yAc_all = [yAc_all; RESULTS(i).yA(:) - mean(RESULTS(i).yA, 'omitnan')];
end
end

% =========================================================================
function draw_bar_panel(ax, nSep, nComb, n, col, monkeyName)
hold(ax, 'on');
bar(ax, 1, nSep,  'FaceColor', col,              'EdgeColor', 'none', 'BarWidth', 0.5);
bar(ax, 2, nComb, 'FaceColor', [0.78 0.78 0.78], 'EdgeColor', 'none', 'BarWidth', 0.5);
yTop = max(nSep, nComb) * 1.22;
text(ax, 1, nSep  + yTop*0.03, sprintf('%d  (%.0f%%)', nSep,  100*nSep/n), ...
    'HorizontalAlignment', 'center', 'FontSize', 9, 'FontWeight', 'bold', 'Color', col);
text(ax, 2, nComb + yTop*0.03, sprintf('%d  (%.0f%%)', nComb, 100*nComb/n), ...
    'HorizontalAlignment', 'center', 'FontSize', 9, 'FontWeight', 'bold', 'Color', [0.4 0.4 0.4]);
hold(ax, 'off');
set(ax, 'XTick', [1 2], 'XTickLabel', {'Separate', 'Combined'});
ylabel(ax, 'Number of units');
xlabel(ax, 'Better AIC model');
title(ax, sprintf('%s  (n = %d units)', monkeyName, n), 'FontSize', 10, 'FontWeight', 'bold');
ylim(ax, [0 yTop]); box(ax, 'off');
end

% =========================================================================
function draw_condition_panel(ax, xf, slopes, ints, xData, yData, col, condLabel, yLims)
% Gray scatter = all data points mean-centered per unit; thin lines = per-unit fits;
% thick line = population mean ± SEM band.
n = numel(slopes);
hold(ax, 'on');
plot(ax, [xf(1) xf(end)], [0 0], ':', 'Color', [0.75 0.75 0.75], ...
    'LineWidth', 0.8, 'HandleVisibility', 'off');

scatter(ax, xData, yData, 10, [0.65 0.65 0.65], 'filled', ...
    'MarkerFaceAlpha', 0.25, 'HandleVisibility', 'off');

for i = 1:n
    yf_i = slopes(i) * xf + ints(i);
    plot(ax, xf, yf_i, '-', 'Color', [col, 0.15], 'LineWidth', 0.6, 'HandleVisibility', 'off');
end

draw_mean_regr(ax, xf, slopes, ints, col, 2.2, condLabel);
hold(ax, 'off');
xlabel(ax, 'Position along preferred axis  (pixels)');
ylabel(ax, 'Activity  (z-score, unit mean removed)');
title(ax, condLabel, 'FontSize', 10, 'FontWeight', 'bold');
legend(ax, 'Location', 'best', 'Box', 'off', 'FontSize', 8);
xlim(ax, [xf(1) xf(end)]);
ylim(ax, yLims);
box(ax, 'off');
end

% =========================================================================
function draw_combined_panel(ax, xf, slopes_t, ints_t, slopes_a, ints_a, slopes_c, ints_c, ...
    xT_all, yTc_all, xA_all, yAc_all, colBlue, colRed, colComb, yLims)
% Blue/red scatter = mean-centered toward/away data; thin lines = per-unit fits;
% thick black line = combined population mean ± SEM band.
n = numel(slopes_t);
hold(ax, 'on');
plot(ax, [xf(1) xf(end)], [0 0], ':', 'Color', [0.75 0.75 0.75], ...
    'LineWidth', 0.8, 'HandleVisibility', 'off');

scatter(ax, xT_all, yTc_all, 10, colBlue, 'filled', 'MarkerFaceAlpha', 0.2, 'HandleVisibility', 'off');
scatter(ax, xA_all, yAc_all, 10, colRed,  'filled', 'MarkerFaceAlpha', 0.2, 'HandleVisibility', 'off');

for i = 1:n
    plot(ax, xf, slopes_t(i)*xf + ints_t(i), '-', 'Color', [colBlue, 0.12], 'LineWidth', 0.6, 'HandleVisibility', 'off');
    plot(ax, xf, slopes_a(i)*xf + ints_a(i), '-', 'Color', [colRed,  0.12], 'LineWidth', 0.6, 'HandleVisibility', 'off');
end

plot(ax, nan, nan, '-', 'Color', colBlue, 'LineWidth', 1.2, 'DisplayName', 'Toward');
plot(ax, nan, nan, '-', 'Color', colRed,  'LineWidth', 1.2, 'DisplayName', 'Away');
draw_mean_regr(ax, xf, slopes_c, ints_c, colComb, 2.2, 'Combined fit');

hold(ax, 'off');
xlabel(ax, 'Position along preferred axis  (pixels)');
ylabel(ax, 'Activity  (z-score, unit mean removed)');
title(ax, 'Combined', 'FontSize', 10, 'FontWeight', 'bold');
legend(ax, 'Location', 'best', 'Box', 'off', 'FontSize', 8);
xlim(ax, [xf(1) xf(end)]);
ylim(ax, yLims);
box(ax, 'off');
end

% =========================================================================
function draw_mean_regr(ax, xf, slopes, ints, col, lw, lbl)
% Population mean regression line +/- 1 SEM band.
n  = numel(slopes);
if n < 2, return; end
ms = mean(slopes); ss = std(slopes) / sqrt(n);
mi = mean(ints);   si = std(ints)   / sqrt(n);
yf  = ms * xf + mi;
sem = sqrt((xf * ss).^2 + si^2);
patch(ax, [xf; flipud(xf)], [yf+sem; flipud(yf-sem)], col, ...
    'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(ax, xf, yf, '-', 'Color', col, 'LineWidth', lw, ...
    'DisplayName', sprintf('%s  (slope = %.4f \\pm %.4f)', lbl, ms, ss));
end
