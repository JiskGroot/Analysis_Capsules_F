%% Plot_AFA_QuartetDistribution.m
% Overlaid distribution of regression data points per unit for x_deg=20 and x_deg=30,
% shown separately per monkey (Nilson / Figaro).

cfg    = config();
cfgF   = config_figaro();
outDir = fullfile(cfg.resultsRoot, 'results', 'results_att_field');

monkeys = {'N', 'F'};
xDegs   = [20, 30];
colors  = {[0.35 0.65 0.95], [0.95 0.50 0.15]};

%% Collect data
nKept = struct();
for m = 1:2
    mk = monkeys{m};
    for k = 1:2
        f = fullfile(outDir, sprintf('afa_regression_aic_%s_%ddeg.mat', mk, xDegs(k)));
        assert(exist(f, 'file') == 2, 'Missing %s', f);
        S = load(f, 'RESULTS');
        vals = 2 * [S.RESULTS.nKept]';
        nKept.(mk)(k,:) = {vals};
        fprintf('Monkey %s, x_deg=%d: %d units  median=%d  mean=%.1f  range=[%d,%d]\n', ...
            mk, xDegs(k), numel(vals), median(vals), mean(vals), min(vals), max(vals));
    end
end

%% Figure: 1 row x 2 cols (one panel per monkey)
monkeyLabels = {'Nilson', 'Figaro'};
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 12 4.5]);
tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

for m = 1:2
    mk   = monkeys{m};
    ax   = nexttile(tl);
    hold(ax, 'on');

    allVals = vertcat(nKept.(mk){:});
    edges   = 0 : 2 : max(allVals) + 2;

    for k = 1:2
        vals = nKept.(mk){k};
        histogram(ax, vals, edges, ...
            'FaceColor', colors{k}, 'EdgeColor', 'w', 'LineWidth', 0.8, ...
            'FaceAlpha', 0.65, 'DisplayName', sprintf('\\pm%d°  (n=%d, med=%d)', ...
            xDegs(k), numel(vals), round(median(vals))));
        xline(ax, median(vals), '--', 'Color', colors{k}*0.75, 'LineWidth', 1.6, ...
            'HandleVisibility', 'off');
    end

    legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', 9);
    xlabel(ax, 'Regression data points per unit', 'FontSize', 11);
    ylabel(ax, 'Number of units', 'FontSize', 11);
    title(ax, monkeyLabels{m}, 'FontSize', 12, 'FontWeight', 'bold');
    box(ax, 'off');
    xlim(ax, [0, max(edges)]);
    hold(ax, 'off');
end

sgtitle(fig, 'Regression data points per unit entering the attentional-field analysis', ...
    'FontSize', 12, 'FontWeight', 'bold');

%% Save
outPNG = fullfile(outDir, 'AFA_QuartetDistribution_comparison.png');
drawnow;
print(fig, outPNG, '-dpng', '-r150');
fprintf('Saved: %s\n', outPNG);
