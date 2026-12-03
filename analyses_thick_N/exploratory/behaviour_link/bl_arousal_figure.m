function bl_arousal_figure(outDir, DS, VAR)
% Figure for bl_arousal.m: per area (rows) the attention-independent visual
% response of the fastest and slowest 25% (a), their difference (b) and the
% window differences next to the late T-D difference of rt_q25_matched (c).
R0 = load(fullfile(outDir, sprintf('bl_arousal_%s_%s.mat', DS, VAR)));
cF = [0.922 0.408 0.204];  cS = [0.063 0.259 0.506];  ink = [0.32 0.32 0.31];  grid = [0.85 0.85 0.85];
t = R0.tC;  W = R0.WIN;  nW = numel(W);
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 26 18], 'Visible', 'off');
tl = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf(['Nilson %s, %s trials - arousal control: visual response averaged over target and distractor ' ...
    '(fast n=%d, median RT %.0f ms, %.0f%% antic.; slow n=%d, median %.0f ms)'], DS, VAR, R0.comp(1).n, R0.comp(1).medRT, ...
    100 * R0.comp(1).pAnt, R0.comp(2).n, R0.comp(2).medRT), 'FontSize', 9);
for ai = 1:3
    R = R0.RES(ai).R;
    % a: traces
    ax = nexttile(tl);  hold(ax, 'on');
    cols = {cF, cS};
    for g = 1:2
        lo = squeeze(R.CI_trace(1, :, g));  hi = squeeze(R.CI_trace(2, :, g));
        fill(ax, [t; flipud(t)], [lo(:); flipud(hi(:))], cols{g}, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        plot(ax, t, R.trace(:, g), '-', 'Color', cols{g}, 'LineWidth', 1.2);
    end
    xline(ax, 0, '-', 'Color', grid);
    ylabel(ax, sprintf('%s (n=%d sites)\nnormMUA re baseline', R.area, R.nSites));
    if ai == 1, title(ax, 'Visual response (T and D pooled)', 'FontWeight', 'normal'); legend(ax, {'', 'fastest 25%', '', 'slowest 25%'}, 'Box', 'off', 'Location', 'northeast'); end
    if ai == 3, xlabel(ax, 'Time from stimulus (ms)'); end
    xlim(ax, [-200 500]);  style(ax, ink);
    % b: difference
    ax = nexttile(tl);  hold(ax, 'on');
    d = R.dTrace(:) - R.nullMeanTrace(:);
    fill(ax, [t; flipud(t)], [R.CI_dTrace(1, :)' - R.nullMeanTrace(:); flipud(R.CI_dTrace(2, :)' - R.nullMeanTrace(:))], ink, ...
        'FaceAlpha', 0.15, 'EdgeColor', 'none');
    plot(ax, t, d, '-', 'Color', 'k', 'LineWidth', 1.2);
    sig = R.P_trace(:) < 0.05;  yy = min(ylim(ax));
    plot(ax, t(sig), yy * ones(nnz(sig), 1), 's', 'MarkerSize', 2.5, 'MarkerFaceColor', ink, 'MarkerEdgeColor', 'none');
    yline(ax, 0, '-', 'Color', grid);  xline(ax, 0, '-', 'Color', grid);
    if ai == 1, title(ax, 'Fast - slow (minus permutation-null mean)', 'FontWeight', 'normal'); end
    if ai == 3, xlabel(ax, 'Time from stimulus (ms)'); end
    xlim(ax, [-200 500]);  style(ax, ink);
    % c: windows
    ax = nexttile(tl);  hold(ax, 'on');
    vals = R.dWin - R.nullMeanWin;  ci = R.CI_win - R.nullMeanWin;
    lbl = arrayfun(@(j) sprintf('%s\n%d..%d', W(j).name, W(j).lim), 1:nW, 'UniformOutput', false);
    for j = 1:nW
        errorbar(ax, j, vals(j), vals(j) - ci(1, j), ci(2, j) - vals(j), 'o', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 4, 'CapSize', 0);
        text(ax, j, ci(2, j), sprintf('P=%.2f', R.P_win(j)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 6.5, 'Color', ink);
    end
    if ~isempty(R0.TD)
        errorbar(ax, nW + 1, R0.TD(ai).dLate, 0, 'd', 'Color', cF, 'MarkerFaceColor', cF, 'MarkerSize', 5, 'CapSize', 0);
        text(ax, nW + 1, R0.TD(ai).dLate, sprintf('  P=%.2f', R0.TD(ai).P), 'FontSize', 6.5, 'Color', cF);
        lbl{end + 1} = sprintf('T-D late\n(matched)');
    end
    yline(ax, 0, '-', 'Color', grid);
    set(ax, 'XTick', 1:numel(lbl), 'XTickLabel', lbl, 'TickLabelInterpreter', 'none');
    xlim(ax, [0.4 numel(lbl) + 0.6]);
    if ai == 1, title(ax, 'Fast - slow per window (95% CI)', 'FontWeight', 'normal'); end
    style(ax, ink);
end
base = fullfile(outDir, sprintf('bl_arousal_%s_%s', DS, VAR));
print(fig, [base '.pdf'], '-dpdf', '-painters', '-bestfit');
print(fig, [base '.png'], '-dpng', '-r200');
close(fig);
fprintf('Saved %s.pdf/.png\n', base);
end

function style(ax, ink)
set(ax, 'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off', 'XColor', ink, 'YColor', ink, 'LineWidth', 0.5);
end
