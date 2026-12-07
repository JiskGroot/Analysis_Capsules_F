function en_front_speed_plot(T, value, outPng)
%EN_FRONT_SPEED_PLOT Fraction of drawn points above the movie threshold over
% time, per distance band along the target arm (= when each part of the
% curve lights up in the movie). Rows: monkey x area; columns: window length.
% T from en_front_speed (rows of one value type are used).
T = T(strcmp(T.value, value), :);
keys = unique(strcat(T.monkey, '_', T.area), 'stable');
wins = unique(T.windowMs);
nR = numel(keys); nC = numel(wins);
fig = figure('Color', 'w', 'Visible', 'off', 'Position', [40 40 330 * nC 190 * nR]);
cm = parula(8);
for r = 1:nR
    for c = 1:nC
        i = find(strcmp(strcat(T.monkey, '_', T.area), keys{r}) & T.windowMs == wins(c), 1);
        if isempty(i), continue; end
        R = T.curves{i};
        ax = subplot(nR, nC, (r - 1) * nC + c); hold(ax, 'on');
        nb = size(R.vVis, 1);
        h = gobjects(nb, 1);
        for b = 1:nb
            if all(isnan(R.vVis(b, :))), continue; end
            h(b) = plot(ax, R.tt, R.vVis(b, :), '-', 'Color', cm(b, :), 'LineWidth', 1.3);
            if isfinite(R.tVis(b)), plot(ax, R.tVis(b), 0.25, 'o', 'Color', cm(b, :), 'MarkerFaceColor', cm(b, :), 'MarkerSize', 4); end
        end
        yline(ax, 0.25, ':', 'Color', [0.6 0.6 0.6]); xline(ax, 0, '-', 'Color', [0.8 0.8 0.8]);
        xlim(ax, [-100 450]); ylim(ax, [0 1]);
        set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7);
        title(ax, sprintf('%s, %d ms: visible slope %.1f ms/w, far-near %.0f ms', strrep(keys{r}, '_', ' '), ...
            wins(c), T.slopeVisible(i), T.farNearVisible(i)), 'FontSize', 7);
        if c == 1, ylabel(ax, 'Fraction visible'); end
        if r == nR, xlabel(ax, 'Window centre (ms)'); end
        if r == 1 && c == 1
            ok = isgraphics(h);
            lab = arrayfun(@(b) sprintf('%g-%g w', R.dc(b) - 1, R.dc(b) + 1), 1:nb, 'UniformOutput', false);
            legend(ax, h(ok), lab(ok), 'Location', 'northwest', 'Box', 'off', 'FontSize', 6);
        end
    end
end
sgtitle(fig, sprintf('Decoder movie (%s): when each distance band along the target arm lights up (fraction of points above threshold; dot = first frame >= 25%%)', value), ...
    'FontSize', 9, 'FontWeight', 'bold');
print(fig, outPng, '-dpng', '-r130');
close(fig);
end
