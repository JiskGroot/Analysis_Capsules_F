% err_figures.m
% Error-trial figure: rows = datasets available (N/F x lines/thick2), columns
% = V1/V4/IT signed score time courses (correct vs error) + a window summary.
% Output: results_thick/joint_analyses/err_fig.pdf/.png

here = fileparts(mfilename('fullpath'));
outDir = fullfile(here, '..', '..', '..', '..', 'results_thick', 'joint_analyses');
sets = {'N', 'lines'; 'N', 'thick2'; 'F', 'lines'; 'F', 'thick2'};
have = cellfun(@(m, d) isfile(fullfile(outDir, sprintf('err_results_%s_%s.mat', m, d))), sets(:, 1), sets(:, 2));
sets = sets(have, :);

cCor = [0.32 0.32 0.31];  cErr = [0.922 0.408 0.204];  ink = cCor;  grid = [0.85 0.85 0.85];
mname = struct('N', 'Nilson', 'F', 'Figaro');
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 30 6.5 * size(sets, 1) + 2], 'Visible', 'off');
tl = tiledlayout(fig, size(sets, 1), 4, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'Attentional modulation on error trials (score > 0: favours the cued object; < 0: favours the chosen distractor)', 'FontSize', 10);

for si = 1:size(sets, 1)
    R = load(fullfile(outDir, sprintf('err_results_%s_%s.mat', sets{si, 1}, sets{si, 2})));
    t = R.tC;  keep = t > -100;
    for ai = 1:3
        E = R.RES(ai);
        ax = nexttile(tl);  hold(ax, 'on');
        yline(ax, 0, 'Color', grid, 'HandleVisibility', 'off');
        band(ax, t(keep), E.mcCI(keep, :), cCor);  band(ax, t(keep), E.meCI(keep, :), cErr);
        plot(ax, t(keep), movmean(E.mc(keep), 3), 'Color', cCor, 'LineWidth', 1.5, 'DisplayName', 'correct (stimulus-matched)');
        plot(ax, t(keep), movmean(E.me(keep), 3), 'Color', cErr, 'LineWidth', 1.5, 'DisplayName', sprintf('error (n = %d)', size(E.scoreErr, 1)));
        yl = ylim(ax);
        s = E.sigDiff & keep;
        plot(ax, t(s), repmat(yl(1) + 0.04 * diff(yl), sum(s), 1), 's', 'Color', ink, 'MarkerFaceColor', ink, 'MarkerSize', 2.5, ...
            'HandleVisibility', 'off');
        xlim(ax, [-100 500]);  xlabel(ax, 'time re stim (ms)');
        if ai == 1
            ylabel(ax, {sprintf('%s %s', mname.(sets{si, 1}), sets{si, 2}), 'signed score (norm.)'});
            if si == 1, legend(ax, 'Box', 'off', 'Location', 'northwest', 'FontSize', 7); end
        end
        title(ax, sprintf('%s (%d sites)', E.area, E.nSites), 'FontWeight', 'normal', 'FontSize', 8);
        style(ax, ink);
    end
    % late-window means: correct (grey) vs error (orange), bootstrap 95% CI
    ax = nexttile(tl);  hold(ax, 'on');
    yline(ax, 0, 'Color', grid);
    for ai = 1:3
        w = R.RES(ai).win.late;
        errorbar(ax, ai - 0.12, w.cor, w.cor - w.corCI(1), w.corCI(2) - w.cor, 'o', 'Color', cCor, ...
            'MarkerFaceColor', cCor, 'MarkerSize', 4, 'CapSize', 0, 'LineWidth', 1);
        errorbar(ax, ai + 0.12, w.err, w.err - w.errCI(1), w.errCI(2) - w.err, 'o', 'Color', cErr, ...
            'MarkerFaceColor', cErr, 'MarkerSize', 4, 'CapSize', 0, 'LineWidth', 1);
        text(ax, ai, w.corCI(2), sprintf('P=%.3f', w.diffP), 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', 'FontSize', 6, 'Color', ink);
    end
    set(ax, 'XTick', 1:3, 'XTickLabel', {'V1', 'V4', 'IT'});  xlim(ax, [0.5 3.5]);
    ylabel(ax, sprintf('score %d-%d ms', R.LATE_WIN));
    title(ax, 'late window: correct vs error (P: label permutation)', 'FontWeight', 'normal', 'FontSize', 7);
    style(ax, ink);
end
fo = fullfile(outDir, 'err_fig');
exportgraphics(fig, [fo '.png'], 'Resolution', 200);
print(fig, [fo '.pdf'], '-dpdf', '-vector', '-bestfit');
fprintf('Saved %s.pdf/.png\n', fo);

function band(ax, t, ci, c)
fill(ax, [t; flipud(t)], [movmean(ci(:, 1), 3); flipud(movmean(ci(:, 2), 3))], c, 'FaceAlpha', 0.15, ...
    'EdgeColor', 'none', 'HandleVisibility', 'off');
end

function style(ax, ink)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'FontName', 'Arial', 'XColor', ink, 'YColor', ink);
end
