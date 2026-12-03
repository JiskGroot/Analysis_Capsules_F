% dist_figures.m
% Figure for dist_compute.m. Set M = 'N'/'F'.
% Output: results_thick/joint_analyses/dist_fig_<M>.pdf/.png

if ~exist('M', 'var'), M = 'N'; end
here = fileparts(mfilename('fullpath'));
outDir = fullfile(here, '..', '..', '..', '..', 'results_thick', 'joint_analyses');
R = load(fullfile(outDir, sprintf('dist_results_%s.mat', M)));

cLines = hex2rgb('#eb6834');                                    % lines dataset
cTier  = [hex2rgb('#86b6ef'); hex2rgb('#3987e5'); hex2rgb('#104281')];  % thick2 thin -> thick
ink = [0.32 0.32 0.31];  grid = [0.85 0.85 0.85];
mname = struct('N', 'Nilson', 'F', 'Figaro');

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 26 21], 'Visible', 'off');
tl = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s: onset of T-D vs distance from the junction (lines + thick2)', mname.(M)), 'FontSize', 11);

for ai = 1:3
    E = R.RES(ai);  T = E.bins;  g = E.good;  f = E.fit;
    se = T.t0se;
    % refit the gamma = 0 and gamma = 1 models for plotting (dataset intercepts)
    [aPx, bPx] = refit(T(g, :), T.t0(g), se(g), 0, R.W_REF);
    [aGC, bGC] = refit(T(g, :), T.t0(g), se(g), 1, R.W_REF);

    for panel = 1:2
        ax = nexttile(tl);  hold(ax, 'on');
        if panel == 1, x = T.dpx; xl = 'distance from junction (px)'; else, x = T.gc; xl = 'distance (object widths)'; end
        for ds = 1:2
            ii = g & T.ds == ds;
            if ds == 1
                errorbar(ax, x(ii), T.t0(ii), se(ii), 'o', 'Color', cLines, 'MarkerSize', 5, 'LineWidth', 1, ...
                    'CapSize', 0, 'DisplayName', 'lines (per array width)');
            else
                for t = 1:3
                    jj = ii & T.grp == t;
                    errorbar(ax, x(jj), T.t0(jj), se(jj), 'o', 'Color', cTier(t, :), 'MarkerFaceColor', cTier(t, :), ...
                        'MarkerSize', 5, 'LineWidth', 1, 'CapSize', 0, 'DisplayName', sprintf('thick2 %s', ...
                        char(string(categorical(t, 1:3, {'thin', 'medium', 'thick'})))));
                end
            end
        end
        xx = linspace(0, max(x(g)) * 1.05, 50);
        for ds = 1:2
            if panel == 1, yy = aPx(ds) + bPx * xx; else, yy = aGC(ds) + bGC * R.W_REF * xx; end
            if ds == 1, c = cLines; else, c = cTier(2, :); end
            plot(ax, xx, yy, '-', 'Color', [c 0.6], 'LineWidth', 1.5, 'HandleVisibility', 'off');
        end
        xlabel(ax, xl);  ylabel(ax, sprintf('%s onset t0 (ms)', E.area));
        if panel == 1
            title(ax, sprintf('pixel model: AIC %.1f', f.aicPx), 'FontWeight', 'normal', 'FontSize', 8);
            if ai == 1, legend(ax, 'Box', 'off', 'Location', 'northwest', 'FontSize', 7); end
        else
            title(ax, sprintf('width (GC) model: AIC %.1f', f.aicGC), 'FontWeight', 'normal', 'FontSize', 8);
        end
        style(ax, ink);
    end

    % gamma profile
    ax = nexttile(tl);  hold(ax, 'on');
    n = sum(g);  aic = n * log(f.sseProfile / n) + 2 * 4;
    patch(ax, [E.gammaCI(1) E.gammaCI(2) E.gammaCI(2) E.gammaCI(1)], [min(aic) min(aic) max(aic) max(aic)], ...
        [0.9 0.9 0.9], 'EdgeColor', 'none');
    plot(ax, R.GAMMAS, aic, '-', 'Color', ink, 'LineWidth', 1.5);
    xline(ax, 0, ':', 'pixels', 'Color', ink, 'FontSize', 7, 'LabelVerticalAlignment', 'top');
    xline(ax, 1, ':', 'widths', 'Color', ink, 'FontSize', 7, 'LabelVerticalAlignment', 'top');
    plot(ax, f.gamma, min(aic), 'o', 'Color', ink, 'MarkerFaceColor', ink, 'MarkerSize', 5);
    xlabel(ax, '\gamma  (t0 = a + b \cdot d \cdot (40/w)^{\gamma})');  ylabel(ax, 'AIC');
    title(ax, sprintf('\\gamma = %.2f [%.2f %.2f]; \\DeltaAIC(px-GC) = %.1f [%.1f %.1f]', f.gamma, E.gammaCI, ...
        f.aicPx - f.aicGC, E.dAIC_CI), 'FontWeight', 'normal', 'FontSize', 7);
    style(ax, ink);
end

fo = fullfile(outDir, sprintf('dist_fig_%s', M));
exportgraphics(fig, [fo '.png'], 'Resolution', 200);
print(fig, [fo '.pdf'], '-dpdf', '-vector', '-bestfit');
fprintf('Saved %s.pdf/.png\n', fo);

function [a, b] = refit(T, t0, se, gamma, wref)
w = 1 ./ se.^2;  w = w / mean(w);
d = T.dpx .* (wref ./ T.w).^gamma;
beta = lscov([double(T.ds == 1), double(T.ds == 2), d], t0, w);
a = beta(1:2);  b = beta(3);
end

function c = hex2rgb(h)
h = char(h);  if h(1) == '#', h = h(2:end); end
c = [hex2dec(h(1:2)) hex2dec(h(3:4)) hex2dec(h(5:6))] / 255;
end

function style(ax, ink)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'FontName', 'Arial', 'XColor', ink, 'YColor', ink);
end
