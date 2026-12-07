%% gAB_areas_tc.m
% Time course of the attentional modulation in V1, V4 and IT, per monkey.
%   V1, V4: within-object modulation pooled over pools A + B (gAB_movie.m
%           outputs: RF on one animal only, that animal target - not target)
%   IT:     no RF positions; response with the object at the targeted V1 RF
%           attended minus the other attended, pool A (gA_areas.m)
% Each curve: mean over sites +- s.e.m. Right panel: each curve divided by
% its own 400-500 ms level, to compare timing.
% Output: results/dataset_pooling/gAB/gAB_areas_tc.png

OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
FIG = fullfile(OUT, 'gAB');
A = load(fullfile(OUT, 'gA', 'gA_areas.mat'), 'RES');
COL = [0.15 0.55 0.30; 0.20 0.45 0.80; 0.80 0.35 0.15];
NAMES = {'V1 (on object)', 'V4 (on object)', 'IT (no RF map)'};
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 17 10], 'Visible', 'off', ...
    'DefaultAxesFontName', 'Arial', 'DefaultAxesFontSize', 7, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
MK = 'NF';
for mi = 1:2
    M = MK(mi);
    V1 = load(fullfile(FIG, sprintf('gAB_%s.mat', M))); V4 = load(fullfile(FIG, sprintf('gAB_V4_%s.mat', M)));
    IT = A.RES.([M '_IT']);
    T = {V1.tbin, V4.tbin, IT.tbin}; Y = {V1.tcm, V4.tcm, IT.tc(end, :)}; E = {V1.tcse, V4.tcse, IT.tcse(end, :)};
    for p = 1:2
        ax = subplot(2, 2, (mi - 1) * 2 + p); hold(ax, 'on');
        for a = 1:3
            t = T{a}; y = Y{a}; e = E{a};
            if p == 2, sc = mean(y(t >= 400 & t <= 500)); y = y / sc; e = e / sc; end
            fill(ax, [t fliplr(t)], [y + e fliplr(y - e)], COL(a, :), 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            plot(ax, t, y, 'Color', COL(a, :), 'LineWidth', 1.4, 'DisplayName', NAMES{a});
        end
        yline(ax, 0, 'Color', [.7 .7 .7], 'HandleVisibility', 'off'); xline(ax, 0, ':', 'HandleVisibility', 'off');
        set(ax, 'XLim', [-100 500]);
        if p == 1, ylabel(ax, sprintf('Monkey %s: target - not target', M)); title(ax, 'Modulation', 'FontWeight', 'normal');
        else, ylabel(ax, 'Relative to 400-500 ms'); title(ax, 'Scaled to the late level', 'FontWeight', 'normal'); set(ax, 'YLim', [-0.3 1.3]); end
        if mi == 2, xlabel(ax, 'Time (ms)'); end
        if mi == 1 && p == 1, legend(ax, 'Location', 'northwest', 'Box', 'off', 'FontSize', 6.5); end
    end
end
exportgraphics(fig, fullfile(FIG, 'gAB_areas_tc.png'), 'Resolution', 250); close(fig);
