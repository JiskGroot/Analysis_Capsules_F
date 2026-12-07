%% fig4b_grid_compare.m
% Grid maps, Paolo's version next to the corrected variants, all in Paolo's
% convention (monkey attended - crocodile attended, 200-500 ms).
% Rows: monkeys N, F. Columns:
%   1 Paolo (October rebuild): targeted array, SNR_day >= 5, designed RF positions, interpolated
%   2 Paolo's selection (targeted array, SNR_day >= 5) at the RF fitted on the early response (F only)
%   3 all localised arrays, all channels at their array's fitted RF, SNR_day >= 5
%   4 all localised arrays, all channels, SNR as for the curve-tracing data
% Panel text: attended - unattended on each animal (site means, 95% CI).
% Output: results/fig4/grid_field/fig4b_grid_compare.png

R4 = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4';
OUT_DIR = fullfile(R4, 'grid_field');
CODE_DIR = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\';
cm = load([CODE_DIR 'cmap_3d.mat']);
CLIM = 0.08; MK = 'NF';
V = {'', '_paoloF', '_array_day5', '_array'};
TT = {'Paolo (designed RF, targeted array, SNR \geq 5)', 'Same selection, RF fitted on early response', ...
      'All arrays, all channels, SNR \geq 5', 'All arrays, all channels, lines SNR'};
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 34 10], 'DefaultAxesFontName', 'Arial', ...
    'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', 7, 'DefaultTextFontSize', 7);
for m = 1:2
    M = MK(m);
    for j = 1:4
        ax = axes(fig, 'Units', 'centimeters', 'Position', [0.3 + (j - 1) * 8.4, 10 - m * 4.8, 8.1, 3.6]); hold(ax, 'on');
        axis(ax, 'off');
        if j == 1
            img = imread(fullfile(R4, sprintf('fig4b_grid_map_%s.png', M)));
            image(ax, img); set(ax, 'YDir', 'reverse', 'DataAspectRatio', [1 1 1]); axis(ax, 'tight', 'off');
            txt = sprintf('Monkey %s: %s', M, TT{j});
        else
            f = fullfile(OUT_DIR, sprintf('grid_field%s.mat', V{j}));
            if ~isfile(f) || (j == 2 && M == 'N')
                text(ax, 0.5, 0.5, 'targeted array not localisable', 'Units', 'normalized', 'HorizontalAlignment', 'center');
                txt = sprintf('Monkey %s: %s', M, TT{j});
            else
                D = load(f);
                Z = real(D.MAPREC.(M)); A = min(1, real(D.WT.(M)) / D.MIN_W);
                idx = round(rescale(min(max(Z, -CLIM), CLIM), 1, size(cm.cmap_3d, 1), 'InputMin', -CLIM, 'InputMax', CLIM));
                image(ax, D.xv, D.yv, ind2rgb(idx, cm.cmap_3d), 'AlphaData', A);
                plot(ax, real(D.Pw([1:end 1])), imag(D.Pw([1:end 1])), 'Color', [46 184 84] / 255 * 0.8, 'LineWidth', 1);
                plot(ax, real(D.Smain([1:end 1])), imag(D.Smain([1:end 1])), 'Color', [140 71 184] / 255, 'LineWidth', 1);
                set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'XLim', D.xv([1 end]), 'YLim', D.yv([1 end]));
                Rr = D.RES.(M);
                txt = sprintf('Monkey %s: %s\nn = %d sites; att - unatt: monkey %+.3f [%+.3f %+.3f], crocodile %+.3f [%+.3f %+.3f]', ...
                    M, TT{j}, Rr.nSite, Rr.regMean(1), Rr.ci(1, :), Rr.regMean(2), Rr.ci(2, :));
            end
        end
        text(ax, 0, 1.02, txt, 'Units', 'normalized', 'VerticalAlignment', 'bottom', 'FontSize', 6.5);
    end
end
annotation(fig, 'textbox', [0.01 0 0.98 0.05], 'EdgeColor', 'none', 'FontSize', 6.5, 'String', ...
    ['All maps: monkey attended - crocodile attended, 200-500 ms (green: higher with the monkey attended; ' ...
     'purple: higher with the crocodile attended), colour scale \pm' num2str(CLIM) '. Columns 2-4: kernel maps at the RF positions ' ...
     'fitted on the early visual response; column 1: Paolo''s interpolation over the designed grid positions (scale \pm0.1).']);
exportgraphics(fig, fullfile(OUT_DIR, 'fig4b_grid_compare.png'), 'Resolution', 200);
