%% fig4b_grid_rfcheck.m
% RF-placement check for the grid maps: the early visual response
% (40-100 ms minus baseline, both attention conditions) drawn in the frame of
% the picture. With the RFs in the right place the map shows the animals.
% Columns: fitted frame (used), assumed frame without per-array shifts, and
% the assumed frame with the y axis inverted (control). Rows: monkeys N, F.
% Needs fig4b_grid_field.m outputs for FRAME = fitted / noshift / wrongsign.
% Output: results/fig4/grid_field/fig4b_grid_rfcheck.png

OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4\grid_field';
FILES = {'grid_field.mat', 'grid_field_noshift.mat', 'grid_field_wrongsign.mat'};
TITLES = {'RFs as used (fitted)', 'Before per-array shifts', 'y axis inverted (control)'};
MK = 'NF';
for j = 1:3, D(j) = load(fullfile(OUT_DIR, FILES{j}), 'MAPE', 'WT', 'xv', 'yv', 'Pw', 'Smain', 'MIN_W', 'RES'); end %#ok<SAGROW>
xl = D(1).xv([1 end]); yl = D(1).yv([1 end]);
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 24 10.5], 'DefaultAxesFontName', 'Arial', ...
    'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', 7, 'DefaultTextFontSize', 7);
for m = 1:2
    M = MK(m);
    hi = prctile(real(D(1).MAPE.(M)(:)), 98);
    for j = 1:3
        ax = axes(fig, 'Units', 'centimeters', 'Position', [0.3 + (j - 1) * 7.9, 10.5 - m * 5.0, 7.6, 4.2]); hold(ax, 'on');
        Z = real(D(j).MAPE.(M)); A = min(1, real(D(j).WT.(M)) / D(j).MIN_W);
        imagesc(ax, D(j).xv, D(j).yv, Z, 'AlphaData', A);
        colormap(ax, gray); clim(ax, [0 hi]);
        plot(ax, real(D(j).Pw([1:end 1])), imag(D(j).Pw([1:end 1])), 'Color', [46 184 84] / 255, 'LineWidth', 1);
        plot(ax, real(D(j).Smain([1:end 1])), imag(D(j).Smain([1:end 1])), 'Color', [160 90 210] / 255, 'LineWidth', 1);
        set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'XLim', xl, 'YLim', yl, 'Visible', 'off');
        text(ax, 0, 1.02, sprintf('Monkey %s: %s (%d sites)', M, TITLES{j}, D(j).RES.(M).nSite), 'Units', 'normalized', ...
            'VerticalAlignment', 'bottom');
    end
end
annotation(fig, 'textbox', [0.01 0 0.98 0.06], 'EdgeColor', 'none', 'FontSize', 6.5, 'String', ...
    ['Early visual response (40-100 ms minus baseline, both conditions), each site at its RF in each layout, drawn in ' ...
     'the picture frame (Gaussian s.d. 0.5 deg); white = strong response. Outlines: monkey (green), crocodile (purple).']);
exportgraphics(fig, fullfile(OUT_DIR, 'fig4b_grid_rfcheck.png'), 'Resolution', 200);
