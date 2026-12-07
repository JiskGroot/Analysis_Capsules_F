%% fig4b_snr_compare.m
% Fig. 4b at the panel-b threshold (SNR >= 5, as in the figure) next to the
% threshold used in a, c and d (SNR >= 2). Same drawing as fig4_nature_ai.m
% (biharmonic interpolation, shared colour limits +-0.12).
% Runs fig4b_grid_map.m for SNR_ALT (outputs fig4b_grid_map_<M>_snr<x>.*),
% reads the figure's SNR >= 5 outputs as they are.
% Output: fig4b_snr_compare.png / .pdf

if ~exist('SNR_ALT', 'var'), SNR_ALT = 2; end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
CODE_DIR = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\';
CLIM = 0.12;
COL_ATT = [46 184 84] / 255;
COL_DIS = [140 71 184] / 255;
MK = 'NF';

for m = 1:2
    MONKEY = MK(m); SNR_TH = SNR_ALT; %#ok<NASGU>
    fig4b_grid_map;
    close all
end
clear MONKEY SNR_TH
CLIM = 0.12;          % fig4b_grid_map (a script) overwrote it

O = load([CODE_DIR 'grid_obj_coords.mat']);
cm = load([CODE_DIR 'cmap_3d.mat']);
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 9.5], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', 7, 'DefaultTextFontSize', 7);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
fprintf('\n  monkey | SNR | sites | r(modVal) vs SNR 5 | range\n');
for m = 1:2
    B5 = load(fullfile(OUT_DIR, sprintf('fig4b_grid_map_%s.mat', MK(m))));
    B2 = load(fullfile(OUT_DIR, sprintf('fig4b_grid_map_%s_snr%g.mat', MK(m), SNR_ALT)));
    Bs = {B5, B2};
    for j = 1:2
        B = Bs{j};
        valid = all(B.nTr >= 1, 2) & ~isnan(B.modVal);
        Pv = B.P(valid, :);
        [xq, yq] = meshgrid(floor(min(B.P(:, 1))):ceil(max(B.P(:, 1))), floor(min(B.P(:, 2))):ceil(max(B.P(:, 2))));
        Zq = griddata(Pv(:, 1), Pv(:, 2), B.modVal(valid), xq, yq, 'v4');
        ax = nexttile(tl);
        imagesc(ax, xq(1, :), yq(:, 1), Zq);
        colormap(ax, cm.cmap_3d); clim(ax, [-CLIM CLIM]);
        hold(ax, 'on');
        plot(ax, O.X2, O.Y2, 'Color', COL_DIS * 0.75, 'LineWidth', 0.8);
        plot(ax, O.X, O.Y, 'Color', COL_ATT * 0.75, 'LineWidth', 0.8);
        plot(ax, Pv(:, 1), Pv(:, 2), '.', 'Color', [.25 .25 .25], 'MarkerSize', 3);
        set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'XLim', xq(1, [1 end]), 'YLim', yq([1 end], 1));
        axis(ax, 'off');
        ok = all(B5.nTr >= 1, 2) & ~isnan(B5.modVal) & ~isnan(B.modVal);
        r = corr(B5.modVal(ok), B.modVal(ok));
        title(ax, sprintf('Monkey %s, SNR \\geq %g (n = %d sites), r vs SNR 5 = %.2f', ...
            MK(m), B.SNR_TH, B.nChan, r), 'FontWeight', 'normal', 'FontSize', 8);
        fprintf('  %s      | %g   | %3d   | %.2f               | %+.3f to %+.3f\n', MK(m), B.SNR_TH, B.nChan, r, ...
            min(B.modVal(valid)), max(B.modVal(valid)));
    end
end
cb = colorbar(ax);
cb.Layout.Tile = 'south';
cb.Limits = [-CLIM CLIM];
cb.Ticks = [-0.1 0 0.1];
cb.Label.String = 'Modulation, attended - distractor (200-500 ms)';
exportgraphics(fig, fullfile(OUT_DIR, 'fig4b_snr_compare.png'), 'Resolution', 300);
exportgraphics(fig, fullfile(OUT_DIR, 'fig4b_snr_compare.pdf'), 'ContentType', 'vector');
fprintf('  saved %s\n', fullfile(OUT_DIR, 'fig4b_snr_compare.{png,pdf}'));
