%% fig4b_grid_nature.m
% Nature-format figure of the grid dataset (fig4b_grid_field.m output):
% rows a monkey N, b monkey F, c both monkeys (equal weight); left, map of
% monkey attended - crocodile attended (200-500 ms) over the picture (green:
% higher when the monkey was the target, purple: higher when the crocodile
% was); right, attended - unattended per region (animal at the RF; background:
% nearer animal), 95% CI.
% Data version: SRC (default '_array_day5': all localised arrays, every
% channel at its array's fitted RF, SNR_day >= 5).
% Output: results/fig4/grid_field/fig4b_grid_nature.pdf / .png

OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4\grid_field';
CODE_DIR = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\';
if ~exist('SRC', 'var'), SRC = '_array_day5'; end
% TARGET: which animal is the target in the map ('monkey': monkey attended - crocodile attended,
% as recorded; 'crocodile': crocodile attended - monkey attended). Green = the target animal.
if ~exist('TARGET', 'var'), TARGET = 'monkey'; end
D = load(fullfile(OUT_DIR, sprintf('grid_field%s.mat', SRC)));
cm = load([CODE_DIR 'cmap_3d.mat']);
% colours follow the map: green = monkey-attended condition, purple = crocodile-attended condition
COL_ATT = [46 184 84] / 255; COL_DIS = [140 71 184] / 255; REF = [200 200 200] / 255;
RLAB = {'Monkey', 'Crocodile', 'Bg near monkey', 'Bg near crocodile', 'Bg far'};
if strcmp(TARGET, 'crocodile')
    % region index: 1 monkey, 2 crocodile, 3 near monkey, 4 near crocodile, 5 far
    COLR = [COL_DIS; COL_ATT; 0.80 0.70 0.88; 0.62 0.82 0.66; 0.72 0.72 0.72];
    ORD = [2 4 5 3 1];                              % crocodile, its surround, far, monkey surround, monkey
    MAP_SIGN = -1; COL_P = COL_DIS; COL_S = COL_ATT; CB_LAB = 'Croc. ';
else
    COLR = [COL_ATT; COL_DIS; 0.62 0.82 0.66; 0.80 0.70 0.88; 0.72 0.72 0.72];
    ORD = [1 3 5 4 2];                              % monkey, its surround, far, crocodile surround, crocodile
    MAP_SIGN = 1; COL_P = COL_ATT; COL_S = COL_DIS; CB_LAB = 'Monkey ';
end
FS = 6; FS_S = 5; FS_L = 8; LW_AX = 0.5; MINUS = char(8722);
CLIM = 0.06;
SETS = {'N', 'F', 'EQ'}; LAB = {'Monkey N', 'Monkey F', 'Monkeys N + F (equal weight)'};

xv = D.xv; yv = D.yv; aspect = numel(yv) / numel(xv);
W = 18.3; mapW = 11.0; mapH = mapW * aspect; rowH = mapH + 1.0; H = 0.4 + 3 * rowH + 0.3;
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W H], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', FS, ...
    'DefaultTextFontSize', FS, 'DefaultAxesLineWidth', LW_AX, 'DefaultAxesTickDir', 'out', ...
    'DefaultAxesTickLength', [0.02 0.02], 'DefaultAxesBox', 'off');
letter = @(x, y, s) annotation(fig, 'textbox', [x y - 0.4 0.6 0.4] ./ [W H W H], 'String', s, 'EdgeColor', 'none', ...
    'FontName', 'Arial', 'FontSize', FS_L, 'FontWeight', 'bold', 'Margin', 0, 'VerticalAlignment', 'top');
label = @(x, y, s) annotation(fig, 'textbox', [x y - 0.4 10 0.4] ./ [W H W H], 'String', s, 'EdgeColor', 'none', ...
    'FontName', 'Arial', 'FontSize', FS, 'Margin', 0, 'VerticalAlignment', 'top', 'Interpreter', 'none');
for i = 1:3
    y0 = H - 0.4 - rowH * i;
    letter(0.05, y0 + rowH + 0.05, char('a' + i - 1));
    if i < 3
        R = D.RES.(SETS{i});
        txt = sprintf('%s (n = %d sites)', LAB{i}, R.nSite);
    else
        R = D.RES.EQ; txt = LAB{i};
    end
    label(0.45, y0 + rowH, txt);
    % map
    Mp = MAP_SIGN * real(D.MAPREC.(SETS{i})); Wt = real(D.WT.(SETS{i}));   % (older saves carry a 1e-17 imaginary part)
    ax = axes(fig, 'Units', 'centimeters', 'Position', [0.4 y0 + 0.2 mapW mapH]); hold(ax, 'on');
    idx = round(rescale(min(max(Mp, -CLIM), CLIM), 1, size(cm.cmap_3d, 1), 'InputMin', -CLIM, 'InputMax', CLIM));
    rgb = ind2rgb(idx, cm.cmap_3d);
    image(ax, xv, yv, rgb, 'AlphaData', min(1, Wt / D.MIN_W));
    plot(ax, real(D.Pw([1:end 1])), imag(D.Pw([1:end 1])), 'Color', COL_P * 0.8, 'LineWidth', 1);
    plot(ax, real(D.Smain([1:end 1])), imag(D.Smain([1:end 1])), 'Color', COL_S * 0.8, 'LineWidth', 1);
    set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'XLim', xv([1 end]), 'YLim', yv([1 end]), 'Visible', 'off');
    colormap(ax, cm.cmap_3d); clim(ax, [-CLIM CLIM]);
    if i == 1
        % scale bar 1 deg
        L = D.PPD / abs(D.aP);
        plot(ax, xv(end) - [L 0] - 10, (yv(1) + 12) * [1 1], 'k', 'LineWidth', 1);
        text(ax, xv(end) - L / 2 - 10, yv(1) + 22, '1°', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'FontSize', FS_S);
        cb = colorbar(ax, 'Units', 'centimeters', 'Position', [mapW + 0.55 y0 + 0.4 0.15 1.8], 'TickDirection', 'out', ...
            'Ticks', [-CLIM 0 CLIM], 'LineWidth', LW_AX, 'FontSize', FS_S);
        cb.TickLabels = strrep(compose('%g', cb.Ticks), '-', MINUS);
        if strcmp(TARGET, 'crocodile'), cb.Label.String = ['Croc. ' MINUS ' monkey att.']; else, cb.Label.String = ['Monkey ' MINUS ' croc. att.']; end
        cb.Label.FontSize = FS_S;
    end
    % region means
    axB = axes(fig, 'Units', 'centimeters', 'Position', [13.6 y0 + 0.75 4.3 max(2.2, mapH - 1.0)]); hold(axB, 'on');
    plot(axB, [0.4 5.6], [0 0], 'Color', REF, 'LineWidth', LW_AX);
    for q = 1:5
        k = ORD(q);
        plot(axB, [q q], R.ci(k, :), '-', 'Color', COLR(k, :), 'LineWidth', 1.2);
        plot(axB, q, R.regMean(k), 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', COLR(k, :), 'MarkerEdgeColor', 'w', 'LineWidth', 0.3);
        s = stars(R.p(k));
        if ~isempty(s)
            text(axB, q, max(R.ci(k, :)) + 0.006, s, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', FS_S);
        end
    end
    set(axB, 'XLim', [0.4 5.6], 'YLim', [-0.1 0.1], 'YTick', [-0.1 -0.05 0 0.05 0.1], 'XTick', 1:5, 'XTickLabel', {}, 'FontSize', FS_S);
    set(axB, 'YTickLabel', strrep(compose('%g', get(axB, 'YTick')), '-', MINUS));
    if i == 3
        set(axB, 'XTickLabel', RLAB(ORD)); xtickangle(axB, 35);
    end
    ylabel(axB, ['Attended ' MINUS ' unattended'], 'FontSize', FS);
end
set(fig, 'Renderer', 'painters', 'PaperUnits', 'centimeters', 'PaperSize', [W H], 'PaperPosition', [0 0 W H]);
base = fullfile(OUT_DIR, ['fig4b_grid_nature' SRC]);
if strcmp(TARGET, 'crocodile'), base = [base '_crocTarget']; end
print(fig, [base '.pdf'], '-dpdf', '-vector');
print(fig, [base '.png'], '-dpng', '-r300');

function s = stars(p)
if p < 0.001, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; else, s = ''; end
end
