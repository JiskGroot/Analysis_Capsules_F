%% fig4_nature.m
% Fig. 4 as one Nature-style figure (183 mm wide, Arial 5-7 pt, bold
% lowercase panel letters), assembled from the saved panel results:
%   a  V1, 9 positions, monkey N : time x position surface (A_STYLE =
%      'surface', as Paolo's draft) or flat map ('map'), + mean modulation
%      per position with statistics (fig4a_clean_N.mat)
%   b  V1, grid map, monkey F    : interpolated modulation over the two
%      objects (fig4b_grid_map_F.mat)
%   c,d V4 / IT, complex stimuli, monkeys N and F: attended vs distractor
%      responses and modulation with model fit and latency (fig4cd_v4_it.mat)
% a and b share one colour scale. Exact-size PDF (vector) + 300 dpi PNG.
%
% Inputs (workspace, optional): OUT_DIR, A_STYLE ('surface' | 'map'),
% CD_FILE ('fig4cd_v4_it' or 'fig4cd_v4_it_v1')
% Needs: fig4a_clean.m, fig4b_grid_map.m (MONKEY='F', not flipped) and
% fig4cd_v4_it.m outputs

if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
if ~exist('A_STYLE', 'var'), A_STYLE = 'surface'; end
if ~exist('SURF_SMOOTH_MS', 'var'), SURF_SMOOTH_MS = 60; end   % on top of the 40-ms map smoothing
if ~exist('CD_FILE', 'var'), CD_FILE = 'fig4cd_v4_it'; end
CODE_DIR = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\';

W = 18.3; H = 12.45;                        % cm
CLIM = 0.12;                               % shared by a and b
COL_ATT = [46 184 84] / 255;
COL_DIS = [140 71 184] / 255;
GREY = [0.6 0.6 0.6];
REF = [200 200 200] / 255;
FS = 6; FS_SMALL = 5; FS_LETTER = 8;
LW_AX = 0.5; LW_DATA = 1;

A = load(fullfile(OUT_DIR, 'fig4a_clean_N.mat'));
B = load(fullfile(OUT_DIR, 'fig4b_grid_map_F.mat'));
D = load(fullfile(OUT_DIR, [CD_FILE '.mat']));
O = load([CODE_DIR 'grid_obj_coords.mat']);
cm = load([CODE_DIR 'cmap_3d.mat']);

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 W H], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', ...
    'DefaultAxesFontSize', FS, 'DefaultTextFontSize', FS, ...
    'DefaultAxesLineWidth', LW_AX, 'DefaultAxesTickDir', 'out', ...
    'DefaultAxesTickLength', [0.02 0.02], 'DefaultAxesBox', 'off', ...
    'DefaultAxesXColor', 'k', 'DefaultAxesYColor', 'k');
mkax = @(x, y, w, h) axes(fig, 'Units', 'centimeters', 'Position', [x y w h]);

%% a: V1, 9 positions (monkey N)
nPos = numel(A.mu);
tKeep = A.tb >= -100 & A.tb <= 500;
yA = 7.45; hA = 3.9;

if strcmp(A_STYLE, 'surface')
    % same data as the flat map, drawn as in the draft: pchip across
    % positions, coarse grid so the vector PDF stays small
    tF = -100:4:496;                                          % tb ends at 499
    yF = 1:0.2:nPos;
    M = smoothdata(A.modMap, 2, 'gaussian', SURF_SMOOTH_MS);  % extra, display only
    M = interp1(A.tb, M', tF)';                               % nPos x nT
    Z = interp1(1:nPos, M, yF, 'pchip');
    ax = mkax(0.95, yA - 0.35, 5.2, hA + 0.55);
    surf(ax, tF, yF, Z, 'EdgeColor', 'none', 'FaceColor', 'interp');
    colormap(ax, cm.cmap_3d); clim(ax, [-CLIM CLIM]);
    hold(ax, 'on');
    for p = 1:nPos
        plot3(ax, tF, p * ones(size(tF)), M(p, :), 'Color', [.15 .15 .15], 'LineWidth', 0.3);
    end
    plot3(ax, zeros(size(yF)), yF, Z(:, tF == 0)', ':', 'Color', [.3 .3 .3], 'LineWidth', LW_AX);
    axis(ax, [-100 500 0.8 nPos + 0.2 -0.25 0.2]);
    view(ax, [-61 42]);
    set(ax, 'YDir', 'reverse', 'XTick', 0:200:400, 'YTick', 1:nPos, 'ZTick', [-0.2 0 0.2], ...
        'Color', 'none', 'TickLength', [0.02 0.02]);
    grid(ax, 'off');
    xlabel(ax, 'Time (ms)');
    ylabel(ax, 'Position');
    zlabel(ax, 'Modulation');
    annotation(fig, 'textbox', [0.55, yA + hA + 0.05, 5, 0.35] ./ [W H W H], 'String', ...
        sprintf('V1, monkey N (n = %d-%d sites)', min(A.nChan), max(A.nChan)), 'EdgeColor', 'none', ...
        'FontName', 'Arial', 'FontSize', FS, 'VerticalAlignment', 'bottom', 'Margin', 0);
else
    ax = mkax(1.15, yA, 5.0, hA);
    imagesc(ax, A.tb(tKeep), 1:nPos, A.modMap(:, tKeep));
    colormap(ax, cm.cmap_3d); clim(ax, [-CLIM CLIM]);
    hold(ax, 'on');
    xline(ax, 0, ':', 'Color', [.3 .3 .3], 'LineWidth', LW_AX);
    for yb = [1.5 4.5 5.5 8.5]
        yline(ax, yb, 'Color', [1 1 1], 'LineWidth', 0.75);
    end
    set(ax, 'YDir', 'reverse', 'YTick', 1:nPos, 'XTick', -100:100:500, ...
        'XTickLabel', {'', '0', '', '200', '', '400', ''}, 'TickLength', [0.015 0.015]);
    xlabel(ax, 'Time (ms)');
    ylabel(ax, 'Position');
    text(ax, 0, 1.03, 'V1, monkey N', 'Units', 'normalized', 'VerticalAlignment', 'bottom');
    text(ax, 1, 1.03, sprintf('n = %d-%d sites', min(A.nChan), max(A.nChan)), 'Units', 'normalized', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', FS_SMALL, 'Color', [.35 .35 .35]);
end

ax = mkax(6.95, yA, 1.3, hA);
hold(ax, 'on');
xl = 0.22;
patch(ax, [-xl xl xl -xl], [1.5 1.5 4.5 4.5], COL_ATT, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
patch(ax, [-xl xl xl -xl], [5.5 5.5 8.5 8.5], COL_DIS, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
xline(ax, 0, 'Color', REF, 'LineWidth', LW_AX);
plot(ax, A.mu, 1:nPos, '-', 'Color', [.45 .45 .45], 'LineWidth', LW_AX);
for p = 1:nPos
    c = COL_ATT; if A.mu(p) < 0, c = COL_DIS; end
    plot(ax, A.mu(p) + A.se(p) * [-1 1], [p p], 'Color', c, 'LineWidth', LW_DATA);
    plot(ax, A.mu(p), p, 'o', 'MarkerSize', 3, 'MarkerFaceColor', c, 'MarkerEdgeColor', 'w', 'LineWidth', 0.25);
    s = stars(A.pHolm(p));
    if ~isempty(s)
        if A.mu(p) > 0, ha = 'left'; else, ha = 'right'; end
        text(ax, A.mu(p) + sign(A.mu(p)) * (A.se(p) + 0.012), p + 0.12, s, 'FontSize', FS, ...
            'HorizontalAlignment', ha, 'VerticalAlignment', 'middle');
    end
end
set(ax, 'YDir', 'reverse', 'YLim', [0.5 nPos + 0.5], 'XLim', [-xl xl], 'XTick', [-0.2 0 0.2], ...
    'XTickLabel', {'-0.2', '', '0.2'}, 'XTickLabelRotation', 0, 'YTick', 1:nPos, 'YTickLabel', ...
    {'Background', 'Border', 'Centre', 'Border', 'Gap', 'Border', 'Centre', 'Border', 'Background'}, ...
    'YAxisLocation', 'right', 'TickLength', [0.03 0.03]);
xlabel(ax, sprintf('Modulation\n%d-%d ms', A.WIN));
% brackets naming the two objects, right of the position labels
axO = mkax(9.4, yA, 0.5, hA);
hold(axO, 'on'); axO.Visible = 'off';
set(axO, 'YDir', 'reverse', 'YLim', [0.5 nPos + 0.5], 'XLim', [0 1]);
objs = {[1.6 4.4], COL_ATT, 'Attended'; [5.6 8.4], COL_DIS, 'Distractor'};
for i = 1:2
    yy = objs{i, 1};
    plot(axO, [0 0.15 0.15 0], yy([1 1 2 2]), 'Color', objs{i, 2} * 0.8, 'LineWidth', LW_AX);
    text(axO, 0.45, mean(yy), objs{i, 3}, 'Color', objs{i, 2} * 0.8, 'FontSize', FS_SMALL, ...
        'Rotation', -90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end

%% b: V1, grid map (monkey F)
valid = all(B.nTr >= 1, 2) & ~isnan(B.modVal);
Pv = B.P(valid, :);
[xq, yq] = meshgrid(floor(min(B.P(:, 1))):ceil(max(B.P(:, 1))), floor(min(B.P(:, 2))):ceil(max(B.P(:, 2))));
Zq = griddata(Pv(:, 1), Pv(:, 2), B.modVal(valid), xq, yq, 'v4');
xB = 10.4; bw = W - xB - 0.1; bh = bw * (yq(end, 1) - yq(1, 1)) / (xq(1, end) - xq(1, 1));
yB = yA + hA - bh;
ax = mkax(xB, yB, bw, bh);
imagesc(ax, xq(1, :), yq(:, 1), Zq);
colormap(ax, cm.cmap_3d); clim(ax, [-CLIM CLIM]);
hold(ax, 'on');
plot(ax, O.X2, O.Y2, 'Color', COL_DIS * 0.75, 'LineWidth', 1);
plot(ax, O.X, O.Y, 'Color', COL_ATT * 0.75, 'LineWidth', 1);
plot(ax, Pv(:, 1), Pv(:, 2), '.', 'Color', [.25 .25 .25], 'MarkerSize', 3);
set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'XLim', xq(1, [1 end]), 'YLim', yq([1 end], 1), ...
    'Visible', 'off');
text(ax, 0, 1.03, sprintf('V1, monkey F (n = %d sites)', B.nChan), 'Units', 'normalized', ...
    'VerticalAlignment', 'bottom', 'Visible', 'on');
axB = ax;

% shared colour bar (a and b) and legend for the map
cb = colorbar(axB, 'southoutside');
cb.Units = 'centimeters';
cb.Position = [xB + bw - 3.0, yB - 0.55, 3.0, 0.14];
cb.Ticks = [-0.1 0 0.1];
cb.TickLabels = {'-0.1', '0', '0.1'};
set(cb, 'FontSize', FS, 'TickDirection', 'out', 'LineWidth', LW_AX, 'TickLength', 0.04);
cb.Label.String = 'Modulation (attended - distractor)';
cb.Label.FontSize = FS;
axL = mkax(xB, yB - 1.15, 4.5, 0.9);
hold(axL, 'on'); axis(axL, [0 10 0 3]); axL.Visible = 'off';
plot(axL, [0 0.9], [2.4 2.4], 'Color', COL_ATT * 0.75, 'LineWidth', 1);
text(axL, 1.2, 2.4, 'Attended object (RF of recorded sites)', 'FontSize', FS_SMALL);
plot(axL, [0 0.9], [1.4 1.4], 'Color', COL_DIS * 0.75, 'LineWidth', 1);
text(axL, 1.2, 1.4, 'Distractor object', 'FontSize', FS_SMALL);
plot(axL, 0.45, 0.4, '.', 'Color', [.25 .25 .25], 'MarkerSize', 3);
text(axL, 1.2, 0.4, 'Sampled position', 'FontSize', FS_SMALL);

%% c, d: V4 and IT (complex stimuli)
R = D.R;
areas = {'V4', 'IT'};
monk = {'N', 'F'};
colW = 3.45; gap = 0.62; gapCD = 1.05;
x0 = [1.15, 1.15 + colW + gap];
x0 = [x0, x0(2) + colW + gapCD, x0(2) + colW + gapCD + colW + gap];
yMod = 0.75; hMod = 1.75;
yTr = yMod + hMod + 0.25; hTr = 2.45;
tLim = [-100 500];
yModLim = [-0.05 0.15];
k = 0;
for a = 1:2
    for m = 1:2
        k = k + 1;
        r = R(strcmp({R.monkey}, monk{m}) & strcmp({R.area}, areas{a}));
        tb = r.tb;
        n = size(r.att, 1);

        % responses
        ax = mkax(x0(k), yTr, colW, hTr);
        hold(ax, 'on');
        xline(ax, 0, ':', 'Color', GREY, 'LineWidth', LW_AX);
        shade(ax, tb, r.dis, COL_DIS, LW_DATA);
        shade(ax, tb, r.att, COL_ATT, LW_DATA);
        set(ax, 'XLim', tLim, 'YLim', [-0.05 1], 'XTick', 0:200:400, 'XTickLabel', [], ...
            'YTick', 0:0.5:1, 'YTickLabel', {'0', '0.5', '1'});
        if m == 1, ylabel(ax, 'Normalized MUA'); end
        title(ax, sprintf('Monkey %s', monk{m}), 'FontSize', FS, 'FontWeight', 'normal');
        text(ax, 1, 0.98, sprintf('n = %d', n), 'Units', 'normalized', 'FontSize', FS_SMALL, ...
            'Color', [.35 .35 .35], 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
        if k == 1
            text(ax, 1, 0.8, 'Attended', 'Units', 'normalized', 'Color', COL_ATT * 0.85, ...
                'FontSize', FS_SMALL, 'HorizontalAlignment', 'right');
            text(ax, 1, 0.71, 'Distractor', 'Units', 'normalized', 'Color', COL_DIS * 0.85, ...
                'FontSize', FS_SMALL, 'HorizontalAlignment', 'right');
        end

        % modulation, fit and latency
        ax = mkax(x0(k), yMod, colW, hMod);
        hold(ax, 'on');
        yline(ax, 0, 'Color', REF, 'LineWidth', LW_AX);
        xline(ax, 0, ':', 'Color', GREY, 'LineWidth', LW_AX);
        sig = r.p < 0.05;
        if sig
            patch(ax, r.popLat + r.siteSEM * [-1 1 1 -1], yModLim([1 1 2 2]), COL_ATT, ...
                'FaceAlpha', 0.18, 'EdgeColor', 'none');
        end
        shade(ax, tb, r.modu, COL_ATT, LW_DATA);
        plot(ax, tb, r.yf, 'k', 'LineWidth', 0.75);
        if sig
            yA_ = yModLim(2) - 0.012;
            plot(ax, r.popLat, yA_, 'v', 'MarkerSize', 3.5, 'MarkerFaceColor', COL_ATT * 0.8, ...
                'MarkerEdgeColor', 'none');
            text(ax, r.popLat + 18, yA_, sprintf('%.0f ms', r.popLat), 'Color', COL_ATT * 0.8, ...
                'FontSize', FS_SMALL, 'VerticalAlignment', 'middle');
        else
            text(ax, 0.97, 0.9, 'n.s.', 'Units', 'normalized', 'FontSize', FS_SMALL, ...
                'HorizontalAlignment', 'right');
        end
        set(ax, 'XLim', tLim, 'YLim', yModLim, 'XTick', 0:200:400, 'YTick', 0:0.05:0.15, ...
            'YTickLabel', {'0', '0.05', '0.10', '0.15'});
        xlabel(ax, 'Time (ms)');
        if m == 1, ylabel(ax, 'Modulation'); end
    end
end

% area headers
yHead = yTr + hTr + 0.5;
for a = 1:2
    xs = x0(2 * a - 1); xe = x0(2 * a) + colW;
    annotation(fig, 'line', [xs xe] / W, [yHead yHead] / H, 'LineWidth', LW_AX);
    annotation(fig, 'textbox', [xs, yHead + 0.02, xe - xs, 0.35] ./ [W H W H], 'String', ...
        sprintf('%s, complex images', areas{a}), 'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontName', 'Arial', 'FontSize', FS, 'Margin', 0);
end

%% panel letters
L = {'a', 0.1, H - 0.1; 'b', xB - 0.45, H - 0.1; 'c', 0.1, yHead + 0.45; 'd', x0(3) - 0.75, yHead + 0.45};
for i = 1:size(L, 1)
    annotation(fig, 'textbox', [L{i, 2}, L{i, 3} - 0.4, 0.5, 0.4] ./ [W H W H], 'String', L{i, 1}, ...
        'EdgeColor', 'none', 'FontName', 'Arial', 'FontSize', FS_LETTER, 'FontWeight', 'bold', ...
        'VerticalAlignment', 'top', 'Margin', 0);
end

%% export at exact size
set(fig, 'Renderer', 'painters', 'PaperUnits', 'centimeters', 'PaperSize', [W H], 'PaperPosition', [0 0 W H]);
tag = 'fig4_nature';
if ~strcmp(A_STYLE, 'surface'), tag = [tag '_amap']; end
if ~strcmp(CD_FILE, 'fig4cd_v4_it'), tag = [tag strrep(CD_FILE, 'fig4cd_v4_it', '')]; end
base = fullfile(OUT_DIR, tag);
print(fig, [base '.pdf'], '-dpdf', '-vector');
print(fig, [base '.png'], '-dpng', '-r300');
fprintf('saved %s.{pdf,png} (%.0f x %.0f mm)\n', base, W * 10, H * 10);

%% helpers
function shade(ax, t, X, c, lw)
X = smoothdata(X, 2, 'gaussian', 20);           % display only, as fig4cd_v4_it.m
mu = mean(X, 1, 'omitnan');
se = std(X, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(X), 1));
fill(ax, [t fliplr(t)], [mu + se, fliplr(mu - se)], c, 'FaceAlpha', 0.25, 'EdgeColor', 'none');
plot(ax, t, mu, 'Color', c, 'LineWidth', lw);
end

function s = stars(p)
s = '';
if p < 0.05, s = '*'; end
if p < 0.01, s = '**'; end
if p < 0.001, s = '***'; end
end
