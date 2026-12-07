%% fig4_nature_ai.m
% Data layer of the final Fig. 4 (183 mm wide) for Illustrator:
%   a  per monkey (N, F): example 9-position stimulus (placed by
%      fig4_layout.jsx) | V1 ribbons over time | modulation per position.
%      Final estimate from
%      fig4a_final.m: within site and object configuration, no baseline
%      subtraction, 95% CI = hierarchical bootstrap (sites + trials). The
%      3D plot shows one ribbon per position (no interpolation between
%      positions), Gaussian s.d. 15 ms
%   c,d latency + 95% CI from fig4cd_latency_final.m (fit to the unsmoothed
%      population modulation, no padding; bootstrap over sites)
%   b  V1 grid maps, monkeys N and F | example complex image for c, d (JSX)
%   c,d V4 / IT, complex images, monkeys N and F
% Writes fig4_ai_raw.pdf (exact size, vector) and fig4_ai_meta.js (image
% rectangles and RF positions in mm from the top-left, read by
% fig4_layout.jsx).
%
% Inputs (workspace, optional): OUT_DIR
% Needs: fig4a_final.m (N, F), fig4cd_latency_final.m, fig4b_grid_map.m (N, F), fig4cd_v4_it.m and
% fig4_stim_schematic.m outputs

if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
CODE_DIR = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\';

W = 18.3; H = 21.2;                        % cm
CLIM = 0.12;                               % shared by a and b
COL_ATT = [46 184 84] / 255;
COL_DIS = [140 71 184] / 255;
GREY = [0.6 0.6 0.6];
REF = [200 200 200] / 255;
FS = 6; FS_SMALL = 5; FS_LETTER = 8;
LW_AX = 0.5; LW_DATA = 1;
MK = 'NF';

LT = load(fullfile(OUT_DIR, 'fig4cd_latency_final.mat'));
D = load(fullfile(OUT_DIR, 'fig4cd_v4_it.mat'));
O = load([CODE_DIR 'grid_obj_coords.mat']);
cm = load([CODE_DIR 'cmap_3d.mat']);
for m = 1:2
    AA(m) = load(fullfile(OUT_DIR, sprintf('fig4a_final_%s.mat', MK(m)))); %#ok<SAGROW>
    BB(m) = load(fullfile(OUT_DIR, sprintf('fig4b_grid_map_%s.mat', MK(m)))); %#ok<SAGROW>
    SPs{m} = readtable(fullfile(OUT_DIR, 'stim', sprintf('fig4_stim_9pos_points_%s.csv', MK(m)))); %#ok<SAGROW>
end

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 1 W H], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', ...
    'DefaultAxesFontSize', FS, 'DefaultTextFontSize', FS, ...
    'DefaultAxesLineWidth', LW_AX, 'DefaultAxesTickDir', 'out', ...
    'DefaultAxesTickLength', [0.02 0.02], 'DefaultAxesBox', 'off', ...
    'DefaultAxesXColor', 'k', 'DefaultAxesYColor', 'k');
mkax = @(x, y, w, h) axes(fig, 'Units', 'centimeters', 'Position', [x y w h]);
txt = @(x, y, s, varargin) annotation(fig, 'textbox', [x, y, 17, 0.4] ./ [W H W H], 'String', s, ...
    'EdgeColor', 'none', 'FontName', 'Arial', 'FontSize', FS, 'VerticalAlignment', 'bottom', ...
    'Margin', 0, 'Interpreter', 'none', varargin{:});

%% a: V1, 9 positions, one row per monkey
nPos = 9;
hA = 3.5;
yAs = [16.85, 12.0];                                       % axes bottom, rows N and F
xl = 0.05 * ceil(max(arrayfun(@(A) max(abs(A.ci(:))), AA)) / 0.05 + 0.4);   % shared profile limit
zl = [min(-0.25, 0.05 * floor(min(arrayfun(@(A) min(A.aTs(:)), AA)) / 0.05)), ...
      max(0.2, 0.05 * ceil(max(arrayfun(@(A) max(A.aTs(:)), AA)) / 0.05))];
schem = struct('x', {}, 'top', {}, 'w', {});
for m = 1:2
    A = AA(m); yA = yAs(m);
    nArr = numel(unique(A.siteArr));
    if m == 1
        ttl = sprintf('V1, monkey N: RF stepped across the attended and the distractor object (n = %d sites, %d arrays)', ...
            A.nSite, nArr);
    else
        ttl = sprintf('V1, monkey F (n = %d sites, %d arrays)', A.nSite, nArr);
    end
    txt(0.55, yA + hA + 0.12, ttl);
    mu = A.aW(:)'; ci = A.ci; pHolm = A.pHolm(:)';

    % example stimulus goes in x 0.3-3.7 (JSX)
    schem(m) = struct('x', 3, 'top', (H - (yA + hA)) * 10, 'w', 34);

    % one ribbon per position (no interpolation between positions)
    tK = A.tbin >= -100 & A.tbin <= 500;
    tR = A.tbin(tK);
    HW = 0.36;                                             % ribbon half-width (position units)
    ax = mkax(4.85, yA - 0.35, 6.1, hA + 0.55);
    hold(ax, 'on');
    for p = 1:nPos
        z = A.aTs(p, tK);
        surf(ax, tR, p + [-HW; HW], [z; z], [z; z], 'EdgeColor', 'none', 'FaceColor', 'interp');
        plot3(ax, tR, (p + HW) * ones(size(tR)), z, 'Color', [.1 .1 .1], 'LineWidth', 0.4);
    end
    plot3(ax, [-100 -100], [0.5 nPos + 0.5], [0 0], ':', 'Color', [.3 .3 .3], 'LineWidth', LW_AX);   % modulation 0
    colormap(ax, cm.cmap_3d); clim(ax, [-CLIM CLIM]);
    axis(ax, [-100 500 0.5 nPos + 0.5 zl]);
    view(ax, [-61 42]);
    set(ax, 'YDir', 'reverse', 'XTick', 0:200:400, 'YTick', 1:nPos, 'ZTick', [-0.2 0 0.2], ...
        'Color', 'none', 'TickLength', [0.02 0.02]);
    grid(ax, 'off');
    xlabel(ax, 'Time (ms)');
    ylabel(ax, 'RF position');
    zlabel(ax, 'Modulation');

    ax = mkax(12.25, yA, 2.4, hA);
    hold(ax, 'on');
    patch(ax, [-xl xl xl -xl], [1.5 1.5 4.5 4.5], COL_ATT, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    patch(ax, [-xl xl xl -xl], [5.5 5.5 8.5 8.5], COL_DIS, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    xline(ax, 0, 'Color', REF, 'LineWidth', LW_AX);
    plot(ax, mu, 1:nPos, '-', 'Color', [.45 .45 .45], 'LineWidth', LW_AX);
    for p = 1:nPos
        c = [.5 .5 .5];                                    % background and gap: not on an object
        if p >= 2 && p <= 4, c = COL_ATT; elseif p >= 6 && p <= 8, c = COL_DIS; end
        plot(ax, ci(p, :), [p p], 'Color', c, 'LineWidth', LW_DATA);
        plot(ax, mu(p), p, 'o', 'MarkerSize', 3, 'MarkerFaceColor', c, 'MarkerEdgeColor', 'w', 'LineWidth', 0.25);
        s = stars(pHolm(p));
        if ~isempty(s)
            if mu(p) > 0, ha = 'left'; xs = ci(p, 2) + 0.008; else, ha = 'right'; xs = ci(p, 1) - 0.008; end
            text(ax, xs, p + 0.12, s, 'FontSize', FS, 'HorizontalAlignment', ha, 'VerticalAlignment', 'middle');
        end
    end
    xt = -floor(xl / 0.1) * 0.1:0.1:floor(xl / 0.1) * 0.1;
    xtl = compose('%g', round(xt * 10) / 10);
    xtl(abs(xt) > 1e-9 & abs(xt) < max(xt) - 1e-9) = {''};
    set(ax, 'YDir', 'reverse', 'YLim', [0.5 nPos + 0.5], 'XLim', [-xl xl], 'XTick', xt, ...
        'XTickLabel', xtl, 'XTickLabelRotation', 0, 'YTick', 1:nPos, 'YTickLabel', ...
        compose('%d  %s (%d)', (1:nPos)', string({'Background', 'Border', 'Centre', 'Border', 'Gap', 'Border', ...
        'Centre', 'Border', 'Background'}'), A.sitesPerPos(:)), 'YAxisLocation', 'right', 'TickLength', [0.03 0.03]);
    text(ax, 1.08, 1.02, 'Position (sites)', 'Units', 'normalized', 'FontSize', FS_SMALL, 'Color', [.35 .35 .35], ...
        'VerticalAlignment', 'bottom');
    xlabel(ax, sprintf('Modulation\n(%d-%d ms, 95%% CI)', A.WIN));
    axO = mkax(17.3, yA, 0.5, hA);
    hold(axO, 'on'); axO.Visible = 'off';
    set(axO, 'YDir', 'reverse', 'YLim', [0.5 nPos + 0.5], 'XLim', [0 1]);
    objs = {[1.6 4.4], COL_ATT, 'Attended'; [5.6 8.4], COL_DIS, 'Distractor'};
    for i = 1:2
        yy = objs{i, 1};
        plot(axO, [0 0.15 0.15 0], yy([1 1 2 2]), 'Color', objs{i, 2} * 0.8, 'LineWidth', LW_AX);
        text(axO, 0.45, mean(yy), objs{i, 3}, 'Color', objs{i, 2} * 0.8, 'FontSize', FS_SMALL, ...
            'Rotation', -90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    end
end

%% b: V1, grid maps, monkeys N and F
yB = 7.95; bw = 6.8;
xBs = [0.55, 7.75];
for m = 1:2
    B = BB(m);
    valid = all(B.nTr >= 1, 2) & ~isnan(B.modVal);
    Pv = B.P(valid, :);
    [xq, yq] = meshgrid(floor(min(B.P(:, 1))):ceil(max(B.P(:, 1))), floor(min(B.P(:, 2))):ceil(max(B.P(:, 2))));
    Zq = griddata(Pv(:, 1), Pv(:, 2), B.modVal(valid), xq, yq, 'v4');
    bh = bw * (yq(end, 1) - yq(1, 1)) / (xq(1, end) - xq(1, 1));
    txt(xBs(m), yB + bh + 0.08, sprintf('V1, monkey %s (n = %d sites, %d RF positions)', MK(m), B.nChan, sum(valid)));
    ax = mkax(xBs(m), yB, bw, bh);
    imagesc(ax, xq(1, :), yq(:, 1), Zq);
    colormap(ax, cm.cmap_3d); clim(ax, [-CLIM CLIM]);
    hold(ax, 'on');
    plot(ax, O.X2, O.Y2, 'Color', COL_DIS * 0.75, 'LineWidth', 0.8);
    plot(ax, O.X, O.Y, 'Color', COL_ATT * 0.75, 'LineWidth', 0.8);
    plot(ax, Pv(:, 1), Pv(:, 2), '.', 'Color', [.25 .25 .25], 'MarkerSize', 2.5);
    set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'XLim', xq(1, [1 end]), 'YLim', yq([1 end], 1), ...
        'Visible', 'off');
    if m == 2, axB = ax; end
end

% shared colour bar (a and b), key for the maps
cb = colorbar(axB, 'southoutside');
cb.Units = 'centimeters';
cb.Position = [xBs(2) + bw - 3.2, yB - 0.42, 3.2, 0.13];
cb.Ticks = [-0.1 0 0.1];
cb.TickLabels = {'-0.1', '0', '0.1'};
set(cb, 'FontSize', FS, 'TickDirection', 'out', 'LineWidth', LW_AX, 'TickLength', 0.04);
cb.Label.String = 'Modulation, attended - distractor (a, b)';
cb.Label.FontSize = FS;
axL = mkax(xBs(1), yB - 1.0, 7.5, 0.75);
hold(axL, 'on'); axis(axL, [0 15 0 2]); axL.Visible = 'off';
plot(axL, [0 0.7], [1.5 1.5], 'Color', COL_ATT * 0.75, 'LineWidth', 1);
text(axL, 0.95, 1.5, 'Attended object', 'FontSize', FS_SMALL);
plot(axL, [0 0.7], [0.5 0.5], 'Color', COL_DIS * 0.75, 'LineWidth', 1);
text(axL, 0.95, 0.5, 'Distractor object', 'FontSize', FS_SMALL);
plot(axL, 5.35, 1.5, '.', 'Color', [.25 .25 .25], 'MarkerSize', 3);
text(axL, 5.8, 1.5, 'RF position (interpolated in between)', 'FontSize', FS_SMALL);

% example complex image goes in the right column (JSX)
compImg = struct('x', 149.5, 'top', (H - (yB + bh)) * 10, 'w', 33);

%% c, d: V4 and IT (complex images)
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

        ax = mkax(x0(k), yTr, colW, hTr);
        hold(ax, 'on');
        xline(ax, 0, ':', 'Color', GREY, 'LineWidth', LW_AX);
        shade(ax, tb, r.dis, COL_DIS, LW_DATA);
        shade(ax, tb, r.att, COL_ATT, LW_DATA);
        set(ax, 'XLim', tLim, 'YLim', [-0.05 1], 'XTick', 0:200:400, 'XTickLabel', [], ...
            'YTick', 0:0.5:1, 'YTickLabel', {'0', '0.5', '1'});
        if m == 1, ylabel(ax, 'Normalized MUA'); end
        title(ax, sprintf('Monkey %s', monk{m}), 'FontSize', FS, 'FontWeight', 'normal');
        text(ax, 1, 0.98, sprintf('n = %d sites', n), 'Units', 'normalized', 'FontSize', FS_SMALL, ...
            'Color', [.35 .35 .35], 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
        if k == 1
            text(ax, 1, 0.8, 'Attended', 'Units', 'normalized', 'Color', COL_ATT * 0.85, ...
                'FontSize', FS_SMALL, 'HorizontalAlignment', 'right');
            text(ax, 1, 0.71, 'Distractor', 'Units', 'normalized', 'Color', COL_DIS * 0.85, ...
                'FontSize', FS_SMALL, 'HorizontalAlignment', 'right');
        end

        ax = mkax(x0(k), yMod, colW, hMod);
        hold(ax, 'on');
        yline(ax, 0, 'Color', REF, 'LineWidth', LW_AX);
        xline(ax, 0, ':', 'Color', GREY, 'LineWidth', LW_AX);
        sig = r.p < 0.05;
        if sig
            lt = LT.L(strcmp({LT.L.monkey}, r.monkey) & strcmp({LT.L.area}, r.area));
            patch(ax, lt.ci([1 2 2 1]), yModLim([1 1 2 2]), COL_ATT, ...
                'FaceAlpha', 0.18, 'EdgeColor', 'none');
        end
        shade(ax, tb, r.modu, COL_ATT, LW_DATA);
        lt = LT.L(strcmp({LT.L.monkey}, r.monkey) & strcmp({LT.L.area}, r.area));
        plot(ax, tb, lt.yf, 'k', 'LineWidth', 0.75);
        if sig
            yA_ = yModLim(2) - 0.012;
            plot(ax, lt.lat, yA_, 'v', 'MarkerSize', 3.5, 'MarkerFaceColor', COL_ATT * 0.8, ...
                'MarkerEdgeColor', 'none');
            text(ax, lt.ci(2) + 12, yA_, sprintf('%.0f ms', lt.lat), 'Color', COL_ATT * 0.8, ...
                'FontSize', FS_SMALL, 'VerticalAlignment', 'middle');
        else
            text(ax, 0.97, 0.9, 'n.s.', 'Units', 'normalized', 'FontSize', FS_SMALL, ...
                'HorizontalAlignment', 'right');
        end
        set(ax, 'XLim', tLim, 'YLim', yModLim, 'XTick', 0:200:400, 'YTick', 0:0.05:0.15, ...
            'YTickLabel', {'0', '0.05', '0.10', '0.15'});
        xlabel(ax, 'Time (ms)');
        if m == 1, ylabel(ax, 'Modulation'); end
        if k == 1
            text(ax, 0.03, 0.62, sprintf('Attended -\ndistractor'), 'Units', 'normalized', ...
                'Color', COL_ATT * 0.85, 'FontSize', FS_SMALL, 'VerticalAlignment', 'middle');
        end
    end
end

yHead = yTr + hTr + 0.5;
for a = 1:2
    xs = x0(2 * a - 1); xe = x0(2 * a) + colW;
    annotation(fig, 'line', [xs xe] / W, [yHead yHead] / H, 'LineWidth', LW_AX);
    annotation(fig, 'textbox', [xs, yHead + 0.04, xe - xs, 0.35] ./ [W H W H], 'String', ...
        sprintf('%s, complex images', areas{a}), 'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontName', 'Arial', 'FontSize', FS, 'Margin', 0);
end

%% panel letters
L = {'a', 0.05, H - 0.05; 'b', 0.05, yB + bh + 0.5; 'c', 0.05, yHead + 0.45; 'd', x0(3) - 0.8, yHead + 0.45};
for i = 1:size(L, 1)
    annotation(fig, 'textbox', [L{i, 2}, L{i, 3} - 0.4, 0.5, 0.4] ./ [W H W H], 'String', L{i, 1}, ...
        'EdgeColor', 'none', 'FontName', 'Arial', 'FontSize', FS_LETTER, 'FontWeight', 'bold', ...
        'VerticalAlignment', 'top', 'Margin', 0);
end

%% export + meta for Illustrator
set(fig, 'Renderer', 'painters', 'PaperUnits', 'centimeters', 'PaperSize', [W H], 'PaperPosition', [0 0 W H]);
base = fullfile(OUT_DIR, 'fig4_ai_raw');
print(fig, [base '.pdf'], '-dpdf', '-vector');
print(fig, [base '.png'], '-dpng', '-r200');

fid = fopen(fullfile(OUT_DIR, 'fig4_ai_meta.js'), 'w');
fprintf(fid, '({\n W: %.2f, H: %.2f,\n', W * 10, H * 10);
fprintf(fid, ' comp: {file: "%s", x: %.3f, top: %.3f, w: %.3f, h: %.3f},\n', ...
    strrep(fullfile(OUT_DIR, 'stim', 'fig4_stim_comp.png'), '\', '/'), compImg.x, compImg.top, compImg.w, compImg.w * 768 / 1024);
fprintf(fid, ' stim9: [\n');
for m = 1:2
    SP = SPs{m};
    sc = schem(m).w / SP.img_w(1);                            % mm per stimulus pixel
    pts = [schem(m).x + SP.x * sc, schem(m).top + SP.y * sc];
    cue = [schem(m).x + SP.cue_x(1) * sc, schem(m).top + SP.cue_y(1) * sc];
    rad = mean(vecnorm(pts - cue, 2, 2));
    ang = unwrap(atan2(pts(:, 2) - cue(2), pts(:, 1) - cue(1)));   % 1 -> 9 along the arc
    aa = linspace(ang(1), ang(end), 120)';
    arc = cue + rad * [cos(aa), sin(aa)];
    fprintf(fid, '  {monkey: "%s", file: "%s", x: %.3f, top: %.3f, w: %.3f, h: %.3f,\n', MK(m), ...
        strrep(fullfile(OUT_DIR, 'stim', sprintf('fig4_stim_9pos_%s.png', MK(m))), '\', '/'), ...
        schem(m).x, schem(m).top, schem(m).w, SP.img_h(1) * sc);
    fprintf(fid, '   cue: [%.3f, %.3f],\n', cue);
    fprintf(fid, '   pts: [%s],\n', strjoin(compose('[%.3f, %.3f]', pts), ', '));
    sep = ''; if m < 2, sep = ','; end
    fprintf(fid, '   arc: [%s]}%s\n', strjoin(compose('[%.3f, %.3f]', arc), ', '), sep);
end
fprintf(fid, ' ]\n})\n');
fclose(fid);
fprintf('saved %s.pdf and fig4_ai_meta.js (%.0f x %.0f mm)\n', base, W * 10, H * 10);

%% helpers
function shade(ax, t, X, c, lw)
X = gsmooth(X, 5);                              % display only, Gaussian s.d. 5 ms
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

function y = gsmooth(x, sd)
% Gaussian smoothing along dim 2 (s.d. in samples), normalised at the edges
h = ceil(3 * sd);
k = exp(-0.5 * ((-h:h) / sd) .^ 2);
den = conv(ones(1, size(x, 2)), k, 'same');
y = zeros(size(x));
for r = 1:size(x, 1)
    y(r, :) = conv(x(r, :), k, 'same') ./ den;
end
end
