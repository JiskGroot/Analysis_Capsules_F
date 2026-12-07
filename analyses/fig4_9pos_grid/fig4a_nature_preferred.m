%% fig4a_nature_preferred.m
% Nature-format version of the 9-position V1 figure (183 mm wide, Arial
% 5-7 pt, bold lowercase panel letters, exact-size vector PDF + 300 dpi PNG).
% Rows: monkey N (monkey attended), monkey F (crocodile attended), N + F
% pooled (monkey attended); d: attention effect on each animal per monkey.
% All explanatory text lives in the figure legend
% (results/fig4/fig4a_preferred_legend.md), not in the figure.
% Needs fig4a_final_{N,F,NF}_snrLines.mat (with the per-animal contrasts),
% results/fig4/stim/fig4_stim_9pos_<tag>[_fg1].png + points csv.
% Output: results/fig4/fig4a_nature_preferred.pdf / .png

OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4';
CODE_DIR = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\';
TAG = '_snrLines';
% ROWS (optional input): one entry per row with fields
%   src  : 'N', 'F', 'NF' (site-weighted pooled file) or 'EQ' (equal-weight
%          average of N and F, each in its own view from 'views')
%   view : 'monkey' | 'crocodile' (for src N/F/NF); views = {viewN, viewF} for EQ
%   lab  : row label;  stim : example image tag (+ 'view' decides fg1/fg2 image);  zcap
if ~exist('ROWS', 'var')
    ROWS = struct('src', {'N', 'F', 'NF'}, 'view', {'monkey', 'crocodile', 'monkey'}, 'views', {[], [], []}, ...
        'lab', {'Monkey N, monkey attended', 'Monkey F, crocodile attended', 'Monkeys N + F, monkey attended'}, ...
        'stim', {'N', 'F_trueRF', 'N'}, 'zcap', {[-0.2 0.3], [-0.4 0.3], [-0.2 0.2]});
    OUT_NAME = 'fig4a_nature_preferred'; SHOW_D = true;
end
if ~exist('OUT_NAME', 'var'), OUT_NAME = 'fig4a_nature_rows'; end
if ~exist('SHOW_D', 'var'), SHOW_D = false; end
if ~exist('D_STYLE', 'var'), D_STYLE = 'objects'; end   % 'objects' (object means) | 'positions' (per position on each animal)
if ~exist('KEY_X', 'var'), KEY_X = 8.2; end
nRow = numel(ROWS);
STIM_ALIGN = 'F_trueRF';
CLIM = 0.15;                                    % one colour scale for all rows
SURF_SMOOTH_MS = 60;
COL_ATT = [46 184 84] / 255; COL_DIS = [140 71 184] / 255; GREY = [.55 .55 .55]; REF = [200 200 200] / 255;
COL_ANIM = [0.30 0.42 0.22; 0.55 0.33 0.18];    % crocodile, monkey
FS = 6; FS_S = 5; FS_L = 8; LW_AX = 0.5;
MINUS = char(8722);
nPos = 9;
names = {'Background', 'Border', 'Centre', 'Border', 'Gap', 'Border', 'Centre', 'Border', 'Background'};
cm = load([CODE_DIR 'cmap_3d.mat']);

for i = 1:nRow
    if strcmp(ROWS(i).src, 'EQ')
        % equal weight: each monkey's estimate in its own view, then the plain mean of the two;
        % SE from the two independent hierarchical bootstraps, normal-approximation CI and P (Holm)
        aN = loadRow(OUT_DIR, 'N', TAG, ROWS(i).views{1});
        aF = loadRow(OUT_DIR, 'F', TAG, ROWS(i).views{2});
        a = aN;
        a.aW = (aN.aW + aF.aW) / 2; a.se = sqrt(aN.se .^ 2 + aF.se .^ 2) / 2;
        a.ci = a.aW + [-1 1] * 1.96 .* a.se;
        a.pHolm = holm(2 * normcdf(-abs(a.aW) ./ a.se));
        a.aT = (aN.aT + aF.aT) / 2;
        a.con = (aN.con + aF.con) / 2;
        seC = sqrt(((aN.conCI(:, 2) - aN.conCI(:, 1)) / 3.92) .^ 2 + ((aF.conCI(:, 2) - aF.conCI(:, 1)) / 3.92) .^ 2) / 2;
        a.conCI = a.con + [-1 1] * 1.96 .* seC;
        view_i = ROWS(i).views{1};
    else
        a = loadRow(OUT_DIR, ROWS(i).src, TAG, ROWS(i).view);
        view_i = ROWS(i).view;
    end
    a.view = view_i;
    A(i) = a; %#ok<SAGROW>
    fprintf('row %d (%s): object contrast %+.3f [%+.3f %+.3f]; per position %s\n', i, ROWS(i).lab, a.con(1), a.conCI(1, :), ...
        mat2str(round(a.aW' * 1000) / 1000));
end

W = 18.3; rowH = 5.2; H = 0.3 + nRow * rowH + 4.3 * SHOW_D + 0.3 * ~SHOW_D;
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W H], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', FS, ...
    'DefaultTextFontSize', FS, 'DefaultAxesLineWidth', LW_AX, 'DefaultAxesTickDir', 'out', ...
    'DefaultAxesTickLength', [0.02 0.02], 'DefaultAxesBox', 'off', 'DefaultAxesXColor', 'k', ...
    'DefaultAxesYColor', 'k', 'DefaultAxesZColor', 'k');
letter = @(x, y, s) annotation(fig, 'textbox', [x y - 0.4 0.6 0.4] ./ [W H W H], 'String', s, 'EdgeColor', 'none', ...
    'FontName', 'Arial', 'FontSize', FS_L, 'FontWeight', 'bold', 'Margin', 0, 'VerticalAlignment', 'top');
label = @(x, y, s) annotation(fig, 'textbox', [x y - 0.4 8 0.4] ./ [W H W H], 'String', s, 'EdgeColor', 'none', ...
    'FontName', 'Arial', 'FontSize', FS, 'Margin', 0, 'VerticalAlignment', 'top', 'Interpreter', 'none');

for i = 1:nRow
    a = A(i); y0 = H - 0.3 - rowH * i;          % bottom of the row
    letter(0.05, y0 + rowH, char('a' + i - 1));
    label(0.45, y0 + rowH - 0.05, ROWS(i).lab);

    % example stimulus with the 9 RF positions
    drawStim(fig, [0.15 y0 + 0.55 3.6 3.9], fullfile(OUT_DIR, 'stim'), ROWS(i).stim, STIM_ALIGN, a.view, ...
        COL_ATT, COL_DIS, GREY, FS_S);

    % smooth surface with lines along each position and across positions at t = 0
    ax = axes(fig, 'Units', 'centimeters', 'Position', [4.7 y0 + 0.45 6.4 4.1]); hold(ax, 'on');
    tK = a.tbin >= -100 & a.tbin <= 500; tR = a.tbin(tK);
    zl = ROWS(i).zcap;
    M = smoothdata(a.aT(:, tK), 2, 'gaussian', SURF_SMOOTH_MS / 5);
    yF = 1:0.1:nPos;
    Z = interp1(1:nPos, M, yF, 'pchip');
    Z = min(max(Z, zl(1)), zl(2));
    surf(ax, tR, yF, Z, 'EdgeColor', 'none', 'FaceColor', 'interp');
    dz = 0.006 * diff(zl);
    for p = 1:nPos
        plot3(ax, tR, p * ones(size(tR)), Z(abs(yF - p) < 1e-9, :) + dz, 'k', 'LineWidth', 0.4);
    end
    [~, t0] = min(abs(tR));
    plot3(ax, tR(t0) * ones(size(yF)), yF, Z(:, t0)' + dz, 'k', 'LineWidth', 0.4);
    colormap(ax, cm.cmap_3d); clim(ax, [-CLIM CLIM]);
    axis(ax, [-100 500 0.5 nPos + 0.5 zl]); view(ax, [-61 42]); grid(ax, 'off');
    zt = 0.1 * (ceil(zl(1) / 0.1):floor(zl(2) / 0.1));
    set(ax, 'YDir', 'reverse', 'XTick', 0:200:400, 'YTick', 1:nPos, 'ZTick', zt, 'Color', 'none');
    fixMinus(ax, 'Z');
    zlabel(ax, ['Att ' MINUS ' dist']);
    xlabel(ax, 'Time (ms)'); ylabel(ax, 'Position');
    if i == 1
        cb = colorbar(ax, 'Units', 'centimeters', 'Position', [11.35 y0 + 2.0 0.15 1.8], 'TickDirection', 'out', ...
            'Ticks', [-0.1 0 0.1], 'LineWidth', LW_AX, 'FontSize', FS_S);
        cb.TickLabels = strrep(cb.TickLabels, '-', MINUS);
        cb.Label.String = ['Att ' MINUS ' dist']; cb.Label.FontSize = FS_S;
    end

    % 200-500 ms per position
    ax = axes(fig, 'Units', 'centimeters', 'Position', [12.9 y0 + 0.75 2.3 3.9]); hold(ax, 'on');
    xlR = 0.05 * ceil(max(abs(a.ci(:))) / 0.05 + 0.1);
    patch(ax, [-xlR xlR xlR -xlR], [1.5 1.5 4.5 4.5], COL_ATT, 'FaceAlpha', 0.13, 'EdgeColor', 'none');
    patch(ax, [-xlR xlR xlR -xlR], [5.5 5.5 8.5 8.5], COL_DIS, 'FaceAlpha', 0.13, 'EdgeColor', 'none');
    plot(ax, [0 0], [0.5 nPos + 0.5], 'Color', REF, 'LineWidth', LW_AX);
    plot(ax, a.aW, 1:nPos, '-', 'Color', [.5 .5 .5], 'LineWidth', 0.5);
    for p = 1:nPos
        c = GREY;
        if p >= 2 && p <= 4, c = COL_ATT; elseif p >= 6 && p <= 8, c = COL_DIS; end
        plot(ax, a.ci(p, :), [p p], 'Color', c, 'LineWidth', 1);
        plot(ax, a.aW(p), p, 'o', 'MarkerSize', 3, 'MarkerFaceColor', c, 'MarkerEdgeColor', 'w', 'LineWidth', 0.3);
        s = stars(a.pHolm(p));
        if ~isempty(s)
            text(ax, a.aW(p), p - 0.33, s, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontSize', FS_S);
        end
    end
    xt = [-0.1 0 0.1]; if xlR >= 0.25, xt = [-0.2 0 0.2]; end
    set(ax, 'YDir', 'reverse', 'YLim', [0.5 nPos + 0.5], 'XLim', [-xlR xlR], 'XTick', xt, 'YTick', 1:nPos, ...
        'YTickLabel', compose('%d %s', (1:nPos)', string(names')), 'YAxisLocation', 'right', 'FontSize', FS_S);
    fixMinus(ax, 'X');
    xlabel(ax, ['Att ' MINUS ' dist'], 'FontSize', FS);
end

if SHOW_D && strcmp(D_STYLE, 'positions')
% d: attended - unattended at each position on each animal, per monkey
letter(0.05, 4.3, char('a' + nRow));
MKS = 'NF'; ANIM = {'Crocodile', 'Monkey'};
for m = 1:2
    R = loadRow(OUT_DIR, MKS(m), TAG, 'crocodile');               % recorded: crocodile at 2-4
    E = {R.aW(2:4), -R.aW([8 7 6])};                              % outer border, centre, inner border
    C = {R.ci(2:4, :), -R.ci([8 7 6], [2 1])};
    axD = axes(fig, 'Units', 'centimeters', 'Position', [1.3 + (m - 1) * 4.3, 0.95, 3.4, 2.75]); hold(axD, 'on');
    plot(axD, [0.6 3.4], [0 0], 'Color', REF, 'LineWidth', LW_AX);
    for o = 1:2
        x = (1:3) + (o - 1.5) * 0.22;
        for k = 1:3
            plot(axD, [x(k) x(k)], C{o}(k, :), '-', 'Color', COL_ANIM(o, :), 'LineWidth', 0.9);
        end
        plot(axD, x, E{o}, '-', 'Color', COL_ANIM(o, :), 'LineWidth', 0.5);
        hD(o) = plot(axD, x, E{o}, 'o', 'MarkerSize', 3, 'MarkerFaceColor', COL_ANIM(o, :), 'MarkerEdgeColor', 'w', ...
            'LineWidth', 0.3); %#ok<SAGROW>
    end
    set(axD, 'XLim', [0.6 3.4], 'YLim', [-0.15 0.3], 'YTick', [-0.1 0 0.1 0.2 0.3], 'XTick', 1:3, ...
        'XTickLabel', {'Outer', 'Centre', 'Inner'}, 'FontSize', FS_S);
    fixMinus(axD, 'Y');
    title(axD, sprintf('Monkey %s', MKS(m)), 'FontWeight', 'normal', 'FontSize', FS);
    if m == 1, ylabel(axD, ['Attended ' MINUS ' unattended'], 'FontSize', FS); else, set(axD, 'YTickLabel', []); end
end
lg = legend(axD, hD, ANIM, 'Box', 'off', 'FontSize', FS_S, 'Units', 'centimeters', 'Position', [9.0 2.9 1.8 0.7]);
lg.ItemTokenSize = [8 8];
end

if SHOW_D && strcmp(D_STYLE, 'objects')
% d: attention effect on each animal
letter(0.05, 4.3, char('a' + nRow));
axP = axes(fig, 'Units', 'centimeters', 'Position', [1.3 0.85 3.4 3.0]); hold(axP, 'on');
plot(axP, [0.5 2.5], [0 0], 'Color', REF, 'LineWidth', LW_AX);
keys = {'(crocodile)', '(monkey)'}; ANIM = {'Crocodile', 'Monkey'};
for m = 1:2
    for o = 1:2
        j = find(contains(A(m).CON(:, 1), keys{o}));
        x = m + (o - 1.5) * 0.3;
        plot(axP, [x x], A(m).conCI(j, :), '-', 'Color', COL_ANIM(o, :), 'LineWidth', 1);
        hP(o) = plot(axP, x, A(m).con(j), 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', COL_ANIM(o, :), ...
            'MarkerEdgeColor', 'w', 'LineWidth', 0.3); %#ok<SAGROW>
    end
end
set(axP, 'XLim', [0.5 2.5], 'YLim', [-0.05 0.2], 'YTick', [0 0.1 0.2], 'XTick', 1:2, ...
    'XTickLabel', {'Monkey N', 'Monkey F'});
ylabel(axP, 'Attended - unattended');
axP.YLabel.String = ['Attended ' MINUS ' unattended'];
lg = legend(axP, hP, ANIM, 'Box', 'off', 'FontSize', FS_S, 'Units', 'centimeters', 'Position', [4.8 2.9 1.8 0.7]);
lg.ItemTokenSize = [8 8];
end

if SHOW_D
% colour key for the position categories
axK = axes(fig, 'Units', 'centimeters', 'Position', [KEY_X 1.3 5 2.2], 'Visible', 'off'); hold(axK, 'on');
set(axK, 'XLim', [0 5], 'YLim', [0 3]);
KEY = {COL_ATT, 'Attended object (positions 2' + string(char(8211)) + '4)'; ...
       COL_DIS, 'Distractor object (positions 6' + string(char(8211)) + '8)'; ...
       GREY, 'Background (1, 9) and gap (5)'};
for k = 1:3
    yk = 3 - k * 0.8;
    plot(axK, 0.2, yk, 'o', 'MarkerSize', 5, 'MarkerFaceColor', KEY{k, 1}, 'MarkerEdgeColor', 'w', 'LineWidth', 0.4);
    text(axK, 0.5, yk, KEY{k, 2}, 'FontSize', FS, 'VerticalAlignment', 'middle');
end

end

% export at exact size
set(fig, 'Renderer', 'painters', 'PaperUnits', 'centimeters', 'PaperSize', [W H], 'PaperPosition', [0 0 W H]);
base = fullfile(OUT_DIR, OUT_NAME);
print(fig, [base '.pdf'], '-dpdf', '-vector');
print(fig, [base '.png'], '-dpng', '-r300');

function a = loadRow(OUT_DIR, M, TAG, view)
L = load(fullfile(OUT_DIR, sprintf('fig4a_final_%s%s.mat', M, TAG)));
a = struct('aW', L.aW(:), 'se', L.se(:), 'ci', L.ci, 'pHolm', L.pHolm(:), 'aT', L.aT, 'tbin', L.tbin, 'WIN', L.WIN, ...
    'CON', {L.CON}, 'con', L.con, 'conCI', L.conCI);
if strcmp(view, 'monkey')                       % monkey attended - crocodile attended, monkey at 2-4
    rv = 9:-1:1;
    a.aW = -a.aW(rv); a.se = a.se(rv); a.ci = -a.ci(rv, [2 1]); a.pHolm = a.pHolm(rv); a.aT = -a.aT(rv, :);
end
end

function ph = holm(p)
[~, ord] = sort(p(:)); k = numel(p); ph = zeros(size(p));
ph(ord) = min(1, cummax((k - (1:k)' + 1) .* p(ord)));
end

function drawStim(fig, pos, stimDir, tag, alignTag, view, COL_ATT, COL_DIS, GREY, FS)
% example stimulus with the 9 RF positions (true RF size), rotated to the
% reference orientation; numbers outside the arc around the start cue
if strcmp(view, 'monkey')
    img = imread(fullfile(stimDir, sprintf('fig4_stim_9pos_%s_fg1.png', tag)));
else
    img = imread(fullfile(stimDir, sprintf('fig4_stim_9pos_%s.png', tag)));
end
P = readtable(fullfile(stimDir, sprintf('fig4_stim_9pos_points_%s.csv', tag)));
if ~strcmp(tag, alignTag)
    R = readtable(fullfile(stimDir, sprintf('fig4_stim_9pos_points_%s.csv', alignTag)));
    va = @(T) atan2(-(T.y - T.cue_y(1)), T.x - T.cue_x(1));
    th = angle(mean(exp(1i * (va(R) - va(P)))));
    bg = double(img(5, 5, :));
    mask = imrotate(ones(size(img, 1), size(img, 2)), rad2deg(th), 'bilinear', 'loose');
    mask = min(1, max(0, (mask - 0.02) / 0.96));
    imgR = double(imrotate(img, rad2deg(th), 'bilinear', 'loose'));
    for k = 1:size(imgR, 3), imgR(:, :, k) = imgR(:, :, k) + (1 - mask) * bg(k); end
    imgR = uint8(min(255, imgR));
    c0 = [(size(img, 2) + 1) / 2, (size(img, 1) + 1) / 2];
    c1 = [(size(imgR, 2) + 1) / 2, (size(imgR, 1) + 1) / 2];
    rot = @(x, y) deal(c1(1) + (x - c0(1)) * cos(th) + (y - c0(2)) * sin(th), ...
                       c1(2) - (x - c0(1)) * sin(th) + (y - c0(2)) * cos(th));
    [P.x, P.y] = rot(P.x, P.y);
    [cxr, cyr] = rot(P.cue_x(1), P.cue_y(1)); P.cue_x(:) = cxr; P.cue_y(:) = cyr;
    img = imgR;
end
ax = axes(fig, 'Units', 'centimeters', 'Position', pos); hold(ax, 'on');
image(ax, img); axis(ax, 'image'); set(ax, 'YDir', 'reverse', 'Visible', 'off');
cx = P.cue_x(1); cy = P.cue_y(1);
ang = unwrap(atan2(P.y - cy, P.x - cx)); rad = hypot(P.x - cx, P.y - cy);
u = linspace(1, height(P), 200);
aU = interp1(1:height(P), ang, u, 'pchip'); rU = interp1(1:height(P), rad, u, 'pchip');
plot(ax, cx + rU .* cos(aU), cy + rU .* sin(aU), ':', 'Color', [1 1 1] * 0.95, 'LineWidth', 0.6);
t = linspace(0, 2 * pi, 60);
for q = 1:height(P)
    if strcmp(view, 'monkey'), qL = 10 - q; else, qL = q; end
    c = GREY;
    if qL >= 2 && qL <= 4, c = COL_ATT; elseif qL >= 6 && qL <= 8, c = COL_DIS; end
    r = P.rf_radius(q);
    patch(ax, P.x(q) + r * cos(t), P.y(q) + r * sin(t), c, 'FaceAlpha', 0.85, 'EdgeColor', 'w', 'LineWidth', 0.4);
    d = [P.x(q) - cx, P.y(q) - cy]; d = d / norm(d);
    tp = [P.x(q), P.y(q)] + d * (r + 14);
    if tp(1) < 10 || tp(1) > size(img, 2) - 10 || tp(2) < 10 || tp(2) > size(img, 1) - 10
        tp = [P.x(q), P.y(q)] - d * (r + 14);
    end
    text(ax, tp(1), tp(2), num2str(qL), 'Color', 'w', 'FontWeight', 'bold', 'FontSize', FS, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end
end

function fixMinus(ax, which)
% proper minus signs in numeric tick labels
t = get(ax, [which 'Tick']);
set(ax, [which 'TickLabel'], strrep(compose('%g', t(:)), '-', char(8722)));
end

function s = stars(p)
if p < 0.001, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; else, s = ''; end
end
