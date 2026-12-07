%% it_rf_arrays_N.m
% Monkey N: RF location and size per array (9-16), next to the implant photo.
% One panel per array: a circle for every channel with a THINGS RF fit
% (diameter = RF size) and a thick circle for the array median (median x,
% median y, median size). RFs of arrays 9-12 are shaded grey underneath.
% Channel selection = the rule of the lines-pipeline RF plot
% (analyses/exploratory/RFs.m): centre and widths finite, widths > 0, and
% |x| <= 200 and |y| <= 200 (THINGS units, px) to drop failed fits. No SNR
% selection.
% Two labels per array:
%   colour of the RFs = region in the photo / Blackrock sheet: V4 (A11) blue,
%                       IT/V4 (A9, A10, A12) green, IT (A13-16) orange
%   tag + frame       = area used in our analyses: V4 = A9-12 (indigo),
%                       IT = A13-16 (dark red); rings on the photo likewise
% RFs: THINGS_RF1s_N.mat, px -> deg at 28.9 px/deg (THINGS session; the 44.82 used
% elsewhere in the code is wrong: THINGS px vs sparse-noise deg gives ~26-28 px/deg).
% SRC = 'sn' uses Maureen's sparse-noise RFs instead (see load_rf_N.m: Gaussian
% centres, size = FWHM, ecc <= 12 deg, fit r^2 >= RS_MIN; dashed box = mapped area).
% Output: results/dataset_pooling/it_profile/it_rf_arrays_N<tag>.png / .pdf / .mat
%   tag '' = THINGS, '_sn' = sparse noise with fit r^2 cut, '_sn_all' = no r^2 cut
%
% Inputs (workspace, optional): SRC ('things' | 'sn'), MAXPX (200), PPD (28.9), RS_MIN (0.5)

if ~exist('MAXPX', 'var'), MAXPX = 200; end
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
FIG = [ROOT 'results\dataset_pooling\it_profile'];
if ~exist('PPD', 'var'), PPD = 28.9; end   % THINGS session px/deg (user, 2026-11-11; code's 44.82 is wrong)
ARR = 9:16;
REG = {'V1/V2','V1/V2','V1','V1','V1','V1','V1','V1','IT/V4','IT/V4','V4','IT/V4','IT','IT','IT','IT'};
COL = containers.Map({'V4', 'IT/V4', 'IT'}, {[0.05 0.55 0.95], [0.10 0.70 0.25], [0.95 0.50 0.00]});
ANA = {'V4', 'V4', 'V4', 'V4', 'IT', 'IT', 'IT', 'IT'};                 % analysis split for arrays 9-16
ACOL = containers.Map({'V4', 'IT'}, {[0.25 0.20 0.60], [0.65 0.10 0.15]});
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');

%% RFs (THINGS or sparse noise), selection in load_rf_N.m
if ~exist('SRC', 'var'), SRC = 'things'; end
if ~exist('RS_MIN', 'var'), RS_MIN = 0.5; end
RF = load_rf_N(SRC, 'PPD', PPD, 'MAXPX', MAXPX, 'RS_MIN', RS_MIN);
c = RF.c; sz = RF.sz; keep = RF.keep; nFit = RF.nFit; selTag = RF.label;
arr = ceil((1:1024)' / 64);

%% per-array table
Tb = table();
for a = ARR
    s = arr == a; k = s & keep;
    Tb = [Tb; table(a, string(REG{a}), string(ANA{a - 8}), sum(s & nFit), sum(s & nFit & ~keep), sum(k), median(real(c(k))), median(imag(c(k))), ...
        median(abs(c(k))), median(sz(k)), prctile(sz(k), 25), prctile(sz(k), 75), ...
        'VariableNames', {'array', 'sheet', 'analysis', 'nFit', 'nRejected', 'nKept', 'medX', 'medY', 'medEcc', 'medSize', 'size25', 'size75'})]; %#ok<AGROW>
end
disp(Tb);
save(fullfile(FIG, ['it_rf_arrays_N' RF.tag '.mat']), 'Tb', 'keep', 'MAXPX', 'PPD', 'SRC', 'RS_MIN');

%% figure: photo | 2 x 4 array panels, summary strips below
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 24 16.4], 'Visible', 'off');
th = linspace(0, 2 * pi, 120); lim = 14;

% implant photo (Blackrock sheet), arrays 9-16 outlined in their colour
img = imread(fullfile(FIG, 'N_array_map_photo.png'));
MP = load(fullfile(FIG, 'it_map_N.mat')); POS = MP.POS;
crop = img(60:1240, 470:1020, :); off = [469 59];
ax = axes(fig, 'Units', 'centimeters', 'Position', [0.3 3.4 5.4 11.9]);
image(ax, crop); axis(ax, 'image', 'off'); hold(ax, 'on');
for a = ARR
    p = POS(a, :) - off;
    plot(ax, p(1) + 78 * cos(th), p(2) + 78 * sin(th), '-', 'Color', 'w', 'LineWidth', 3.2);
    plot(ax, p(1) + 78 * cos(th), p(2) + 78 * sin(th), '-', 'Color', ACOL(ANA{a - 8}), 'LineWidth', 1.8);
end
title(ax, {'Implant (Blackrock sheet colours)', 'rings = our analysis split'}, 'FontSize', 7.5, 'FontWeight', 'normal');
tl = {'\color[rgb]{0.25 0.20 0.60}\bf\circ analysis V4 (A9-12)', '\color[rgb]{0.65 0.10 0.15}\bf\circ analysis IT (A13-16)'};
text(ax, 0.02, -0.03, tl, 'Units', 'normalized', 'FontSize', 6.8, 'VerticalAlignment', 'top', 'Interpreter', 'tex');
text(ax, -0.04, 1.06, 'A', 'Units', 'normalized', 'FontSize', 11, 'FontWeight', 'bold');

% array panels
w = 3.75; h = 3.75; gx = 0.55; gy = 1.05; x0 = 6.6; y0 = 6.0;
pool = find(arr >= 9 & arr <= 12 & keep);
for j = 1:8
    a = ARR(j); r_ = floor((j - 1) / 4); c_ = mod(j - 1, 4);
    ax = axes(fig, 'Units', 'centimeters', 'Position', [x0 + c_ * (w + gx), y0 + (1 - r_) * (h + gy), w, h]); hold(ax, 'on');
    for i = pool'
        patch(ax, real(c(i)) + sz(i) / 2 * cos(th), imag(c(i)) + sz(i) / 2 * sin(th), [0.5 0.5 0.5], 'FaceAlpha', 0.015, 'EdgeColor', 'none');
    end
    cc = COL(REG{a});
    s = find(arr == a & keep);
    for i = s', plot(ax, real(c(i)) + sz(i) / 2 * cos(th), imag(c(i)) + sz(i) / 2 * sin(th), 'Color', [cc 0.35], 'LineWidth', 0.4); end
    plot(ax, real(c(s)), imag(c(s)), '.', 'Color', cc, 'MarkerSize', 4);
    mc = median(real(c(s))) + 1i * median(imag(c(s))); ms = median(sz(s));
    plot(ax, real(mc) + ms / 2 * cos(th), imag(mc) + ms / 2 * sin(th), 'Color', cc * 0.65, 'LineWidth', 2);
    plot(ax, real(mc), imag(mc), 'o', 'MarkerFaceColor', cc * 0.65, 'MarkerEdgeColor', 'w', 'MarkerSize', 5);
    plot(ax, [-lim lim], [0 0], ':', [0 0], [-lim lim], ':', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.5);
    plot(ax, [-0.7 0.7], [0 0], 'k', [0 0], [-0.7 0.7], 'k', 'LineWidth', 1);
    if ~isempty(RF.box), b = RF.box; plot(ax, b([1 2 2 1 1]), b([3 3 4 4 3]), '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 0.6); end
    ac = ACOL(ANA{j});
    set(ax, 'DataAspectRatio', [1 1 1], 'XLim', [-lim lim], 'YLim', [-lim lim], 'FontSize', 6, 'TickDir', 'out', 'Box', 'on', ...
        'XTick', -10:5:10, 'YTick', -10:5:10, 'XColor', ac, 'YColor', ac, 'LineWidth', 1.3);
    text(ax, 0.97, 0.96, ['analysis ' ANA{j}], 'Units', 'normalized', 'FontSize', 6, 'FontWeight', 'bold', 'Color', 'w', ...
        'BackgroundColor', ac, 'Margin', 1, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
    if c_ == 0, ylabel(ax, 'deg', 'FontSize', 6.5); end
    if r_ == 1, xlabel(ax, 'deg', 'FontSize', 6.5); end
    title(ax, sprintf('A%d  sheet: %s   (n = %d)', a, REG{a}, numel(s)), 'FontSize', 7.5, 'Color', cc * 0.8, 'FontWeight', 'bold');
    text(ax, 0.03, 0.04, sprintf('median size %.1f°, ecc %.1f°', ms, median(abs(c(s)))), 'Units', 'normalized', 'FontSize', 5.8, 'Color', [0.25 0.25 0.25]);
    if j == 1, text(ax, -0.22, 1.16, 'B', 'Units', 'normalized', 'FontSize', 11, 'FontWeight', 'bold'); end
end
boxNote = ''; if ~isempty(RF.box), boxNote = ' Dashed box = area covered by the sparse-noise grid.'; end
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [6.5 15.45 17.3 0.8], 'EdgeColor', 'none', 'FontSize', 6.8, 'String', ...
    sprintf(['RFs per array (%s). Thin circles = channels, thick = array median (median centre, median size); ' ...
     'grey shading = all RFs of arrays 9-12; + = fixation. RF colour = Blackrock sheet region; ' ...
     'frame + tag = our analysis split (indigo V4, dark red IT).%s'], selTag, boxNote));

% summary strips
rng(1);
SUM = {sz, 'RF size (deg)', 'RF size per array (bar = median)'; abs(c), 'RF eccentricity (deg)', 'RF centre distance from fixation'};
for p = 1:2
    ax = axes(fig, 'Units', 'centimeters', 'Position', [7.3 + (p - 1) * 8.6, 1.4, 7.3, 3.3]); hold(ax, 'on');
    v = SUM{p, 1};
    for j = 1:8
        a = ARR(j); cc = COL(REG{a}); s = arr == a & keep;
        scatter(ax, j + (rand(sum(s), 1) - 0.5) * 0.4, v(s), 6, cc, 'filled', 'MarkerFaceAlpha', 0.35);
        plot(ax, [j - 0.3 j + 0.3], [1 1] * median(v(s)), '-', 'Color', cc * 0.65, 'LineWidth', 2);
    end
    set(ax, 'FontSize', 6.5, 'TickDir', 'out', 'Box', 'off', 'XTick', 1:8, 'XTickLabel', "A" + string(ARR), 'XLim', [0.4 8.6]);
    if p == 1, set(ax, 'YScale', 'log', 'YTick', [1 2 4 8 16 32], 'YLim', [0.8 30]); end
    ylabel(ax, SUM{p, 2}); title(ax, SUM{p, 3}, 'FontSize', 7.5, 'FontWeight', 'bold');
    if p == 1, text(ax, -0.16, 1.12, 'C', 'Units', 'normalized', 'FontSize', 11, 'FontWeight', 'bold'); end
    xline(ax, 4.5, ':', 'Color', [0.6 0.6 0.6]);
    yl = ylim(ax); ylim(ax, yl);                                   % brackets below the array labels
    if p == 1, yb = yl(1) / 1.75; else, yb = yl(1) - 0.20 * diff(yl); end
    plot(ax, [0.7 4.3], [yb yb], '-', 'Color', ACOL('V4'), 'LineWidth', 2.5, 'Clipping', 'off');
    plot(ax, [4.7 8.3], [yb yb], '-', 'Color', ACOL('IT'), 'LineWidth', 2.5, 'Clipping', 'off');
    text(ax, 2.5, yb, 'analysis V4', 'FontSize', 6, 'FontWeight', 'bold', 'Color', ACOL('V4'), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
    text(ax, 6.5, yb, 'analysis IT', 'FontSize', 6, 'FontWeight', 'bold', 'Color', ACOL('IT'), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
end
exportgraphics(fig, fullfile(FIG, ['it_rf_arrays_N' RF.tag '.png']), 'Resolution', 300);
exportgraphics(fig, fullfile(FIG, ['it_rf_arrays_N' RF.tag '.pdf']), 'ContentType', 'vector');
close(fig);
