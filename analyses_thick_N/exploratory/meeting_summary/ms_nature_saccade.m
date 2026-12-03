%% ms_nature_saccade.m
% Nature-style figure (183 mm): timing of attentional enhancement vs saccade timing,
% monkey N, lines and thick2 datasets.
%   a  timeline: attention onset per area (thick2: elastic-net t0, thick to thin width;
%      lines: T-D onset, matched-unit analysis) vs go signal and saccade times
%   b  saccade latency re the go signal (correct trials)
%   c  onset shift, fastest minus slowest 25% of RT, all correct trials (anticipatory
%      saccades included); observed minus permutation-null mean
%   d  late (300-500 ms) T-D difference, fastest minus slowest 25%
%   e  two example T-D time courses (fastest vs slowest 25%)
% Data: sacc_times_N.mat (extract_sacc_times_N.m), rtm_<lines|thick2>_<all|nonant>.mat
% (rt_q25_matched.m), en_nature_cache_N.mat (en_nature_compute.m, margin rule).
% Output: results_thick/saccade_rt/nature/Fig_saccade_attention.pdf/.png + _stats.txt
S = ms_style();
rtDir = fullfile(S.root, 'results_thick', 'saccade_rt');
outDir = fullfile(rtDir, 'nature');  if ~exist(outDir, 'dir'), mkdir(outDir); end
ST = load(fullfile(rtDir, 'sacc_times_N.mat'), 'S');  ST = ST.S;
dsets = {'lines', 'thick2'};  vars = {'all', 'nonant'};
for i = 1:2, for j = 1:2, Q.(dsets{i}).(vars{j}) = load(fullfile(rtDir, sprintf('rtm_%s_%s.mat', dsets{i}, vars{j}))); end, end
NAT = load(fullfile(S.root, 'results_thick', 'elastic_net_decoder', 'en_nature_cache_N.mat'));  NAT = NAT.NAT.margin;
areas = {'V1', 'V4', 'IT'};
C.lines = [0.30 0.30 0.30];  C.thick2 = [0.55 0.30 0.65];  C.fast = [0.90 0.40 0.15];  C.slow = [0.10 0.25 0.50];
C.ref = [0.75 0.75 0.75];  C.ink = [0.15 0.15 0.15];
FS = 6;  FSL = 7;  FSA = 5.5;

W = 183;  H = 118;
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W / 10 H / 10], 'Renderer', 'painters', ...
    'InvertHardcopy', 'off', 'Visible', 'off');
set(fig, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', FS, 'DefaultTextFontSize', FS);
st = {};

%% a: timeline
ax = mm_axes(fig, 12, 6, 100, 40, H);
edges = 0:20:1100;  medS = nan(1, 2);
for i = 1:2
    s = ST.(dsets{i});  ok = s.correct == 1 & isfinite(s.sacc_ms);
    c = histcounts(s.sacc_ms(ok), edges);  c = c / max(c) * 0.95;
    patch(ax, repelem(edges, 2), [0 repelem(c, 2) 0], C.(dsets{i}), 'FaceAlpha', 0.22, 'EdgeColor', C.(dsets{i}), 'LineWidth', 0.6);
    medS(i) = median(s.sacc_ms(ok));
end
tOn = nan(3, 2);
for a = 1:3
    y = 1.2 + 0.3 * (3 - a);
    F = NAT.(areas{a}).fit.shared;  t0 = F.t0;                       % thin, medium, thick
    plot(ax, [t0(3) t0(1)], [y y] + 0.07, '-', 'Color', C.thick2, 'LineWidth', 2.5);
    tl = mean(Q.lines.all.RES(a).R.t0all);
    plot(ax, tl, y - 0.07, 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', C.lines, 'MarkerEdgeColor', 'w', 'LineWidth', 0.3);
    text(ax, -12, y, areas{a}, 'HorizontalAlignment', 'right', 'FontSize', FSL, 'FontWeight', 'bold');
    tOn(a, :) = [mean(t0([1 3])), tl];
end
plot(ax, [0 0], [0 2.1], '-', 'Color', C.ink, 'LineWidth', 0.6);
plot(ax, [500 500], [0 2.1], '--', 'Color', C.ink, 'LineWidth', 0.6);
text(ax, 6, 2.08, 'Stimulus', 'VerticalAlignment', 'top', 'FontSize', FS);
text(ax, 506, 2.08, 'Go signal (fixed delay)', 'VerticalAlignment', 'top', 'FontSize', FS);
text(ax, 720, 0.72, sprintf('Saccades (correct trials)\nmedian %.0f ms (lines), %.0f ms (thick2)', medS), 'FontSize', FS);
xlim(ax, [-100 1100]);  ylim(ax, [0 2.1]);
set(ax, 'YTick', [], 'YColor', 'none', 'XTick', 0:100:1100);
xlabel(ax, 'Time from stimulus onset (ms)', 'FontSize', FSL);
% key
kx = 650;  ky = [1.9 1.72 1.54 1.36];
plot(ax, kx + [0 40], ky(1) * [1 1], '-', 'Color', C.thick2, 'LineWidth', 2.5);
text(ax, kx + 48, ky(1), ['Attention onset, thick2 (thick ' char(8594) ' thin)'], 'FontSize', FSA);
plot(ax, kx + 20, ky(2), 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', C.lines, 'MarkerEdgeColor', 'w');
text(ax, kx + 48, ky(2), 'Attention onset, lines', 'FontSize', FSA);
patch(ax, kx + [0 40 40 0], ky(3) + [-0.05 -0.05 0.05 0.05], C.lines, 'FaceAlpha', 0.22, 'EdgeColor', C.lines, 'LineWidth', 0.5);
text(ax, kx + 48, ky(3), 'Saccade times, lines', 'FontSize', FSA);
patch(ax, kx + [0 40 40 0], ky(4) + [-0.05 -0.05 0.05 0.05], C.thick2, 'FaceAlpha', 0.22, 'EdgeColor', C.thick2, 'LineWidth', 0.5);
text(ax, kx + 48, ky(4), 'Saccade times, thick2', 'FontSize', FSA);
st{end + 1} = sprintf('a: thick2 elastic-net t0 thin..thick V1 %s V4 %s IT %s ms; lines matched T-D onset (mean fast/slow) %s ms; saccade median lines %.0f thick2 %.0f ms re stimulus', ...
    mat2str(round(NAT.V1.fit.shared.t0)), mat2str(round(NAT.V4.fit.shared.t0)), mat2str(round(NAT.IT.fit.shared.t0)), mat2str(round(tOn(:, 2)')), medS);

%% b: RT re go
ax = mm_axes(fig, 135, 6, 42, 40, H);
e2 = -100:10:400;  pAnt = nan(1, 2);
patch(ax, [-100 100 100 -100], [0 0 0.13 0.13], [0.94 0.94 0.94], 'EdgeColor', 'none');
for i = 1:2
    s = ST.(dsets{i});  ok = s.correct == 1 & isfinite(s.rt_go_ms);
    c = histcounts(s.rt_go_ms(ok), e2, 'Normalization', 'probability');
    stairs(ax, e2, [c c(end)], '-', 'Color', C.(dsets{i}), 'LineWidth', 0.9);
    pAnt(i) = mean(s.rt_go_ms(ok) < 100);
end
text(ax, 0, 0.127, {'Anticipatory', '(< 100 ms)'}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', FSA, 'Color', [0.45 0.45 0.45]);
text(ax, 395, 0.12, sprintf('Lines: %.0f%% anticipatory', 100 * pAnt(1)), 'HorizontalAlignment', 'right', 'FontSize', FSA, 'Color', C.lines);
text(ax, 395, 0.107, sprintf('Thick2: %.0f%% anticipatory', 100 * pAnt(2)), 'HorizontalAlignment', 'right', 'FontSize', FSA, 'Color', C.thick2);
xlim(ax, [-100 400]);  ylim(ax, [0 0.13]);  set(ax, 'XTick', 0:100:400, 'YTick', 0:0.04:0.12);
xlabel(ax, 'Saccade latency re go signal (ms)', 'FontSize', FSL);  ylabel(ax, 'Fraction of correct trials', 'FontSize', FSL);
st{end + 1} = sprintf('b: anticipatory (<100 ms re go) lines %.1f%%, thick2 %.1f%%', 100 * pAnt);

%% c, d: fast - slow
conds = {'lines', 'all'; 'thick2', 'all'};                     % all correct trials, anticipatory saccades included
mkr = {'o', 's'};  fil = [1 1];  nc = size(conds, 1);
axC = mm_axes(fig, 12, 64, 40, 44, H);  axD = mm_axes(fig, 60, 64, 34, 44, H);
for A_ = [axC axD], plot(A_, [0 0], [0.4 9.6], '-', 'Color', C.ref, 'LineWidth', 0.5); end
for a = 1:3
    for k = 1:nc
        R = Q.(conds{k, 1}).(conds{k, 2}).RES(a).R;
        y = (a - 1) * 3 + k;
        col = C.(conds{k, 1});  fc = col;  if ~fil(k), fc = 'w'; end
        dT = R.dT0all - R.nullMean.dT0all;  dL = R.dLateAll - R.nullMean.dLateAll;
        plot(axC, R.CI_dT0all, [y y], '-', 'Color', col, 'LineWidth', 0.7);
        plot(axC, dT, y, mkr{k}, 'MarkerSize', 3.2, 'MarkerEdgeColor', col, 'MarkerFaceColor', fc, 'LineWidth', 0.5);
        text(axC, 178, y, pstr(R.P_dT0all), 'HorizontalAlignment', 'right', 'FontSize', FSA, 'Color', col);
        plot(axD, [0 dL], [y y], '-', 'Color', col, 'LineWidth', 0.7);
        plot(axD, dL, y, mkr{k}, 'MarkerSize', 3.2, 'MarkerEdgeColor', col, 'MarkerFaceColor', fc, 'LineWidth', 0.5);
        text(axD, 0.094, y, pstr(R.P_dLateAll), 'HorizontalAlignment', 'right', 'FontSize', FSA, 'Color', col);
        st{end + 1} = sprintf('%s %s %s: onset fast-slow %+.0f ms [%.0f %.0f] P %.3f | late T-D fast-slow %+.3f P %.3f', ...
            areas{a}, conds{k, 1}, conds{k, 2}, dT, R.CI_dT0all, R.P_dT0all, dL, R.P_dLateAll); %#ok<SAGROW>
    end
end
xlim(axC, [-250 180]);  xlim(axD, [-0.04 0.095]);  set(axD, 'XTick', -0.02:0.02:0.06);
for A_ = [axC axD]
    for a = 1:2, plot(A_, A_.XLim, [1 1] * (3 * a), ':', 'Color', C.ref, 'LineWidth', 0.4); end
    set(A_, 'YDir', 'reverse', 'YTick', [1.5 4.5 7.5], 'YTickLabel', areas);  ylim(A_, [0.3 8.7]);
end
xlabel(axC, ['Attention onset, fast ' char(8722) ' slow (ms)'], 'FontSize', FSL);
xlabel(axD, ['Late T' char(8722) 'D, fast ' char(8722) ' slow'], 'FontSize', FSL);
% key c, d
axk = mm_axes(fig, 99, 64, 22, 20, H);  axis(axk, 'off');  xlim(axk, [0 22]);  ylim(axk, [0 20]);
lab = {'Lines', 'Thick2'};
for k = 1:nc
    col = C.(conds{k, 1});  fc = col;  if ~fil(k), fc = 'w'; end
    plot(axk, 1, 19 - 4 * k, mkr{k}, 'MarkerSize', 3.2, 'MarkerEdgeColor', col, 'MarkerFaceColor', fc, 'LineWidth', 0.5);
    text(axk, 3, 19 - 4 * k, lab{k}, 'FontSize', FSA, 'Color', col);
end

%% e: examples
ex = {'lines', 'all', 2, 'Lines, V4'; 'thick2', 'all', 3, 'Thick2, IT'};
for e = 1:2
    q = Q.(ex{e, 1}).(ex{e, 2});  R = q.RES(ex{e, 3}).R;
    ax = mm_axes(fig, 135 + (e - 1) * 25, 64, 20, 44, H);
    plot(ax, [-100 500], [0 0], '-', 'Color', C.ref, 'LineWidth', 0.5);
    hS = plot(ax, q.tC, movmean(R.Pall(:, 2), 3), '-', 'Color', C.slow, 'LineWidth', 0.9);
    hF = plot(ax, q.tC, movmean(R.Pall(:, 1), 3), '-', 'Color', C.fast, 'LineWidth', 0.9);
    xlim(ax, [-100 500]);  set(ax, 'XTick', 0:200:400);
    title(ax, ex{e, 4}, 'FontSize', FSL, 'FontWeight', 'normal');
    xlabel(ax, 'Time (ms)', 'FontSize', FSL);
    yl = ylim(ax);
    if e == 1
        ylabel(ax, ['T ' char(8722) ' D (normalised)'], 'FontSize', FSL);
        text(ax, -90, yl(2), 'Fastest 25%', 'Color', C.fast, 'VerticalAlignment', 'top', 'FontSize', FSA);
        text(ax, -90, yl(2) - 0.09 * diff(yl), 'Slowest 25%', 'Color', C.slow, 'VerticalAlignment', 'top', 'FontSize', FSA);
        text(ax, 495, yl(1), sprintf('onset %+.0f ms', R.dT0all - R.nullMean.dT0all), 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', FSA);
    else
        text(ax, 495, yl(1), sprintf('late %+.3f', R.dLateAll - R.nullMean.dLateAll), 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', FSA);
    end
end

letter(fig, 'a', 2, 2, H);  letter(fig, 'b', 124, 2, H);  letter(fig, 'c', 2, 59, H);  letter(fig, 'd', 55, 59, H);  letter(fig, 'e', 124, 59, H);
base = fullfile(outDir, 'Fig_saccade_attention');
fig.PaperUnits = 'centimeters';  fig.PaperSize = [W H] / 10;  fig.PaperPosition = [0 0 W H] / 10;
print(fig, [base '.pdf'], '-dpdf', '-vector');  print(fig, [base '.png'], '-dpng', '-r400');
close(fig);
copyfile([base '.png'], fullfile(S.outDir, 'Fig3_nature_saccade.png'));  copyfile([base '.pdf'], fullfile(S.outDir, 'Fig3_nature_saccade.pdf'));
fid = fopen([base '_stats.txt'], 'w');  fprintf(fid, '%s\n', st{:});  fclose(fid);
fprintf('%s\n', st{:});

function ax = mm_axes(fig, x, yTop, w, hgt, H)
ax = axes(fig, 'Units', 'centimeters', 'Position', [x, H - yTop - hgt, w, hgt] / 10);
hold(ax, 'on');
set(ax, 'FontName', 'Arial', 'FontSize', 6, 'TickDir', 'out', 'TickLength', [0.02 0.02], 'LineWidth', 0.5, ...
    'Box', 'off', 'XColor', [0.15 0.15 0.15], 'YColor', [0.15 0.15 0.15], 'Layer', 'top', 'Color', 'none');
end

function letter(fig, s, x, yTop, H)
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [x, H - yTop - 4, 4, 4] / 10, 'String', s, ...
    'FontName', 'Arial', 'FontSize', 8, 'FontWeight', 'bold', 'EdgeColor', 'none', 'Margin', 0, 'VerticalAlignment', 'top');
end

function s = pstr(p)
if p < 0.001, s = 'P < 0.001'; else, s = sprintf('P = %.2f', p); if p < 0.01, s = sprintf('P = %.3f', p); end, end
end
