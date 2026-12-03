%% ms_nature_rf_object.m
% Nature-style figure (183 mm): object-direction attention and RF gain in IT.
%   a  RF centre and preferred T-D direction of each unit
%   b  example unit: attention effect vs RF coverage difference, by target direction
%   c  same RF coverage, target pointing preferred vs away
%   d  direction neutral (T-D axis perpendicular to preferred), more target vs more
%      distractor in the RF
%   e  attention effect (preferred-facing target) vs fraction of the target arm in the RF
% Data: object_vs_field.mat (per-layout target-swap effects) and integrated.mat
% (RF-overlap quartiles, afa_integrated_analysis.m). Every image is used with both arms as
% target; preferred direction fitted on half of the layouts, contrasts on the other half.
% Output: results/attentional_field/pub/nature_rf_object/Fig_rf_object.pdf/.png (+ stats)
S = ms_style();
pubDir = fullfile(S.root, 'results', 'attentional_field', 'pub');
outDir = fullfile(pubDir, 'nature_rf_object');  if ~exist(outDir, 'dir'), mkdir(outDir); end
D  = load(fullfile(pubDir, 'object_vs_field', 'object_vs_field.mat'), 'U', 'GEO', 'hasRF', 'mk');
IN = load(fullfile(pubDir, 'integrated', 'integrated.mat'), 'S', 'P', 'mk');
U = D.U;  GEO = D.GEO;  h = find(D.hasRF(:));  mk = D.mk(:);  nU = numel(U);
NSPLIT = 50;  rs = RandStream('mt19937ar', 'Seed', 1018);
C.N = [33 102 172] / 255;  C.F = [217 115 25] / 255;  C.pref = [200 100 30] / 255;  C.away = [0.55 0.55 0.55];
C.rf = [199 64 74] / 255;  C.ref = [0.75 0.75 0.75];  C.ink = [0.15 0.15 0.15];
FS = 6;  FSL = 7;  FSA = 5.5;  mkCol = {C.F, C.N};

%% ---- data ----
[q1, q2, pref, rfx, rfy] = deal(nan(nU, 1));
dW = cell(nU, 1);
for u = h'
    G = GEO{mk(u)};  d = U(u).dL;  th = G.th;  ug = unique(G.grp);
    w = rf_len(G.P1, G.L(:, 1), U(u).rf, U(u).rfSize) - rf_len(G.P2, G.L(:, 2), U(u).rf, U(u).rfSize);  dW{u} = w;
    b = [cosd(th), sind(th)] \ d;  pref(u) = atan2d(b(2), b(1));  rfx(u) = U(u).rf(1);  rfy(u) = U(u).rf(2);
    bal = abs(w) <= prctile(abs(w), 100 / 3);  big = abs(w) >= prctile(abs(w), 200 / 3);
    acc = zeros(2, 2);
    for sp = 1:NSPLIT
        tr = ismember(G.grp, ug(randperm(rs, numel(ug), floor(numel(ug) / 2))));
        for side = 1:2
            if side == 2, tr = ~tr; end
            te = ~tr;
            b = [cosd(th(tr)), sind(th(tr))] \ d(tr);  c = cosd(th - atan2d(b(2), b(1)));
            k = te & bal & abs(c) > cosd(45);  v = d(k) .* sign(c(k));      acc(1, :) = acc(1, :) + [sum(v) numel(v)];
            k = te & big & abs(c) <= cosd(60); v = d(k) .* sign(w(k));      acc(2, :) = acc(2, :) + [sum(v) numel(v)];
        end
    end
    q1(u) = acc(1, 1) / acc(1, 2);  q2(u) = acc(2, 1) / acc(2, 2);
end
h1 = h(isfinite(q1(h)));  h2 = h(isfinite(q2(h)));
cand = intersect(h1, h2);  cand = cand(IN.S.pORI(cand) < 0.05 & IN.S.pRF(cand) < 0.05);
[~, i] = max(min(q1(cand) / median(q1(h1)), q2(cand) / median(q2(h2))));  ue = cand(i);
okE = all(isfinite(IN.P.Q2), 2);
[mE, ciE] = ms_bootmean(IN.P.Q2(okE, :), mk(okE), 10000);  xE = mean(IN.P.Q2x(okE, :));

%% ---- figure ----
W = 183;  H = 112;
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W / 10 H / 10], 'Renderer', 'painters', ...
    'InvertHardcopy', 'off', 'Visible', 'off');
set(fig, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', FS, 'DefaultTextFontSize', FS);

% a: RF map
ax = mm_axes(fig, 12, 6, 48, 48, H);
t0 = linspace(0, 2 * pi, 100);
plot(ax, cos(t0), sin(t0), ':', 'Color', C.ref, 'LineWidth', 0.5);
plot(ax, [-5 5], [0 0], '-', 'Color', [0.88 0.88 0.88], 'LineWidth', 0.4);  plot(ax, [0 0], [-5 5], '-', 'Color', [0.88 0.88 0.88], 'LineWidth', 0.4);
for u = h'
    plot(ax, rfx(u) + [0 0.9 * cosd(pref(u))], rfy(u) + [0 0.9 * sind(pref(u))], '-', 'Color', mkCol{mk(u)}, 'LineWidth', 0.6);
    plot(ax, rfx(u), rfy(u), 'o', 'MarkerSize', 2.2, 'MarkerFaceColor', mkCol{mk(u)}, 'MarkerEdgeColor', 'w', 'LineWidth', 0.2);
end
plot(ax, 0, 0, '+', 'Color', C.ink, 'MarkerSize', 5, 'LineWidth', 0.8);
axis(ax, 'equal');  xlim(ax, [-5 5]);  ylim(ax, [-5 5]);  set(ax, 'XTick', -4:2:4, 'YTick', -4:2:4);
xlabel(ax, ['RF centre, horizontal (' char(176) ')'], 'FontSize', FSL);  ylabel(ax, ['RF centre, vertical (' char(176) ')'], 'FontSize', FSL);
text(ax, -4.8, 4.8, sprintf('Monkey N (n = %d)', nnz(mk(h) == 2)), 'Color', C.N, 'VerticalAlignment', 'top', 'FontSize', FS);
text(ax, -4.8, 4.0, sprintf('Monkey F (n = %d)', nnz(mk(h) == 1)), 'Color', C.F, 'VerticalAlignment', 'top', 'FontSize', FS);
text(ax, 4.9, -4.9, {'line: preferred T-D direction', ['dotted: 1' char(176) ' from fixation']}, 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', 'FontSize', FSA, 'Color', [0.45 0.45 0.45]);

% b: example unit
ax = mm_axes(fig, 82, 6, 92, 48, H);
G = GEO{mk(ue)};  d = U(ue).dL;  w = dW{ue} / max(abs(dW{ue}));
b = [cosd(G.th), sind(G.th)] \ d;  c = cosd(G.th - atan2d(b(2), b(1)));
W2 = [w; -w];  D2 = [d; -d];  C2 = [c; -c];
yl = ceil(max(abs(D2)) * 10) / 10;
plot(ax, [-1 1], [0 0], '-', 'Color', C.ref, 'LineWidth', 0.5);  plot(ax, [0 0], [-yl yl], '-', 'Color', C.ref, 'LineWidth', 0.5);
k = abs(C2) <= cosd(45);  scatter(ax, W2(k), D2(k), 5, 'MarkerEdgeColor', [0.72 0.72 0.72], 'LineWidth', 0.4);
k = C2 < -cosd(45);       scatter(ax, W2(k), D2(k), 7, C.away, 'filled', 'MarkerFaceAlpha', 0.85);
k = C2 > cosd(45);        scatter(ax, W2(k), D2(k), 7, C.pref, 'filled', 'MarkerFaceAlpha', 0.85);
xlim(ax, [-1.05 1.05]);  ylim(ax, [-yl yl]);  set(ax, 'XTick', -1:0.5:1);
xlabel(ax, ['Distractor  ' char(8592) '  more in RF  ' char(8594) '  target'], 'FontSize', FSL);
ylabel(ax, ['Attention effect, T ' char(8722) ' D (z)'], 'FontSize', FSL);
text(ax, -1, yl, 'target points in preferred direction', 'Color', C.pref, 'VerticalAlignment', 'top', 'FontSize', FS);
text(ax, -1, yl * 0.88, 'target points away', 'Color', [0.4 0.4 0.4], 'VerticalAlignment', 'top', 'FontSize', FS);
text(ax, -1, yl * 0.76, 'sideways', 'Color', [0.6 0.6 0.6], 'VerticalAlignment', 'top', 'FontSize', FS);
text(ax, 1.03, -yl, sprintf('example unit (monkey %s)', char(70 + 8 * (mk(ue) == 2))), 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', 'FontSize', FSA, 'Color', [0.45 0.45 0.45]);

% c, d: paired contrasts
specs = {q1, h1, {'Same RF coverage'}, {'Away', 'Preferred'}, C.pref, 'Target direction'; ...
         q2, h2, {'T-D axis \perp preferred'}, {'Distractor', 'Target'}, C.rf, 'More in RF'};
cx = [12 70];
for qi = 1:2
    v = specs{qi, 1};  hq = specs{qi, 2};
    ax = mm_axes(fig, cx(qi), 70, 30, 34, H);
    plot(ax, [0.6 2.4], [0 0], '-', 'Color', C.ref, 'LineWidth', 0.5);
    for u = hq', plot(ax, [1 2], [-v(u) v(u)], '-', 'Color', [mkCol{mk(u)} 0.3], 'LineWidth', 0.35); end
    [m, ci] = ms_bootmean(v(hq), mk(hq), 10000);
    plot(ax, [1 2], [-m m], '-', 'Color', C.ink, 'LineWidth', 1.2);
    plot(ax, [1 1], -ci, '-', 'Color', C.ink, 'LineWidth', 0.8);  plot(ax, [2 2], ci, '-', 'Color', C.ink, 'LineWidth', 0.8);
    plot(ax, 1, -m, 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', C.away, 'MarkerEdgeColor', C.ink, 'LineWidth', 0.5);
    plot(ax, 2, m, 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', specs{qi, 5}, 'MarkerEdgeColor', C.ink, 'LineWidth', 0.5);
    xlim(ax, [0.6 2.4]);  ylim(ax, [-0.5 0.5]);  set(ax, 'XTick', [1 2], 'XTickLabel', specs{qi, 4}, 'YTick', -0.4:0.2:0.4);
    xlabel(ax, specs{qi, 6}, 'FontSize', FSL);
    ylabel(ax, ['Attention effect, T ' char(8722) ' D (z)'], 'FontSize', FSL);
    title(ax, specs{qi, 3}, 'FontSize', FSL, 'FontWeight', 'normal', 'Interpreter', 'tex');
    e = 2 * v(hq);  p = signrank(e);
    if qi == 1
        text(ax, 0.65, 0.48, {'thin: single units', '(blue N, orange F)', 'thick: mean, 95% CI'}, 'VerticalAlignment', 'top', ...
            'FontSize', FSA, 'Color', [0.4 0.4 0.4]);
    end
    text(ax, 2.38, -0.49, sprintf('%d/%d units\nP = %s', nnz(e > 0), numel(hq), pstr(p)), 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom', 'FontSize', FSA);
end

% e: graded RF effect
ax = mm_axes(fig, 128, 70, 45, 34, H);
plot(ax, [0.45 1], [1 1], '--', 'Color', C.ref, 'LineWidth', 0.5);
for k = 1:4, plot(ax, [xE(k) xE(k)], ciE(:, k), '-', 'Color', C.rf, 'LineWidth', 0.8); end
plot(ax, xE, mE, '-o', 'Color', C.rf, 'LineWidth', 1, 'MarkerSize', 3.5, 'MarkerFaceColor', C.rf, 'MarkerEdgeColor', 'w', 'LineWidth', 1);
xlim(ax, [0.45 1]);  ylim(ax, [0 2.2]);  set(ax, 'XTick', 0.5:0.1:1, 'YTick', 0:0.5:2);
xlabel(ax, 'Target arm inside RF (relative)', 'FontSize', FSL);
ylabel(ax, 'Attention effect (unit mean = 1)', 'FontSize', FSL);
title(ax, sprintf('Target points preferred (n = %d)', nnz(okE)), 'FontSize', FSL, 'FontWeight', 'normal');
pTopBottom = signrank(IN.P.Q2(okE, 4), IN.P.Q2(okE, 1));

% panel letters
letter(fig, 'a', 2, 2, H);  letter(fig, 'b', 70, 2, H);  letter(fig, 'c', 2, 64, H);  letter(fig, 'd', 60, 64, H);  letter(fig, 'e', 117, 64, H);

base = fullfile(outDir, 'Fig_rf_object');
fig.PaperUnits = 'centimeters';  fig.PaperSize = [W H] / 10;  fig.PaperPosition = [0 0 W H] / 10;
print(fig, [base '.pdf'], '-dpdf', '-vector');  print(fig, [base '.png'], '-dpng', '-r400');
close(fig);
copyfile([base '.png'], fullfile(S.outDir, 'Fig14_nature_rf_object.png'));
copyfile([base '.pdf'], fullfile(S.outDir, 'Fig14_nature_rf_object.pdf'));

fid = fopen([base '_stats.txt'], 'w');
fprintf(fid, 'Units with THINGS RF: %d (F %d, N %d); example unit %d (monkey %d)\n', numel(h), nnz(mk(h) == 1), nnz(mk(h) == 2), ue, mk(ue));
fprintf(fid, 'c same RF coverage: preferred - away %.3f z (mean of units), %d/%d units > 0, signed-rank P = %.2g\n', mean(2 * q1(h1)), nnz(q1(h1) > 0), numel(h1), signrank(q1(h1)));
fprintf(fid, 'd T-D axis perpendicular: target - distractor in RF %.3f z, %d/%d units > 0, P = %.2g\n', mean(2 * q2(h2)), nnz(q2(h2) > 0), numel(h2), signrank(q2(h2)));
fprintf(fid, 'e RF-overlap quartiles x %s, effect %s (CI lo %s, hi %s); top vs bottom P = %.2g (n = %d)\n', mat2str(xE, 2), mat2str(mE, 2), ...
    mat2str(ciE(1, :), 2), mat2str(ciE(2, :), 2), pTopBottom, nnz(okE));
fclose(fid);
type([base '_stats.txt']);

%% =====================================================================================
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

function W = rf_len(P, L, rf, sz)
W = cellfun(@(p) mean(exp(-sum((p - rf).^2, 2) / (2 * sz^2))), P) .* L;
end

function s = pstr(p)
if p < 1e-3
    e = floor(log10(p));  s = sprintf('%.0f%s10^{%d}', p / 10^e, char(215), e);
else
    s = sprintf('%.3f', p);
end
end
