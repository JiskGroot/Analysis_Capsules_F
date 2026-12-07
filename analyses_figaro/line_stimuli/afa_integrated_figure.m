%% afa_integrated_figure.m
% Main figure and Extended Data figure for afa_integrated_analysis.m.
% Main (183 mm):
%   a  three hypotheses and the response pattern each predicts
%   b  example unit, object orientation: target-swap effect (RF part removed) vs target
%      direction relative to the preferred direction
%   c  example unit, RF gain: target-swap effect (orientation part removed) vs RF overlap
%   d  population: attention-related response vs target position (step or ramp?)
%   e  population: attention effect vs how much of the target arm lies in the RF
%   f  population pattern similarity between layouts vs distance (monkey N)
%   g  single units: unique variance of orientation vs RF (per-unit permutation tests)
%   h  population: unique variance of orientation, RF, and the ramp
%   i  preferred direction relative to the RF direction, before / after removing the RF part
%   j  time course of the orientation and RF components
% Extended Data: controls (pre-attention window, attention-specific measure, RF size,
%   per monkey, junction weighting, stimulus direction sampling, RF-free preferred
%   directions, RF-removed step plot, population similarity monkey F)
% Output: <resultsDir>/attentional_field/pub/integrated/Fig_integrated.pdf/.png, ED_integrated.pdf/.png

cfg = config();
inDir = fullfile(cfg.resultsDir, 'attentional_field', 'pub', 'integrated');
I = load(fullfile(inDir, 'integrated.mat'));
O = load(fullfile(cfg.resultsDir, 'attentional_field', 'pub', 'object_vs_field', 'object_vs_field.mat'), 'U', 'GEO');
S = I.S;  P = I.P;  TC = I.TC;  RSA = I.RSA;  mk = I.mk;  h = I.hasRF;  nU = numel(mk);  nBoot = 5000;  rng(4, 'twister');
C.ori = [47 111 181] / 255;  C.rf = [196 78 82] / 255;  C.ramp = [120 140 70] / 255;  C.pref = [200 100 30] / 255;
C.away = [140 140 140] / 255;  C.ref = [0.85 0.85 0.85];  C.F = [0.25 0.25 0.25];  C.N = [0.6 0.6 0.6];
FS = 6;  FSs = 5;
ad = @(a, b) mod(a - b + 180, 360) - 180;

%% ======================= MAIN FIGURE =======================
W = 18.3;  H = 17.4;
fig = newfig(W, H);
r1 = 12.35;  r2 = 6.85;  r3 = 1.0;  hh = 3.75;

% ---- a: hypotheses ----
names = {'Object orientation', 'Attentional field', 'RF gain'};  cols = {C.ori, C.ramp, C.rf};
for k = 1:3
    ax = axes(fig, 'Units', 'centimeters', 'Position', [0.55 + (k - 1) * 2.25, r1 + 0.55, 1.85, 2.2]);  hold(ax, 'on');
    x1 = linspace(-3, 0.5, 20);  x2 = linspace(-0.5, 3, 20);
    switch k
        case 1, ya = -0.5 * ones(size(x1));  yp = 0.5 * ones(size(x2));
        case 2, ya = 0.25 * x1;  yp = 0.25 * x2;
        case 3, ya = -0.6 * exp(-(x1 + 0.5).^2 / 2);  yp = 0.6 * exp(-(x2 - 0.5).^2 / 2);
    end
    plot(ax, [-3.3 3.3], [0 0], '-', 'Color', C.ref, 'LineWidth', 0.4);
    plot(ax, x1, ya, '-', 'Color', C.away, 'LineWidth', 1.4);  plot(ax, x2, yp, '-', 'Color', C.pref, 'LineWidth', 1.4);
    set(ax, 'XLim', [-3.3 3.3], 'YLim', [-0.9 0.9], 'XTick', [], 'YTick', [], 'Box', 'off', 'LineWidth', 0.5, 'XColor', 'k', 'YColor', 'k');
    title(ax, names{k}, 'FontSize', FS, 'FontWeight', 'bold', 'Color', cols{k});
    if k == 1, ylabel(ax, 'Attention response', 'FontSize', FSs); end
    if k == 2, xlabel(ax, 'Target position along preferred direction', 'FontSize', FSs); end
end
ax = axes(fig, 'Units', 'centimeters', 'Position', [0.55 r1 - 0.75 6.6 0.45], 'Visible', 'off');  xlim(ax, [0 1]);  ylim(ax, [0 1]);  hold(ax, 'on');
plot(ax, [0.02 0.08], [0.5 0.5], '-', 'Color', C.pref, 'LineWidth', 1.4);
plot(ax, [0.5 0.56], [0.5 0.5], '-', 'Color', C.away, 'LineWidth', 1.4);
text(ax, 0.1, 0.5, 'target faces preferred direction', 'FontSize', FSs, 'Color', C.pref);
text(ax, 0.58, 0.5, 'target faces away', 'FontSize', FSs, 'Color', C.away);

% ---- b, c: example units ----
okU = find(h & isfinite(S.uORI));
cand = okU(S.pORI(okU) < 0.05 & S.pRF(okU) >= 0.05);  [~, i] = max(S.uORI(cand));  uO = cand(i);
cand = okU(S.pRF(okU) < 0.05 & S.pORI(okU) < 0.05);   [~, i] = max(S.uRF(cand));  uR = cand(i);
[d, th, dW, b] = unit_fit(O, uO, mk);
ax = axes(fig, 'Units', 'centimeters', 'Position', [8.4 r1 3.6 hh]);  hold(ax, 'on');
xr = ad(th, atan2d(b(3), b(2)));  yr = d - b(1) * dW;
scatter(ax, xr, yr, 6, [0.35 0.35 0.35], 'filled');
xx = -180:180;  plot(ax, xx, hypot(b(2), b(3)) * cosd(xx), '-', 'Color', C.ori, 'LineWidth', 1.4);
plot(ax, [-180 180], [0 0], '-', 'Color', C.ref, 'LineWidth', 0.4);
style(ax, FS);  set(ax, 'XLim', [-180 180], 'XTick', -180:90:180);
xlabel(ax, 'Target direction re. preferred (°)', 'FontSize', FS);  ylabel(ax, 'Target-swap effect, RF part removed (z)', 'FontSize', FS);
title(ax, {sprintf('Example unit 1 (monkey %s)', ternary(mk(uO) == 1, 'F', 'N')), ...
    sprintf('orientation %.0f%% (P %s), RF %.0f%% (n.s.)', 100 * S.uORI(uO), pstr(S.pORI(uO)), 100 * max(S.uRF(uO), 0))}, ...
    'FontSize', FS, 'FontWeight', 'normal');
[d, th, dW, b] = unit_fit(O, uR, mk);
ax = axes(fig, 'Units', 'centimeters', 'Position', [13.9 r1 3.6 hh]);  hold(ax, 'on');
yr = d - [cosd(th), sind(th)] * b(2:3);
scatter(ax, dW, yr, 6, [0.35 0.35 0.35], 'filled');
xx = linspace(min(dW), max(dW), 10);  plot(ax, xx, b(1) * xx, '-', 'Color', C.rf, 'LineWidth', 1.4);
plot(ax, xlim(ax), [0 0], '-', 'Color', C.ref, 'LineWidth', 0.4);
style(ax, FS);
xlabel(ax, 'Target minus distractor inside RF (°)', 'FontSize', FS);  ylabel(ax, 'Target-swap effect, orientation removed (z)', 'FontSize', FS);
title(ax, {sprintf('Example unit 2 (monkey %s)', ternary(mk(uR) == 1, 'F', 'N')), ...
    sprintf('RF %.0f%% (P %s), orientation %.0f%%', 100 * S.uRF(uR), pstr(S.pRF(uR)), 100 * S.uORI(uR))}, ...
    'FontSize', FS, 'FontWeight', 'normal');

% ---- d: step or ramp (all units) ----
ax = axes(fig, 'Units', 'centimeters', 'Position', [1.3 r2 3.9 hh]);  hold(ax, 'on');
ok = all(isfinite(P.YP), 2);
step_axes(ax, P.XP(ok, :), P.YP(ok, :), P.XA(ok, :), P.YA(ok, :), mk(ok), C, nBoot, FS, FSs);
title(ax, sprintf('Step, not ramp (n = %d)', nnz(ok)), 'FontSize', FS, 'FontWeight', 'normal');
ylabel(ax, 'Attention-related response (z)', 'FontSize', FS);

% ---- e: RF gain curve ----
ax = axes(fig, 'Units', 'centimeters', 'Position', [7.3 r2 3.6 hh]);  hold(ax, 'on');
ok = all(isfinite(P.Q2), 2);
[m2, c2] = boot_mean(P.Q2(ok, :), mk(ok), nBoot);  x2 = mean(P.Q2x(ok, :));
plot(ax, [0 1], [1 1], '--', 'Color', C.ref, 'LineWidth', 0.6);
plot(ax, [x2; x2], c2, '-', 'Color', C.rf, 'LineWidth', 0.6);
plot(ax, x2, m2, '-o', 'Color', C.rf, 'MarkerFaceColor', C.rf, 'MarkerSize', 3, 'LineWidth', 1.2);
style(ax, FS);  set(ax, 'XLim', [0.4 1], 'YLim', [0 2]);
xlabel(ax, 'Target arm inside RF (relative)', 'FontSize', FS);  ylabel(ax, 'Attention effect (unit mean = 1)', 'FontSize', FS);
title(ax, sprintf('Larger in the RF (n = %d)', nnz(ok)), 'FontSize', FS, 'FontWeight', 'normal');

% ---- f: population similarity (monkey N) ----
ax = axes(fig, 'Units', 'centimeters', 'Position', [13.1 r2 4.4 hh]);  hold(ax, 'on');
rsa_axes(ax, RSA(2), C, FS, FSs);
title(ax, sprintf('Population pattern (monkey N, %d units)', RSA(2).nUnits), 'FontSize', FS, 'FontWeight', 'normal');

% ---- g: single units, unique orientation vs unique RF ----
ax = axes(fig, 'Units', 'centimeters', 'Position', [1.3 r3 3.6 hh]);  hold(ax, 'on');
k = find(h);  sO = S.pORI(k) < 0.05;  sR = S.pRF(k) < 0.05;
lim = [-0.15 0.75];
plot(ax, lim, [0 0], '-', 'Color', C.ref, 'LineWidth', 0.4);  plot(ax, [0 0], lim, '-', 'Color', C.ref, 'LineWidth', 0.4);
scatter(ax, S.uORI(k(~sO & ~sR)), S.uRF(k(~sO & ~sR)), 7, [0.75 0.75 0.75], 'filled');
scatter(ax, S.uORI(k(sO & ~sR)), S.uRF(k(sO & ~sR)), 7, C.ori, 'filled');
scatter(ax, S.uORI(k(~sO & sR)), S.uRF(k(~sO & sR)), 7, C.rf, 'filled');
scatter(ax, S.uORI(k(sO & sR)), S.uRF(k(sO & sR)), 7, [0.35 0.2 0.45], 'filled');
style(ax, FS);  axis(ax, 'square');  set(ax, 'XLim', lim, 'YLim', lim);
xlabel(ax, 'Unique variance, orientation', 'FontSize', FS);  ylabel(ax, 'Unique variance, RF', 'FontSize', FS);
title(ax, sprintf('Single units (n = %d)', numel(k)), 'FontSize', FS, 'FontWeight', 'normal');
labs = {sprintf('both %d', nnz(sO & sR)), sprintf('orientation only %d', nnz(sO & ~sR)), sprintf('RF only %d', nnz(~sO & sR)), sprintf('neither %d', nnz(~sO & ~sR))};
lc = {[0.35 0.2 0.45], C.ori, C.rf, [0.6 0.6 0.6]};
for j = 1:4, text(ax, lim(2), lim(2) - (j - 1) * 0.06, labs{j}, 'Color', lc{j}, 'FontSize', FSs, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top'); end

% ---- h: population unique variance ----
ax = axes(fig, 'Units', 'centimeters', 'Position', [6.5 r3 2.6 hh]);  hold(ax, 'on');
V = {S.uORI(h), S.uRF(h), S.r2RAMP};  mkV = {mk(h), mk(h), mk};  cc = [C.ori; C.rf; C.ramp];
for j = 1:3
    [mv, cv] = boot_mean(V{j}, mkV{j}, nBoot);
    bar(ax, j, mv, 0.65, 'FaceColor', cc(j, :), 'EdgeColor', 'none');  plot(ax, [j j], cv, 'k-', 'LineWidth', 0.6);
    for m = 1:2, s = mkV{j} == m; scatter(ax, j + (m - 1.5) * 0.36, mean(V{j}(s)), 8, ternary(m == 1, [1 1 1], [0 0 0]), 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.4); end
end
plot(ax, [0.4 3.6], [0 0], '-', 'Color', 'k', 'LineWidth', 0.5);
style(ax, FS);  set(ax, 'XTick', 1:3, 'XTickLabel', {'Orient.', 'RF', 'Field'}, 'XLim', [0.4 3.6], 'YLim', [-0.03 0.3]);
ylabel(ax, ['Unique variance (CV R' char(178) ')'], 'FontSize', FS);
title(ax, 'Population', 'FontSize', FS, 'FontWeight', 'normal');

% ---- i: preferred direction relative to the RF direction ----
ax = axes(fig, 'Units', 'centimeters', 'Position', [10.6 r3 3.2 hh]);  hold(ax, 'on');
ed = -180:30:180;  c1 = histcounts(ad(S.prefORI(h), S.prefRFdir(h)), ed) / nnz(h);  c2 = histcounts(ad(S.prefRES(h), S.prefRFdir(h)), ed) / nnz(h);
stairs(ax, ed, [c1 c1(end)], '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.2);  stairs(ax, ed, [c2 c2(end)], '-', 'Color', C.ori, 'LineWidth', 1.2);
plot(ax, [-180 180], [1 1] / 12, ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.6);
style(ax, FS);  set(ax, 'XLim', [-180 180], 'XTick', -180:90:180, 'YLim', [0 0.3]);
xlabel(ax, 'Preferred minus RF direction (°)', 'FontSize', FS);  ylabel(ax, 'Fraction of units', 'FontSize', FS);
title(ax, 'RF bias removed', 'FontSize', FS, 'FontWeight', 'normal');
text(ax, -175, 0.295, {sprintf('original, mean cos %+.2f', mean(cosd(ad(S.prefORI(h), S.prefRFdir(h)))))}, 'FontSize', FSs, 'Color', [0.45 0.45 0.45], 'VerticalAlignment', 'top');
text(ax, -175, 0.265, {sprintf('RF removed, %+.2f', mean(cosd(ad(S.prefRES(h), S.prefRFdir(h)))))}, 'FontSize', FSs, 'Color', C.ori, 'VerticalAlignment', 'top');

% ---- j: time course ----
ax = axes(fig, 'Units', 'centimeters', 'Position', [15.0 r3 3.0 hh]);  hold(ax, 'on');
t = TC.t;
patch(ax, [40 100 100 40], [-0.02 -0.02 0.16 0.16], [0.93 0.93 0.93], 'EdgeColor', 'none');
plot(ax, [-100 500], [0 0], '-', 'Color', C.ref, 'LineWidth', 0.4);  plot(ax, [0 0], [-0.02 0.16], '-', 'Color', C.ref, 'LineWidth', 0.4);
tc_line(ax, t, TC.ori(h, :), mk(h), C.ori, nBoot);  tc_line(ax, t, TC.rf(h, :), mk(h), C.rf, nBoot);
style(ax, FS);  set(ax, 'XLim', [-100 500], 'XTick', 0:200:400, 'YLim', [-0.02 0.16]);
xlabel(ax, 'Time from stimulus onset (ms)', 'FontSize', FS);  ylabel(ax, 'Component size (z)', 'FontSize', FS);
title(ax, 'Time course', 'FontSize', FS, 'FontWeight', 'normal');
text(ax, -90, 0.155, 'orientation', 'Color', C.ori, 'FontSize', FSs, 'VerticalAlignment', 'top');
text(ax, -90, 0.137, 'RF gain', 'Color', C.rf, 'FontSize', FSs, 'VerticalAlignment', 'top');

save_fig(fig, fullfile(inDir, 'Fig_integrated'));

%% ======================= EXTENDED DATA =======================
fig = newfig(18.3, 12.2);
rA = 7.45;  rB = 1.0;  hh = 3.6;
% a: pre-attention window vs late, and attention-specific measure
ax = axes(fig, 'Units', 'centimeters', 'Position', [1.2 rA 3.3 hh]);  hold(ax, 'on');
vals = [mean(S.r2ORI), mean(S.r2ORIvis); mean(S.r2FULL(h)), mean(S.r2FULLvis(h))];
b = bar(ax, vals, 'grouped', 'EdgeColor', 'none');  b(1).FaceColor = [0.3 0.3 0.3];  b(2).FaceColor = [0.75 0.75 0.75];
style(ax, FS);  set(ax, 'XTick', 1:2, 'XTickLabel', {'Orientation', 'Orient. + RF'}, 'YLim', [-0.05 0.32]);
ylabel(ax, ['CV R' char(178)], 'FontSize', FS);  title(ax, 'Late vs 40-100 ms', 'FontSize', FS, 'FontWeight', 'normal');
text(ax, 0.6, 0.31, {'dark: 300-500 ms', 'light: 40-100 ms'}, 'FontSize', FSs, 'VerticalAlignment', 'top');
% b: attention-specific (late minus early) unique variance
ax = axes(fig, 'Units', 'centimeters', 'Position', [5.6 rA 2.8 hh]);  hold(ax, 'on');
vals = [mean(S.uORI(h)), mean(S.uORI_A(h)); mean(S.uRF(h)), mean(S.uRF_A(h))];
b = bar(ax, vals, 'grouped', 'EdgeColor', 'none');  b(1).FaceColor = [0.3 0.3 0.3];  b(2).FaceColor = [0.75 0.75 0.75];
style(ax, FS);  set(ax, 'XTick', 1:2, 'XTickLabel', {'Orient.', 'RF'}, 'YLim', [0 0.2]);
ylabel(ax, 'Unique variance', 'FontSize', FS);  title(ax, 'Late minus 40-100 ms', 'FontSize', FS, 'FontWeight', 'normal');
text(ax, 0.55, 0.195, {'dark: late', 'light: late minus early'}, 'FontSize', FSs, 'VerticalAlignment', 'top');
% c: RF size
ax = axes(fig, 'Units', 'centimeters', 'Position', [9.5 rA 2.8 hh]);  hold(ax, 'on');
vals = [mean(S.uORI2(h)), mean(S.uORI(h)), mean(S.uORI4(h)); mean(S.uRF2(h)), mean(S.uRF(h)), mean(S.uRF4(h))];
b = bar(ax, vals, 'grouped', 'EdgeColor', 'none');  b(1).FaceColor = [0.75 0.75 0.75];  b(2).FaceColor = [0.3 0.3 0.3];  b(3).FaceColor = [0.55 0.55 0.55];
style(ax, FS);  set(ax, 'XTick', 1:2, 'XTickLabel', {'Orient.', 'RF'}, 'YLim', [0 0.2]);
ylabel(ax, 'Unique variance', 'FontSize', FS);  title(ax, 'RF size', 'FontSize', FS, 'FontWeight', 'normal');
text(ax, 0.55, 0.195, {'2° / THINGS / 4°'}, 'FontSize', FSs, 'VerticalAlignment', 'top');
% d: per monkey
ax = axes(fig, 'Units', 'centimeters', 'Position', [13.5 rA 2.8 hh]);  hold(ax, 'on');
vals = [mean(S.uORI(h & mk == 1)), mean(S.uORI(h & mk == 2)); mean(S.uRF(h & mk == 1)), mean(S.uRF(h & mk == 2))];
b = bar(ax, vals, 'grouped', 'EdgeColor', 'none');  b(1).FaceColor = C.F;  b(2).FaceColor = C.N;
style(ax, FS);  set(ax, 'XTick', 1:2, 'XTickLabel', {'Orient.', 'RF'}, 'YLim', [0 0.32]);
ylabel(ax, 'Unique variance', 'FontSize', FS);  title(ax, 'Per monkey', 'FontSize', FS, 'FontWeight', 'normal');
text(ax, 2.45, 0.315, {sprintf('dark: F (n = %d)', nnz(h & mk == 1)), sprintf('light: N (n = %d)', nnz(h & mk == 2))}, 'FontSize', FSs, 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
% e: stimulus direction sampling (N) and f: RF-free preferred directions
ax = axes(fig, 'Units', 'centimeters', 'Position', [0.5 rB - 0.2 3.6 hh + 0.4]);  rose_axes(ax, I.SAMP{2}, [0.5 0.5 0.5], FSs);
title(ax, 'Stimulus T-D directions (N)', 'FontSize', FS, 'FontWeight', 'normal');
ax = axes(fig, 'Units', 'centimeters', 'Position', [4.4 rB - 0.2 3.6 hh + 0.4]);  rose_axes(ax, S.prefRES(h & S.pORI < 0.05), C.ori, FSs);
title(ax, 'Preferred directions, RF removed', 'FontSize', FS, 'FontWeight', 'normal');
% g: RF-removed step plot
ax = axes(fig, 'Units', 'centimeters', 'Position', [9.1 rB 3.5 hh]);  hold(ax, 'on');
ok = all(isfinite(P.YPr), 2);
step_axes(ax, P.XPr(ok, :), P.YPr(ok, :), P.XAr(ok, :), P.YAr(ok, :), mk(ok), C, nBoot, FS, FSs);
ylabel(ax, 'Attention response, RF removed (z)', 'FontSize', FS);  title(ax, sprintf('RF part removed (n = %d)', nnz(ok)), 'FontSize', FS, 'FontWeight', 'normal');
% h: population similarity monkey F
ax = axes(fig, 'Units', 'centimeters', 'Position', [14.0 rB 3.9 hh]);  hold(ax, 'on');
rsa_axes(ax, RSA(1), C, FS, FSs);
title(ax, sprintf('Population pattern (monkey F, %d units)', RSA(1).nUnits), 'FontSize', FS, 'FontWeight', 'normal');
save_fig(fig, fullfile(inDir, 'ED_integrated'));
fprintf('example units: orientation #%d, RF #%d\n', uO, uR);

%% =====================================================================================
function o = ternary(c, a, b), if c, o = a; else, o = b; end, end
function s = pstr(p), if p < 0.001, s = '< 0.001'; else, s = sprintf('= %.3f', p); end, end
function fig = newfig(W, H)
fig = figure('Units', 'centimeters', 'Position', [2 2 W H], 'Color', 'w', 'PaperUnits', 'centimeters', 'PaperSize', [W H], ...
    'PaperPosition', [0 0 W H], 'Renderer', 'painters', 'Visible', 'off', 'DefaultTextInterpreter', 'none', 'DefaultAxesTickLabelInterpreter', 'none');
end
function save_fig(fig, base)
print(fig, [base '.pdf'], '-dpdf', '-painters');  print(fig, [base '.svg'], '-dsvg', '-painters');  print(fig, [base '.png'], '-dpng', '-r400');  close(fig);
fprintf('saved %s\n', base);
end
function style(ax, FS)
set(ax, 'FontName', 'Arial', 'FontSize', FS, 'TickDir', 'out', 'TickLength', [0.025 0.025], 'LineWidth', 0.5, 'Box', 'off', 'XColor', 'k', 'YColor', 'k', 'Layer', 'top');
end
function [d, th, dW, b] = unit_fit(O, u, mk)
G = O.GEO{mk(u)};  Uu = O.U(u);  d = Uu.dL;  th = G.th;
w = @(Pc, L) cellfun(@(p) mean(exp(-sum((p - Uu.rf).^2, 2) / (2 * Uu.rfSize^2))), Pc) .* L;
dW = w(G.P1, G.L(:, 1)) - w(G.P2, G.L(:, 2));
b = [dW, cosd(th), sind(th)] \ d;
end
function [m, ci] = boot_mean(Y, mkS, B)
m = mean(Y, 1);  bs = nan(B, size(Y, 2));
for b = 1:B
    k = [];  for g = unique(mkS(:)).', kg = find(mkS == g); k = [k; kg(randi(numel(kg), numel(kg), 1))]; end %#ok<AGROW>
    bs(b, :) = mean(Y(k, :), 1);
end
ci = prctile(bs, [2.5 97.5]);
end
function step_axes(ax, XP, YP, XA, YA, mkS, C, B, FS, FSs)
[mP, cP] = boot_mean(YP, mkS, B);  [mA, cA] = boot_mean(YA, mkS, B);  xp = mean(XP);  xa = mean(XA);
plot(ax, [-4 4], [0 0], '-', 'Color', C.ref, 'LineWidth', 0.4);  plot(ax, [0 0], [-0.16 0.16], '-', 'Color', C.ref, 'LineWidth', 0.4);
plot(ax, [xa; xa], cA, '-', 'Color', C.away, 'LineWidth', 0.6);  plot(ax, xa, mA, '-', 'Color', C.away, 'LineWidth', 1.2);
scatter(ax, xa, mA, 12, 'MarkerEdgeColor', C.away, 'MarkerFaceColor', 'w', 'LineWidth', 0.8);
plot(ax, [xp; xp], cP, '-', 'Color', C.pref, 'LineWidth', 0.6);  plot(ax, xp, mP, '-', 'Color', C.pref, 'LineWidth', 1.2);  scatter(ax, xp, mP, 12, C.pref, 'filled');
style(ax, FS);  set(ax, 'XLim', [-4 4], 'YLim', [-0.16 0.16], 'XTick', -3:3:3);
xlabel(ax, 'Target position along pref. direction (°)', 'FontSize', FS);
text(ax, 3.9, 0.155, 'faces preferred', 'Color', C.pref, 'FontSize', FSs, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
text(ax, -3.9, -0.155, 'faces away', 'Color', C.away, 'FontSize', FSs, 'VerticalAlignment', 'bottom');
end
function rsa_axes(ax, R, C, FS, FSs)
e = quantile(R.dist, linspace(0, 1, 6));  ctr = (e(1:end - 1) + e(2:end)) / 2;
same = R.dth < 45;  opp = R.dth > 135;
[ms, mo, ss, so] = deal(nan(1, 5));
for b = 1:5
    k = R.dist >= e(b) & R.dist <= e(b + 1);
    ms(b) = mean(R.sv(k & same));  ss(b) = std(R.sv(k & same)) / sqrt(nnz(k & same));
    mo(b) = mean(R.sv(k & opp));   so(b) = std(R.sv(k & opp)) / sqrt(nnz(k & opp));
end
plot(ax, [0 max(e)], [0 0], '-', 'Color', C.ref, 'LineWidth', 0.4);
plot(ax, [ctr; ctr], [ms - ss; ms + ss], '-', 'Color', C.ori, 'LineWidth', 0.6);  plot(ax, ctr, ms, '-o', 'Color', C.ori, 'MarkerFaceColor', C.ori, 'MarkerSize', 3, 'LineWidth', 1.2);
plot(ax, [ctr; ctr], [mo - so; mo + so], '-', 'Color', C.away, 'LineWidth', 0.6);  plot(ax, ctr, mo, '-o', 'Color', C.away, 'MarkerFaceColor', 'w', 'MarkerSize', 3, 'LineWidth', 1.2);
style(ax, FS);  set(ax, 'XLim', [0 max(e) * 1.02]);
xlabel(ax, 'Distance between layouts (°)', 'FontSize', FS);  ylabel(ax, 'Population pattern similarity (r)', 'FontSize', FS);
yl = ylim(ax);
text(ax, max(e), yl(2), 'same T-D direction', 'Color', C.ori, 'FontSize', FSs, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
text(ax, max(e), yl(1), 'opposite direction', 'Color', C.away, 'FontSize', FSs, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
end
function tc_line(ax, t, M, mkS, col, B)
[m, ci] = boot_mean(M, mkS, B);
patch(ax, [t fliplr(t)], [ci(1, :) fliplr(ci(2, :))], col, 'FaceAlpha', 1, 'EdgeColor', 'none', 'FaceColor', 1 - 0.25 * (1 - col));
plot(ax, t, m, '-', 'Color', col, 'LineWidth', 1.2);
end
function rose_axes(ax, ang, col, FSs)
hold(ax, 'on');  axis(ax, 'equal', 'off');
cnt = histcounts(mod(ang + 15, 360), 0:30:360) / numel(ang);  R = 1 / max(cnt);
tt = linspace(0, 2 * pi, 100);  plot(ax, 0.1 * R * cos(tt), 0.1 * R * sin(tt), '-', 'Color', [0.88 0.88 0.88], 'LineWidth', 0.4);
plot(ax, [-1 1], [0 0], '-', 'Color', [0.88 0.88 0.88], 'LineWidth', 0.4);  plot(ax, [0 0], [-1 1], '-', 'Color', [0.88 0.88 0.88], 'LineWidth', 0.4);
for k = 1:12
    a = deg2rad((k - 1) * 30 + linspace(-15, 15, 10));  rr = cnt(k) * R;
    patch(ax, [0 rr * cos(a) 0], [0 rr * sin(a) 0], col, 'EdgeColor', 'w', 'LineWidth', 0.3);
end
text(ax, 1.08, 0, 'R', 'FontSize', FSs);  text(ax, -1.2, 0, 'L', 'FontSize', FSs);
text(ax, 0, 1.12, 'Up', 'FontSize', FSs, 'HorizontalAlignment', 'center');  text(ax, 0, -1.15, 'Down', 'FontSize', FSs, 'HorizontalAlignment', 'center');
text(ax, 0.1 * R * cosd(45), 0.1 * R * sind(45), '0.1', 'FontSize', FSs - 0.5, 'Color', [0.5 0.5 0.5]);
set(ax, 'XLim', [-1.3 1.3], 'YLim', [-1.3 1.35]);
end
