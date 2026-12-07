%% afa_object_vs_field_figure.m
% Figure for afa_object_vs_field.m: object-oriented (relative) vs attentional-field
% (location) coding of the attentional direction preference in IT, and the role of the RF.
%   a  the two hypotheses for one T-D configuration at two locations
%   b  thought experiment in the data: target-swap effect / relative-direction prediction
%      for layouts whose target lies on the preferred side, vs target position relative
%      to the THINGS RF along the preferred axis (1 = location does not matter)
%   c  model comparison (CV R2): relative direction, object-centred field, screen-fixed
%      field, THINGS-RF field
%   d  per unit: screen-fixed vs object-centred field (identical complexity)
%   e  fitted field centre vs THINGS RF along the preferred axis
%   f  the shared-part slope that drives the AFA labels (+/-30 deg layouts, arm positions):
%      visual (40-100 ms, before attention) vs late (300-500 ms), by AFA label
%   g  late shared part explained by the visual response, with or without an attention field
% Output: <resultsDir>/attentional_field/pub/object_vs_field/AFA_object_vs_field.pdf/.svg/.png

cfg = config();
inDir = fullfile(cfg.resultsDir, 'attentional_field', 'pub', 'object_vs_field');
D = load(fullfile(inDir, 'object_vs_field.mat'));
nU = numel(D.U);  mk = D.mk;  hasRF = D.hasRF;  isO = D.isO;
C.obj = [47 111 181] / 255;  C.fld = [200 100 30] / 255;  C.F = [0.35 0.35 0.35];  C.N = [0.62 0.62 0.62];
C.ref = [0.82 0.82 0.82];  C.scr = [0.15 0.15 0.15];  C.rel = [0.55 0.55 0.55];  C.rf = [0.80 0.33 0.33];
FS = 6;  FSs = 5;  W = 18.3;  H = 11.2;  nBoot = 10000;
fig = figure('Units', 'centimeters', 'Position', [2 2 W H], 'Color', 'w', 'PaperUnits', 'centimeters', ...
    'PaperSize', [W H], 'PaperPosition', [0 0 W H], 'Renderer', 'painters', 'Visible', 'off', ...
    'DefaultTextInterpreter', 'none', 'DefaultAxesTickLabelInterpreter', 'none');
rowT = 6.35;  rowB = 1.0;  hA = 3.9;

%% a: hypotheses
ax = axes(fig, 'Units', 'centimeters', 'Position', [0.2 rowT - 0.2 5.4 hA + 0.5]);  hold(ax, 'on');  axis(ax, 'equal', 'off');
v0 = [0 0];  aT = [1.1 3.2];  aD = [-1.1 3.2];  shifts = [-1.9 1.9];
th = linspace(0, 2 * pi, 80);
plot(ax, 1.9 + 1.5 * cos(th), 2.2 + 1.5 * sin(th), '--', 'Color', C.rf, 'LineWidth', 0.6);
text(ax, 1.9, 4.0, 'RF', 'Color', C.rf, 'FontSize', FSs, 'HorizontalAlignment', 'center');
for k = 1:2
    o = [shifts(k) 0];
    plot(ax, o(1) + [v0(1) aD(1)], o(2) + [v0(2) aD(2)], '-', 'Color', [0.78 0.78 0.78], 'LineWidth', 3);
    plot(ax, o(1) + [v0(1) aT(1)], o(2) + [v0(2) aT(2)], '-', 'Color', [0.1 0.1 0.1], 'LineWidth', 3);
end
quiver(ax, -3.6, -0.7, 7.2, 0, 0, 'Color', [0.4 0.4 0.4], 'MaxHeadSize', 0.08, 'LineWidth', 0.6);
text(ax, 3.7, -0.7, 'preferred direction', 'FontSize', FSs, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Color', [0.4 0.4 0.4]);
text(ax, -3.7, -1.55, {'Object-oriented: same T-D direction,', 'same effect at both locations'}, 'FontSize', FSs, 'Color', C.rel);
text(ax, -3.7, -2.75, {'Attentional field: effect depends on', 'where the target lies (RF)'}, 'FontSize', FSs, 'Color', C.scr);
text(ax, shifts(1) + 1.1, 3.55, 'T', 'FontSize', FSs, 'HorizontalAlignment', 'center');
text(ax, shifts(1) - 1.1, 3.55, 'D', 'FontSize', FSs, 'HorizontalAlignment', 'center', 'Color', [0.5 0.5 0.5]);
set(ax, 'XLim', [-3.8 3.9], 'YLim', [-3.4 4.3]);

%% b: thought experiment
ax = axes(fig, 'Units', 'centimeters', 'Position', [6.75 rowT 3.6 hA]);  hold(ax, 'on');
ctr = D.binE(1:end - 1) + diff(D.binE) / 2;
TE = D.TErf(hasRF, :);  mkR = mk(hasRF);  rng(2, 'twister');
med = nan(1, numel(ctr));  ci = nan(2, numel(ctr));
for b = 1:numel(ctr)
    v = TE(:, b);  ok = isfinite(v);  if nnz(ok) < 10, continue; end
    med(b) = median(v(ok));  bs = nan(nBoot, 1);  vv = v(ok);  mm = mkR(ok);
    for i = 1:nBoot
        s = [];  for m = 1:2, k = find(mm == m); if isempty(k), continue; end, s = [s; k(randi(numel(k), numel(k), 1))]; end %#ok<AGROW>
        bs(i) = median(vv(s));
    end
    ci(:, b) = prctile(bs, [2.5 97.5]);
end
plot(ax, [-5 5], [1 1], '-', 'Color', C.rel, 'LineWidth', 1);
plot(ax, [-5 5], [0 0], '-', 'Color', C.ref, 'LineWidth', 0.5);  plot(ax, [0 0], [-1 2], '-', 'Color', C.ref, 'LineWidth', 0.5);
ok = isfinite(med);
patch(ax, [ctr(ok) fliplr(ctr(ok))], [ci(1, ok) fliplr(ci(2, ok))], [0.85 0.85 0.85], 'EdgeColor', 'none');
plot(ax, ctr(ok), med(ok), '-o', 'Color', C.scr, 'MarkerFaceColor', C.scr, 'MarkerSize', 3, 'LineWidth', 1);
style(ax, FS);  set(ax, 'XLim', [-4 5], 'YLim', [-1 2], 'XTick', -4:2:4, 'YTick', -1:1:2);
xlabel(ax, 'Target position rel. to RF centre (°)', 'FontSize', FS);
ylabel(ax, 'Effect / direction-only prediction', 'FontSize', FS);
text(ax, 4.9, 1.08, 'object-oriented prediction', 'FontSize', FSs, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'Color', C.rel);
text(ax, -3.9, -0.95, sprintf('target on preferred side; n = %d units', nnz(any(isfinite(TE), 2))), 'FontSize', FSs, 'VerticalAlignment', 'bottom');

%% c: model comparison
ax = axes(fig, 'Units', 'centimeters', 'Position', [11.75 rowT 2.9 hA]);  hold(ax, 'on');
cols = [1 7 5 9];  lab = {'Relative direction', 'Object-centred field', 'Screen-fixed field', 'THINGS-RF field'};
bc = [C.rel; C.rel * 0.8 + 0.2; C.scr; C.rf];
for k = 1:4
    j = cols(k);  sel = ternary(j >= D.iRF, hasRF, true(nU, 1));  v = D.R2(sel, j);
    Wb = boot_w(mk(sel), nBoot);  cc = prctile((Wb.' * v) / numel(v), [2.5 97.5]);
    bar(ax, k, mean(v), 0.65, 'FaceColor', bc(k, :), 'EdgeColor', 'none');
    plot(ax, [k k], cc, 'k-', 'LineWidth', 0.6);
    for m = 1:2
        sm = sel & mk == m;  scatter(ax, k + (m - 1.5) * 0.36, mean(D.R2(sm, j)), 9, ternary(m == 1, 'w', 'k'), 'filled', ...
            'MarkerEdgeColor', 'k', 'LineWidth', 0.4);
    end
end
style(ax, FS);  set(ax, 'XTick', 1:4, 'XTickLabel', lab, 'XTickLabelRotation', 35, 'XLim', [0.4 4.6], 'YLim', [0 0.35]);
ax.XAxis.FontSize = FSs;
ylabel(ax, ['Target-swap effect explained (CV R' char(178) ')'], 'FontSize', FS);
text(ax, 0.5, 0.345, {'markers: monkey F (open), N (filled)'}, 'FontSize', FSs - 0.5, 'VerticalAlignment', 'top');

%% d: per unit, screen-fixed vs object-centred field
ax = axes(fig, 'Units', 'centimeters', 'Position', [15.4 rowT 2.7 hA]);  hold(ax, 'on');
lim = [-0.4 0.9];
plot(ax, lim, lim, '-', 'Color', C.ref, 'LineWidth', 0.5);
for m = 1:2
    s = mk == m;  scatter(ax, D.R2(s, 5), D.R2(s, 7), 6, ternary(m == 1, C.F, C.N), 'filled');
end
style(ax, FS);  axis(ax, 'square');  set(ax, 'XLim', lim, 'YLim', lim, 'XTick', [-0.4 0 0.4 0.8], 'YTick', [-0.4 0 0.4 0.8]);
xlabel(ax, ['Screen-fixed field (CV R' char(178) ')'], 'FontSize', FS);  ylabel(ax, ['Object-centred field (CV R' char(178) ')'], 'FontSize', FS);
nb = nnz(D.R2(:, 5) > D.R2(:, 7));
text(ax, 0.88, -0.38, sprintf('%d / %d units below diagonal', nb, nU), 'FontSize', FSs, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
text(ax, -0.37, 0.88, 'dark: monkey F, light: N', 'FontSize', FSs, 'VerticalAlignment', 'top');

%% e: fitted field centre vs THINGS RF along the preferred axis
ax = axes(fig, 'Units', 'centimeters', 'Position', [1.25 rowB 3.6 hA]);  hold(ax, 'on');
lim = [-4 7];
plot(ax, lim, lim, '-', 'Color', C.ref, 'LineWidth', 0.5);
k = find(hasRF);
for m = 1:2
    s = k(mk(k) == m);  scatter(ax, D.rfAlong(s), D.cAlong(s), 6, ternary(m == 1, C.F, C.N), 'filled');
end
style(ax, FS);  axis(ax, 'square');  set(ax, 'XLim', lim, 'YLim', lim);
xlabel(ax, 'THINGS RF along preferred axis (°)', 'FontSize', FS);  ylabel(ax, 'Fitted field centre along axis (°)', 'FontSize', FS);
[rho, pr] = corr(D.rfAlong(k), D.cAlong(k), 'Type', 'Spearman');
text(ax, lim(2) - 0.2, lim(1) + 0.2, {sprintf('rho = %.2f, P %s', rho, pstr(pr)), sprintf('centre-RF distance %.1f° (shuffled %.1f°)', D.dObs, median(D.dNull))}, ...
    'FontSize', FSs, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');

%% f: the slope behind the AFA labels is already there before attention (40-100 ms)
ax = axes(fig, 'Units', 'centimeters', 'Position', [7.0 rowB 3.6 hA]);  hold(ax, 'on');
lim = [-0.08 0.12];
plot(ax, lim, lim, '-', 'Color', C.ref, 'LineWidth', 0.5);  plot(ax, lim, [0 0], '-', 'Color', C.ref, 'LineWidth', 0.5);  plot(ax, [0 0], lim, '-', 'Color', C.ref, 'LineWidth', 0.5);
scatter(ax, D.afaV(isO), D.afaL(isO), 6, C.obj, 'filled');  scatter(ax, D.afaV(~isO), D.afaL(~isO), 6, C.fld, 'filled');
style(ax, FS);  axis(ax, 'square');  set(ax, 'XLim', lim, 'YLim', lim);
xlabel(ax, 'Shared-part slope, 40-100 ms (z/°)', 'FontSize', FS);  ylabel(ax, 'Shared-part slope, 300-500 ms (z/°)', 'FontSize', FS);
text(ax, lim(1) + 0.005, lim(2) - 0.003, {sprintf('r = %.2f', corr(D.afaV, D.afaL, 'Type', 'Spearman')), 'blue: AFA object, orange: AFA field'}, 'FontSize', FSs, 'VerticalAlignment', 'top');

%% g: shared part explained by the visual response, with or without an attention-field term
ax = axes(fig, 'Units', 'centimeters', 'Position', [12.55 rowB 2.4 hA]);  hold(ax, 'on');
Wb = boot_w(mk, nBoot);
for k = 1:3
    v = D.R2s(:, k);  cc = prctile((Wb.' * v) / nU, [2.5 97.5]);
    bar(ax, k, mean(v), 0.65, 'FaceColor', ternary(k == 1, [0.55 0.55 0.55], ternary(k == 2, [0.35 0.35 0.35], [0.8 0.8 0.8])), 'EdgeColor', 'none');
    plot(ax, [k k], cc, 'k-', 'LineWidth', 0.6);
end
style(ax, FS);  set(ax, 'XTick', 1:3, 'XTickLabel', {'Visual response', '+ attention field', 'Field alone'}, 'XTickLabelRotation', 35, 'XLim', [0.4 3.6], 'YLim', [0 0.5]);
ax.XAxis.FontSize = FSs;
ylabel(ax, ['Late shared part explained (CV R' char(178) ')'], 'FontSize', FS);

base = fullfile(inDir, 'AFA_object_vs_field');
print(fig, [base '.pdf'], '-dpdf', '-painters');  print(fig, [base '.svg'], '-dsvg', '-painters');  print(fig, [base '.png'], '-dpng', '-r600');
close(fig);  fprintf('saved %s.pdf/.svg/.png\n', base);
fprintf('panel b medians: %s\n', mat2str(med, 2));

%% =====================================================================================
function o = ternary(c, a, b), if c, o = a; else, o = b; end, end
function s = pstr(p), if p < 1e-4, s = '< 0.0001'; elseif p < 0.001, s = '< 0.001'; else, s = sprintf('= %.3f', p); end, end
function W = boot_w(mkS, B)
n = numel(mkS);  W = zeros(n, B);
for m = unique(mkS(:)).'
    k = find(mkS == m);
    for b = 1:B, W(:, b) = W(:, b) + accumarray(k(randi(numel(k), numel(k), 1)), 1, [n 1]); end
end
end
function style(ax, FS)
set(ax, 'FontName', 'Arial', 'FontSize', FS, 'TickDir', 'out', 'TickLength', [0.025 0.025], 'LineWidth', 0.5, ...
    'Box', 'off', 'XColor', 'k', 'YColor', 'k', 'Layer', 'top');
end
