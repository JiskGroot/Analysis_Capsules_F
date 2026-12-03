%% ms_fig6_rf_vs_pref.m
% RF location vs preferred T-D direction of the AFA units (IT, lines, F + N).
% RF centre = THINGS RF (deg, same Cartesian frame as ALLCOORDS, +y up, as in
% afa_rf_model_classification.m); preferred direction = late-window direction tuning
% of afa_pub_figure.m (prefDeg); RF-removed direction = integrated analysis
% (prefRES: orientation term fitted jointly with the RF-gain term).
% Correlation: circular-circular (Fisher & Lee) between RF polar angle and preferred
% direction, plus mean cos(pref - RF angle); P from shuffling RFs across units within
% monkey (10000x).
S = ms_style();
pubDir = fullfile(S.root, 'results', 'attentional_field', 'pub');
RM = load(fullfile(pubDir, 'rf_model', 'AFA_rf_model.mat'), 'rf', 'rfSize', 'prefDeg', 'hasRF', 'mk');
IN = load(fullfile(pubDir, 'integrated', 'integrated.mat'), 'S', 'hasRF', 'mk');
assert(isequal(RM.mk(:), IN.mk(:)) && isequal(RM.hasRF(:), IN.hasRF(:)), 'unit order differs');
h = RM.hasRF;  mk = RM.mk;
rfx = RM.rf(:, 1);  rfy = RM.rf(:, 2);
phi = atan2d(rfy, rfx);  ecc = hypot(rfx, rfy);
pref = RM.prefDeg;  prefR = IN.S.prefRES;
NPERM = 10000;  rs = RandStream('mt19937ar', 'Seed', 16);

sets = {h, h & ecc >= 1};  setName = {'all units with an RF', 'RF eccentricity \geq 1 deg'};
res = struct();
for k = 1:2
    u = find(sets{k});
    for v = 1:2
        if v == 1, p = pref(u); else, p = prefR(u); end
        [res(k, v).r, res(k, v).pr] = circcorr_perm(p, phi(u), mk(u), NPERM, rs);
        [res(k, v).c, res(k, v).pc] = meancos_perm(p, phi(u), mk(u), NPERM, rs);
        res(k, v).n = numel(u);
    end
end

%% ---- figure ----
f = figure('Units', 'centimeters', 'Position', [2 2 32 14], 'Color', 'w', 'Visible', 'off');
mkCol = {S.mk.F, S.mk.N};

% a: map
ax = ms_axes(f, [0.05 0.14 0.27 0.66], S);
th = linspace(0, 2 * pi, 100);
plot(ax, cos(th), sin(th), ':', 'Color', S.grey);
plot(ax, [-8 8], [0 0], '-', 'Color', S.light);  plot(ax, [0 0], [-8 8], '-', 'Color', S.light);
L = 0.9;
for u = find(h)'
    c = mkCol{mk(u)};
    plot(ax, rfx(u) + [0 L * cosd(pref(u))], rfy(u) + [0 L * sind(pref(u))], '-', 'Color', c, 'LineWidth', 0.9);
    plot(ax, rfx(u), rfy(u), 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', c, 'MarkerEdgeColor', 'w', 'LineWidth', 0.3);
end
plot(ax, 0, 0, '+', 'Color', S.ink, 'MarkerSize', 9, 'LineWidth', 1.3);
axis(ax, 'equal');  lim = ceil(max(abs([rfx(h); rfy(h)])) + 1);
xlim(ax, [-lim lim]);  ylim(ax, [-lim lim]);
xlabel(ax, 'RF centre, horizontal (deg)');  ylabel(ax, 'RF centre, vertical (deg)');
title(ax, sprintf('RF centre + preferred direction (n = %d)', nnz(h)), 'FontSize', 10, 'FontWeight', 'normal');
text(ax, -lim + 0.3, lim - 0.3, sprintf('monkey N (%d)', nnz(h & mk == 2)), 'Color', S.mk.N, 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
text(ax, -lim + 0.3, lim - 1.1, sprintf('monkey F (%d)', nnz(h & mk == 1)), 'Color', S.mk.F, 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
text(ax, lim - 0.3, -lim + 0.3, 'dotted: 1 deg', 'Color', S.grey, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 7.5);
ms_letter(f, ax, 'a', S, 0.04);

% b: scatter RF angle vs preferred direction
ax = ms_axes(f, [0.40 0.14 0.24 0.66], S);
for d = [-360 0 360], plot(ax, [-180 180], [-180 180] + d, '-', 'Color', S.light, 'LineWidth', 1); end
wrap = @(a) mod(a + 180, 360) - 180;
for u = find(h)'
    a = min(1, 0.25 + ecc(u) / 4);
    scatter(ax, wrap(phi(u)), wrap(pref(u)), 10 + 6 * min(ecc(u), 5), mkCol{mk(u)}, 'filled', 'MarkerFaceAlpha', a);
end
xlim(ax, [-180 180]);  ylim(ax, [-180 180]);  set(ax, 'XTick', -180:90:180, 'YTick', -180:90:180);
axis(ax, 'square');
xlabel(ax, 'RF polar angle (deg)');  ylabel(ax, 'Preferred T-D direction (deg)');
txt = sprintf(['circular r = %+.2f, P %s (all, n = %d)\ncircular r = %+.2f, P %s (ecc \\geq 1 deg, n = %d)'], ...
    res(1, 1).r, pfmt(res(1, 1).pr), res(1, 1).n, res(2, 1).r, pfmt(res(2, 1).pr), res(2, 1).n);
title(ax, txt, 'FontSize', 8.5, 'FontWeight', 'normal');
text(ax, 175, -175, sprintf('size / opacity: eccentricity'), 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
ms_letter(f, ax, 'b', S, 0.045);

% c: angular difference, original vs RF removed
ax = ms_axes(f, [0.72 0.14 0.25 0.66], S);
ed = -180:30:180;
u = find(sets{2});
c1 = histcounts(wrap(pref(u) - phi(u)), ed, 'Normalization', 'probability');
c2 = histcounts(wrap(prefR(u) - phi(u)), ed, 'Normalization', 'probability');
stairs(ax, ed, [c1 c1(end)], '-', 'Color', S.ink, 'LineWidth', 1.8);
stairs(ax, ed, [c2 c2(end)], '-', 'Color', S.obj, 'LineWidth', 1.6);
plot(ax, [-180 180], [1 1] / 12, ':', 'Color', S.grey);
xlim(ax, [-180 180]);  set(ax, 'XTick', -180:90:180);
ylim(ax, [0 0.5]);
xlabel(ax, 'Preferred direction minus RF angle (deg)');  ylabel(ax, 'Fraction of units');
title(ax, sprintf('Alignment (ecc \\geq 1 deg, n = %d)', numel(u)), 'FontSize', 10, 'FontWeight', 'normal');
text(ax, -175, max(ylim(ax)), sprintf('preferred direction: mean cos %+.2f, P %s', res(2, 1).c, pfmt(res(2, 1).pc)), ...
    'Color', S.ink, 'FontName', S.font, 'FontSize', 8, 'VerticalAlignment', 'top');
text(ax, -175, 0.93 * max(ylim(ax)), sprintf('RF part removed: mean cos %+.2f, P %s', res(2, 2).c, pfmt(res(2, 2).pc)), ...
    'Color', S.obj, 'FontName', S.font, 'FontSize', 8, 'VerticalAlignment', 'top');
text(ax, 175, 1 / 12, 'uniform', 'Color', S.grey, 'FontName', S.font, 'FontSize', 7.5, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
ms_letter(f, ax, 'c', S, 0.045);

ms_header(f, S, 'Preferred T-D direction tends to point toward the unit''s RF', ...
    sprintf(['RFs at least 1 deg from fixation: mean cos(preferred - RF angle) %+.2f (P %s), circular r %+.2f (P %s); near-foveal RFs carry little angle information. ' ...
     'With the RF-gain part removed the alignment drops to %+.2f (P %s).'], ...
    res(2, 1).c, pfmt(res(2, 1).pc), res(2, 1).r, pfmt(res(2, 1).pr), res(2, 2).c, pfmt(res(2, 2).pc)));
set(findall(f, 'Type', 'textboxshape'), 'Interpreter', 'tex');
annotation(f, 'textbox', [0.02 0.0 0.96 0.05], 'String', ...
    ['IT, lines, direction-tuned units with a THINGS RF (F 11, N 89). RF polar angle measured from fixation. Preferred direction = late-window direction tuning (AFA analysis); ' ...
     'RF part removed = orientation term fitted jointly with RF gain (integrated analysis). P: RFs shuffled across units within monkey (10,000x). Median RF size ~6 deg.'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom');
ms_save(f, S, 'Fig6_RF_vs_preferred_direction');
close(f);
for k = 1:2
    fprintf('%s (n %d): pref r %+.3f P %.4f, cos %+.3f P %.4f | RF removed r %+.3f P %.4f, cos %+.3f P %.4f\n', setName{k}, res(k, 1).n, ...
        res(k, 1).r, res(k, 1).pr, res(k, 1).c, res(k, 1).pc, res(k, 2).r, res(k, 2).pr, res(k, 2).c, res(k, 2).pc);
end
for m = 1:2
    u = find(h & mk == m & ecc >= 1);
    [r, p] = circcorr_perm(pref(u), phi(u), mk(u), NPERM, rs);  [c, pc] = meancos_perm(pref(u), phi(u), mk(u), NPERM, rs);
    fprintf('monkey %d (ecc>=1, n %d): r %+.3f P %.4f, cos %+.3f P %.4f\n', m, numel(u), r, p, c, pc);
end

function r = circcorr(a, b)
% Fisher & Lee circular-circular correlation (degrees in)
a = deg2rad(a(:));  b = deg2rad(b(:));  n = numel(a);
num = 0;  da = 0;  db = 0;
for i = 1:n - 1
    j = i + 1:n;
    num = num + sum(sin(a(i) - a(j)) .* sin(b(i) - b(j)));
    da = da + sum(sin(a(i) - a(j)) .^ 2);  db = db + sum(sin(b(i) - b(j)) .^ 2);
end
r = num / sqrt(da * db);
end

function [r, p] = circcorr_perm(a, b, mk, nPerm, rs)
r = circcorr(a, b);  nl = zeros(nPerm, 1);
for k = 1:nPerm, nl(k) = circcorr(a, shuffle_within(b, mk, rs)); end
p = (1 + nnz(abs(nl) >= abs(r))) / (nPerm + 1);
end

function [c, p] = meancos_perm(a, b, mk, nPerm, rs)
c = mean(cosd(a(:) - b(:)));  nl = zeros(nPerm, 1);
for k = 1:nPerm, nl(k) = mean(cosd(a(:) - shuffle_within(b(:), mk, rs))); end
p = (1 + nnz(nl >= c)) / (nPerm + 1);
end

function y = shuffle_within(x, mk, rs)
y = x(:);
for g = unique(mk(:))'
    k = find(mk(:) == g);  y(k) = x(k(randperm(rs, numel(k))));
end
end

function s = pfmt(p)
if p < 0.001, s = '< 0.001'; else, s = sprintf('= %.3f', p); end
end
