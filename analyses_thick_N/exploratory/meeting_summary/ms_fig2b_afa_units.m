%% ms_fig2b_afa_units.m
% Meeting summary, item 2b: the AFA unit analysis (afa_integrated_analysis.m ->
% integrated.mat). Target-swap effect per layout = orientation (cosine of the T-D
% direction) + RF gain (target minus distractor inside the THINGS RF); unique
% cross-validated variance per part, layout permutations.
S = ms_style();
intDir = fullfile(S.root, 'results', 'attentional_field', 'pub', 'integrated');
I = load(fullfile(intDir, 'integrated.mat'));
P = I.P;  U = I.S;  TC = I.TC;  mk = I.mk;  h = I.hasRF;
cOri = S.obj;  cRF = S.rf;  cBoth = [0.40 0.22 0.50];

f = figure('Units', 'centimeters', 'Position', [2 2 32 14], 'Color', 'w', 'Visible', 'off');
y0 = 0.16;  hh = 0.64;

%% ---- a: step, not ramp ----
ax = ms_axes(f, [0.06 y0 0.19 hh], S);
ok = all(isfinite(P.YP), 2) & all(isfinite(P.YA), 2);
[mP, cP] = ms_bootmean(P.YP(ok, :), mk(ok));  xP = mean(P.XP(ok, :));
[mA, cA] = ms_bootmean(P.YA(ok, :), mk(ok));  xA = mean(P.XA(ok, :));
plot(ax, [-4 4], [0 0], '-', 'Color', S.light, 'LineWidth', 0.5);
plot(ax, [0 0], [-0.16 0.13], '-', 'Color', S.light, 'LineWidth', 0.5);
eb(ax, xA, cA, S.grey);  plot(ax, xA, mA, '-o', 'Color', S.grey, 'LineWidth', 1.5, 'MarkerFaceColor', 'w', 'MarkerSize', 6);
eb(ax, xP, cP, S.fld);   plot(ax, xP, mP, '-o', 'Color', S.fld, 'LineWidth', 1.8, 'MarkerFaceColor', S.fld, 'MarkerEdgeColor', 'w', 'MarkerSize', 7);
xlim(ax, [-4 4]);  ylim(ax, [-0.16 0.13]);  set(ax, 'XTick', -3:3);
xlabel(ax, 'Target position along preferred dir. (deg)');  ylabel(ax, 'Attention-related response (z)');
text(ax, 3.8, 0.125, 'target faces preferred', 'Color', S.fld, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
text(ax, -3.8, -0.155, 'faces away', 'Color', S.grey, 'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 8.5);
stepPos = mean(P.YP(ok, :) - P.YA(ok, :), 2) > 0;
title(ax, sprintf('Step, not ramp (%d / %d units step up)', nnz(stepPos), nnz(ok)), 'FontSize', 10, 'FontWeight', 'normal');
ms_letter(f, ax, 'a', S, 0.045);

%% ---- b: larger with the target in the RF ----
ax = ms_axes(f, [0.31 y0 0.15 hh], S);
ok2 = all(isfinite(P.Q2), 2);
[m2, c2] = ms_bootmean(P.Q2(ok2, :), mk(ok2));  x2 = mean(P.Q2x(ok2, :));
plot(ax, [0.4 1], [1 1], '--', 'Color', S.light, 'LineWidth', 0.8);
eb(ax, x2, c2, cRF);
plot(ax, x2, m2, '-o', 'Color', cRF, 'LineWidth', 1.8, 'MarkerFaceColor', cRF, 'MarkerEdgeColor', 'w', 'MarkerSize', 7);
xlim(ax, [0.45 1]);  ylim(ax, [0 2.2]);
xlabel(ax, 'Target arm inside RF (relative)');  ylabel(ax, 'Attention effect (unit mean = 1)');
title(ax, sprintf('Bigger in the RF (n = %d)', nnz(ok2)), 'FontSize', 10, 'FontWeight', 'normal');
ms_letter(f, ax, 'b', S, 0.045);

%% ---- c: unique variance per unit ----
ax = ms_axes(f, [0.52 y0 0.19 hh], S);
k = find(h & isfinite(U.uORI));  sO = U.pORI(k) < 0.05;  sR = U.pRF(k) < 0.05;
plot(ax, [-0.15 0.75], [0 0], '-', 'Color', S.light);  plot(ax, [0 0], [-0.15 0.75], '-', 'Color', S.light);
scatter(ax, U.uORI(k(~sO & ~sR)), U.uRF(k(~sO & ~sR)), 16, [0.75 0.75 0.75], 'filled');
scatter(ax, U.uORI(k(sO & ~sR)), U.uRF(k(sO & ~sR)), 16, cOri, 'filled');
scatter(ax, U.uORI(k(~sO & sR)), U.uRF(k(~sO & sR)), 16, cRF, 'filled');
scatter(ax, U.uORI(k(sO & sR)), U.uRF(k(sO & sR)), 16, cBoth, 'filled');
axis(ax, 'square');  xlim(ax, [-0.12 0.72]);  ylim(ax, [-0.12 0.72]);
xlabel(ax, 'Unique variance: object orientation');  ylabel(ax, 'Unique variance: RF gain');
lines = {sprintf('both  %d', nnz(sO & sR)), sprintf('orientation only  %d', nnz(sO & ~sR)), ...
         sprintf('RF only  %d', nnz(~sO & sR)), sprintf('neither  %d', nnz(~sO & ~sR))};
cl = {cBoth, cOri, cRF, S.grey};
for i = 1:4
    text(ax, 0.70, 0.70 - (i - 1) * 0.06, lines{i}, 'Color', cl{i}, 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
end
title(ax, sprintf('Single units with an RF (n = %d)', numel(k)), 'FontSize', 10, 'FontWeight', 'normal');
ms_letter(f, ax, 'c', S, 0.05);

%% ---- d: population unique variance ----
ax = ms_axes(f, [0.765 y0 + 0.39 0.20 0.25], S);
vals = {U.uORI(h), U.uRF(h), U.r2RAMP};  cc = {cOri, cRF, S.fld};
for i = 1:3
    v = vals{i};  v = v(isfinite(v));
    [mm, ci] = ms_bootmean(v, ones(size(v)));
    bar(ax, i, mm, 0.6, 'FaceColor', cc{i}, 'EdgeColor', 'none');
    plot(ax, [i i], ci, '-', 'Color', S.ink, 'LineWidth', 1);
    text(ax, i, max(ci) + 0.012, sprintf('%.2f', mm), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 8);
end
xlim(ax, [0.4 3.6]);  ylim(ax, [-0.01 0.19]);
set(ax, 'XTick', 1:3, 'XTickLabel', {'Orient.', 'RF gain', 'Field ramp'});
ylabel(ax, 'CV R^2 (unique)');
title(ax, 'Population', 'FontSize', 10, 'FontWeight', 'normal');
ms_letter(f, ax, 'd', S, 0.05);

%% ---- e: time course ----
ax = ms_axes(f, [0.765 y0 0.20 0.25], S);
t = TC.t;
for comp = 1:2
    if comp == 1, Y = TC.ori(h, :); col = cOri; else, Y = TC.rf(h, :); col = cRF; end
    [mm, ci] = ms_bootmean(Y, mk(h), 1000);
    patch(ax, [t fliplr(t)], [ci(1, :) fliplr(ci(2, :))], col, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    plot(ax, t, mm, '-', 'Color', col, 'LineWidth', 1.6);
end
plot(ax, [t(1) t(end)], [0 0], '-', 'Color', S.light);  plot(ax, [0 0], [-0.02 0.16], '-', 'Color', S.light);
xlim(ax, [t(1) t(end)]);  ylim(ax, [-0.02 0.16]);
xlabel(ax, 'Time from stimulus (ms)');  ylabel(ax, 'Component (z)');
text(ax, t(1) + 10, 0.155, 'orientation', 'Color', cOri, 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8);
text(ax, t(1) + 10, 0.13, 'RF gain', 'Color', cRF, 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8);
ms_letter(f, ax, 'e', S, 0.05);

ms_header(f, S, '2b  AFA unit analysis: object-based attention, scaled by the RF; no attentional field', ...
    ['The target-swap effect is a step set by which way the target lies (orientation), and grows when more of the target is in the RF. ' ...
     'Both add unique variance; a ramp across space adds ~0. Orientation appears at ~100 ms (half-max 180 ms).']);
annotation(f, 'textbox', [0.02 0.0 0.96 0.05], 'String', ...
    ['IT, lines, 141 direction-tuned units (F 37, N 104), 100 with a THINGS RF (N 89). Unique variance = CV R^2 (folds by layout) of full model minus model without the part; P from layout permutations. ' ...
     'Caveat: the RF component is already above zero before stimulus onset (p = 2e-8); the orientation component is not.'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom');
ms_save(f, S, 'Fig2b_AFA_unit_analysis');
close(f);
fprintf('Fig2b done: step up %d/%d\n', nnz(stepPos), nnz(ok));

function eb(ax, x, ci, col)
for i = 1:numel(x), plot(ax, [x(i) x(i)], ci(:, i), '-', 'Color', col, 'LineWidth', 1); end
end
