%% afa_explainer_figures.m
% Teaching figures for the AFA / RF / attention-spread explainer (discussion with Pieter).
%   E1  toy: identical attention step + flat or rising visual drive -> "object" or "field" label
%   E2  two real units (object- and field-labelled): every quartet, measured = visual drive
%       + attention, with the AIC fits (two separate lines vs one combined line)
%   E3  one real unit for the spread model: measured target-swap differences vs the RF model
%       predictions for sigma_att = 0 and 4 deg, and the unit's CV R2 across sigma_att
% Inputs: pub/rf_model/AFA_rf_model.mat, pub/attention_spread/AFA_attention_spread.mat
% Output: <resultsDir>/attentional_field/pub/explainer/E1_toy.png, E2_example_units.png, E3_spread_unit.png

cfg = config();
pubDir = fullfile(cfg.resultsDir, 'attentional_field', 'pub');
outDir = fullfile(pubDir, 'explainer');
if ~exist(outDir, 'dir'), mkdir(outDir); end
C.obj = [47 111 181] / 255;  C.fld = [200 100 30] / 255;  C.anti = [140 140 140] / 255;  C.ref = [0.82 0.82 0.82];
FS = 7;

%% E1: toy mechanism
rng(4, 'twister');
nQ = 40;  c = 4 * rand(nQ, 1) - 2;  half = 1.25;  att = 0.08;  noise = 0.025;
fig = newfig(18, 9.5);
slopes = [0 att / half];  rowName = {'Flat shared response', 'Shared response rises along the preferred axis'};
for r = 1:2
    b = slopes(r) * c + noise * randn(nQ, 1);
    xP = c + half;  xA = c - half;
    Y = {b, b, att * ones(nQ, 1), -att * ones(nQ, 1), b + att, b - att};
    ttl = {'Shared (visual drive)', 'Target swap', 'Measured = shared + target swap'};
    for k = 1:3
        ax = axes(fig, 'Units', 'centimeters', 'Position', [2.6 + (k - 1) * 5.3, 1.2 + (2 - r) * 4.1, 4.1, 3.0]);  hold(ax, 'on');
        yP = Y{2 * k - 1};  yA = Y{2 * k};
        if k == 2, yP = yP + noise * randn(nQ, 1) * 0.4; yA = yA + noise * randn(nQ, 1) * 0.4; end
        if k == 3, yP = Y{1} + att + noise * 0.4 * randn(nQ, 1); yA = Y{2} - att + noise * 0.4 * randn(nQ, 1); end
        plot_quartets(ax, xP, yP, xA, yA, C.fld * (r == 2) + C.obj * (r == 1), C);
        [lab, dAIC] = aic_label(xP, yP, xA, yA);
        draw_fits(ax, xP, yP, xA, yA, lab);
        style(ax, FS);  set(ax, 'XLim', [-4 4], 'YLim', [-0.3 0.3], 'XTick', -3:3:3, 'YTick', -0.2:0.2:0.2);
        if r == 1, title(ax, ttl{k}, 'FontSize', FS, 'FontWeight', 'bold'); end
        if k == 1, ylabel(ax, 'Response (z)', 'FontSize', FS);
            text(ax, -7.2, 0, rowName{r}, 'Rotation', 90, 'HorizontalAlignment', 'center', 'FontSize', FS, 'FontWeight', 'bold', 'Clipping', 'off'); end
        if r == 2, xlabel(ax, 'Arm position along preferred axis (°)', 'FontSize', FS); end
        if k == 3
            text(ax, 3.9, -0.29, sprintf('classified: %s', ternary(lab, 'OBJECT (step)', 'FIELD (one line)')), 'FontSize', FS, ...
                'FontWeight', 'bold', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'Color', ternary(lab, C.obj, C.fld));
        end
    end
end
savefig_png(fig, fullfile(outDir, 'E1_toy.png'));

%% E2: two real example units
D = load(fullfile(pubDir, 'rf_model', 'AFA_rf_model.mat'));
nU = numel(D.U);  step = nan(nU, 1);
for u = 1:nU, A = D.U(u).att; step(u) = mean(A.actPref_c) - mean(A.actAntip_c); end
candO = find(D.objObs >= 0.9 & abs(D.visSlope) < 0.01);  [~, i] = max(step(candO));  uO = candO(i);
candF = find(D.objObs <= 0.1 & D.visSlope > 0.04);       [~, i] = max(step(candF));  uF = candF(i);
fig = newfig(18, 9.5);
ex = [uO uF];  rowName = {'Object-oriented unit', 'Attentional-field unit'};
sets = {'vis', 'att', 'obs'};  ttl = {'Shared (visual drive)', 'Target swap', 'Measured'};
for r = 1:2
    u = ex(r);  col = ternary(r == 1, C.obj, C.fld);
    allY = [];  for k = 1:3, P = D.U(u).(sets{k}); allY = [allY; P.actPref_c; P.actAntip_c]; end %#ok<AGROW>
    yl = [-1 1] * max(abs(allY)) * 1.1;
    for k = 1:3
        P = D.U(u).(sets{k});
        ax = axes(fig, 'Units', 'centimeters', 'Position', [2.6 + (k - 1) * 5.3, 1.2 + (2 - r) * 4.1, 4.1, 3.0]);  hold(ax, 'on');
        plot_quartets(ax, P.projPref, P.actPref_c, P.projAntip, P.actAntip_c, col, C);
        lab = aic_label(P.projPref, P.actPref_c, P.projAntip, P.actAntip_c);
        draw_fits(ax, P.projPref, P.actPref_c, P.projAntip, P.actAntip_c, lab);
        style(ax, FS);  set(ax, 'XLim', [-5 5], 'YLim', yl);
        if r == 1, title(ax, ttl{k}, 'FontSize', FS, 'FontWeight', 'bold'); end
        if k == 1, ylabel(ax, 'Response (z, centred)', 'FontSize', FS);
            text(ax, -8.6, 0, {rowName{r}, sprintf('monkey %s, %d quartets', ternary(D.mk(u) == 1, 'F', 'N'), P.nKept)}, ...
                'Rotation', 90, 'HorizontalAlignment', 'center', 'FontSize', FS - 0.5, 'FontWeight', 'bold', 'Color', col, 'Clipping', 'off'); end
        if r == 2, xlabel(ax, 'Arm position along preferred axis (°)', 'FontSize', FS); end
        text(ax, 4.9, yl(1), sprintf('AIC on this alone: %s', ternary(lab, 'object', 'field')), 'FontSize', FS - 1, ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'Color', [0.3 0.3 0.3]);
    end
    if all(isfinite(D.rf(u, :)))
        axV = findobj(fig, 'Type', 'axes');  axV = axV(3);       % visual-drive panel of this row
        text(axV, -4.9, yl(2), sprintf('RF centre along preferred axis: %+.1f°', D.rfAlong(u)), 'FontSize', FS - 1, 'VerticalAlignment', 'top');
    end
end
savefig_png(fig, fullfile(outDir, 'E2_example_units.png'));
fprintf('E2 units: object #%d (objFrac %.2f, visSlope %+.3f), field #%d (objFrac %.2f, visSlope %+.3f)\n', ...
    uO, D.objObs(uO), D.visSlope(uO), uF, D.objObs(uF), D.visSlope(uF));

%% E3: one unit in the spread model
S = load(fullfile(pubDir, 'attention_spread', 'AFA_attention_spread.mat'));
[~, uS] = max(S.R2(:, 1, 1));
G = S.GEO{S.mk(uS)};  Uu = S.U(uS);
pred = predict_d(G, Uu.rf, Uu.rfSize, S.SIG);
fig = newfig(18, 5.6);
for k = 1:2
    j = find(S.SIG == ternary(k == 1, 0, 4));  x = pred(:, j);  ok = isfinite(Uu.d);
    g = (x(ok).' * Uu.d(ok)) / (x(ok).' * x(ok));
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.4 + (k - 1) * 5.4, 1.2, 4.0, 3.6]);  hold(ax, 'on');
    scatter(ax, g * x(ok), Uu.d(ok), 7, [0.25 0.25 0.25], 'filled');
    lim = [-1 1] * max(abs([g * x(ok); Uu.d(ok)])) * 1.05;
    plot(ax, lim, lim, '-', 'Color', C.fld, 'LineWidth', 0.8);
    style(ax, FS);  set(ax, 'XLim', lim, 'YLim', lim);  axis(ax, 'square');
    xlabel(ax, sprintf('Model prediction, %s = %g°', char(963), S.SIG(j)), 'FontSize', FS);
    if k == 1, ylabel(ax, 'Measured target-swap difference (z)', 'FontSize', FS); end
    title(ax, sprintf('%s = %g°: CV R%s = %.2f', char(963), S.SIG(j), char(178), S.R2(uS, j, 1)), 'FontSize', FS, 'FontWeight', 'normal');
end
ax = axes(fig, 'Units', 'centimeters', 'Position', [12.6 1.2 4.8 3.6]);  hold(ax, 'on');
plot(ax, 1:numel(S.SIG), S.R2(uS, :, 1), '-o', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 3, 'LineWidth', 1);
style(ax, FS);  set(ax, 'XTick', 1:numel(S.SIG), 'XTickLabel', {'0', '.25', '.5', '1', '2', '4', '8', '16'}, 'XLim', [0.6 numel(S.SIG) + 0.4]);
xlabel(ax, [char(963) ' (°)'], 'FontSize', FS);  ylabel(ax, ['CV R' char(178) ' of this unit'], 'FontSize', FS);
title(ax, 'Which spread fits best?', 'FontSize', FS, 'FontWeight', 'normal');
savefig_png(fig, fullfile(outDir, 'E3_spread_unit.png'));
fprintf('E3 unit #%d: monkey %d, RF (%.1f, %.1f) size %.1f, CV R2 sigma 0 = %.2f, 4 = %.2f\n', uS, S.mk(uS), Uu.rf, Uu.rfSize, S.R2(uS, 1, 1), S.R2(uS, S.SIG == 4, 1));

%% =====================================================================================
function o = ternary(c, a, b), if c, o = a; else, o = b; end, end

function fig = newfig(W, H)
fig = figure('Units', 'centimeters', 'Position', [2 2 W H], 'Color', 'w', 'PaperUnits', 'centimeters', ...
    'PaperSize', [W H], 'PaperPosition', [0 0 W H], 'Renderer', 'painters', 'Visible', 'off', ...
    'DefaultTextInterpreter', 'none', 'DefaultAxesTickLabelInterpreter', 'none');
end

function savefig_png(fig, f), print(fig, f, '-dpng', '-r250'); close(fig); fprintf('saved %s\n', f); end

function plot_quartets(ax, xP, yP, xA, yA, col, C)
plot(ax, [-6 6], [0 0], '-', 'Color', C.ref, 'LineWidth', 0.5);
scatter(ax, xA, yA, 9, 'MarkerEdgeColor', C.anti, 'MarkerFaceColor', 'w', 'LineWidth', 0.5);
scatter(ax, xP, yP, 9, col, 'filled');
end

function [lab, d] = aic_label(xT, yT, xA, yA)
pT = polyfit(xT, yT, 1);  pA = polyfit(xA, yA, 1);  pC = polyfit([xT; xA], [yT; yA], 1);
RSS_sep = sum((yT - polyval(pT, xT)).^2) + sum((yA - polyval(pA, xA)).^2);
RSS_c = sum(([yT; yA] - polyval(pC, [xT; xA])).^2);  n = numel(xT) + numel(xA);
d = (n * log(RSS_c / n) + 4) - (n * log(RSS_sep / n) + 8);  lab = d > 0;
end

function draw_fits(ax, xP, yP, xA, yA, lab)
if lab
    p = polyfit(xP, yP, 1);  xx = [min(xP) max(xP)];  plot(ax, xx, polyval(p, xx), '-', 'Color', 'k', 'LineWidth', 1);
    p = polyfit(xA, yA, 1);  xx = [min(xA) max(xA)];  plot(ax, xx, polyval(p, xx), '-', 'Color', 'k', 'LineWidth', 1);
else
    p = polyfit([xP; xA], [yP; yA], 1);  xx = [min([xP; xA]) max([xP; xA])];  plot(ax, xx, polyval(p, xx), '-', 'Color', 'k', 'LineWidth', 1);
end
end

function Y = predict_d(G, rf, sz, SIG)
nImg = numel(G.P1);  Y = nan(nImg, numel(SIG));
for i = 1:nImg
    r1 = exp(-sum((G.P1{i} - rf).^2, 2) / (2 * sz^2));  r2 = exp(-sum((G.P2{i} - rf).^2, 2) / (2 * sz^2));
    for k = 1:numel(SIG)
        if SIG(k) == 0, a12 = zeros(size(r1)); a21 = zeros(size(r2));
        else, a12 = exp(-G.D12{i}.^2 / (2 * SIG(k)^2));  a21 = exp(-G.D21{i}.^2 / (2 * SIG(k)^2));
        end
        Y(i, k) = (mean(r1) * G.L(i, 1) + mean(r2 .* a21) * G.L(i, 2)) - (mean(r2) * G.L(i, 2) + mean(r1 .* a12) * G.L(i, 1));
    end
end
end

function style(ax, FS)
set(ax, 'FontName', 'Arial', 'FontSize', FS, 'TickDir', 'out', 'TickLength', [0.02 0.02], 'LineWidth', 0.5, ...
    'Box', 'off', 'XColor', 'k', 'YColor', 'k', 'Layer', 'top');
end
