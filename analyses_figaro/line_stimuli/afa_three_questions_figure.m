%% afa_three_questions_figure.m
% Three questions about the attentional direction preference of IT units (lines dataset,
% 141 direction-tuned units of afa_pub_figure.m; 100 with a THINGS RF), late window.
%   Q1  Object-based step or attentional ramp?  Attention-related response = late response
%       minus what the unit's own early visual response (40-100 ms, before the target effect
%       starts) predicts (per-unit linear fit over all stimuli). Plotted against target-arm
%       position along the preferred axis for target facing the preferred direction vs away
%       (layouts within +/-30 deg, as the AFA analysis).
%       Step between conditions, flat within  -> object-based (T-D orientation)
%       One line rising across both           -> attentional field (ramp)
%   Q2  RF sensitivity: target-swap effect for layouts with the target facing the preferred
%       direction (within 45 deg) vs how much of the target arm lies in the unit's THINGS RF
%       (RF-weighted arm length, quartiles per unit, effect / unit mean).
%   Q3  Is the orientation preference just RF position? CV R2 of the target-swap effect:
%       RF overlap only (target - distractor RF-weighted length), T-D orientation only
%       (cosine of target direction), both.
% Input : pub/object_vs_field/object_vs_field.mat (afa_object_vs_field.m)
% Output: pub/object_vs_field/THREE_QUESTIONS.png/.pdf + three_questions_stats.txt

cfg = config();
inDir = fullfile(cfg.resultsDir, 'attentional_field', 'pub', 'object_vs_field');
D = load(fullfile(inDir, 'object_vs_field.mat'));
U = D.U;  nU = numel(U);  mk = D.mk;  hasRF = D.hasRF;  nG = 4;  nBoot = 5000;  rng(1, 'twister');
colP = [0.78 0.39 0.12];  colA = [0.55 0.55 0.55];  colRF = [0.80 0.33 0.33];  colO = [0.18 0.43 0.71];

%% Q1: attention-related response (late minus early-predicted) vs target position
[XP, YP, XA, YA] = deal(nan(nU, nG));  slopeIn = nan(nU, 2);  stepSz = nan(nU, 1);
for u = 1:nU
    G = D.GEO{mk(u)};  up = [cosd(U(u).prefDeg), sind(U(u).prefDeg)];
    L1 = U(u).sL + U(u).dL / 2;  L2 = U(u).sL - U(u).dL / 2;          % late: arm 1 / arm 2 target
    E1 = U(u).sV + U(u).dV / 2;  E2 = U(u).sV - U(u).dV / 2;          % early (visual) window
    b = [ones(2 * numel(L1), 1), [E1; E2]] \ [L1; L2];
    r1 = L1 - (b(1) + b(2) * E1);  r2 = L2 - (b(1) + b(2) * E2);      % attention-related residuals
    ad = mod(G.th - U(u).prefDeg + 180, 360) - 180;
    pA = abs(ad) <= 30;  pB = abs(ad) >= 150;                         % arm 1 or arm 2 is the preferred-facing target
    xP = [G.m1(pA, :) * up.'; G.m2(pB, :) * up.'];  yP = [r1(pA); r2(pB)];
    xA = [G.m2(pA, :) * up.'; G.m1(pB, :) * up.'];  yA = [r2(pA); r1(pB)];
    if numel(yP) < nG, continue; end
    gm = mean([yP; yA]);  yP = yP - gm;  yA = yA - gm;
    [~, iP] = sort(xP);  [~, iA] = sort(xA);  e = round(linspace(0, numel(xP), nG + 1));
    for g = 1:nG
        k = iP(e(g) + 1:e(g + 1));  XP(u, g) = mean(xP(k));  YP(u, g) = mean(yP(k));
        k = iA(e(g) + 1:e(g + 1));  XA(u, g) = mean(xA(k));  YA(u, g) = mean(yA(k));
    end
    pp = polyfit(xP, yP, 1);  pa = polyfit(xA, yA, 1);  slopeIn(u, :) = [pp(1) pa(1)];
    stepSz(u) = mean(yP) - mean(yA);
end
okU = all(isfinite(YP), 2);

%% Q2: effect vs RF overlap of the target arm (target facing the preferred direction)
nQb = 4;  Q2 = nan(nU, nQb);  Q2x = nan(nU, nQb);
for u = find(hasRF).'
    G = D.GEO{mk(u)};  Wt = rf_len(G.P1, G.L(:, 1), U(u).rf, U(u).rfSize);  Wd = rf_len(G.P2, G.L(:, 2), U(u).rf, U(u).rfSize);
    Xo = [cosd(G.th), sind(G.th)];  bo = Xo \ U(u).dL;  pref = atan2d(bo(2), bo(1));
    s1 = cosd(G.th - pref) > cosd(45);  s2 = cosd(G.th - pref) < -cosd(45);
    d = [U(u).dL(s1); -U(u).dL(s2)];  wT = [Wt(s1); Wd(s2)];             % effect with the preferred-facing arm as target
    if numel(d) < 8 || mean(d) <= 0, continue; end
    wT = wT / max(wT);  [~, o] = sort(wT);  e = round(linspace(0, numel(d), nQb + 1));
    for q = 1:nQb, k = o(e(q) + 1:e(q + 1)); Q2(u, q) = mean(d(k)) / mean(d); Q2x(u, q) = mean(wT(k)); end
end
okQ2 = all(isfinite(Q2), 2);

%% Q3: RF overlap vs T-D orientation
r2RF = D.R2(hasRF, D.iRF);  r2OR = D.R2(hasRF, 1);  r2BO = D.R2(hasRF, D.iRF + 1);  mkR = mk(hasRF);

%% Figure
f = figure('Units', 'centimeters', 'Position', [2 2 19 7.6], 'Color', 'w', 'Visible', 'off', 'DefaultTextInterpreter', 'none');
% Q1
ax = axes(f, 'Units', 'centimeters', 'Position', [1.5 1.4 4.6 4.6]);  hold(ax, 'on');
[mP, cP] = boot_mean(YP(okU, :), mk(okU), nBoot);  [mA, cA] = boot_mean(YA(okU, :), mk(okU), nBoot);
xp = mean(XP(okU, :));  xa = mean(XA(okU, :));
plot(ax, [-4 4], [0 0], '-', 'Color', [0.85 0.85 0.85]);  plot(ax, [0 0], [-0.15 0.15], '-', 'Color', [0.85 0.85 0.85]);
plot(ax, [xa; xa], cA, '-', 'Color', colA);  plot(ax, xa, mA, '-', 'Color', colA, 'LineWidth', 1.5);
scatter(ax, xa, mA, 28, 'MarkerEdgeColor', colA, 'MarkerFaceColor', 'w', 'LineWidth', 1.2);
plot(ax, [xp; xp], cP, '-', 'Color', colP);  plot(ax, xp, mP, '-', 'Color', colP, 'LineWidth', 1.5);  scatter(ax, xp, mP, 28, colP, 'filled');
style(ax);  set(ax, 'XLim', [-4 4], 'YLim', [-0.15 0.15], 'XTick', -3:3:3);
xlabel(ax, 'Target-arm position along preferred direction (°)', 'FontSize', 8);
ylabel(ax, 'Attention-related response (z)', 'FontSize', 8);
title(ax, {'1. Step or ramp?', sprintf('all %d units', nnz(okU))}, 'FontSize', 9);
text(ax, 3.9, 0.145, 'target faces preferred', 'Color', colP, 'FontSize', 7, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
text(ax, -3.9, -0.145, 'target faces away', 'Color', colA, 'FontSize', 7, 'VerticalAlignment', 'bottom');
% Q2
ax = axes(f, 'Units', 'centimeters', 'Position', [8.0 1.4 4.3 4.6]);  hold(ax, 'on');
[m2, c2] = boot_mean(Q2(okQ2, :), mk(okQ2), nBoot);  x2 = mean(Q2x(okQ2, :));
plot(ax, [0 1], [1 1], '--', 'Color', [0.7 0.7 0.7]);
plot(ax, [x2; x2], c2, '-', 'Color', colRF);  plot(ax, x2, m2, '-o', 'Color', colRF, 'MarkerFaceColor', colRF, 'MarkerSize', 4, 'LineWidth', 1.5);
style(ax);  set(ax, 'XLim', [0 1], 'YLim', [0 2], 'XTick', 0:0.5:1);
xlabel(ax, 'Target arm inside the RF (relative)', 'FontSize', 8);  ylabel(ax, 'Attention effect (1 = unit average)', 'FontSize', 8);
title(ax, {'2. Bigger when the target is in the RF?', sprintf('%d units with RF', nnz(okQ2))}, 'FontSize', 9);
% Q3
ax = axes(f, 'Units', 'centimeters', 'Position', [14.2 1.4 4.3 4.6]);  hold(ax, 'on');
vals = {r2RF, r2OR, r2BO};  cols = [colRF; colO; 0.25 0.25 0.25];  lab = {'RF overlap', 'T-D orientation', 'Both'};
for k = 1:3
    [mv, cv] = boot_mean(vals{k}, mkR, nBoot);
    bar(ax, k, mv, 0.65, 'FaceColor', cols(k, :), 'EdgeColor', 'none');  plot(ax, [k k], cv, 'k-', 'LineWidth', 0.8);
end
style(ax);  set(ax, 'XTick', 1:3, 'XTickLabel', lab, 'XLim', [0.4 3.6], 'YLim', [0 0.35]);
ylabel(ax, 'Attention effects explained (CV R²)', 'FontSize', 8);
title(ax, {'3. Is orientation just the RF?', sprintf('%d units with RF', nnz(hasRF))}, 'FontSize', 9);
print(f, fullfile(inDir, 'THREE_QUESTIONS.png'), '-dpng', '-r250');  print(f, fullfile(inDir, 'THREE_QUESTIONS.pdf'), '-dpdf', '-painters');  close(f);

%% Stats
fid = fopen(fullfile(inDir, 'three_questions_stats.txt'), 'w');
pr = @(varargin) cellfun(@(ff) fprintf(ff, varargin{:}), {1, fid}, 'UniformOutput', false);
pr('Q1 (n = %d): attention-related response, preferred-facing %s | facing away %s\n', nnz(okU), mat2str(mP, 2), mat2str(mA, 2));
pr('   step between conditions (mean over positions): %+.3f z, %d / %d units positive, sign test p = %.2g\n', ...
   median(stepSz(okU)), nnz(stepSz(okU) > 0), nnz(okU), signtest(stepSz(okU)));
pr('   slope within condition (z/deg): preferred-facing median %+.4f (p = %.2g), facing away %+.4f (p = %.2g)\n', ...
   median(slopeIn(okU, 1)), signrank(slopeIn(okU, 1)), median(slopeIn(okU, 2)), signrank(slopeIn(okU, 2)));
pr('Q2 (n = %d): effect by RF-overlap quartile %s (x = %s); top vs bottom quartile p = %.2g (signrank)\n', ...
   nnz(okQ2), mat2str(m2, 2), mat2str(x2, 2), signrank(Q2(okQ2, 4), Q2(okQ2, 1)));
pr('Q3 (n = %d): CV R2 RF overlap %.3f, T-D orientation %.3f, both %.3f\n', nnz(hasRF), mean(r2RF), mean(r2OR), mean(r2BO));
pr('   orientation adds beyond RF overlap: %+.3f, %d / %d units, p = %.2g\n', mean(r2BO - r2RF), nnz(r2BO > r2RF), numel(r2RF), signtest(r2BO - r2RF));
pr('   RF overlap adds beyond orientation: %+.3f, %d / %d units, p = %.2g\n', mean(r2BO - r2OR), nnz(r2BO > r2OR), numel(r2RF), signtest(r2BO - r2OR));
fclose(fid);

%% =====================================================================================
function W = rf_len(P, L, rf, sz)
W = cellfun(@(p) mean(exp(-sum((p - rf).^2, 2) / (2 * sz^2))), P) .* L;
end

function [m, ci] = boot_mean(Y, mkS, B)
m = mean(Y, 1);  bs = nan(B, size(Y, 2));
for b = 1:B
    k = [];  for g = unique(mkS(:)).', kg = find(mkS == g); k = [k; kg(randi(numel(kg), numel(kg), 1))]; end %#ok<AGROW>
    bs(b, :) = mean(Y(k, :), 1);
end
ci = prctile(bs, [2.5 97.5]);
end

function style(ax)
set(ax, 'FontName', 'Arial', 'FontSize', 8, 'TickDir', 'out', 'Box', 'off', 'LineWidth', 0.75);
end
