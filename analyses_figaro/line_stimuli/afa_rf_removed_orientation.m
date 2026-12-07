%% afa_rf_removed_orientation.m
% Take the RF effect out of each unit's attention effect and look at the object-orientation
% preference that is left (lines dataset, IT, the 100 direction-tuned units with a THINGS RF).
%
% Per unit, target-swap effect per layout (late window, colours averaged):
%   d = g * dW + a cos(theta) + b sin(theta)        joint least-squares fit
%   dW    = RF-weighted length of the target arm minus that of the distractor arm
%           (Gaussian RF at the THINGS centre, sigma = THINGS size): the RF effect
%   theta = target direction (distractor end -> target end): the T-D orientation
% RF-free orientation preference = direction and amplitude of (a, b).
% Significance: layout orientations permuted across unique layouts (dW kept), 2000 times.
% Compared with: the original preference (orientation-only fit) and the direction the RF
% alone favours (cosine fit of dW over theta).
% Step plot: attention-related response (late minus early-predicted, as
% afa_three_questions_figure.m) with the fitted RF part removed, arranged by the RF-free
% preferred direction.
% Input : pub/object_vs_field/object_vs_field.mat
% Output: pub/object_vs_field/RF_REMOVED.png/.pdf, rf_removed_stats.txt

cfg = config();
inDir = fullfile(cfg.resultsDir, 'attentional_field', 'pub', 'object_vs_field');
D = load(fullfile(inDir, 'object_vs_field.mat'));
U = D.U;  mk = D.mk;  idx = find(D.hasRF);  n = numel(idx);  nPerm = 2000;  nG = 4;  rng(7, 'twister');
[prefOrig, ampOrig, prefRes, ampRes, pRes, prefRF, gRF] = deal(nan(n, 1));
[XP, YP, XA, YA] = deal(nan(n, nG));  stepSz = nan(n, 1);  slopeIn = nan(n, 2);
for i = 1:n
    u = idx(i);  G = D.GEO{mk(u)};  d = U(u).dL;  th = G.th;
    dW = rf_len(G.P1, G.L(:, 1), U(u).rf, U(u).rfSize) - rf_len(G.P2, G.L(:, 2), U(u).rf, U(u).rfSize);
    C = [cosd(th), sind(th)];
    b0 = C \ d;  prefOrig(i) = atan2d(b0(2), b0(1));  ampOrig(i) = hypot(b0(1), b0(2));
    bR = C \ dW;  prefRF(i) = atan2d(bR(2), bR(1));
    b = [dW, C] \ d;  gRF(i) = b(1);  prefRes(i) = atan2d(b(3), b(2));  ampRes(i) = hypot(b(2), b(3));
    % permutation: shuffle orientations across unique layouts (repeats of a layout move together)
    grp = G.grp;  ug = unique(grp);  thG = arrayfun(@(g) th(find(grp == g, 1)), ug);  nullA = nan(nPerm, 1);
    for p = 1:nPerm
        tp = thG(randperm(numel(ug)));  tq = tp(arrayfun(@(g) find(ug == g), grp));
        bp = [dW, cosd(tq), sind(tq)] \ d;  nullA(p) = hypot(bp(2), bp(3));
    end
    pRes(i) = (1 + nnz(nullA >= ampRes(i))) / (1 + nPerm);
    % step plot with the RF part removed, arranged by the RF-free preferred direction
    up = [cosd(prefRes(i)), sind(prefRes(i))];
    L1 = U(u).sL + d / 2;  L2 = U(u).sL - d / 2;  E1 = U(u).sV + U(u).dV / 2;  E2 = U(u).sV - U(u).dV / 2;
    bb = [ones(2 * numel(L1), 1), [E1; E2]] \ [L1; L2];
    r1 = L1 - (bb(1) + bb(2) * E1) - gRF(i) * dW / 2;  r2 = L2 - (bb(1) + bb(2) * E2) + gRF(i) * dW / 2;
    ad = mod(th - prefRes(i) + 180, 360) - 180;  pA = abs(ad) <= 30;  pB = abs(ad) >= 150;
    xP = [G.m1(pA, :) * up.'; G.m2(pB, :) * up.'];  yP = [r1(pA); r2(pB)];
    xA = [G.m2(pA, :) * up.'; G.m1(pB, :) * up.'];  yA = [r2(pA); r1(pB)];
    if numel(yP) < nG, continue; end
    gm = mean([yP; yA]);  yP = yP - gm;  yA = yA - gm;
    [~, iP] = sort(xP);  [~, iA] = sort(xA);  e = round(linspace(0, numel(xP), nG + 1));
    for g = 1:nG
        k = iP(e(g) + 1:e(g + 1));  XP(i, g) = mean(xP(k));  YP(i, g) = mean(yP(k));
        k = iA(e(g) + 1:e(g + 1));  XA(i, g) = mean(xA(k));  YA(i, g) = mean(yA(k));
    end
    pp = polyfit(xP, yP, 1);  pa = polyfit(xA, yA, 1);  slopeIn(i, :) = [pp(1) pa(1)];  stepSz(i) = mean(yP) - mean(yA);
end
sig = pRes < 0.05;
angd = @(a, b) mod(a - b + 180, 360) - 180;
alignOrig = cosd(angd(prefOrig, prefRF));  alignRes = cosd(angd(prefRes, prefRF));  rot = angd(prefRes, prefOrig);
% alignment null: RF directions shuffled across units within monkey
mkR = mk(idx);  nullO = nan(nPerm, 1);  nullR = nullO;
for p = 1:nPerm
    q = (1:n).';  for m = 1:2, k = find(mkR == m); q(k) = k(randperm(numel(k))); end
    nullO(p) = mean(cosd(angd(prefOrig, prefRF(q))));  nullR(p) = mean(cosd(angd(prefRes, prefRF(q))));
end

%% Figure
colO = [0.55 0.55 0.55];  colR = [0.18 0.43 0.71];  colP = [0.78 0.39 0.12];  colA = [0.55 0.55 0.55];
f = figure('Units', 'centimeters', 'Position', [2 2 19 7.8], 'Color', 'w', 'Visible', 'off', 'DefaultTextInterpreter', 'none');
% a: does the preference still point to the RF?
ax = axes(f, 'Units', 'centimeters', 'Position', [1.4 1.5 4.2 4.5]);  hold(ax, 'on');
ed = -180:30:180;
h1 = histcounts(angd(prefOrig, prefRF), ed) / n;  h2 = histcounts(angd(prefRes, prefRF), ed) / n;
stairs(ax, [ed(1:end - 1) ed(end)], [h1 h1(end)], '-', 'Color', colO, 'LineWidth', 1.5);
stairs(ax, [ed(1:end - 1) ed(end)], [h2 h2(end)], '-', 'Color', colR, 'LineWidth', 1.5);
plot(ax, [-180 180], [1 1] / 12, ':', 'Color', [0.6 0.6 0.6]);
style(ax);  set(ax, 'XLim', [-180 180], 'XTick', -180:90:180, 'YLim', [0 0.32]);
xlabel(ax, 'Preferred direction minus RF direction (°)', 'FontSize', 8);  ylabel(ax, 'Fraction of units', 'FontSize', 8);
title(ax, {'a. Does the preference', 'still point to the RF?'}, 'FontSize', 9);
text(ax, -175, 0.315, {sprintf('original (mean cos %+.2f)', mean(alignOrig)), ''}, 'Color', colO, 'FontSize', 7, 'VerticalAlignment', 'top');
text(ax, -175, 0.285, sprintf('RF removed (mean cos %+.2f)', mean(alignRes)), 'Color', colR, 'FontSize', 7, 'VerticalAlignment', 'top');
% b: RF-free preferred directions (screen coordinates)
ax = axes(f, 'Units', 'centimeters', 'Position', [7.3 1.2 4.4 4.8]);  hold(ax, 'on');  axis(ax, 'equal', 'off');
sel = sig;  cnt = histcounts(mod(prefRes(sel) + 15, 360), 0:30:360) / max(1, nnz(sel));  R = 1 / max(cnt);
for r = [0.1 0.2 0.3], if r <= max(cnt) * 1.05, tt = linspace(0, 2 * pi, 100); plot(ax, r * R * cos(tt), r * R * sin(tt), '-', 'Color', [0.88 0.88 0.88]); end, end
plot(ax, [-1 1], [0 0], '-', 'Color', [0.88 0.88 0.88]);  plot(ax, [0 0], [-1 1], '-', 'Color', [0.88 0.88 0.88]);
for k = 1:12
    a = deg2rad((k - 1) * 30 + linspace(-15, 15, 10));  rr = cnt(k) * R;
    patch(ax, [0 rr * cos(a) 0], [0 rr * sin(a) 0], colR, 'EdgeColor', 'w');
end
text(ax, 1.1, 0, 'R', 'FontSize', 7);  text(ax, -1.2, 0, 'L', 'FontSize', 7);  text(ax, 0, 1.12, 'Up', 'FontSize', 7, 'HorizontalAlignment', 'center');
text(ax, 0, -1.15, 'Down', 'FontSize', 7, 'HorizontalAlignment', 'center');
set(ax, 'XLim', [-1.3 1.3], 'YLim', [-1.3 1.4]);
title(ax, {'b. Preferred direction, RF removed', sprintf('%d / %d units still significant', nnz(sig), n)}, 'FontSize', 9);
% c: step plot with the RF part removed
ax = axes(f, 'Units', 'centimeters', 'Position', [14.0 1.5 4.4 4.5]);  hold(ax, 'on');
ok = all(isfinite(YP), 2) & sig;
[mP, cP] = boot_mean(YP(ok, :), mkR(ok));  [mA, cA] = boot_mean(YA(ok, :), mkR(ok));  xp = mean(XP(ok, :));  xa = mean(XA(ok, :));
plot(ax, [-4 4], [0 0], '-', 'Color', [0.85 0.85 0.85]);  plot(ax, [0 0], [-0.2 0.2], '-', 'Color', [0.85 0.85 0.85]);
plot(ax, [xa; xa], cA, '-', 'Color', colA);  plot(ax, xa, mA, '-', 'Color', colA, 'LineWidth', 1.5);
scatter(ax, xa, mA, 28, 'MarkerEdgeColor', colA, 'MarkerFaceColor', 'w', 'LineWidth', 1.2);
plot(ax, [xp; xp], cP, '-', 'Color', colP);  plot(ax, xp, mP, '-', 'Color', colP, 'LineWidth', 1.5);  scatter(ax, xp, mP, 28, colP, 'filled');
style(ax);  set(ax, 'XLim', [-4 4], 'YLim', [-0.2 0.2], 'XTick', -3:3:3);
xlabel(ax, 'Target position along preferred dir. (°)', 'FontSize', 8);  ylabel(ax, 'Attention response, RF removed (z)', 'FontSize', 8);
title(ax, {'c. Step without the RF effect', sprintf('%d units', nnz(ok))}, 'FontSize', 9);
text(ax, 3.9, 0.195, 'target faces preferred', 'Color', colP, 'FontSize', 7, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
text(ax, -3.9, -0.195, 'target faces away', 'Color', colA, 'FontSize', 7, 'VerticalAlignment', 'bottom');
print(f, fullfile(inDir, 'RF_REMOVED.png'), '-dpng', '-r250');  print(f, fullfile(inDir, 'RF_REMOVED.pdf'), '-dpdf', '-painters');  close(f);

%% Stats
fid = fopen(fullfile(inDir, 'rf_removed_stats.txt'), 'w');
pr = @(varargin) cellfun(@(ff) fprintf(ff, varargin{:}), {1, fid}, 'UniformOutput', false);
pr('RF effect removed (joint fit d = g*dW + orientation), %d units with RF (F %d, N %d)\n', n, nnz(mkR == 1), nnz(mkR == 2));
pr('RF effect: gain g > 0 in %d / %d units\n', nnz(gRF > 0), n);
pr('RF-free orientation preference significant (P < 0.05, layout permutation) in %d / %d units (F %d / %d, N %d / %d)\n', ...
   nnz(sig), n, nnz(sig & mkR == 1), nnz(mkR == 1), nnz(sig & mkR == 2), nnz(mkR == 2));
pr('amplitude: original median %.3f, RF removed median %.3f z (ratio median %.2f)\n', median(ampOrig), median(ampRes), median(ampRes ./ ampOrig));
pr('rotation of the preferred direction (RF removed - original): median |rot| %.0f deg; within 45 deg for %d / %d units\n', ...
   median(abs(rot)), nnz(abs(rot) <= 45), n);
pr('alignment with the RF-predicted direction (mean cos): original %+.2f (shuffle %+.2f, p = %.4f); RF removed %+.2f (shuffle %+.2f, p = %.4f)\n', ...
   mean(alignOrig), mean(nullO), mean(nullO >= mean(alignOrig)), mean(alignRes), mean(nullR), mean(nullR >= mean(alignRes)));
th2 = deg2rad(prefRes(sig));  z1 = mean(exp(1i * th2));  z2 = mean(exp(2i * th2));
pr('RF-free preferred directions (significant units): mean direction %.0f deg, vector length %.2f (Rayleigh p = %.3f); axis vector length %.2f\n', ...
   rad2deg(angle(z1)), abs(z1), exp(-nnz(sig) * abs(z1)^2), abs(z2));
pr('   fraction pointing right (cos > 0): %.2f; up (sin > 0): %.2f\n', mean(cosd(prefRes(sig)) > 0), mean(sind(prefRes(sig)) > 0));
okS = all(isfinite(YP), 2) & sig;
pr('step plot (RF removed, %d units): preferred-facing %s | facing away %s\n', nnz(okS), mat2str(mP, 2), mat2str(mA, 2));
pr('   step %+.3f z (median), %d / %d units positive; slope within condition: preferred %+.4f (p = %.2g), away %+.4f (p = %.2g) z/deg\n', ...
   median(stepSz(okS)), nnz(stepSz(okS) > 0), nnz(okS), median(slopeIn(okS, 1)), signrank(slopeIn(okS, 1)), median(slopeIn(okS, 2)), signrank(slopeIn(okS, 2)));
fclose(fid);
save(fullfile(inDir, 'rf_removed.mat'), 'idx', 'prefOrig', 'ampOrig', 'prefRes', 'ampRes', 'pRes', 'prefRF', 'gRF', 'YP', 'YA', 'XP', 'XA', 'stepSz', 'slopeIn');

%% =====================================================================================
function W = rf_len(P, L, rf, sz)
W = cellfun(@(p) mean(exp(-sum((p - rf).^2, 2) / (2 * sz^2))), P) .* L;
end
function [m, ci] = boot_mean(Y, mkS)
B = 5000;  m = mean(Y, 1);  bs = nan(B, size(Y, 2));
for b = 1:B
    k = [];  for g = unique(mkS(:)).', kg = find(mkS == g); k = [k; kg(randi(numel(kg), numel(kg), 1))]; end %#ok<AGROW>
    bs(b, :) = mean(Y(k, :), 1);
end
ci = prctile(bs, [2.5 97.5]);
end
function style(ax)
set(ax, 'FontName', 'Arial', 'FontSize', 8, 'TickDir', 'out', 'Box', 'off', 'LineWidth', 0.75);
end
