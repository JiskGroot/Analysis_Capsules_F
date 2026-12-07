%% afa_coverage_bias.m
% Is the preferred T-D direction of IT units a by-product of stimulus coverage?
% The lines layouts were placed over the V1 RFs, so for a given IT RF some target
% directions put more of the target (than of the distractor) inside the RF. If IT
% units only reflected RF gain, their "preferred direction" would be the direction in
% which the target covers the RF best.
%   1. coverage: arm density of all layouts, V1 and IT RF centres; where the target
%      arm lies as a function of T-D direction
%   2. geometry-predicted preference: direction of the RF-coverage difference
%      dW = W_target - W_distractor (cos/sin regression, stimulus geometry + THINGS RF
%      only, no neural data) vs the measured preferred direction (cos/sin fit of the
%      target-swap effect d)
%   3. attention effect with coverage balanced: preferred direction estimated on one
%      half of the unique layouts (cosine fit, RF ignored), tuning of d tested on the
%      other half using only layouts where target and distractor cover the RF equally
%      (|dW| in the unit's lowest tercile); 50 random splits. Mirror test: RF effect
%      (d vs dW) in layouts whose T-D direction is orthogonal to the preferred one.
% Data: object_vs_field.mat (U.dL = late target-swap effect per layout, z; GEO).
% Output: results/attentional_field/pub/coverage_bias/ + meeting_summary/Fig7_coverage_bias.png
S = ms_style();
cfg0 = config();
pubDir = fullfile(cfg0.resultsDir, 'attentional_field', 'pub');
outDir = fullfile(pubDir, 'coverage_bias');  if ~exist(outDir, 'dir'), mkdir(outDir); end
D = load(fullfile(pubDir, 'object_vs_field', 'object_vs_field.mat'), 'U', 'GEO', 'hasRF', 'mk');
U = D.U;  GEO = D.GEO;  hasRF = D.hasRF(:);  mk = D.mk(:);  nU = numel(U);
PPD = [22.85 25.86];  mkS = 'FN';  NSPLIT = 50;  NPERM = 10000;
rs = RandStream('mt19937ar', 'Seed', 1016);
wrap = @(a) mod(a + 180, 360) - 180;

%% V1 RF centres (THINGS mapping, channel numbering of the thick configs)
V1rf = cell(2, 1);
for m = 1:2
    if m == 1, cfgT = config_thick_F(); else, cfgT = config_thick(); end
    R = load(fullfile(cfg0.matDir, sprintf('THINGS_RF1s_%s.mat', mkS(m))), 'all_centrex', 'all_centrey');
    ch = cfgT.chanV1(:);  ch = ch(ch <= numel(R.all_centrex));
    xy = [reshape(R.all_centrex(ch), [], 1), reshape(R.all_centrey(ch), [], 1)] / PPD(m);
    V1rf{m} = xy(all(isfinite(xy), 2) & all(abs(xy) < 12, 2), :);
end

%% per-unit quantities
[prefMeas, prefGeo, geoDepth, phi, ecc] = deal(nan(nU, 1));
dW = cell(nU, 1);
for u = 1:nU
    G = GEO{mk(u)};  C = [cosd(G.th), sind(G.th)];
    b = C \ U(u).dL;  prefMeas(u) = atan2d(b(2), b(1));
    if hasRF(u)
        rf = U(u).rf;  sz = U(u).rfSize;
        dW{u} = rf_len(G.P1, G.L(:, 1), rf, sz) - rf_len(G.P2, G.L(:, 2), rf, sz);
        br = C \ dW{u};  prefGeo(u) = atan2d(br(2), br(1));
        geoDepth(u) = hypot(br(1), br(2)) / std(dW{u});      % how direction-dependent the coverage is
        phi(u) = atan2d(rf(2), rf(1));  ecc(u) = norm(rf);
    end
end
h = find(hasRF);
cosGM = mean(cosd(prefMeas(h) - prefGeo(h)));
nullGM = zeros(NPERM, 1);
for k = 1:NPERM, nullGM(k) = mean(cosd(prefMeas(h) - shuffle_within(prefGeo(h), mk(h), rs))); end
pGM = (1 + nnz(nullGM >= cosGM)) / (NPERM + 1);
cosPG = mean(cosd(prefGeo(h(ecc(h) >= 1)) - phi(h(ecc(h) >= 1))));

%% cross-validated tuning with coverage balanced
angBins = -180:45:180;  nb = numel(angBins) - 1;  bc = angBins(1:end - 1) + 22.5;
[TB, TA, TO] = deal(nan(nU, nb));          % balanced / all test layouts / RF-favoured
[ampB, ampA] = deal(nan(nU, 1));
rfX = nan(nU, 5);  rfY = nan(nU, 5);         % RF effect, orthogonal-direction layouts
for u = h'
    G = GEO{mk(u)};  d = U(u).dL;  th = G.th;  w = dW{u};  grp = G.grp;  ug = unique(grp);
    bal = abs(w) <= prctile(abs(w), 100 / 3);
    [sB, nB_, sA, nA_] = deal(zeros(1, nb));  [aB, aA] = deal([]);
    xs = [];  ys = [];
    for sp = 1:NSPLIT
        half = ug(randperm(rs, numel(ug), floor(numel(ug) / 2)));
        tr = ismember(grp, half);
        for side = 1:2
            if side == 2, tr = ~tr; end
            te = ~tr;
            b = [cosd(th(tr)), sind(th(tr))] \ d(tr);  pr = atan2d(b(2), b(1));
            ad = wrap(th - pr);
            bi = discretize(ad, angBins);
            % each layout also counts mirrored (target/distractor roles swapped: angle + 180, -d)
            bm = discretize(wrap(ad + 180), angBins);
            for k = find(te & bal)'
                sB(bi(k)) = sB(bi(k)) + d(k);  nB_(bi(k)) = nB_(bi(k)) + 1;
                sB(bm(k)) = sB(bm(k)) - d(k);  nB_(bm(k)) = nB_(bm(k)) + 1;
            end
            for k = find(te)'
                sA(bi(k)) = sA(bi(k)) + d(k);  nA_(bi(k)) = nA_(bi(k)) + 1;
                sA(bm(k)) = sA(bm(k)) - d(k);  nA_(bm(k)) = nA_(bm(k)) + 1;
            end
            aB(end + 1) = 2 * mean(d(te & bal) .* cosd(ad(te & bal))); %#ok<SAGROW>
            aA(end + 1) = 2 * mean(d(te) .* cosd(ad(te))); %#ok<SAGROW>
            orth = te & abs(cosd(ad)) <= cosd(60);                  % T-D direction within 30 deg of orthogonal
            xs = [xs; w(orth); -w(orth)];  ys = [ys; d(orth); -d(orth)]; %#ok<AGROW>
        end
    end
    TB(u, :) = sB ./ nB_;  TA(u, :) = sA ./ nA_;
    ampB(u) = mean(aB, 'omitnan');  ampA(u) = mean(aA, 'omitnan');
    % RF effect: d vs dW quintiles (dW scaled by the unit's max |dW|)
    xs = xs / max(abs(w));  e = prctile(xs, 0:20:100);  e(end) = e(end) + eps;
    for q = 1:5
        k = xs >= e(q) & xs < e(q + 1);
        rfX(u, q) = mean(xs(k));  rfY(u, q) = mean(ys(k));
    end
end
pAmpB = signrank(ampB(h));  pAmpA = signrank(ampA(h));
nPosB = nnz(ampB(h) > 0);
slopeRF = nan(nU, 1);
for u = h', p = polyfit(rfX(u, :), rfY(u, :), 1); slopeRF(u) = p(1); end
pSlope = signrank(slopeRF(h));
save(fullfile(outDir, 'coverage_bias.mat'), 'prefMeas', 'prefGeo', 'geoDepth', 'phi', 'ecc', 'TB', 'TA', 'ampB', 'ampA', ...
    'rfX', 'rfY', 'slopeRF', 'cosGM', 'pGM', 'bc', 'hasRF', 'mk');

%% ---- figure ----
f = figure('Units', 'centimeters', 'Position', [2 2 32 19], 'Color', 'w', 'Visible', 'off');
mkCol = {S.mk.F, S.mk.N};
% a, b: coverage maps
for m = [2 1]
    G = GEO{m};
    pts = [cell2mat(G.P1); cell2mat(G.P2)];
    ax = ms_axes(f, [0.05 + (2 - m) * 0.215, 0.53, 0.17, 0.32], S);
    ed = -8:0.25:8;
    Hc = histcounts2(pts(:, 1), pts(:, 2), ed, ed);
    imagesc(ax, ed(1:end - 1) + 0.125, ed(1:end - 1) + 0.125, Hc' / max(Hc(:)));
    colormap(ax, flipud(gray(256)) .^ 0.6);  clim(ax, [0 1]);  set(ax, 'YDir', 'normal');
    scatter(ax, V1rf{m}(:, 1), V1rf{m}(:, 2), 4, [0.85 0.2 0.2], 'filled', 'MarkerFaceAlpha', 0.35);
    k = h(mk(h) == m);
    scatter(ax, arrayfun(@(u) U(u).rf(1), k), arrayfun(@(u) U(u).rf(2), k), 14, mkCol{m}, 'filled', 'MarkerEdgeColor', 'w');
    plot(ax, 0, 0, '+', 'Color', S.ink, 'MarkerSize', 8, 'LineWidth', 1.2);
    axis(ax, 'equal');  xlim(ax, [-7 7]);  ylim(ax, [-7 7]);
    title(ax, sprintf('Monkey %s: where the lines are', mkS(m)), 'FontSize', 10, 'FontWeight', 'normal');
    xlabel(ax, 'Horizontal (deg)');
    if m == 2, ylabel(ax, 'Vertical (deg)'); ms_letter(f, ax, 'a', S, 0.04); end
end
axl = ms_axes(f, [0.05 0.865 0.4 0.02], S);  axis(axl, 'off');  xlim(axl, [0 1]);  ylim(axl, [0 1]);
patch(axl, [0 0.03 0.03 0], [0 0 1 1], [0.45 0.45 0.45], 'EdgeColor', 'none');
text(axl, 0.04, 0.5, 'arm density (all layouts)', 'FontName', S.font, 'FontSize', 8);
scatter(axl, 0.36, 0.5, 14, [0.85 0.2 0.2], 'filled');  text(axl, 0.38, 0.5, 'V1 RF centres', 'FontName', S.font, 'FontSize', 8);
scatter(axl, 0.62, 0.5, 18, S.mk.N, 'filled');  text(axl, 0.64, 0.5, 'IT units (AFA) RF centres', 'FontName', S.font, 'FontSize', 8);

% c: where the target sits as a function of T-D direction (monkey N)
ax = ms_axes(f, [0.52 0.53 0.19 0.32], S);
G = GEO{2};  db = discretize(wrap(G.th), -180:45:180);  cm = hsv(8);
plot(ax, 0, 0, '+', 'Color', S.ink, 'MarkerSize', 8, 'LineWidth', 1.2);
for b = 1:8
    k = db == b;  if ~any(k), continue; end
    mT = mean(G.m1(k, :), 1);  mD = mean(G.m2(k, :), 1);
    plot(ax, [mD(1) mT(1)], [mD(2) mT(2)], '-', 'Color', [cm(b, :) 0.6], 'LineWidth', 1.2);
    plot(ax, mT(1), mT(2), 'o', 'MarkerSize', 6, 'MarkerFaceColor', cm(b, :), 'MarkerEdgeColor', 'w');
    plot(ax, mD(1), mD(2), 'o', 'MarkerSize', 4, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', cm(b, :));
    text(ax, mT(1) + 0.15, mT(2) + 0.15, sprintf('%d%s (n %d)', round(-180 + 45 * (b - 0.5)), char(176), nnz(k)), ...
        'FontName', S.font, 'FontSize', 6.5, 'Color', cm(b, :) * 0.8);
end
axis(ax, 'equal');  xlim(ax, [-3.5 5.5]);  ylim(ax, [-4.5 4]);
xlabel(ax, 'Horizontal (deg)');  ylabel(ax, 'Vertical (deg)');
title(ax, {'Monkey N: mean target (\bullet) and distractor (\circ)', 'arm midpoint per T-D direction'}, 'FontSize', 9, 'FontWeight', 'normal');
ms_letter(f, ax, 'b', S, 0.045);

% d: measured vs geometry-predicted preference
ax = ms_axes(f, [0.78 0.53 0.19 0.32], S);
for d0 = [-360 0 360], plot(ax, [-180 180], [-180 180] + d0, '-', 'Color', S.light, 'LineWidth', 1); end
for u = h'
    scatter(ax, wrap(prefGeo(u)), wrap(prefMeas(u)), 10 + 25 * min(geoDepth(u), 1.5), mkCol{mk(u)}, 'filled', 'MarkerFaceAlpha', 0.65);
end
xlim(ax, [-180 180]);  ylim(ax, [-180 180]);  set(ax, 'XTick', -180:90:180, 'YTick', -180:90:180);
xlabel(ax, 'Coverage-predicted direction (deg)');  ylabel(ax, 'Measured preferred direction (deg)');
title(ax, sprintf('mean cos %+.2f, P %s (n = %d)', cosGM, pfmt(pGM), numel(h)), 'FontSize', 9, 'FontWeight', 'normal');
text(ax, 175, -175, 'size: direction dependence of coverage', 'FontName', S.font, 'FontSize', 7, 'Color', S.grey, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
ms_letter(f, ax, 'c', S, 0.05);

% e: attention tuning, coverage balanced vs all (cross-validated)
ax = ms_axes(f, [0.07 0.115 0.30 0.30], S);
[mA, cA] = ms_bootmean(TA(h, :), mk(h));  [mB, cB] = ms_bootmean(TB(h, :), mk(h));
plot(ax, [-180 180], [0 0], '-', 'Color', S.light);
patch(ax, [bc fliplr(bc)], [cA(1, :) fliplr(cA(2, :))], S.grey, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
patch(ax, [bc fliplr(bc)], [cB(1, :) fliplr(cB(2, :))], S.obj, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
hA = plot(ax, bc, mA, '-o', 'Color', S.grey, 'LineWidth', 1.5, 'MarkerFaceColor', S.grey, 'MarkerSize', 5);
hB = plot(ax, bc, mB, '-o', 'Color', S.obj, 'LineWidth', 1.8, 'MarkerFaceColor', S.obj, 'MarkerEdgeColor', 'w', 'MarkerSize', 6);
xlim(ax, [-180 180]);  set(ax, 'XTick', -180:90:180);
xlabel(ax, 'T-D direction relative to preferred (deg)');  ylabel(ax, 'Attention effect: target swap (z)');
legend(ax, [hB hA], {'target and distractor cover the RF equally', 'all layouts'}, 'Location', 'south', 'Box', 'off', 'FontSize', 8);
title(ax, sprintf('Direction effect, RF coverage balanced (%d / %d units, P %s)', nPosB, numel(h), pfmt(pAmpB)), ...
    'FontSize', 9.5, 'FontWeight', 'normal');
ms_letter(f, ax, 'd', S, 0.05);

% f: per-unit amplitude balanced vs all
ax = ms_axes(f, [0.46 0.115 0.20 0.30], S);
lim = [-0.15 0.55];
plot(ax, lim, lim, '-', 'Color', S.light);  plot(ax, lim, [0 0], '-', 'Color', S.light);  plot(ax, [0 0], lim, '-', 'Color', S.light);
for u = h', scatter(ax, ampA(u), ampB(u), 16, mkCol{mk(u)}, 'filled', 'MarkerFaceAlpha', 0.6); end
xlim(ax, lim);  ylim(ax, lim);  axis(ax, 'square');
xlabel(ax, 'Direction effect, all layouts (z)');  ylabel(ax, 'Direction effect, balanced (z)');
title(ax, sprintf('Per unit (median ratio %.2f)', median(ampB(h) ./ ampA(h), 'omitnan')), 'FontSize', 9.5, 'FontWeight', 'normal');
ms_letter(f, ax, 'e', S, 0.05);

% g: RF effect in orthogonal-direction layouts
ax = ms_axes(f, [0.73 0.115 0.24 0.30], S);
[mR, cR] = ms_bootmean(rfY(h, :), mk(h));  xR = mean(rfX(h, :), 1);
plot(ax, [-1 1], [0 0], '-', 'Color', S.light);  plot(ax, [0 0], [-0.3 0.3], '-', 'Color', S.light);
for q = 1:5, plot(ax, [xR(q) xR(q)], cR(:, q), '-', 'Color', S.rf, 'LineWidth', 1); end
plot(ax, xR, mR, '-o', 'Color', S.rf, 'LineWidth', 1.8, 'MarkerFaceColor', S.rf, 'MarkerEdgeColor', 'w', 'MarkerSize', 6);
xlim(ax, [-1 1]);  ylim(ax, [-0.25 0.25]);
xlabel(ax, 'Target minus distractor inside RF (relative)');  ylabel(ax, 'Attention effect (z)');
title(ax, sprintf('RF effect, T-D direction orthogonal to preferred (P %s)', pfmt(pSlope)), 'FontSize', 9.5, 'FontWeight', 'normal');
ms_letter(f, ax, 'f', S, 0.05);

ms_header(f, S, 'Stimulus coverage biases the preferred direction, but the object effect survives when it is balanced', ...
    sprintf(['The layouts sit over the V1 RFs, so the target covers an IT RF better in some directions; measured preferences follow that coverage direction (mean cos %+.2f). ' ...
     'In layouts where target and distractor cover the RF equally, the direction effect remains (%d / %d units, cross-validated).'], cosGM, nPosB, numel(h)));
annotation(f, 'textbox', [0.02 0.0 0.96 0.04], 'String', ...
    ['IT, lines, 100 direction-tuned units with a THINGS RF (F 11, N 89). Attention effect = late target-swap difference per layout (only the junction differs). ' ...
     'd, e: preferred direction fitted (cosine, RF ignored) on half the unique layouts, tested on the other half; balanced = |W_T - W_D| in the unit''s lowest tercile; 50 splits; P = signed-rank. ' ...
     'c: P from shuffling predicted directions across units within monkey. Shading/bars: 95% unit bootstrap.'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
ms_save(f, S, 'Fig7_coverage_bias');
close(f);

fprintf('V1 RFs: F %d, N %d\n', size(V1rf{1}, 1), size(V1rf{2}, 1));
fprintf('measured vs coverage-predicted: mean cos %+.3f, P %.4f (n %d); predicted vs RF angle (ecc>=1) mean cos %+.3f\n', cosGM, pGM, numel(h), cosPG);
fprintf('direction effect amplitude (cos component, CV): all layouts median %.3f (P %.2g), balanced median %.3f (P %.2g), %d/%d > 0\n', ...
    median(ampA(h)), pAmpA, median(ampB(h)), pAmpB, nPosB, numel(h));
for m = 1:2
    k = h(mk(h) == m);
    fprintf('  monkey %s: balanced median %.3f, %d/%d > 0, P %.2g | all median %.3f\n', mkS(m), median(ampB(k)), nnz(ampB(k) > 0), numel(k), signrank(ampB(k)), median(ampA(k)));
end
fprintf('RF effect slope (orthogonal layouts) median %.3f, %d/%d > 0, P %.2g\n', median(slopeRF(h)), nnz(slopeRF(h) > 0), numel(h), pSlope);

function W = rf_len(P, L, rf, sz)
W = cellfun(@(p) mean(exp(-sum((p - rf).^2, 2) / (2 * sz^2))), P) .* L;
end

function y = shuffle_within(x, mk, rs)
y = x(:);
for g = unique(mk(:))'
    k = find(mk(:) == g);  y(k) = x(k(randperm(rs, numel(k))));
end
end

function s = pfmt(p)
if p < 0.001, s = sprintf('= %.0e', p); else, s = sprintf('= %.3f', p); end
end
