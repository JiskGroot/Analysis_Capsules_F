%% ms_fig13_attention_in_rf.m
% Where inside an IT unit's RF does attention act, and does more object in the RF give
% more modulation? Model-free. IT, lines, 100 direction-tuned units with a THINGS RF.
% For every image (layout) of a unit:
%   in-RF arm   the arm with the larger RF-weighted length W (Gaussian RF, THINGS centre,
%               sigma = THINGS size)
%   modulation  response when the in-RF arm is the target minus when it is the
%               distractor (same image; late window 300-500 ms, z). The unit's
%               object-orientation preference is removed first (cos/sin of the T-D
%               direction, fitted jointly with W_A - W_B), so only the RF-related part
%               remains; the uncorrected version is printed for comparison.
%   location    RF-weighted centroid of the in-RF arm relative to the RF centre, in RF
%               sizes (where the arm's mass sits inside the RF)
%   dominance   (W_in - W_out) / unit's largest W: how much more of the in-RF arm than of
%               the other arm lies in the RF
% Per unit: bin means; then mean over units (95% CI: unit bootstrap within monkey).
S = ms_style();
pubDir = fullfile(S.root, 'results', 'attentional_field', 'pub');
D = load(fullfile(pubDir, 'object_vs_field', 'object_vs_field.mat'), 'U', 'GEO', 'hasRF', 'mk');
U = D.U;  GEO = D.GEO;  h = find(D.hasRF(:));  mk = D.mk(:);  nH = numel(h);
cT = [46 184 84] / 255;  cD = [140 71 184] / 255;
mE = -1.5:0.5:1.5;  mC = mE(1:end - 1) + 0.25;  nm = numel(mC);     % map bins (RF sizes)
rE = 0:0.15:0.75;  nr = numel(rE) - 1;                             % distance bins (5-95% of arms: 0.08-0.64)
dE = 0:0.2:1;  nd = numel(dE) - 1;                                  % dominance bins

[MAP, MAPn] = deal(nan(nH, nm, nm));
[RAD, RADx, RADlo, RADhi] = deal(nan(nH, nr));
[DOM, DOMx, DOMraw] = deal(nan(nH, nd));
allLoc = [];  rfSz = nan(nH, 1);
for i = 1:nH
    u = h(i);  G = GEO{mk(u)};  rf = U(u).rf;  sz = U(u).rfSize;  rfSz(i) = sz;  nQ = numel(G.P1);
    gw = @(P) exp(-sum((P - rf).^2, 2) / (2 * sz^2));
    [WA, WB] = deal(nan(nQ, 1));  [cA, cB] = deal(nan(nQ, 2));
    for q = 1:nQ
        a = gw(G.P1{q});  b = gw(G.P2{q});
        WA(q) = mean(a) * G.L(q, 1);  WB(q) = mean(b) * G.L(q, 2);
        cA(q, :) = (a' * G.P1{q}) / sum(a);  cB(q, :) = (b' * G.P2{q}) / sum(b);
    end
    d = U(u).dL;  C = [cosd(G.th), sind(G.th)];
    bb = [WA - WB, C] \ d;  dAdj = d - C * bb(2:3);                 % remove the orientation part
    inA = WA >= WB;
    mod_ = dAdj;  mod_(~inA) = -dAdj(~inA);                         % modulation of the in-RF arm
    modRaw = d;  modRaw(~inA) = -d(~inA);
    cen = cB;  cen(inA, :) = cA(inA, :);
    loc = (cen - rf) / sz;  r = vecnorm(loc, 2, 2);
    dom = (max(WA, WB) - min(WA, WB)) / max([WA; WB]);
    allLoc = [allLoc; loc]; %#ok<AGROW>
    ix = discretize(loc(:, 1), mE);  iy = discretize(loc(:, 2), mE);
    for a = 1:nm
        for b = 1:nm
            s = ix == a & iy == b;
            if any(s), MAP(i, b, a) = mean(mod_(s));  MAPn(i, b, a) = nnz(s); end
        end
    end
    ir = discretize(r, rE);  hiDom = dom > median(dom);
    for k = 1:nr
        s = ir == k;
        if any(s), RAD(i, k) = mean(mod_(s));  RADx(i, k) = mean(r(s)); end
        if any(s & ~hiDom), RADlo(i, k) = mean(mod_(s & ~hiDom)); end
        if any(s & hiDom), RADhi(i, k) = mean(mod_(s & hiDom)); end
    end
    id = discretize(dom, dE);
    for k = 1:nd
        s = id == k;
        if any(s), DOM(i, k) = mean(mod_(s));  DOMraw(i, k) = mean(modRaw(s));  DOMx(i, k) = mean(dom(s)); end
    end
end
mki = mk(h);

%% ---- figure ----
f = figure('Units', 'centimeters', 'Position', [2 2 32 14], 'Color', 'w', 'Visible', 'off');
th0 = linspace(0, 2 * pi, 100);

% a: where the in-RF arms sit (all images) + example images
ax = ms_axes(f, [0.05 0.19 0.19 0.58], S);
scatter(ax, allLoc(:, 1), allLoc(:, 2), 3, [0.6 0.6 0.6], 'filled', 'MarkerFaceAlpha', 0.25);
for rr = [0.5 1], plot(ax, rr * cos(th0), rr * sin(th0), '--', 'Color', [0.85 0.3 0.3], 'LineWidth', 0.8); end
[~, ie] = max(cellfun(@numel, {U(h).dL}) .* (mki' == 2));  u = h(ie);  G = GEO{mk(u)};  rf = U(u).rf;  sz = U(u).rfSize;
for q = round(linspace(1, numel(G.P1), 4))
    A = (G.P1{q} - rf) / sz;  B = (G.P2{q} - rf) / sz;
    plot(ax, B(:, 1), B(:, 2), '-', 'Color', [cD 0.7], 'LineWidth', 2);  plot(ax, A(:, 1), A(:, 2), '-', 'Color', [cT 0.8], 'LineWidth', 2);
end
plot(ax, 0, 0, '+', 'Color', [0.85 0.3 0.3], 'MarkerSize', 8, 'LineWidth', 1.2);
axis(ax, 'equal');  xlim(ax, [-1.6 1.6]);  ylim(ax, [-1.6 1.6]);
xlabel(ax, 'x re RF centre (RF sizes)');  ylabel(ax, 'y re RF centre (RF sizes)');
title(ax, {'Where the in-RF arm sits', sprintf('(dots: all images; median RF size %.1f deg)', median(rfSz))}, 'FontSize', 9, 'FontWeight', 'normal');
text(ax, 1.55, -1.55, sprintf('lines: example images\ndashed: 0.5 and 1 RF size'), 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
    'FontName', S.font, 'FontSize', 7, 'Color', S.grey);
ms_letter(f, ax, 'a', S, 0.04);

% b: map of modulation by location
ax = ms_axes(f, [0.29 0.19 0.20 0.58], S);
nUnits = squeeze(sum(isfinite(MAP), 1));
Mmap = squeeze(mean(MAP, 1, 'omitnan'));  Mmap(nUnits < 10) = NaN;
imagesc(ax, mC, mC, Mmap, 'AlphaData', ~isnan(Mmap));  set(ax, 'YDir', 'normal');
colormap(ax, green_map());  clim(ax, [0 max(Mmap(:), [], 'omitnan')]);
for rr = [0.5 1], plot(ax, rr * cos(th0), rr * sin(th0), '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 0.8); end
plot(ax, 0, 0, '+', 'Color', S.ink, 'MarkerSize', 8, 'LineWidth', 1.2);
axis(ax, 'equal');  xlim(ax, [-1.5 1.5]);  ylim(ax, [-1.5 1.5]);
cb = colorbar(ax);  cb.Label.String = 'Target - distractor response (z)';  cb.FontSize = 8;
xlabel(ax, 'x re RF centre (RF sizes)');
title(ax, {'Attention effect by position in the RF', '(bins with \geq 10 units)'}, 'FontSize', 9, 'FontWeight', 'normal');
ms_letter(f, ax, 'b', S, 0.04);

% c: radial profile, split by dominance
ax = ms_axes(f, [0.59 0.19 0.16 0.58], S);
xr = mean(RADx, 1, 'omitnan');
plot(ax, [0 0.75], [0 0], '-', 'Color', S.light);
cols = {[0.6 0.6 0.6], cT};  hl = gobjects(2, 1);
for s = 1:2
    if s == 1, Y = RADlo; else, Y = RADhi; end
    ok = sum(isfinite(Y), 1) >= 10;
    [m, ci] = ms_bootmean(Y, mki, 1000);
    for k = find(ok), plot(ax, [xr(k) xr(k)], ci(:, k), '-', 'Color', cols{s}, 'LineWidth', 1); end
    hl(s) = plot(ax, xr(ok), m(ok), '-o', 'Color', cols{s}, 'LineWidth', 2, 'MarkerFaceColor', cols{s}, 'MarkerEdgeColor', 'w', 'MarkerSize', 7);
end
xlim(ax, [0 0.75]);
xlabel(ax, 'Arm distance from RF centre (RF sizes)');  ylabel(ax, 'Target - distractor response (z)');
legend(ax, hl, {'arm dominates the RF a little', 'arm dominates the RF strongly'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 7.5);
title(ax, 'Where in the RF', 'FontSize', 9.5, 'FontWeight', 'normal');
ms_letter(f, ax, 'c', S, 0.05);

% d: dominance
ax = ms_axes(f, [0.82 0.19 0.16 0.58], S);
xd = mean(DOMx, 1, 'omitnan');  ok = sum(isfinite(DOM), 1) >= 10;
[m, ci] = ms_bootmean(DOM, mki, 1000);
plot(ax, [0 1], [0 0], '-', 'Color', S.light);
for k = find(ok), plot(ax, [xd(k) xd(k)], ci(:, k), '-', 'Color', S.ink, 'LineWidth', 1); end
plot(ax, xd(ok), m(ok), '-o', 'Color', S.ink, 'LineWidth', 2, 'MarkerFaceColor', cT, 'MarkerEdgeColor', S.ink, 'MarkerSize', 7);
xlim(ax, [0 1]);
xlabel(ax, 'This arm minus other arm in RF (rel.)');
nu = sum(isfinite(DOM), 1);  for k = find(ok), text(ax, xd(k), 0.005, sprintf('%d', nu(k)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 7, 'Color', S.grey); end
text(ax, 0.02, 0.19, 'numbers: units per bin', 'FontName', S.font, 'FontSize', 7, 'Color', S.grey, 'VerticalAlignment', 'top');  ylabel(ax, 'Target - distractor response (z)');
title(ax, 'How much of the object', 'FontSize', 9.5, 'FontWeight', 'normal');
ms_letter(f, ax, 'd', S, 0.05);

ms_header(f, S, 'Attentional modulation inside the IT receptive field', ...
    ['For each image: the arm that dominates the unit''s RF, and the response when that arm is the target minus when it is the distractor (same image). ' ...
     'The unit''s object-orientation preference is removed first, so this is the RF-related part of attention.']);
annotation(f, 'textbox', [0.02 0.0 0.96 0.05], 'String', ...
    ['IT, lines, 100 direction-tuned units with a THINGS RF (F 11, N 89), late window 300-500 ms. Position = RF-weighted centroid of the in-RF arm, in units of RF size (THINGS). ' ...
     'Per-unit bin means, then mean over units with 95% unit bootstrap; c split at each unit''s median dominance.'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
ms_save(f, S, 'Fig13_attention_in_RF');
close(f);
fprintf('RF size median %.1f deg; in-RF arm distance median %.2f RF sizes (5-95%% %s)\n', median(rfSz), median(vecnorm(allLoc, 2, 2)), ...
    mat2str(prctile(vecnorm(allLoc, 2, 2), [5 95]), 2));
fprintf('radial x %s\n  low dom %s\n  high dom %s\n  all %s\n', mat2str(xr, 2), mat2str(mean(RADlo, 1, 'omitnan'), 2), ...
    mat2str(mean(RADhi, 1, 'omitnan'), 2), mat2str(mean(RAD, 1, 'omitnan'), 2));
fprintf('dominance x %s\n  adjusted %s\n  raw %s\n  units %s\n', mat2str(xd, 2), mat2str(mean(DOM, 1, 'omitnan'), 2), ...
    mat2str(mean(DOMraw, 1, 'omitnan'), 2), mat2str(sum(isfinite(DOM), 1)));

function cm = green_map()
n = 256;  a = linspace(0, 1, n)';
cm = [1 1 1] + ([46 184 84] / 255 * 0.8 - [1 1 1]) .* a;
end
