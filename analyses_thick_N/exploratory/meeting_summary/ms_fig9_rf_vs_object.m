%% ms_fig9_rf_vs_object.m
% One clean test of three accounts of the IT target-swap (attention) effect, using
% each unit's THINGS RF (IT, lines, 100 direction-tuned units with an RF):
%   RF only     attention is a plain enhancement of the whole target; a unit's effect
%               in a layout is g * (target - distractor inside its RF) = g * dW.
%               Predicts: preferred "direction" = direction in which the target
%               covers the RF (~ RF polar angle); no effect when dW = 0.
%   object      effect depends on the direction of the target relative to the
%               distractor, wherever it is: a*cos(theta - pref), also when dW = 0.
%   field       attention-related response rises along a screen axis for both
%               target assignments (ramp of the shared response).
% Panels: a RF centre + preferred direction; b RF angle vs measured preferred
% direction; c the same after removing the RF term (joint fit d = g dW + a cos + b sin);
% d effect vs dW for targets facing the preferred vs opposite direction (preferred
% direction fitted on the other half of the layouts, cosine only, 50 splits);
% e direction tuning in layouts with balanced RF coverage (afa_coverage_bias.m);
% f cross-validated variance of each account (afa_integrated_analysis.m).
S = ms_style();
pubDir = fullfile(S.root, 'results', 'attentional_field', 'pub');
D  = load(fullfile(pubDir, 'object_vs_field', 'object_vs_field.mat'), 'U', 'GEO', 'hasRF', 'mk');
IN = load(fullfile(pubDir, 'integrated', 'integrated.mat'), 'S', 'hasRF', 'mk');
CB = load(fullfile(pubDir, 'coverage_bias', 'coverage_bias.mat'), 'TB', 'TA', 'bc', 'ampB');
U = D.U;  GEO = D.GEO;  h = find(D.hasRF(:));  mk = D.mk(:);  nU = numel(U);
assert(isequal(D.mk(:), IN.mk(:)) && isequal(D.hasRF(:), IN.hasRF(:)));
NPERM = 10000;  NSPLIT = 50;  rs = RandStream('mt19937ar', 'Seed', 1017);
warning('off', 'MATLAB:rankDeficientMatrix');
wrap = @(a) mod(a + 180, 360) - 180;
mkCol = {S.mk.F, S.mk.N};

[pref, prefR, phi, ecc, rfx, rfy] = deal(nan(nU, 1));
dW = cell(nU, 1);
for u = h'
    G = GEO{mk(u)};  rf = U(u).rf;
    dW{u} = rf_len(G.P1, G.L(:, 1), rf, U(u).rfSize) - rf_len(G.P2, G.L(:, 2), rf, U(u).rfSize);
    b = [cosd(G.th), sind(G.th)] \ U(u).dL;  pref(u) = atan2d(b(2), b(1));
    rfx(u) = rf(1);  rfy(u) = rf(2);  phi(u) = atan2d(rf(2), rf(1));  ecc(u) = norm(rf);
end
prefR(h) = IN.S.prefRES(h);
far = h(ecc(h) >= 1);
[r1, p1] = circ_perm(pref(far), phi(far), mk(far), NPERM, rs);   c1 = mean(cosd(pref(far) - phi(far)));
[r2, p2] = circ_perm(prefR(far), phi(far), mk(far), NPERM, rs);  c2 = mean(cosd(prefR(far) - phi(far)));
pc1 = cos_perm(pref(far), phi(far), mk(far), NPERM, rs);  pc2 = cos_perm(prefR(far), phi(far), mk(far), NPERM, rs);

%% d: effect vs RF coverage, split by target direction (cross-validated preference)
wEd = -1:1/3:1;  wC = wEd(1:end - 1) + 1/6;  nw = numel(wC);
[EP, EA] = deal(nan(nU, nw));
gap = nan(nU, 1);
for u = h'
    G = GEO{mk(u)};  d = U(u).dL;  th = G.th;  w = dW{u} / max(abs(dW{u}));  ug = unique(G.grp);
    [sP, nP, sA, nA] = deal(zeros(1, nw));  gg = [];
    for sp = 1:NSPLIT
        tr = ismember(G.grp, ug(randperm(rs, numel(ug), floor(numel(ug) / 2))));
        for side = 1:2
            if side == 2, tr = ~tr; end
            te = ~tr;
            b = [cosd(th(tr)), sind(th(tr))] \ d(tr);  pr = atan2d(b(2), b(1));
            c = cosd(th - pr);  bi = discretize(w, wEd);
            fp = te & c > cosd(45);  fa = te & c < -cosd(45);
            for k = find(fp)', sP(bi(k)) = sP(bi(k)) + d(k);  nP(bi(k)) = nP(bi(k)) + 1; end
            for k = find(fa)', sA(bi(k)) = sA(bi(k)) + d(k);  nA(bi(k)) = nA(bi(k)) + 1; end
            % offset between the two directions at equal coverage: d = g*w + s*[facing pref]
            sel = fp | fa;
            if nnz(fp) >= 2 && nnz(fa) >= 2
                X = [ones(nnz(sel), 1), w(sel), double(fp(sel))];  bb = X \ d(sel);  gg(end + 1) = bb(3); %#ok<SAGROW>
            end
        end
    end
    EP(u, :) = sP ./ nP;  EA(u, :) = sA ./ nA;  gap(u) = mean(gg);
end
pGap = signrank(gap(h));

%% ---- figure ----
f = figure('Units', 'centimeters', 'Position', [2 2 32 20], 'Color', 'w', 'Visible', 'off');
rowT = 0.52;  rowB = 0.115;  hh = 0.30;

% a: RF map with preferred directions
ax = ms_axes(f, [0.05 rowT 0.25 hh], S);
th0 = linspace(0, 2 * pi, 100);
plot(ax, cos(th0), sin(th0), ':', 'Color', S.grey);
plot(ax, [-6 6], [0 0], '-', 'Color', S.light);  plot(ax, [0 0], [-6 6], '-', 'Color', S.light);
for u = h'
    plot(ax, rfx(u) + [0 0.9 * cosd(pref(u))], rfy(u) + [0 0.9 * sind(pref(u))], '-', 'Color', mkCol{mk(u)}, 'LineWidth', 0.9);
    plot(ax, rfx(u), rfy(u), 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', mkCol{mk(u)}, 'MarkerEdgeColor', 'w', 'LineWidth', 0.3);
end
plot(ax, 0, 0, '+', 'Color', S.ink, 'MarkerSize', 8, 'LineWidth', 1.2);
axis(ax, 'equal');  xlim(ax, [-5 5]);  ylim(ax, [-5 5]);
xlabel(ax, 'RF centre, horizontal (deg)');  ylabel(ax, 'RF centre, vertical (deg)');
title(ax, sprintf('RF centre + preferred direction (n = %d)', numel(h)), 'FontSize', 10, 'FontWeight', 'normal');
text(ax, -4.8, 4.8, sprintf('monkey N (%d)', nnz(mk(h) == 2)), 'Color', S.mk.N, 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
text(ax, -4.8, 4.1, sprintf('monkey F (%d)', nnz(mk(h) == 1)), 'Color', S.mk.F, 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
text(ax, 4.9, -4.9, 'dotted: 1 deg', 'Color', S.grey, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 7.5);
ms_letter(f, ax, 'a', S, 0.04);

% b, c: RF angle vs preferred direction, before / after removing the RF term
lab = {'Measured preferred direction (deg)', 'Preferred direction, RF part removed (deg)'};
PP = {pref, prefR};  RR = [r1 r2];  PR = [p1 p2];  CC = [c1 c2];  PCs = [pc1 pc2];
ttl = {'RF position vs preferred direction', 'After removing the RF term'};
for k = 1:2
    ax = ms_axes(f, [0.375 + (k - 1) * 0.31, rowT, 0.21, hh], S);
    for d0 = [-360 0 360], plot(ax, [-180 180], [-180 180] + d0, '-', 'Color', S.light, 'LineWidth', 1); end
    for u = h'
        al = 0.25 + 0.75 * (ecc(u) >= 1);
        scatter(ax, wrap(phi(u)), wrap(PP{k}(u)), 10 + 6 * min(ecc(u), 5), mkCol{mk(u)}, 'filled', 'MarkerFaceAlpha', al);
    end
    xlim(ax, [-180 180]);  ylim(ax, [-180 180]);  set(ax, 'XTick', -180:90:180, 'YTick', -180:90:180);  axis(ax, 'square');
    xlabel(ax, 'RF polar angle (deg)');  ylabel(ax, lab{k});
    title(ax, {ttl{k}, sprintf('mean cos %+.2f (P %s), circ. r %+.2f (P %s)', CC(k), pfmt(PCs(k)), RR(k), pfmt(PR(k)))}, ...
        'FontSize', 8.5, 'FontWeight', 'normal');
    ms_letter(f, ax, char('b' + k - 1), S, 0.065);
end

% d: effect vs RF coverage, split by direction
ax = ms_axes(f, [0.06 rowB 0.25 hh], S);
plot(ax, [-1 1], [0 0], '-', 'Color', S.light);  plot(ax, [0 0], [-0.4 0.4], '-', 'Color', S.light);
plot(ax, [-1 1], [-1 1] * 0.0, ':', 'Color', S.grey);
cP = S.fld;  cA = S.grey;
for side = 1:2
    if side == 1, E = EP(h, :); c = cP; fc = cP; else, E = EA(h, :); c = cA; fc = 'w'; end
    nOK = sum(isfinite(E), 1) >= 10;
    [m, ci] = ms_bootmean(E, mk(h), 1000);
    for b = find(nOK), plot(ax, [wC(b) wC(b)], ci(:, b), '-', 'Color', c, 'LineWidth', 1); end
    hl(side) = plot(ax, wC(nOK), m(nOK), '-o', 'Color', c, 'LineWidth', 1.8, 'MarkerFaceColor', fc, 'MarkerEdgeColor', c, 'MarkerSize', 6); %#ok<SAGROW>
end
xlim(ax, [-1 1]);  ylim(ax, [-0.4 0.4]);
xlabel(ax, 'Target minus distractor inside RF (relative)');  ylabel(ax, 'Attention effect: target swap (z)');
legend(ax, hl, {'target faces preferred direction', 'target faces away'}, 'Location', 'northwest', 'Box', 'off', 'FontSize', 8);
title(ax, {'Same RF coverage, different direction', sprintf('offset at equal coverage %+.2f z (%d / %d units > 0, P %s)', median(gap(h)), nnz(gap(h) > 0), numel(h), pfmt(pGap))}, ...
    'FontSize', 8.5, 'FontWeight', 'normal');
text(ax, 0.95, -0.37, sprintf('RF only predicts\none line through 0'), 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
    'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey);
ms_letter(f, ax, 'd', S, 0.05);

% e: direction tuning with RF coverage balanced
ax = ms_axes(f, [0.39 rowB 0.215 hh], S);
[mB, cB] = ms_bootmean(CB.TB(h, :), mk(h));
plot(ax, [-180 180], [0 0], '-', 'Color', S.light);
patch(ax, [CB.bc fliplr(CB.bc)], [cB(1, :) fliplr(cB(2, :))], S.obj, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
plot(ax, CB.bc, mB, '-o', 'Color', S.obj, 'LineWidth', 1.8, 'MarkerFaceColor', S.obj, 'MarkerEdgeColor', 'w', 'MarkerSize', 6);
xlim(ax, [-180 180]);  ylim(ax, [-0.25 0.25]);  set(ax, 'XTick', -180:90:180);
xlabel(ax, 'T-D direction relative to preferred (deg)');  ylabel(ax, 'Attention effect (z)');
nPosB = nnz(CB.ampB(h) > 0);
title(ax, {'Target and distractor cover the RF equally', sprintf('direction effect in %d / %d units (P %s)', nPosB, numel(h), pfmt(signrank(CB.ampB(h))))}, ...
    'FontSize', 8.5, 'FontWeight', 'normal');
text(ax, 175, -0.24, 'RF only predicts a flat line', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey);
ms_letter(f, ax, 'e', S, 0.05);

% f: cross-validated variance of each account
ax = ms_axes(f, [0.73 rowB 0.24 hh], S);
IS = IN.S;
vals = {IS.r2RF(h), IS.r2ORI(h), IS.r2FULL(h), IS.r2RAMP};
nm = {'RF only', 'Object direction only', 'RF + object direction', 'Attentional field'};
cc = {S.rf, S.obj, [0.40 0.22 0.50], S.fld};
for i = 1:4
    v = vals{i};  v = v(isfinite(v));
    [mm, ci] = ms_bootmean(v, ones(size(v)));
    barh(ax, i, mm, 0.6, 'FaceColor', cc{i}, 'EdgeColor', 'none');
    plot(ax, ci, [i i], '-', 'Color', S.ink, 'LineWidth', 1);
    text(ax, max(ci) + 0.01, i, sprintf('%.2f', mm), 'VerticalAlignment', 'middle', 'FontName', S.font, 'FontSize', 8.5);
end
set(ax, 'YDir', 'reverse', 'YTick', 1:4, 'YTickLabel', nm);  xlim(ax, [0 0.36]);  ylim(ax, [0.4 4.6]);
xlabel(ax, 'Cross-validated R^2');
uO = nnz(IS.pORI(h) < 0.05);  uR = nnz(IS.pRF(h) < 0.05);
title(ax, {'How much each account explains', sprintf('unique: direction %d / %d units, RF %d / %d', uO, numel(h), uR, numel(h))}, ...
    'FontSize', 8.5, 'FontWeight', 'normal');
ms_letter(f, ax, 'f', S, 0.105);

ms_header(f, S, 'IT attention = object-direction step + RF-weighted gain; no attentional field', ...
    ['The RF pulls each unit''s preferred direction toward its RF (b; mostly gone once the RF term is removed, c), but the direction effect itself is not RF coverage: ' ...
     'it is there at equal coverage (d) and with coverage balanced (e). RF coverage scales the effect (d, slope). A spatial field adds ~nothing (f).']);
annotation(f, 'textbox', [0.02 0.0 0.96 0.035], 'String', ...
    ['IT, lines, 100 direction-tuned units with a THINGS RF (F 11, N 89). Attention effect = late (300-500 ms) target-swap difference per layout. ' ...
     'b, c: statistics for RFs >= 1 deg from fixation (n = 53, bold; faint: < 1 deg), P from shuffling RFs across units within monkey. d, e: preferred direction fitted on half of the unique layouts, tested on the other half (50 splits); 95% unit bootstrap. ' ...
     'f: CV over layouts; field = ramp of the shared attention-related response (all 141 units).'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
ms_save(f, S, 'Fig9_RF_vs_object_attention');
close(f);
fprintf('b: r %+.3f P %.4f cos %+.3f P %.4f | c: r %+.3f P %.4f cos %+.3f P %.4f (n %d)\n', r1, p1, c1, pc1, r2, p2, c2, pc2, numel(far));
fprintf('d: offset median %.3f, %d/%d > 0, P %.2g\n', median(gap(h)), nnz(gap(h) > 0), numel(h), pGap);
fprintf('d curves pref %s | away %s\n', mat2str(mean(EP(h, :), 1, 'omitnan'), 2), mat2str(mean(EA(h, :), 1, 'omitnan'), 2));

function W = rf_len(P, L, rf, sz)
W = cellfun(@(p) mean(exp(-sum((p - rf).^2, 2) / (2 * sz^2))), P) .* L;
end

function r = circcorr(a, b)
a = deg2rad(a(:));  b = deg2rad(b(:));  n = numel(a);  num = 0;  da = 0;  db = 0;
for i = 1:n - 1
    j = i + 1:n;
    num = num + sum(sin(a(i) - a(j)) .* sin(b(i) - b(j)));
    da = da + sum(sin(a(i) - a(j)) .^ 2);  db = db + sum(sin(b(i) - b(j)) .^ 2);
end
r = num / sqrt(da * db);
end

function [r, p] = circ_perm(a, b, mk, nPerm, rs)
r = circcorr(a, b);  nl = zeros(nPerm, 1);
for k = 1:nPerm, nl(k) = circcorr(a, shuffle_within(b, mk, rs)); end
p = (1 + nnz(abs(nl) >= abs(r))) / (nPerm + 1);
end

function p = cos_perm(a, b, mk, nPerm, rs)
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
if p < 0.001, s = sprintf('= %.0e', p); else, s = sprintf('= %.3f', p); end
end
