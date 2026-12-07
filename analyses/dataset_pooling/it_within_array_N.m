%% it_within_array_N.m
% Monkey N: is there a gradient WITHIN an array (one side of the 8x8 grid to
% the other) in RF size and in similarity to V4?
% Electrode layout: Blackrock sheet 'Array mapping' (data/Nilson/SN 11388-000003
% Data.xlsx): every array is an 8x8 block, channel k (1-64 within the array)
% at row mod(k-1, 8) + 1, column floor((k-1) / 8) + 1. The sheet does not
% say how each array is rotated on cortex, so gradient directions are in
% array (grid) coordinates only.
%   A  layout check: if the grid is the physical layout, nearby electrodes
%      must have nearby RFs (retinotopy) and similar responses. RF-centre
%      distance and response-profile similarity against electrode distance,
%      per array, with a shuffle null (electrode positions permuted).
%   B  per-electrode maps for arrays 9-16: RF size (THINGS fit), RF size
%      relative to local V4 and response similarity to local V4 (both from
%      it_v4pool_N.m: V4 pool = arrays 9-12, location-matched), with the
%      fitted linear gradient (arrow) when significant
%   C  gradient strength (R^2 of y ~ row + column, shuffle P) and the angle
%      between the RF-size and the similarity gradients (180 deg = RFs grow
%      toward the side that is less V4-like)
% Needs it_profile.mat, it_v4pool_N_<WIN>.mat, resp_profile_N_<WIN>.mat.
% Output: results/dataset_pooling/it_profile/it_within_array_N_<WIN>.png/.pdf, .mat
%
% Inputs (workspace, optional): WIN ('early'), NPERM (1000)

if ~exist('WIN', 'var'), WIN = 'early'; end
if ~exist('NPERM', 'var'), NPERM = 1000; end
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
FIG = [ROOT 'results\dataset_pooling\it_profile'];
L = load(fullfile(FIG, 'it_profile.mat')); P = L.PROF.N;
V = load(fullfile(FIG, sprintf('it_v4pool_N_%s.mat', WIN)));
C = load(fullfile(FIG, sprintf('resp_profile_N_%s.mat', WIN)));
MP = load(fullfile(FIG, 'it_map_N.mat'));
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
rng(1);

ch = (1:1024)'; k = ch - 64 * (P.arr - 1);
row = mod(k - 1, 8) + 1; col = floor((k - 1) / 8) + 1;
gpos = col + 1i * row;                                             % grid position (x = column, y = row)
okR = C.REL >= 0.3;
ARR = 9:16;
[~, o] = sort(V.dist(ARR)); ORD = ARR(o);                         % V4 pool first, then IT by distance
ORD = [9 10 11 12 ORD(~ismember(ORD, 9:12))];

%% A: layout check
LC = table();
for a = 1:16
    s = find(P.arr == a & P.rfok);
    [r1, p1] = pair_corr(gpos(s), @(i, j) abs(P.c(s(i)) - P.c(s(j))), NPERM);
    r2 = NaN; p2 = NaN;
    if a >= 9
        s2 = find(P.arr == a & okR);
        [r2, p2] = pair_corr(gpos(s2), @(i, j) -diagsel(C.Cc, s2(i), s2(j)), NPERM);   % dissimilarity: rho > 0 = neighbours alike
    end
    LC = [LC; table(a, numel(s), r1, p1, r2, p2, 'VariableNames', {'array', 'nRF', 'rhoRFdist', 'pRF', 'rhoRespDist', 'pResp'})]; %#ok<AGROW>
end
disp(LC);

%% B/C: gradients per array
MEAS = {'logSize', log2(P.sz), P.rfok, 'RF size (deg)'; ...
        'sizeRatio', V.sizeRatio, isfinite(V.sizeRatio), 'Size vs local V4'; ...
        'respSim', V.respSim, isfinite(V.respSim), 'Similarity to local V4'};
G = struct();
for m = 1:size(MEAS, 1)
    for a = ARR
        s = find(P.arr == a & MEAS{m, 3} & isfinite(MEAS{m, 2}));
        G.(MEAS{m, 1})(a) = grad_fit(real(gpos(s)), imag(gpos(s)), MEAS{m, 2}(s), NPERM);
    end
end
GT = table();
for a = ARR
    gs = G.logSize(a); gr = G.respSim(a); gz = G.sizeRatio(a);
    ang = NaN; if all(isfinite([gs.b gr.b])), ang = abs(angle(gs.b / gr.b)) * 180 / pi; end
    ang2 = NaN; if all(isfinite([gz.b gr.b])), ang2 = abs(angle(gz.b / gr.b)) * 180 / pi; end
    GT = [GT; table(a, string(MP.REG{a}), V.dist(a), gs.n, gs.R2, gs.p, 2 ^ (7 * abs(gs.b)), gz.R2, gz.p, gr.n, gr.R2, gr.p, 7 * abs(gr.b), ang, ang2, ...
        'VariableNames', {'array', 'sheet', 'distV4', 'nRF', 'R2size', 'pSize', 'sizeFoldAcross', 'R2ratio', 'pRatio', ...
        'nResp', 'R2sim', 'pSim', 'simChangeAcross', 'angleSizeSim', 'angleRatioSim'})]; %#ok<AGROW>
end
disp(GT);
save(fullfile(FIG, sprintf('it_within_array_N_%s.mat', WIN)), 'LC', 'GT', 'G', 'row', 'col');

%% figure
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 19 17], 'Visible', 'off');
FS = 7; CV4 = [0.10 0.55 0.95]; CIT = [0.90 0.45 0.05];

% A: layout check, binned pairs (V1 arrays pooled, V4 pool, IT)
ax = axes(fig, 'Units', 'centimeters', 'Position', [1.3 12.2 4.6 3.9]); hold(ax, 'on');
GRP = {1:8, 'V1 arrays', [0.15 0.55 0.30]; 9:12, 'V4 pool', CV4; 13:16, 'IT', CIT};
for g = 1:3
    [x, y, e] = binned_pairs(P, gpos, GRP{g, 1});
    errorbar(ax, x, y, e, '-o', 'Color', GRP{g, 3}, 'MarkerFaceColor', GRP{g, 3}, 'MarkerSize', 3, 'CapSize', 0, 'LineWidth', 1, 'DisplayName', GRP{g, 2});
end
set(ax, 'FontSize', FS, 'TickDir', 'out', 'Box', 'off', 'XLim', [0.5 8]);
xlabel(ax, 'Electrode distance (grid steps, 400 \mum)'); ylabel(ax, 'RF centre distance (deg)');
legend(ax, 'Location', 'northwest', 'Box', 'off', 'FontSize', 6);
title(ax, 'Grid check: neighbours share RFs', 'FontSize', 7.5, 'FontWeight', 'bold');
text(ax, -0.28, 1.12, 'A', 'Units', 'normalized', 'FontSize', 10, 'FontWeight', 'bold');
% A2: per-array check
ax = axes(fig, 'Units', 'centimeters', 'Position', [7.2 12.2 4.6 3.9]); hold(ax, 'on');
cA = repmat([0.15 0.55 0.30], 16, 1); cA(9:12, :) = repmat(CV4, 4, 1); cA(13:16, :) = repmat(CIT, 4, 1);
for a = 1:16
    bar(ax, a, LC.rhoRFdist(a), 0.7, 'FaceColor', cA(a, :), 'EdgeColor', 'none');
    if LC.pRF(a) < 0.05, text(ax, a, max(LC.rhoRFdist(a), 0) + 0.02, '*', 'HorizontalAlignment', 'center', 'FontSize', 8); end
end
set(ax, 'FontSize', FS, 'TickDir', 'out', 'Box', 'off', 'XTick', 1:16, 'XLim', [0.3 16.7]);
xlabel(ax, 'Array'); ylabel(ax, {'\rho (electrode distance,', 'RF centre distance)'});
title(ax, 'Retinotopy within each array', 'FontSize', 7.5, 'FontWeight', 'bold');
text(ax, 0.02, 0.98, '* shuffle P < .05', 'Units', 'normalized', 'FontSize', 6, 'VerticalAlignment', 'top');
% A3: gradient summary
ax = axes(fig, 'Units', 'centimeters', 'Position', [13.4 12.2 5.2 3.9]); hold(ax, 'on');
xa = 1:numel(ORD); w = 0.27;
cm = [0.45 0.45 0.45; 0.75 0.55 0.20; 0.55 0.30 0.70];
fn = {'R2size', 'R2ratio', 'R2sim'}; pn = {'pSize', 'pRatio', 'pSim'};
for m = 1:3
    y = arrayfun(@(a) GT.(fn{m})(GT.array == a), ORD); pp = arrayfun(@(a) GT.(pn{m})(GT.array == a), ORD);
    bar(ax, xa + (m - 2) * w, y, w, 'FaceColor', cm(m, :), 'EdgeColor', 'none', 'DisplayName', MEAS{m, 4});
    for i = find(pp < 0.05), text(ax, xa(i) + (m - 2) * w, y(i) + 0.01, '*', 'HorizontalAlignment', 'center', 'FontSize', 7); end
end
set(ax, 'FontSize', FS, 'TickDir', 'out', 'Box', 'off', 'XTick', xa, 'XTickLabel', "A" + string(ORD), 'XLim', [0.4 numel(ORD) + 0.6]);
ylabel(ax, 'Gradient R^2 (row + column)'); legend(ax, 'Location', 'northwest', 'Box', 'off', 'FontSize', 5.5);
title(ax, 'How much a linear gradient explains', 'FontSize', 7.5, 'FontWeight', 'bold');
xline(ax, 4.5, ':', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
text(ax, 2.5, -0.16, 'V4 pool', 'Units', 'data', 'HorizontalAlignment', 'center', 'FontSize', 6, 'Color', CV4);
text(ax, 6.5, -0.16, 'IT (near to far from V4)', 'Units', 'data', 'HorizontalAlignment', 'center', 'FontSize', 6, 'Color', CIT);

% B: electrode maps
cmS = parula(256); cmR = flipud(brewer_div(256));
x0 = 1.3; y0 = 0.9; wB = 1.9; gB = 0.2; hB = 1.9; gV = 1.25;
for m = 1:3
    v = MEAS{m, 2};
    switch m
        case 1, cl = [-0.5 3.5]; cmap = cmS; tl = 'RF size';
        case 2, cl = [-2 2]; cmap = cmR; tl = 'Size vs local V4';
        case 3, cl = [0 1]; cmap = cmS; tl = 'Similarity to local V4';
    end
    for j = 1:numel(ORD)
        a = ORD(j);
        ax = axes(fig, 'Units', 'centimeters', 'Position', [x0 + (j - 1) * (wB + gB), y0 + (3 - m) * (hB + gV), wB, hB]);
        Mg = nan(8); s = find(P.arr == a & MEAS{m, 3} & isfinite(v));
        Mg(sub2ind([8 8], row(s), col(s))) = v(s);
        imagesc(ax, Mg, 'AlphaData', isfinite(Mg), cl); colormap(ax, cmap); hold(ax, 'on');
        set(ax, 'Color', [0.93 0.93 0.93], 'XTick', [], 'YTick', [], 'DataAspectRatio', [1 1 1], 'Box', 'on', 'XColor', [0.7 0.7 0.7], 'YColor', [0.7 0.7 0.7]);
        g = G.(MEAS{m, 1})(a);
        if isfinite(g.p) && g.p < 0.05
            d = g.b / abs(g.b) * 3;                                % arrow toward increasing value
            quiver(ax, 4.5 - real(d) / 2, 4.5 - imag(d) / 2, real(d), imag(d), 0, 'k', 'LineWidth', 1.4, 'MaxHeadSize', 0.9);
        end
        if m == 1
            cc = CV4 * (a <= 12) + CIT * (a > 12);
            title(ax, sprintf('A%d', a), 'FontSize', 7, 'Color', cc * 0.8, 'FontWeight', 'bold');
        end
        if isfinite(g.p), xlabel(ax, sprintf('R^2 %.2f, P %.2g', g.R2, g.p), 'FontSize', 5.5); end
        if j == 1
            ylabel(ax, tl, 'FontSize', 6.5, 'FontWeight', 'bold');
            if m == 1, text(ax, -0.5, 1.35, 'B', 'Units', 'normalized', 'FontSize', 10, 'FontWeight', 'bold'); end
        end
        if j == numel(ORD)
            cb = colorbar(ax, 'Units', 'centimeters', 'Position', [x0 + j * (wB + gB) - 0.05, y0 + (3 - m) * (hB + gV) + 0.2, 0.18, hB - 0.4]);
            cb.FontSize = 5.5;
            if m == 1, cb.Ticks = 0:3; cb.TickLabels = {'1°', '2°', '4°', '8°'}; end
            if m == 2, cb.Ticks = -2:2; cb.TickLabels = {'¼×', '½×', '1×', '2×', '4×'}; end
            if m == 3, cb.Ticks = 0:0.5:1; end
        end
    end
end
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [1.2 9.5 17 1.0], 'EdgeColor', 'none', 'FontSize', 6.5, 'String', ...
    ['Electrode maps (8\times8 grid as in the Blackrock sheet; array rotation on cortex unknown). Arrow = direction in which the value increases, ' ...
     'shown when the row+column fit beats 1000 position shuffles (P < .05). Grey = no RF fit / unreliable site.']);
exportgraphics(fig, fullfile(FIG, sprintf('it_within_array_N_%s.png', WIN)), 'Resolution', 300);
exportgraphics(fig, fullfile(FIG, sprintf('it_within_array_N_%s.pdf', WIN)), 'ContentType', 'vector');
close(fig);

%% helpers
function v = diagsel(Cc, i, j)
v = Cc(sub2ind(size(Cc), i, j));
end

function [r, p] = pair_corr(g, dfun, nperm)
% Spearman between electrode distance and dfun(i, j) over all pairs; shuffle electrode positions
n = numel(g); r = NaN; p = NaN; if n < 6, return; end
[I, J] = find(triu(true(n), 1));
dv = dfun(I, J); ok = isfinite(dv); I = I(ok); J = J(ok); dv = dv(ok);
r = corr(abs(g(I) - g(J)), dv, 'type', 'Spearman');
rn = nan(nperm, 1);
for q = 1:nperm, gp = g(randperm(n)); rn(q) = corr(abs(gp(I) - gp(J)), dv, 'type', 'Spearman'); end
p = (1 + sum(rn >= r)) / (1 + nperm);
end

function out = grad_fit(x, y, v, nperm)
out = struct('b', NaN, 'R2', NaN, 'p', NaN, 'n', numel(v));
if numel(v) < 8, return; end
X = [ones(numel(v), 1) x y];
b = X \ v; R2 = 1 - sum((v - X * b) .^ 2) / sum((v - mean(v)) .^ 2);
Rn = nan(nperm, 1);
for q = 1:nperm, vp = v(randperm(numel(v))); bp = X \ vp; Rn(q) = 1 - sum((vp - X * bp) .^ 2) / sum((vp - mean(vp)) .^ 2); end
out.b = b(2) + 1i * b(3); out.R2 = R2; out.p = (1 + sum(Rn >= R2)) / (1 + nperm);
end

function [x, y, e] = binned_pairs(P, gpos, arrs)
D = []; R = [];
for a = arrs
    s = find(P.arr == a & P.rfok); [I, J] = find(triu(true(numel(s)), 1));
    D = [D; abs(gpos(s(I)) - gpos(s(J)))]; R = [R; abs(P.c(s(I)) - P.c(s(J)))]; %#ok<AGROW>
end
ed = [0.5 1.5 2.5 3.5 4.5 5.5 6.5 8]; x = nan(1, 7); y = x; e = x;
for b = 1:7
    s = D >= ed(b) & D < ed(b + 1); x(b) = mean(D(s)); y(b) = median(R(s));
    e(b) = 1.2533 * std(R(s)) / sqrt(sum(s));
end
end

function c = brewer_div(n)
k = [0.13 0.40 0.67; 0.57 0.77 0.87; 0.97 0.97 0.97; 0.96 0.65 0.51; 0.70 0.09 0.17];
c = interp1(linspace(0, 1, 5), k, linspace(0, 1, n));
end
