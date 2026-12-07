%% between_check.m
% Are the animal-set "between" RFs really between T and D? (2026-12-03, user: RFs just outside an
% animal are labelled between-close although they are not between.)
% Current rule (nat_xsection.m): background RF centre inside the joint convex hull of both animals
% that can see D (line of sight to D's closest point or to any of 12 outline points).
% Gap = dT + dD to the CLOSEST points, which need not lie across from each other.
% Diagnostic: angle at the RF centre between the directions to its closest T point and its closest
% D point (180 deg = T and D on opposite sides; small = D lies behind or beside T).
% Output: results/dataset_pooling/gap/paper_fig/between_check_<M>.png + printed summary

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = fullfile(ROOT, 'results', 'dataset_pooling'); CACHE = fullfile(OUT, 'sameobj', 'cache');
OUTD = fullfile(OUT, 'gap', 'paper_fig');
A_ = load(fullfile(OUT, 'gap', 'animals_gap', 'ag_obs.mat'), 'ALL'); ALL = A_.ALL;
if ~exist('M', 'var'), M = 'N'; end
if ~exist('EXPICS', 'var'), EXPICS = {[58 1], [43 1]}; end
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
fig = figure('Units', 'centimeters', 'Position', [1 1 30 16], 'Color', 'w', 'Visible', 'off');
for k = 1:2
    Y = ALL{M == 'NF', k}; ds = char(Y.ds(1));
    Dk = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = Dk.Dk; s = Dk.site; keep = find(s.snr >= -inf & ~s.noisy);
    R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim'); st = R.stim;
    key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
    i2 = find(st.fg == 2); i1 = find(st.fg == 1); [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
    Y.angTD = nan(height(Y), 1); Y.gapX = nan(height(Y), 1);
    for p = unique(Y.pic)'
        [pC, pM] = polys2(st, pairs(p, 1), Dk.TPL);
        r_ = find(Y.pic == p); z = s.c(keep(Y.site(r_)));
        [~, nC] = near_poly(z, pC); [~, nM] = near_poly(z, pM);
        Y.angTD(r_) = abs(angle((nM - z) ./ (nC - z))) * 180 / pi;
    end
    b = Y.cls == 3 & Y.area <= 2;
    fprintf('%s %s between RFs (V1+V4): %d obs; angle T-RF-D: <60 %.0f%%, 60-90 %.0f%%, 90-120 %.0f%%, >=120 %.0f%%\n', M, ds, nnz(b), ...
        100 * mean(Y.angTD(b) < 60), 100 * mean(Y.angTD(b) >= 60 & Y.angTD(b) < 90), 100 * mean(Y.angTD(b) >= 90 & Y.angTD(b) < 120), 100 * mean(Y.angTD(b) >= 120));
    for g = [4 1e9]
        bb = b & Y.gap <= g; if g < 1e9, nm = 'close (gap<=4)'; else, nm = 'all'; end
        fprintf('     %-15s median angle %.0f deg, %.0f%% below 90 deg\n', nm, median(Y.angTD(bb)), 100 * mean(Y.angTD(bb) < 90));
    end
    % histogram
    ax = subplot(2, 3, 3 * (k - 1) + 1); hold(ax, 'on');
    histogram(ax, Y.angTD(b & Y.gap <= 4), 0:10:180, 'FaceColor', [0.98 0.65 0.28]); histogram(ax, Y.angTD(b & Y.gap > 4), 0:10:180, 'FaceColor', [0.6 0.27 0.05]);
    xlabel(ax, 'angle closest-T / RF / closest-D (deg)'); ylabel(ax, 'RF x picture'); title(ax, sprintf('%s %s, between RFs (V1+V4)', M, ds), 'Interpreter', 'none', 'FontSize', 8);
    legend(ax, {'close', 'far'}, 'Box', 'off', 'Location', 'northwest'); set(ax, 'FontSize', 7, 'TickDir', 'out');
    % example pictures: between RFs with lines to the closest T (green) and D (purple) points
    for e = 1:2
        pic = EXPICS{e}(1); if k == 1 && e == 2, pic = []; end
        ax = subplot(2, 3, 3 * (k - 1) + 1 + e); hold(ax, 'on');
        if k == 1, cand = unique(Y.pic(b)); pics = [EXPICS{1}(1) cand(round(end / 2))]; pic = pics(e);
        else, cand = unique(Y.pic(b)); pics = [EXPICS{2}(1) cand(round(end / 3))]; pic = pics(e); end
        [pC, pM] = polys2(st, pairs(pic, 1), Dk.TPL);
        fill(ax, real(pM), imag(pM), [0.85 0.78 0.92], 'EdgeColor', [0.55 0.27 0.72]); fill(ax, real(pC), imag(pC), [0.8 0.92 0.82], 'EdgeColor', [0.18 0.6 0.3]);
        pb = [pC; pM]; kh = convhull(real(pb), imag(pb)); plot(ax, real(pb(kh)), imag(pb(kh)), 'k:');
        r_ = find(Y.pic == pic & Y.area <= 2 & Y.bk == Y.bk(find(Y.pic == pic, 1))); z = s.c(keep(Y.site(r_)));
        [~, nC] = near_poly(z, pC); [~, nM] = near_poly(z, pM);
        for i = 1:numel(r_)
            c = Y.cls(r_(i));
            if c == 3
                if Y.gap(r_(i)) <= 4, col = [0.98 0.65 0.28]; else, col = [0.6 0.27 0.05]; end
                plot(ax, real([nC(i) z(i) nM(i)]), imag([nC(i) z(i) nM(i)]), '-', 'Color', [0.3 0.3 0.3 0.25], 'LineWidth', 0.4);
                plot(ax, real(z(i)), imag(z(i)), 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'k');
                if Y.angTD(r_(i)) < 90, plot(ax, real(z(i)), imag(z(i)), 'rx', 'MarkerSize', 6); end
            elseif c == 1, plot(ax, real(z(i)), imag(z(i)), 'o', 'MarkerSize', 3, 'MarkerFaceColor', [0.26 0.47 0.76], 'MarkerEdgeColor', 'k');
            end
        end
        axis(ax, 'equal'); set(ax, 'XTick', [], 'YTick', []); box(ax, 'on');
        title(ax, sprintf('%s picture %d: orange/brown = between close/far, blue = outer, red x = angle < 90 deg', ds, pic), 'Interpreter', 'none', 'FontSize', 7);
    end
end
exportgraphics(fig, fullfile(OUTD, sprintf('between_check_%s.png', M)), 'Resolution', 200); close(fig);

function [pC, pM] = polys2(st, g1, TPL)
cP = st.cls(g1); cS = 3 - cP;
pP = st.aP(g1) * TPL(cP).w(:) + st.bP(g1);
if st.refl(g1), pS = st.aS(g1) * conj(TPL(cS).w(:)) + st.bS(g1); else, pS = st.aS(g1) * TPL(cS).w(:) + st.bS(g1); end
if cP == 1, pC = pP; pM = pS; else, pC = pS; pM = pP; end
end

function [d, q] = near_poly(p, poly)
a = poly(:); b = a([2:end 1]); ab = b - a; L2 = abs(ab) .^ 2; L2(L2 == 0) = eps;
d = inf(numel(p), 1); q = complex(nan(numel(p), 1));
for s = 1:numel(a)
    t = real((p - a(s)) .* conj(ab(s))) / L2(s); t = min(max(t, 0), 1);
    c = a(s) + t * ab(s); dd = abs(p - c); u = dd < d; d(u) = dd(u); q(u) = c(u);
end
end
