%% unused_check.m
% Why are some background RFs between the animals "not used"? (2026-12-03, user question on the white
% diamonds in gpf_<M>_pool.png). Draws, for every background RF (V1 + V4) of the example pictures, the
% lines to its closest T (green) and closest D (purple) outline points, with the angle closest-T / RF /
% closest-D. between needs >= ANGMIN (120 deg) and no animal on either path; outer of T needs T on the
% path to the closest D point. Output: results/dataset_pooling/gap/paper_fig/unused_check.png

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = fullfile(ROOT, 'results', 'dataset_pooling'); CACHE = fullfile(OUT, 'sameobj', 'cache');
A = load(fullfile(OUT, 'gap', 'animals_gap', 'ag_obs_pool.mat'), 'ALL');
EX = {'N', 2, 'comp_back100', 55, 1; 'F', 2, 'comp_back100', 26, 1};
CT = [46 184 84] / 255; CD = [140 71 184] / 255; CO = [0.26 0.47 0.76]; CB = [0.98 0.65 0.28];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
fig = figure('Units', 'centimeters', 'Position', [1 1 30 15], 'Color', 'w', 'Visible', 'off');
for e = 1:size(EX, 1)
    [M, k, ds, pic, bk] = EX{e, :};
    Y = A.ALL{M == 'NF', k}; q = Y(Y.ds == ds & Y.pic == pic & Y.bk == bk & Y.area == 2 & Y.dC >= 0 & Y.dM >= 0, :);
    Dk = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = Dk.Dk; s = Dk.site; keep = find(s.snr >= -inf & ~s.noisy);
    R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim'); st = R.stim;
    key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
    i2 = find(st.fg == 2); i1 = find(st.fg == 1); [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
    g1 = pairs(pic, 1); cP = st.cls(g1); cS = 3 - cP;
    pP = st.aP(g1) * Dk.TPL(cP).w(:) + st.bP(g1);
    if st.refl(g1), pS = st.aS(g1) * conj(Dk.TPL(cS).w(:)) + st.bS(g1); else, pS = st.aS(g1) * Dk.TPL(cS).w(:) + st.bS(g1); end
    if cP == 1, pC = pP; pM = pS; else, pC = pS; pM = pP; end
    z = s.c(keep(q.site)); [~, nC] = near_pt(z, pC); [~, nM] = near_pt(z, pM);
    ax = subplot(1, 2, e); hold(ax, 'on');
    fill(ax, real(pM), imag(pM), [0.9 0.85 0.95], 'EdgeColor', CD, 'LineWidth', 1);
    fill(ax, real(pC), imag(pC), [0.85 0.95 0.87], 'EdgeColor', CT, 'LineWidth', 1);
    un = ~ismember(q.cls, [1 3]);
    for i = find(un)'
        plot(ax, real([z(i) nC(i)]), imag([z(i) nC(i)]), '-', 'Color', CT, 'LineWidth', 0.6);
        plot(ax, real([z(i) nM(i)]), imag([z(i) nM(i)]), '-', 'Color', CD, 'LineWidth', 0.6);
        text(ax, real(z(i)), imag(z(i)), sprintf('  %.0f%s', q.angTD(i), char(176)), 'FontSize', 6, 'Color', [0.2 0.2 0.2]);
    end
    scatter(ax, real(z(un)), imag(z(un)), 30, [1 1 1], 'd', 'filled', 'MarkerEdgeColor', 'k');
    scatter(ax, real(z(q.cls == 3)), imag(z(q.cls == 3)), 30, CB, 'd', 'filled', 'MarkerEdgeColor', 'k');
    scatter(ax, real(z(q.cls == 1)), imag(z(q.cls == 1)), 30, CO, 'd', 'filled', 'MarkerEdgeColor', 'k');
    zz = z(un | q.cls == 3 | q.cls == 1); c0 = mean(zz); h = max([abs(real(zz - c0)); abs(imag(zz - c0))]) * 1.6 + 40;
    axis(ax, 'equal'); xlim(ax, real(c0) + [-h h]); ylim(ax, imag(c0) + [-h h]); set(ax, 'XTick', [], 'YTick', []); box(ax, 'on');
    title(ax, sprintf('%s %s picture %d, V4 background RFs: white = not used (number = angle closest-T / RF / closest-D)', M, ds, pic), 'FontSize', 7, 'Interpreter', 'none');
    fprintf('%s: %d white, angles %s\n', M, nnz(un), mat2str(round(sort(q.angTD(un)))'));
end
exportgraphics(fig, fullfile(OUT, 'gap', 'paper_fig', 'unused_check.png'), 'Resolution', 200); close(fig);

function [d, q] = near_pt(p, poly)
a = poly(:); b = a([2:end 1]); ab = b - a; L2 = abs(ab) .^ 2; L2(L2 == 0) = eps;
d = inf(numel(p), 1); q = complex(nan(numel(p), 1));
for s = 1:numel(a)
    t = real((p - a(s)) .* conj(ab(s))) / L2(s); t = min(max(t, 0), 1);
    c = a(s) + t * ab(s); dd = abs(p - c); u = dd < d; d(u) = dd(u); q(u) = c(u);
end
end
