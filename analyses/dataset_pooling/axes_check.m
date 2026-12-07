%% axes_check.m
% Visual check of the 'axes' labelling rule (2026-12-03): each animal = a line along its long axis
% (animals_gap.m LABEL axes). Shows, for example pictures, both axis lines (dashed, drawn across the
% animal's extent) and every background V1 (circle) / V4 (diamond) RF centre coloured by its label:
% orange between, blue outer side of T, grey outer side of D, white not used.
% Output: results/dataset_pooling/gap/paper_fig/axes_check_<M>.png

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = fullfile(ROOT, 'results', 'dataset_pooling'); CACHE = fullfile(OUT, 'sameobj', 'cache');
A = load(fullfile(OUT, 'gap', 'animals_gap', 'ag_obs_pool_ax.mat'), 'ALL');
if ~exist('EX', 'var')
    EX = {'N', 2, 'comp_back100', 55, 1; 'N', 1, 'comp_nat', 33, 1; 'N', 2, 'back_grid4', 0, 0; 'N', 1, 'nat_9pos4', 0, 0; ...
          'F', 2, 'comp_back100', 26, 1; 'F', 1, 'comp_nat', 23, 1; 'F', 2, 'back_grid_half_NEW1', 0, 0; 'F', 1, 'nat_9pos4', 0, 0};
end
CT = [46 184 84] / 255; CD = [140 71 184] / 255; CO = [0.26 0.47 0.76]; CB = [0.98 0.65 0.28];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
for M = 'NF'
    ex = EX([EX{:, 1}] == M, :);
    fig = figure('Units', 'centimeters', 'Position', [1 1 32 17], 'Color', 'w', 'Visible', 'off');
    for e = 1:size(ex, 1)
        [~, k, ds, pic, bk] = ex{e, :};
        Y = A.ALL{M == 'NF', k}; Yd = Y(Y.ds == ds & Y.area <= 2, :);
        if pic == 0                                              % pick the picture with most between + outer RFs
            [g, kk] = findgroups(Yd(:, {'pic', 'bk'})); sc = splitapply(@(c) min(nnz(c == 3), nnz(c == 1)) * 100 + nnz(c == 0), Yd.cls, g);
            [~, b] = max(sc); pic = kk.pic(b); bk = kk.bk(b);
        end
        q = Yd(Yd.pic == pic & Yd.bk == bk, :);
        Dk = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = Dk.Dk; s = Dk.site; keep = find(s.snr >= -inf & ~s.noisy);
        R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim'); st = R.stim;
        key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
        i2 = find(st.fg == 2); i1 = find(st.fg == 1); [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
        g1 = pairs(pic, 1); cP = st.cls(g1); cS = 3 - cP;
        pP = st.aP(g1) * Dk.TPL(cP).w(:) + st.bP(g1);
        if st.refl(g1), pS = st.aS(g1) * conj(Dk.TPL(cS).w(:)) + st.bS(g1); else, pS = st.aS(g1) * Dk.TPL(cS).w(:) + st.bS(g1); end
        if cP == 1, pC = pP; pM = pS; else, pC = pS; pM = pP; end
        ax = subplot(2, 4, e); hold(ax, 'on');
        fill(ax, real(pM), imag(pM), [0.92 0.88 0.96], 'EdgeColor', CD, 'LineWidth', 0.8);
        fill(ax, real(pC), imag(pC), [0.88 0.96 0.9], 'EdgeColor', CT, 'LineWidth', 0.8);
        for pp = {pC, CT; pM, CD}'
            [c, u] = paxis(pp{1}); a = real(conj(u) * (pp{1} - c)); L = 1.6 * max(abs(a));
            plot(ax, real(c + u * [-L L]), imag(c + u * [-L L]), '--', 'Color', pp{2}, 'LineWidth', 0.8);
            plot(ax, real(c + u * [min(a) max(a)]), imag(c + u * [min(a) max(a)]), '-', 'Color', pp{2}, 'LineWidth', 2);
        end
        z = s.c(keep(q.site)); bgr = q.dC >= 0 & q.dM >= 0;
        cols = {0, [1 1 1]; 5, [0.6 0.6 0.6]; 1, CO; 3, CB};
        for a = 1:2
            if a == 1, mk = 'o'; sz = 12; else, mk = 'd'; sz = 22; end
            for c_ = 1:4
                b = bgr & q.area == a & q.cls == cols{c_, 1};
                scatter(ax, real(z(b)), imag(z(b)), sz, cols{c_, 2}, mk, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.3);
            end
        end
        pts = [pC; pM]; xr = [min(real(pts)) max(real(pts))]; yr = [min(imag(pts)) max(imag(pts))]; h = max(diff(xr), diff(yr)) / 2 * 1.1;
        axis(ax, 'equal'); xlim(ax, mean(xr) + [-h h]); ylim(ax, mean(yr) + [-h h]); set(ax, 'XTick', [], 'YTick', []); box(ax, 'on');
        n = @(c) nnz(bgr & q.cls == c);
        title(ax, {sprintf('%s %s pic %d', M, ds, pic), sprintf('between %d, outer T %d, outer D %d, unused %d', n(3), n(1), n(5), n(0))}, 'FontSize', 7, 'Interpreter', 'none', 'FontWeight', 'normal');
    end
    sgtitle(fig, sprintf(['Monkey %s, axis rule: animal = line along its long axis (thick = extent, dashed = extension). ' ...
        'orange between, blue outer side of T, grey outer side of D, white not used; o V1, \diamond V4'], M), 'FontSize', 8);
    exportgraphics(fig, fullfile(OUT, 'gap', 'paper_fig', sprintf('axes_check_%s.png', M)), 'Resolution', 200); close(fig);
end

function [c, u] = paxis(poly)
x = real(poly(:)); y = imag(poly(:)); st = max(range(x), range(y)) / 150;
[gx, gy] = meshgrid(min(x):st:max(x), min(y):st:max(y)); in_ = inpolygon(gx, gy, x, y);
P = [gx(in_) gy(in_)]; c0 = mean(P, 1); [V, E] = eig(cov(P)); [~, i] = max(diag(E));
c = c0(1) + 1i * c0(2); u = V(1, i) + 1i * V(2, i);
end
