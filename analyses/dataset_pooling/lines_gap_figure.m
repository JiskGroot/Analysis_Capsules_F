%% lines_gap_figure.m
% Figure for lines_gap.m (run that first). One figure per monkey, rows V1 / V4 / IT:
%   a  canonical stimulus: late T - D of all layouts projected onto one picture,
%      binned in BIN x BIN deg squares (site mean per square -> mean over sites)
%   b  cross-section: T - D vs distance from the T edge (deg, < 0 on T); RFs between
%      T and D (orange) vs RFs on the outer side of T (grey); dashed = 40-100 ms;
%      purple band = on D; dotted vertical = median RF radius
%   c  between RFs split by gap width (terciles), x = distance from T edge (deg)
%   d  same RFs, x = relative position in the gap (0 = T edge, 1 = D edge)
%      fixed reach -> curves in c overlap; spread up to the distractor -> curves in d overlap
% Statistics in lg_stats_<M>.txt. Values = normalised response (fraction of the site's peak).
% Site = unit of analysis: per-site bin means -> mean over sites; 95% CI bootstrap over sites.

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUTD = fullfile(ROOT, 'results', 'dataset_pooling', 'gap', 'lines_gap');
L_ = load(fullfile(OUTD, 'lg_obs.mat')); O = L_.O; CAN = L_.CAN; AREAS = L_.AREAS;
NB = 1000; rng(1);
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62]; CB = [0.93 0.52 0.10]; CO = [0.35 0.35 0.35];
CG = [0.99 0.75 0.45; 0.93 0.52 0.10; 0.60 0.30 0.02];                % gap terciles narrow -> wide
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
BIN = struct('N', 0.5, 'F', 0.75); XB = struct('N', 0.25, 'F', 0.5); MINS = struct('N', 5, 'F', 3);
cmap = divmap(CD, CT);

for M = 'NF'
    C = CAN.(M); ppd = C.ppd;
    fid = fopen(fullfile(OUTD, sprintf('lg_stats_%s.txt', M)), 'w');
    fprintf(fid, 'lines_gap, monkey %s: T - D (T fixed per layout), normalised response; site bootstrap %d.\n', M, NB);
    fig = figure('Units', 'centimeters', 'Position', [1 1 24 18], 'Color', 'w', 'Visible', 'off');
    for a = 1:3
        q = O(O.M == M & O.area == a, :); if isempty(q), continue; end
        [us, ~, sid] = unique(q.site); nS = numel(us); Wb = bootw(nS, NB);
        rmed = median(q.r(q.cls == 2 | q.cls == 3)); mn = MINS.(M);
        % ---- a: canonical map
        ax = subplot(3, 4, 4 * (a - 1) + 1); hold(ax, 'on');
        bw = BIN.(M) * ppd; ends = [C.s C.tT C.tD];
        x0 = min(real(ends)) - 4 * ppd; x1 = max(real(ends)) + 4 * ppd; y0 = min(imag(ends)) - 4 * ppd; y1 = max(imag(ends)) + 4 * ppd;
        ex = x0:bw:x1; ey = y0:bw:y1;
        ok = isfinite(q.xc) & q.cls > 0;
        ix = discretize(q.xc, ex); iy = discretize(q.yc, ey); ok = ok & isfinite(ix) & isfinite(iy);
        cell_ = sub2ind([numel(ey) - 1, numel(ex) - 1], iy(ok), ix(ok));
        [gk, ~, gi] = unique([cell_, sid(ok)], 'rows');
        sm = accumarray(gi, q.v(ok), [], @mean);                       % site mean per square
        mp = accumarray(gk(:, 1), sm, [(numel(ey) - 1) * (numel(ex) - 1) 1], @mean, NaN);
        ns = accumarray(gk(:, 1), 1, [(numel(ey) - 1) * (numel(ex) - 1) 1]);
        mp(ns < mn) = NaN; mp = reshape(mp, numel(ey) - 1, numel(ex) - 1);
        cl = prctile(abs(mp(:)), 95); if ~(cl > 0), cl = 0.1; end
        im = imagesc(ax, (ex(1:end - 1) + bw / 2 - real(C.s)) / ppd, (ey(1:end - 1) + bw / 2 - imag(C.s)) / ppd, mp); set(im, 'AlphaData', isfinite(mp));
        colormap(ax, cmap); clim(ax, [-cl cl]);
        for e = [C.tT C.tD], pc = (capsule(C.s, e, C.w) - C.s) / ppd; plot(ax, real(pc), imag(pc), '-', 'Color', [0 0 0 0.6], 'LineWidth', 0.6); end
        plot(ax, 0, 0, 'o', 'MarkerSize', 3, 'MarkerFaceColor', [0.85 0.65 0.1], 'MarkerEdgeColor', 'none');
        set(ax, 'YDir', 'reverse', 'DataAspectRatio', [1 1 1]); axis(ax, 'tight');
        cb = colorbar(ax); cb.FontSize = 6;
        xlabel(ax, 'deg from start point'); title(ax, sprintf('%s %s: %d sites, %d layouts', M, AREAS{a}, nS, numel(unique(q.lay))), 'FontSize', 8, 'FontWeight', 'normal'); fmt(ax);
        text(ax, real(C.tT - C.s) / ppd, imag(C.tT - C.s) / ppd, '  T', 'Color', CT, 'FontSize', 8, 'FontWeight', 'bold');
        text(ax, real(C.tD - C.s) / ppd, imag(C.tD - C.s) / ppd, '  D', 'Color', CD, 'FontSize', 8, 'FontWeight', 'bold');
        % ---- b: cross-section
        ax = subplot(3, 4, 4 * (a - 1) + 2); hold(ax, 'on');
        wd = median(q.w); xe = [fliplr(0:-XB.(M):-wd / 2 - 1e-9), XB.(M):XB.(M):5];
        [mT, lT, hT, xT] = prof(q.v, sid, Wb, q.cls == 2, q.dT, xe, mn);
        [mB, lB, hB, xB] = prof(q.v, sid, Wb, q.cls == 3, q.dT, xe, mn);
        [mO, lO, hO, xO] = prof(q.v, sid, Wb, q.cls == 1, q.dT, xe, mn);
        [eB, ~, ~] = prof(q.vE, sid, [], q.cls == 3, q.dT, xe, mn); [eO, ~, ~] = prof(q.vE, sid, [], q.cls == 1, q.dT, xe, mn);
        [eT, ~, ~] = prof(q.vE, sid, [], q.cls == 2, q.dT, xe, mn);
        [dm, dci] = smean(q.v, sid, Wb, q.cls == 4);
        if isfinite(dm), fill(ax, [-wd / 2 5 5 -wd / 2], [dci(1) dci(1) dci(2) dci(2)], CD, 'EdgeColor', 'none', 'FaceAlpha', 0.15); plot(ax, [-wd / 2 5], [dm dm], '-', 'Color', CD, 'LineWidth', 0.8); end
        yline(ax, 0, '-', 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5); xline(ax, 0, '-', 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5);
        xline(ax, rmed, ':', 'Color', [0.4 0.4 0.4]);
        band(ax, xT, mT, lT, hT, CT, 1.5); band(ax, xO, mO, lO, hO, CO, 1.5); band(ax, xB, mB, lB, hB, CB, 1.5);
        plot(ax, xT, eT, '--', 'Color', CT, 'LineWidth', 0.6); plot(ax, xO, eO, '--', 'Color', CO, 'LineWidth', 0.6); plot(ax, xB, eB, '--', 'Color', CB, 'LineWidth', 0.6);
        xlim(ax, [-wd / 2 5]); xlabel(ax, 'distance from T edge (deg)'); ylabel(ax, 'T - D (late)'); fmt(ax);
        if a == 1
            text(ax, 0.98, 0.98, {'\color[rgb]{0.18 0.55 0.34}on T', '\color[rgb]{0.93 0.52 0.10}between T and D', '\color[rgb]{0.35 0.35 0.35}outer side of T', '\color[rgb]{0.48 0.27 0.62}on D (band)', '\color[rgb]{0.4 0.4 0.4}dashed: 40-100 ms'}, ...
                'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 6);
        end
        % ---- c/d: between RFs by gap width
        b3 = q.cls == 3; ge = prctile(q.gap(b3), [0 100/3 200/3 100]); ge(1) = -inf; ge(end) = inf;
        gt = discretize(q.gap, ge);
        axc = subplot(3, 4, 4 * (a - 1) + 3); hold(axc, 'on'); axd = subplot(3, 4, 4 * (a - 1) + 4); hold(axd, 'on');
        for ax_ = [axc axd], yline(ax_, 0, '-', 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5); end
        lab = cell(3, 1);
        for t = 1:3
            sl = b3 & gt == t;
            gmed = median(q.gap(sl));
            [m1, l1, h1, x1_] = prof(q.v, sid, Wb, sl, q.dT, 0:XB.(M):8, mn); band(axc, x1_, m1, l1, h1, CG(t, :), 1.5);
            xline(axc, gmed, ':', 'Color', CG(t, :));
            [m2, l2, h2, x2_] = prof(q.v, sid, Wb, sl, q.u, 0:0.1:1, mn); band(axd, x2_, m2, l2, h2, CG(t, :), 1.5);
            lab{t} = sprintf('\\color[rgb]{%.2f %.2f %.2f}gap %.1f deg', CG(t, :), gmed);
        end
        xlim(axc, [0 max(4, prctile(q.gap(b3), 90))]); xlabel(axc, 'distance from T edge (deg)'); ylabel(axc, 'T - D'); fmt(axc);
        text(axc, 0.98, 0.98, lab, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 6);
        xlim(axd, [0 1]); set(axd, 'XTick', [0 0.5 1], 'XTickLabel', {'T edge', 'mid', 'D edge'}); xlabel(axd, 'relative position in gap'); fmt(axd);
        [r2a, r2r] = cvr2(q(b3, :), sid(b3), XB.(M));
        title(axd, sprintf('CV R^2 abs %.3f vs rel %.3f', r2a, r2r), 'FontSize', 7, 'FontWeight', 'normal');
        if a == 1, title(axc, 'between RFs, by gap width', 'FontSize', 7, 'FontWeight', 'normal'); end
        % ---- statistics
        fprintf(fid, '\n%s %s: %d sites, median RF radius %.2f deg, arm width %.2f deg\n', M, AREAS{a}, nS, rmed, wd);
        names = {'on T (RF centre)', q.cls == 2; 'on D (RF centre)', q.cls == 4};
        clr = q.dT > q.r & q.dD > q.r; w0 = rmed; w1 = rmed + 1.5;
        names(end + 1, :) = {sprintf('between, disc clear, %.1f-%.1f deg from T edge', w0, w1), q.cls == 3 & clr & q.dT >= w0 & q.dT <= w1};
        names(end + 1, :) = {sprintf('outer side of T, disc clear, %.1f-%.1f deg', w0, w1), q.cls == 1 & clr & q.dT >= w0 & q.dT <= w1};
        names(end + 1, :) = {'between, disc clear, all', q.cls == 3 & clr};
        names(end + 1, :) = {'outer side of T, disc clear, all', q.cls == 1 & clr};
        bs = cell(size(names, 1), 1);
        for i = 1:size(names, 1)
            [m_, ci_, b_, n_] = smean(q.v, sid, Wb, names{i, 2}); [mE, ciE] = smean(q.vE, sid, Wb, names{i, 2}); bs{i} = b_;
            fprintf(fid, '   %-52s late %+.4f [%+.4f %+.4f]   early %+.4f [%+.4f %+.4f]  (%d sites, %d points)\n', names{i, 1}, m_, ci_, mE, ciE, n_, nnz(names{i, 2}));
        end
        if ~isempty(bs{3}) && ~isempty(bs{4})
            d_ = bs{4} - bs{3}; fprintf(fid, '   outer - between (%.1f-%.1f deg, disc clear): %+.4f [%+.4f %+.4f]\n', w0, w1, mean(d_), prctile(d_, [2.5 97.5]));
        end
        fprintf(fid, '   between RFs, gap terciles (deg) %s; CV R^2 (site split-half x 50) absolute %.4f, relative %.4f\n', mat2str(round(prctile(q.gap(b3), [100/3 200/3]), 2)), r2a, r2r);
    end
    fclose(fid);
    sgtitle(fig, sprintf('Monkey %s, lines: late (200-500 ms) T - D projected onto one stimulus; T fixed per layout', M), 'FontSize', 9);
    exportgraphics(fig, fullfile(OUTD, sprintf('lg_%s.png', M)), 'Resolution', 250);
    exportgraphics(fig, fullfile(OUTD, sprintf('lg_%s.pdf', M)), 'ContentType', 'vector');
    close(fig);
end
fprintf('done: %s\n', OUTD);

%% ===================================================================
function [m, lo, hi, xc] = prof(v, sid, Wb, sel, x, edges, mn)
xc = (edges(1:end - 1) + edges(2:end)) / 2; nb = numel(xc); m = nan(1, nb); lo = m; hi = m;
bi = discretize(x, edges); ok = sel & isfinite(bi) & isfinite(v);
if ~any(ok), return; end
nS = max(sid);
SM = accumarray([sid(ok) bi(ok)], v(ok), [nS nb], @mean, NaN);
for b = 1:nb
    f = isfinite(SM(:, b)); if nnz(f) < mn, continue; end
    m(b) = mean(SM(f, b));
    if ~isempty(Wb), w = Wb(f, :); bb = (SM(f, b)' * w) ./ max(sum(w, 1), eps); lo(b) = prctile(bb, 2.5); hi(b) = prctile(bb, 97.5); end
end
end

function [m, ci, bb, n] = smean(v, sid, Wb, sel)
m = NaN; ci = [NaN NaN]; bb = []; n = 0; ok = sel & isfinite(v); if ~any(ok), return; end
nS = max(sid); s = accumarray(sid(ok), v(ok), [nS 1], @mean, NaN); f = isfinite(s); n = nnz(f);
m = mean(s(f)); if isempty(Wb), return; end
w = Wb(f, :); bb = (s(f)' * w) ./ max(sum(w, 1), eps); ci = prctile(bb, [2.5 97.5]);
end

function W = bootw(n, NB)
W = zeros(n, NB); for b = 1:NB, W(:, b) = accumarray(randi(n, n, 1), 1, [n 1]); end
end

function [r2a, r2r] = cvr2(q, sid, xb)
% split-half over sites: predict held-out points by training bin means in absolute (dT) or relative (u) bins
rs = RandStream('mt19937ar', 'Seed', 7); us = unique(sid); ra = nan(50, 1); rr = ra;
ea = discretize(q.dT, 0:xb:20); er = discretize(q.u, 0:0.1:1);
for it = 1:50
    tr = ismember(sid, us(rs.randperm(numel(us), floor(numel(us) / 2)))); te = ~tr;
    ya = pred(q.v, ea, tr); yr = pred(q.v, er, tr);
    k = te & isfinite(ya) & isfinite(yr); y = q.v(k); sst = sum((y - mean(y)) .^ 2);
    ra(it) = 1 - sum((y - ya(k)) .^ 2) / sst; rr(it) = 1 - sum((y - yr(k)) .^ 2) / sst;
end
r2a = mean(ra); r2r = mean(rr);
end

function yp = pred(v, bi, tr)
yp = nan(size(v)); ok = tr & isfinite(bi); if ~any(ok), return; end
mb = accumarray(bi(ok), v(ok), [max(bi) 1], @mean, NaN); f = isfinite(bi); yp(f) = mb(bi(f));
end

function p = capsule(a, b, w)
u = (b - a) / abs(b - a); th = linspace(-pi / 2, pi / 2, 30);
p = [b + (w / 2) * u .* exp(1i * th), a - (w / 2) * u .* exp(1i * th), b + (w / 2) * u .* exp(1i * th(1))];
end

function c = divmap(c1, c2)
n = 128; t = linspace(0, 1, n)';
c = [(1 - t) .* c1 + t .* [1 1 1]; (1 - t) .* [1 1 1] + t .* c2];
end

function band(ax, x, m, lo, hi, col, lw)
ok = isfinite(m); if ~any(ok), return; end
d = diff([0 ok 0]); st = find(d == 1); en = find(d == -1) - 1;
for r = 1:numel(st)
    k = st(r):en(r); okc = k(isfinite(lo(k)));
    if numel(okc) > 1, fill(ax, [x(okc) fliplr(x(okc))], [lo(okc) fliplr(hi(okc))], col, 'EdgeColor', 'none', 'FaceAlpha', 0.2); end
    plot(ax, x(k), m(k), '-', 'Color', col, 'LineWidth', lw);
end
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5, 'TickLength', [0.02 0.02]);
end
