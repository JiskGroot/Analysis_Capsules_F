%% rfside_figure.m
% Figure for rf_side.m: is background modulation different between the two
% animals (facing the distractor) than on the outer side of the target?
%   a  example pictures (grey, city) with real V1 RFs: on, edge, between, away;
%      dashed line = convex hull of both animals (inside = between)
%   b  T - D time course (% of on-object late modulation): on, edge, between, away (close)
%   c  late modulation per class, grey vs scene; open = 40-100 ms
% Output: results/dataset_pooling/gap/rf_side/rfside_figure.pdf/.png, rfside_figure_stats.txt

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
CACHE = fullfile(OUT, 'sameobj', 'cache'); RD = fullfile(OUT, 'gap', 'rf_side'); FIG = RD;
load(fullfile(RD, 'rfside_sites.mat'), 'S', 'O', 'tb');
load(fullfile(RD, 'rfside_results.mat'), 'RES');
AREAS = {'V1', 'V4', 'IT'}; NC = 6; PN = {'grey', 'scene'};
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62]; CG = [0.1 0.1 0.1]; CS = [0.20 0.45 0.75]; CZ = [0.78 0.78 0.78];
CB = [0.85 0.45 0.12]; CW = [0.13 0.52 0.68];          % between (orange), away (teal)
KC = [0.05 0.33 0.17; 0.40 0.70 0.45; CB; 0.5 * CB + 0.5; CW; 0.5 * CW + 0.5];
KL = {'on target animal', 'on its edge', 'between, ' + string(char(8804)) + '1 RF radius', 'between, 1' + string(char(8211)) + '3 radii', ...
      'away, ' + string(char(8804)) + '1 RF radius', 'away, 1' + string(char(8211)) + '3 radii'};
S.mk = 1 + (S.M == "F");
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
W = 18.3; H = 18.9;
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 W H], 'Color', 'w', 'PaperUnits', 'centimeters', ...
    'PaperSize', [W H], 'PaperPosition', [0 0 W H], 'Renderer', 'painters');
plab = @(x, y, s) annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [x y 0.6 0.5], 'String', s, 'EdgeColor', 'none', ...
    'FontSize', 10, 'FontWeight', 'bold', 'Margin', 0, 'VerticalAlignment', 'top');

%% ---------------- a: example pictures ----------------
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
EXA = {{'F', 'nat_9pos4', '9pos_nat', 22.85, 0; 'N', 'nat_9pos4', '9pos_nat', 25.86, 0; 'F', 'comp_nat', 'comp_nat', 22.85, 0}, ...
       {'F', 'back_grid_half_NEW1', 'back_grid_half_NEW', 25.62, 0; 'F', 'comp_back100', 'comp_back100', 22.85, 2}};
TTL = {'Grey background', 'Natural scene'};
NEED = [1 2 3 5];                       % classes every example must show
yA = 13.3; hA = 5.0; wA = 6.4;
for e = 1:2
    bestAll = -inf;
    for ce = 1:size(EXA{e}, 1)
        [M_, ds_] = EXA{e}{ce, 1:2};
        L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M_, ds_)), 'Dk'); s_ = L_.Dk.site;
        o = O(O.M == M_ & O.ds == ds_, :); o = o(s_.area(o.site) == 1, :); rmed = median(s_.r(unique(o.site)));
        o = o(s_.r(o.site) <= 1.4 * rmed & s_.r(o.site) >= 0.6 * rmed, :);
        [g, kk] = findgroups(o(:, {'lay', 'A'}));
        for i = 1:height(kk)
            q = o(g == i, :); have = accumarray(q.cls, 1, [NC 1])' > 0;
            if ~all(have(NEED)), continue; end
            zq = s_.c(q.site); rq = s_.r(q.site);
            for cs = {NEED, find(have)}, cl = cs{1};
            for c1 = find(q.cls == 1)'
                sel = zeros(1, numel(cl)); sel(1) = c1;
                for k = 2:numel(cl)
                    cc = find(q.cls == cl(k)); gap = min(abs(zq(cc) - zq(sel(1:k - 1)).') - rq(cc) - rq(sel(1:k - 1)).', [], 2);
                    [~, ix] = max(gap); sel(k) = cc(ix);
                end
                zs = zq(sel); rs = rq(sel); dd = abs(zs - zs.') - rs - rs.'; dd(1:numel(sel) + 1:end) = inf;
                sc = min(dd(:)) / rmed + 3 * (min(dd(:)) > 0.15 * rmed) * (numel(cl) - 4);   % more classes only if they stay apart
                if sc > bestAll, bestAll = sc; EXbest = {ce, q, sel, cl, min(dd(:)) / rmed}; end
            end
            end
        end
    end
    [ce, q, pick, cl, clr] = EXbest{:}; [M, ds, fold, ppd, bk] = EXA{e}{ce, :};
    fprintf('panel a %d: %s %s, classes %s, min clearance %.2f RF radii\n', e, M, ds, mat2str(cl), clr);
    L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = L_.Dk; TPL = Dk.TPL; s = Dk.site;
    R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim'); st = R.stim;
    Cv = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)), 'T');
    r_ = q(1, :);
    [pP, pS] = polys(st, r_.gT, TPL); if r_.A == 2, [pS, pP] = deal(pP, pS); end
    keepT = true(height(Cv.T), 1);
    if bk > 0, K_ = load(fullfile(CACHE, sprintf('bk_%s_%s.mat', M, ds)), 'AL8'); keepT = K_.AL8(Cv.T.trial) == bk; end
    zz = Cv.T.z(R.trialStim == r_.gT & keepT); I = [];
    if ~isempty(zz)
        f = sprintf('%s_stims%smonkey%s%s%s%s%03d.bmp', B, filesep, M, filesep, fold, filesep, mode(zz));
        if isfile(f), I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end, end
    end
    ax = axes(fig, 'Units', 'centimeters', 'Position', [0.5 + (e - 1) * (wA + 0.4), yA, wA, hA]); hold(ax, 'on');
    if ~isempty(I)
        hx = size(I, 2) / 2; hy = size(I, 1) / 2;
        image(ax, 'XData', (1:size(I, 2)) - hx, 'YData', hy - (1:size(I, 1)), 'CData', I);
    end
    pb = [pP; pS]; kh = convhull(real(pb), imag(pb));
    hc = [0.35 0.35 0.35]; if e == 2, hc = [1 1 1]; end
    plot(ax, real(pb(kh)), imag(pb(kh)), '--', 'Color', hc, 'LineWidth', 0.6);
    plot(ax, real([pS; pS(1)]), imag([pS; pS(1)]), '-', 'Color', CD, 'LineWidth', 1.1);
    plot(ax, real([pP; pP(1)]), imag([pP; pP(1)]), '-', 'Color', CT, 'LineWidth', 1.1);
    t_ = exp(1i * linspace(0, 2 * pi, 80));
    for k = 1:numel(cl)
        c = cl(k); zc = s.c(q.site(pick(k))); rr = s.r(q.site(pick(k)));
        fill(ax, real(zc + rr * t_), imag(zc + rr * t_), KC(c, :), 'FaceAlpha', 0.6, 'EdgeColor', 'w', 'LineWidth', 0.8);
        text(ax, real(zc), imag(zc), num2str(c), 'FontSize', 6.5, 'FontWeight', 'bold', 'Color', 'w', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    end
    ap = [pP; pS]; xr = [min(real(ap)) max(real(ap))]; yr = [min(imag(ap)) max(imag(ap))];
    zr = s.c(q.site(pick)); rr = s.r(q.site(pick));
    xr = [min([xr(1); real(zr) - rr]) max([xr(2); real(zr) + rr])]; yr = [min([yr(1); imag(zr) - rr]) max([yr(2); imag(zr) + rr])];
    w = max(diff(xr), diff(yr) * wA / hA) / 2 + 10; cx = mean(xr); cy = mean(yr);
    axis(ax, 'equal'); xlim(ax, cx + [-w w]); ylim(ax, cy + [-w w] * hA / wA); axis(ax, 'off');
    plot(ax, cx + w - 8 - [2 * ppd 0], (cy - w * hA / wA + 8) * [1 1], '-', 'Color', hc, 'LineWidth', 2);
    text(ax, cx + w - 8 - ppd, cy - w * hA / wA + 10, ['2' char(176)], 'Color', hc, 'FontSize', 6.5, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(ax, 0, 1.02, TTL{e}, 'Units', 'normalized', 'FontSize', 8, 'VerticalAlignment', 'bottom');
end
axk = axes(fig, 'Units', 'centimeters', 'Position', [14.1 yA - 0.2 4.1 hA + 0.2], 'Visible', 'off'); hold(axk, 'on');
xlim(axk, [0 1]); ylim(axk, [0 1]);
text(axk, 0, 1.04, 'RF position', 'FontSize', 8, 'VerticalAlignment', 'top');
for c = 1:NC
    y = 0.90 - (c - 1) * 0.09;
    plot(axk, 0.07, y, 'o', 'MarkerSize', 9, 'MarkerFaceColor', KC(c, :), 'MarkerEdgeColor', 'none');
    text(axk, 0.07, y, num2str(c), 'FontSize', 6.5, 'FontWeight', 'bold', 'Color', 'w', 'HorizontalAlignment', 'center');
    text(axk, 0.17, y, KL{c}, 'FontSize', 7);
end
y = 0.90 - 6 * 0.09;
plot(axk, [0.0 0.12], [y y], '-', 'Color', CT, 'LineWidth', 1.3); text(axk, 0.17, y, 'target', 'FontSize', 7);
plot(axk, [0.0 0.12], [y y] - 0.09, '-', 'Color', CD, 'LineWidth', 1.3); text(axk, 0.17, y - 0.09, 'distractor', 'FontSize', 7);
plot(axk, [0.0 0.12], [y y] - 0.18, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 0.6); text(axk, 0.17, y - 0.18, {'hull of both animals', '(inside = between)'}, 'FontSize', 7, 'VerticalAlignment', 'top');
plab(0.05, H - 0.55, 'a');

%% ---------------- b: time courses ----------------
yB = 6.25; hB = 2.35; wB = 4.75;
tok = tb >= -50 & tb <= 500; SHOWB = [1 2 3 5];
for p = 1:2
    for a = 1:3
        q = S.pool == PN{p} & S.area == a; mk = S.mk(q);
        ref = RES.(PN{p})(a).mu(1);
        ax = axes(fig, 'Units', 'centimeters', 'Position', [1.5 + (a - 1) * (wB + 0.95), yB + (2 - p) * (hB + 0.55), wB, hB]); hold(ax, 'on');
        patch(ax, [200 500 500 200], [-300 -300 300 300], [0.94 0.94 0.94], 'EdgeColor', 'none');
        plot(ax, [-50 500], [0 0], '-', 'Color', CZ, 'LineWidth', 0.5);
        for c = fliplr(SHOWB)
            Dm = squeeze(S.T(q, c, :) - S.D(q, c, :)); m = nan(1, numel(tb));
            for b = 1:numel(tb), m(b) = wpool(Dm(:, b), mk, ones(size(mk))); end
            m = movmean(m, 3, 'omitnan') / ref * 100;
            plot(ax, tb(tok), m(tok), '-', 'Color', KC(c, :), 'LineWidth', 1.2);
        end
        fmt(ax); xlim(ax, [-50 500]); ylim(ax, [-100 175]); set(ax, 'XTick', [0 200 400], 'YTick', [-50 0 50 100 150]);
        if p == 1, title(ax, AREAS{a}, 'FontSize', 8, 'FontWeight', 'normal'); set(ax, 'XTickLabel', []); else, xlabel(ax, 'Time (ms)', 'FontSize', 8); end
        if a == 1, ylabel(ax, {regexprep(PN{p}, '^.', '${upper($0)}'), ['T' char(8722) 'D (%)']}, 'FontSize', 8); end
    end
end
plab(0.05, yB + 2 * hB + 1.1, 'b');

%% ---------------- c: summary ----------------
yC = 0.95; hC = 3.0; XC = [1 2 3.4 4.4 5.8 6.8];
for a = 1:3
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.5 + (a - 1) * (wB + 0.95), yC, wB, hC]); hold(ax, 'on');
    plot(ax, [0.4 7.4], [0 0], '-', 'Color', CZ, 'LineWidth', 0.5);
    off = [-0.13 0.13]; cols = {CG, CS};
    for p = 1:2
        Q = RES.(PN{p})(a); x = XC + off(p); ok = Q.n >= 5;
        for c = find(ok), plot(ax, [x(c) x(c)], Q.pc(2:3, c), '-', 'Color', cols{p}, 'LineWidth', 0.75); end
        for grp = {[1 2], [3 4], [5 6]}
            g = grp{1}(ok(grp{1})); plot(ax, x(g), Q.pc(1, g), '-', 'Color', cols{p}, 'LineWidth', 1.0);
        end
        sel = ok & (1:NC) > 1;
        plot(ax, x(sel), Q.pcE(sel), 'o', 'Color', cols{p}, 'MarkerFaceColor', 'w', 'MarkerSize', 3, 'LineWidth', 0.6);
        for c = find(ok), plot(ax, x(c), Q.pc(1, c), 'o', 'MarkerSize', 3.8, 'MarkerFaceColor', cols{p}, 'MarkerEdgeColor', 'w', 'LineWidth', 0.4); end
    end
    fmt(ax); xlim(ax, [0.4 7.4]); ylim(ax, [-105 135]); set(ax, 'XTick', XC, 'XTickLabel', 1:NC, 'YTick', [-50 0 50 100]);
    for c = 1:NC, plot(ax, XC(c), -105, 'o', 'MarkerSize', 4, 'MarkerFaceColor', KC(c, :), 'MarkerEdgeColor', 'none', 'Clipping', 'off'); end
    text(ax, mean(XC(3:4)), 128, 'between', 'FontSize', 7, 'Color', CB, 'HorizontalAlignment', 'center');
    text(ax, mean(XC(5:6)), 128, 'away', 'FontSize', 7, 'Color', CW, 'HorizontalAlignment', 'center');
    xlabel(ax, 'RF position', 'FontSize', 8);
    title(ax, AREAS{a}, 'FontSize', 8, 'FontWeight', 'normal');
    if a == 1, ylabel(ax, {'Late modulation', '(% of on object)'}, 'FontSize', 8); end
end
plab(0.05, yC + hC + 0.85, 'c');
axl = axes(fig, 'Units', 'centimeters', 'Position', [1.5 yC + hC + 0.75 10 0.35], 'Visible', 'off'); hold(axl, 'on'); xlim(axl, [0 10]); ylim(axl, [0 1]);
plot(axl, 0.1, 0.5, 'o', 'MarkerSize', 3.8, 'MarkerFaceColor', CG, 'MarkerEdgeColor', 'w'); text(axl, 0.3, 0.5, 'grey', 'FontSize', 7, 'Color', CG);
plot(axl, 1.3, 0.5, 'o', 'MarkerSize', 3.8, 'MarkerFaceColor', CS, 'MarkerEdgeColor', 'w'); text(axl, 1.5, 0.5, 'natural scene', 'FontSize', 7, 'Color', CS);
plot(axl, 3.6, 0.5, 'o', 'MarkerSize', 3, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.45 0.45 0.45]); text(axl, 3.8, 0.5, ['40' char(8211) '100 ms (stimulus control)'], 'FontSize', 7, 'Color', [0.45 0.45 0.45]);

print(fig, fullfile(FIG, 'rfside_figure.pdf'), '-dpdf', '-painters');
print(fig, fullfile(FIG, 'rfside_figure.png'), '-dpng', '-r300');
close(fig);

%% ---------------- stats text ----------------
fid = fopen(fullfile(FIG, 'rfside_figure_stats.txt'), 'w');
fprintf(fid, 'Late (200-500 ms) T - D per RF position, %% of on-object modulation; 95%% CI (site bootstrap within monkey, 1000); early 40-100 ms.\n');
fprintf(fid, 'between - away: paired within sites that have both classes at the same distance band.\n');
cname = {'on', 'edge', 'between <=1', 'between 1-3', 'away <=1', 'away 1-3'};
for p = 1:2
    for a = 1:3
        Q = RES.(PN{p})(a);
        fprintf(fid, '\n%s %s: on-object modulation %.3f, %d sites\n', PN{p}, AREAS{a}, Q.mu(1), Q.n(1));
        for c = 2:NC
            fprintf(fid, '  %-12s %5.0f%% [%4.0f, %4.0f]  early %+4.0f%%  n = %d sites\n', cname{c}, Q.pc(1, c), Q.pc(2, c), Q.pc(3, c), Q.pcE(c), Q.n(c));
        end
        fprintf(fid, '  between - away, close   %+5.0f%% [%4.0f, %4.0f]  early %+4.0f%%  n = %d sites\n', Q.pd(1, 1), Q.pd(2, 1), Q.pd(3, 1), Q.pdE, Q.nd(1));
        fprintf(fid, '  between - away, further %+5.0f%% [%4.0f, %4.0f]  n = %d sites\n', Q.pd(1, 2), Q.pd(2, 2), Q.pd(3, 2), Q.nd(2));
    end
end
fclose(fid);

%% ===================================================================
function m = wpool(v, mk, w)
c = [];
for M = 1:2
    s = mk == M & isfinite(v) & w > 0;
    if nnz(s) >= 3, c(end + 1) = sum(w(s) .* v(s)) / sum(w(s)); end %#ok<AGROW>
end
m = mean(c); if isempty(c), m = NaN; end
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5, 'TickLength', [0.02 0.02]);
end

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w + st.bS(gi); end
pP = pP(:); pS = pS(:);
end
