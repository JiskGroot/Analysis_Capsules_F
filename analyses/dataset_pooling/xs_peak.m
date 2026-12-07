%% xs_peak.m
% What makes the second peak in the "between" profile near the distractor (nat_xsection.m)?
% For the between RFs (monkey N, T = crocodile) the profile against relative position
% s = dT / (dT + dD) is split by what the RF DISC covers (the class itself uses only the
% RF centre):
%   clear of both animals | disc reaches T | disc reaches only D
% plus the gap width at the RF (dT + dD) relative to the RF diameter, the early window,
% two independent halves of the pictures (odd / even picture number), and, for the bin
% with the largest value nearer D (s >= 0.5), the contribution of each picture with a
% leave-one-picture-out check.
% Output: results/dataset_pooling/gap/nat_xsection/xs_peak.png, xs_peak_stats.txt

NB = 1000; rng(1);
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling']; CACHE = fullfile(OUT, 'sameobj', 'cache');
FIG = fullfile(OUT, 'gap', 'nat_xsection');
L_ = load(fullfile(FIG, 'xs_obs.mat')); X = L_.X; DS = L_.DS; AREAS = L_.AREAS;
PNL = {'grey', 'scene'}; BWs = [0.1 0.125 0.2];
CO = [0.96 0.52 0.10]; CR = [0.84 0.16 0.16]; CB = [0.17 0.47 0.82]; CK = [0.15 0.15 0.15]; CE = [0.5 0.5 0.5]; CZ = [0.8 0.8 0.8];
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
fid = fopen(fullfile(FIG, 'xs_peak_stats.txt'), 'w');
fprintf(fid, 'xs_peak: between RFs (monkey N), T - D = crocodile target - monkey target, late 200-500 ms, %% of the on-T reference.\n');

W = 18.3; H = 17.0;
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 W H], 'Color', 'w', 'PaperUnits', 'centimeters', ...
    'PaperSize', [W H], 'PaperPosition', [0 0 W H], 'Renderer', 'painters');
plab = @(x, y, s) annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [x y - 0.5 0.6 0.5], 'String', s, 'EdgeColor', 'none', ...
    'FontSize', 10, 'FontWeight', 'bold', 'Margin', 0, 'VerticalAlignment', 'top');
PK = struct();
for k = 1:2
    for a = 1:3
        Y = X{k}(X{k}.area == a, :);
        [uk, ~, rid] = unique(Y.key); nR = numel(uk);
        nOn = numel(unique(rid(Y.onC)));
        if nOn >= 15, rs = Y.onC; else, rs = Y.cls == 2; end
        ref = mean(accumarray(rid(rs), Y.v(rs), [nR 1], @mean, NaN), 'omitnan');
        Wb = zeros(nR, NB); for i = 1:NB, Wb(:, i) = accumarray(randi(nR, nR, 1), 1, [nR 1]); end
        refb = (accumarray(rid(rs), Y.v(rs), [nR 1], @mean, NaN)' .* (Wb' > 0)); %#ok<NASGU>
        rr = accumarray(rid(rs), Y.v(rs), [nR 1], @mean, NaN); okr = isfinite(rr);
        refb = (rr(okr)' * Wb(okr, :)) ./ sum(Wb(okr, :), 1);
        E = 0:BWs(a):1; xc = E(1:end - 1) + BWs(a) / 2;
        B = Y.cls == 3; Y.G = Y.dC + Y.dM;
        clr = B & Y.fT == 0 & Y.fD == 0; tT = B & Y.fT > 0; tD = B & Y.fT == 0 & Y.fD > 0;
        pf = @(sel, fld) prof(Y.(fld), sel, Y.s, E, rid, nR, Wb, ref, refb);
        A = pf(B, 'v'); C1 = pf(clr, 'v'); C2 = pf(tT, 'v'); C3 = pf(tD, 'v'); Ae = pf(B, 'vE');
        odd = mod(Y.pic, 2) == 1; Ao = pf(B & odd, 'v'); Aev = pf(B & ~odd, 'v');
        % the bin with the largest value nearer D
        cand = find(xc >= 0.5 & isfinite(A.mu)); [~, ib] = max(A.mu(cand)); ib = cand(ib);
        [~, ~, bb] = histcounts(Y.s, E); inPk = B & bb == ib;
        PK(k, a).ib = ib; PK(k, a).xc = xc; PK(k, a).inPk = inPk; PK(k, a).Y = Y;
        % picture contributions + leave-one-picture-out
        picID = Y.pic * 10 + Y.bk; up = unique(picID(inPk)); jk = nan(numel(up), 1); cnt = zeros(numel(up), 1); pm = cnt;
        for i = 1:numel(up)
            s_ = inPk & picID ~= up(i);
            jk(i) = 100 * mean(accumarray(rid(s_), Y.v(s_), [nR 1], @mean, NaN), 'omitnan') / ref;
            cnt(i) = nnz(inPk & picID == up(i)); pm(i) = 100 * mean(Y.v(inPk & picID == up(i))) / ref;
        end
        PK(k, a).pics = up; PK(k, a).cnt = cnt; PK(k, a).pm = pm; PK(k, a).jk = jk;
        fT0 = mean(Y.fT(inPk) > 0); fD0 = mean(Y.fD(inPk) > 0); gr = median(Y.G(inPk) ./ (2 * Y.r(inPk)));
        grAll = median(Y.G(B) ./ (2 * Y.r(B)));
        fprintf(fid, '\n%s %s: between RFs %d (points %d). Peak nearer D at s = %.2f: %+.0f%% [%+.0f %+.0f], early %+.0f%%, %d RFs, %d points, %d pictures\n', ...
            PNL{k}, AREAS{a}, numel(unique(rid(B))), nnz(B), xc(ib), A.mu(ib), A.lo(ib), A.hi(ib), Ae.mu(ib), A.nRF(ib), nnz(inPk), numel(up));
        fprintf(fid, '   in the peak bin: RF disc reaches T in %.0f%% of points, reaches D in %.0f%%; median gap / RF diameter %.2f (all between: %.2f)\n', 100 * fT0, 100 * fD0, gr, grAll);
        fprintf(fid, '   peak bin by RF coverage: clear of both %+.0f%% (%d RFs) | disc reaches T %+.0f%% (%d RFs) | disc reaches only D %+.0f%% (%d RFs)\n', ...
            C1.mu(ib), C1.nRF(ib), C2.mu(ib), C2.nRF(ib), C3.mu(ib), C3.nRF(ib));
        fprintf(fid, '   odd pictures %+.0f%% [%+.0f %+.0f], even pictures %+.0f%% [%+.0f %+.0f]\n', Ao.mu(ib), Ao.lo(ib), Ao.hi(ib), Aev.mu(ib), Aev.lo(ib), Aev.hi(ib));
        [cs, oi] = sort(cnt, 'descend');
        fprintf(fid, '   largest picture shares of the peak-bin points: %s %%; leave-one-picture-out range %+.0f to %+.0f%%\n', ...
            mat2str(round(100 * cs(1:min(3, end))' / sum(cnt))), min(jk), max(jk));
        fprintf(fid, '   profile (bins %s):\n     all %s\n     clear %s\n     reaches T %s\n     reaches only D %s\n     early %s\n     odd %s\n     even %s\n', ...
            mat2str(round(xc, 3)), sprintf('%6.0f', A.mu), sprintf('%6.0f', C1.mu), sprintf('%6.0f', C2.mu), sprintf('%6.0f', C3.mu), sprintf('%6.0f', Ae.mu), sprintf('%6.0f', Ao.mu), sprintf('%6.0f', Aev.mu));
        % panel: profile split by RF coverage
        ax = axes(fig, 'Units', 'centimeters', 'Position', [1.5 + (a - 1) * 5.75, 11.9 - (k - 1) * 4.6, 4.7, 3.2]); hold(ax, 'on');
        plot(ax, [0 1], [0 0], '-', 'Color', CZ, 'LineWidth', 0.5); plot(ax, [0 1], [100 100], ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5); plot(ax, [0 1], [-100 -100], ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
        patch(ax, E([ib ib + 1 ib + 1 ib]), [-190 -190 190 190], [1 0.9 0.6], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
        band(ax, xc, A.mu, A.lo, A.hi, CK, 1.4);
        plot(ax, xc, C1.mu, '-', 'Color', CO, 'LineWidth', 1.1); plot(ax, xc, C2.mu, '-', 'Color', CR, 'LineWidth', 1.1); plot(ax, xc, C3.mu, '-', 'Color', CB, 'LineWidth', 1.1);
        plot(ax, xc, Ae.mu, '--', 'Color', CE, 'LineWidth', 0.8);
        fmt(ax); xlim(ax, [0 1]); ylim(ax, [-190 190]); set(ax, 'XTick', [0 0.5 1], 'XTickLabel', {'T edge', '', 'D edge'}, 'YTick', [-100 0 100]);
        title(ax, sprintf('%s, %s', AREAS{a}, PNL{k}), 'FontSize', 8, 'FontWeight', 'normal');
        if a == 1, ylabel(ax, ['T' char(8722) 'D (% of on T)'], 'FontSize', 7.5); end
        PK(k, a).A = A; PK(k, a).Ao = Ao; PK(k, a).Aev = Aev; PK(k, a).E = E;
    end
end
plab(0.05, H - 0.15, 'a');
axl = axes(fig, 'Units', 'centimeters', 'Position', [1.5 H - 0.75 16.5 0.4], 'Visible', 'off'); hold(axl, 'on'); xlim(axl, [0 1]); ylim(axl, [0 1]);
LG = {'all between RFs', CK, '-'; 'RF disc clear of both', CO, '-'; 'RF disc reaches T', CR, '-'; 'RF disc reaches only D', CB, '-'; ['40' char(8211) '100 ms'], CE, '--'};
for i = 1:size(LG, 1)
    x0 = (i - 1) * 0.2; plot(axl, x0 + [0 0.03], [0.5 0.5], LG{i, 3}, 'Color', LG{i, 2}, 'LineWidth', 1.3);
    text(axl, x0 + 0.04, 0.5, LG{i, 1}, 'FontSize', 7, 'Color', LG{i, 2});
end
text(axl, 1.0, -0.6, 'shaded: bin with the largest value nearer D', 'FontSize', 6.5, 'Color', [0.7 0.55 0.1], 'HorizontalAlignment', 'right');

% ---- b: the scene V1 peak in detail (odd / even pictures, picture contributions, example picture)
k = 2; a = 1; Q = PK(k, a);
ax = axes(fig, 'Units', 'centimeters', 'Position', [1.5, 1.0, 4.7, 3.6]); hold(ax, 'on');
plot(ax, [0 1], [0 0], '-', 'Color', CZ, 'LineWidth', 0.5);
patch(ax, Q.E([Q.ib Q.ib + 1 Q.ib + 1 Q.ib]), [-190 -190 190 190], [1 0.9 0.6], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
band(ax, Q.xc, Q.Ao.mu, Q.Ao.lo, Q.Ao.hi, [0.35 0.55 0.85], 1.2); band(ax, Q.xc, Q.Aev.mu, Q.Aev.lo, Q.Aev.hi, [0.85 0.45 0.35], 1.2);
fmt(ax); xlim(ax, [0 1]); ylim(ax, [-190 190]); set(ax, 'XTick', [0 0.5 1], 'XTickLabel', {'T edge', '', 'D edge'}, 'YTick', [-100 0 100]);
ylabel(ax, ['T' char(8722) 'D (% of on T)'], 'FontSize', 7.5); title(ax, 'V1, scene: two halves of the pictures', 'FontSize', 8, 'FontWeight', 'normal');
text(ax, 0.03, 0.95, 'odd pictures', 'Units', 'normalized', 'Color', [0.35 0.55 0.85], 'FontSize', 6.5);
text(ax, 0.03, 0.83, 'even pictures', 'Units', 'normalized', 'Color', [0.85 0.45 0.35], 'FontSize', 6.5);
ax = axes(fig, 'Units', 'centimeters', 'Position', [7.25, 1.0, 4.7, 3.6]); hold(ax, 'on');
[cs, oi] = sort(Q.cnt, 'descend'); n_ = numel(cs);
yyaxis(ax, 'left'); bar(ax, 1:n_, 100 * cs / sum(cs), 0.8, 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', 'none'); ylabel(ax, '% of peak-bin points', 'FontSize', 7.5);
set(ax, 'YColor', [0.4 0.4 0.4]);
yyaxis(ax, 'right'); plot(ax, 1:n_, Q.pm(oi), 'o', 'MarkerSize', 3, 'MarkerFaceColor', CK, 'MarkerEdgeColor', 'none'); ylabel(ax, ['picture mean T' char(8722) 'D (%)'], 'FontSize', 7.5);
set(ax, 'YColor', CK); fmt(ax); xlim(ax, [0 n_ + 1]); xlabel(ax, 'pictures (sorted by share)', 'FontSize', 7.5);
title(ax, 'V1, scene: pictures in the peak bin', 'FontSize', 8, 'FontWeight', 'normal');
% example: the picture with the largest share, peak-bin RFs drawn as discs
up = Q.pics(oi(1)); pic = floor(up / 10); bk = mod(up, 10); Y = Q.Y;
[pC, pM, z, r] = geom_pic('N', DS{k}, pic, Y(Q.inPk & Y.pic == pic & Y.bk == bk, :), CACHE, OUT);
ax = axes(fig, 'Units', 'centimeters', 'Position', [12.6, 0.8, 5.4, 4.1]); hold(ax, 'on');
fill(ax, real(pC), imag(pC), CT, 'FaceAlpha', 0.25, 'EdgeColor', CT); fill(ax, real(pM), imag(pM), CD, 'FaceAlpha', 0.25, 'EdgeColor', CD);
t_ = exp(1i * linspace(0, 2 * pi, 60));
for i = 1:numel(z), plot(ax, real(z(i) + r(i) * t_), imag(z(i) + r(i) * t_), '-', 'Color', [CO 0.6], 'LineWidth', 0.5); end
scatter(ax, real(z), imag(z), 8, CO, 'filled');
axis(ax, 'equal', 'off'); title(ax, sprintf('largest contributor (picture %d): peak-bin RFs', pic), 'FontSize', 7.5, 'FontWeight', 'normal');
plab(0.05, 5.65, 'b');
print(fig, fullfile(FIG, 'xs_peak.png'), '-dpng', '-r300'); close(fig); fclose(fid);
type(fullfile(FIG, 'xs_peak_stats.txt'));

%% ===================================================================
function S = prof(v, sel, x, E, rid, nR, Wb, ref, refb)
nb = numel(E) - 1; S.mu = nan(1, nb); S.lo = S.mu; S.hi = S.mu; S.nRF = zeros(1, nb);
[~, ~, b] = histcounts(x, E); b(~sel) = 0;
for i = 1:nb
    s = b == i; if ~any(s), continue; end
    rv = accumarray(rid(s), v(s), [nR 1], @mean, NaN); ok = isfinite(rv); S.nRF(i) = nnz(ok);
    if nnz(ok) < 10, continue; end
    S.mu(i) = 100 * mean(rv(ok)) / ref;
    mb = (rv(ok)' * Wb(ok, :)) ./ max(sum(Wb(ok, :), 1), eps);
    ci = prctile(100 * mb ./ refb, [2.5 97.5]); S.lo(i) = ci(1); S.hi(i) = ci(2);
end
end

function [pC, pM, z, r] = geom_pic(M, ds, pic, q, CACHE, OUT)
L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); s = L_.Dk.site; TPL = L_.Dk.TPL;
R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim'); st = R.stim;
key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
i2 = find(st.fg == 2); i1 = find(st.fg == 1); [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
g1 = pairs(pic, 1); cP = st.cls(g1); cS = 3 - cP;
pP = st.aP(g1) * TPL(cP).w(:) + st.bP(g1);
if st.refl(g1), pS = st.aS(g1) * conj(TPL(cS).w(:)) + st.bS(g1); else, pS = st.aS(g1) * TPL(cS).w(:) + st.bS(g1); end
if cP == 1, pC = pP; pM = pS; else, pC = pS; pM = pP; end
keep = find(~s.noisy);
z = s.c(keep(q.site)); r = s.r(keep(q.site));
end

function band(ax, x, m, lo, hi, col, lw)
ok = isfinite(m); if ~any(ok), return; end
d = diff([0 ok 0]); st = find(d == 1); en = find(d == -1) - 1;
for q = 1:numel(st)
    k = st(q):en(q); okc = k(isfinite(lo(k)));
    if numel(okc) > 1, fill(ax, [x(okc) fliplr(x(okc))], [lo(okc) fliplr(hi(okc))], col, 'EdgeColor', 'none', 'FaceAlpha', 0.2); end
    plot(ax, x(k), m(k), '-', 'Color', col, 'LineWidth', lw);
end
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5, 'TickLength', [0.02 0.02]);
end
