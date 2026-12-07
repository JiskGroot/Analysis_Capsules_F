%% cross_section.m
% Per-RF cross-section through the two animals (user's sketch, 2026-11-19).
% For every layout (same picture, either animal target):
%   division line  = best linear separation between the two animals (LDA on
%                    the filled pixels, threshold at the fewest misclassified
%                    pixels); n = its normal, pointing to the target
%   cross-section  = the line through the RF centre, orthogonal to the
%                    division line (i.e. at the RF's "height" along it)
%   s              = signed position of the RF on that line (deg; 0 = division
%                    line, + = towards the target)
%   target / distractor extent on that line = first and last crossing of the
%                    line with each outline (deg, same axis)
%   v              = late(target attended) - late(distractor attended)
% Only RF x layout pairs whose cross-section crosses BOTH animals are kept.
% Each layout gives the measured value (P animal target) and its mirror
% (S animal target: s -> -s, v -> -v), so group curves are antisymmetric
% about s = 0 by construction.
% Group over RFs: bin s; per RF (site) mean per bin; mean over sites
% (N + F = mean of the monkeys), 95% CI by site bootstrap.
%
% Output: results/dataset_pooling/gap/cross_section/
%   xs_example.png   one RF in 5 layouts (as the sketch) + its own curve
%   xs_profiles.png/.pdf  group curves per area, grey / city / jungle
%   xs_obs_<SEL>.mat, xs_log.txt
%
% Inputs (workspace, optional): SEL ('lines'), NBOOT, REBUILD

if ~exist('SEL', 'var'), SEL = 'lines'; end
if ~exist('NBOOT', 'var'), NBOOT = 1000; end
if ~exist('REBUILD', 'var'), REBUILD = false; end
SNR_TH = struct('N', 0.7, 'F', 0.5);
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
CACHE = fullfile(OUT, 'sameobj', 'cache'); FIG = fullfile(OUT, 'gap', 'cross_section');
if ~isfolder(FIG), mkdir(FIG); end
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
POOL.grey = {'comp_nat', 'nat_9pos4'};
POOL.city = {'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
POOL.jungle = {'comp_back100_jungle', 'comp_half_jungle'};
PN = fieldnames(POOL);
PPD.N = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, ...
    {25.86, 22.85, 25.86, 28.93, 22.85, 25.62});
PPD.F = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, ...
    {22.85, 22.85, 22.85, 22.85, 22.85, 25.62});
FOLD = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half'}, {'comp_nat', '9pos_nat', 'comp_back100', 'comp_half'});
AREAS = {'V1', 'V4', 'IT'};
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62];
PC = [0.35 0.35 0.35; 0.20 0.45 0.70; 0.15 0.60 0.30];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
diary(fullfile(FIG, 'xs_log.txt')); diary on
fprintf('\n==== cross_section %s  SEL %s ====\n', datestr(now), SEL);
rng(1);

%% ---------------- observations ----------------
fo = fullfile(FIG, sprintf('xs_obs_%s.mat', SEL));
if isfile(fo) && ~REBUILD
    load(fo, 'X', 'LAY');
else
    X = cell(0, 1); LAY = cell(0, 1);
    for ip = 1:numel(PN)
        SETS = POOL.(PN{ip});
        for k = 1:numel(SETS)
            tag = SETS{k}; ds = regexprep(tag, '_jungle$', '');
            for M = 'NF'
                L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, tag)), 'Dk'); Dk = L_.Dk;
                R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim'); st = R.stim; TPL = Dk.TPL;
                s = Dk.site; ppd = PPD.(M)(ds);
                switch SEL
                    case 'lines', pass = s.snr >= SNR_TH.(M) & ~s.noisy;
                    case 'day5',  pass = s.snrDay >= 5 & ~s.noisy;
                end
                Lv = @(rw, g) Dk.L(sub2ind(size(Dk.L), rw, g)); Ev = @(rw, g) Dk.E(sub2ind(size(Dk.E), rw, g));
                key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
                i2 = find(st.fg == 2 & Dk.cnt > 0); i1 = find(st.fg == 1 & Dk.cnt > 0);
                [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
                keep = find(pass); z = s.c(keep); rw = s.row(keep); n = numel(keep);
                for j = 1:size(pairs, 1)
                    g2 = pairs(j, 1); g1 = pairs(j, 2);
                    [pP, pS] = polys(st, g2, TPL);
                    [nv, c0] = division(pP, pS);                     % unit normal (towards P) and threshold (px)
                    xr = real(conj(nv) * z) - c0; yr = imag(conj(nv) * z);
                    [tLo, tHi] = crossings(pP, nv, c0, yr); [dLo, dHi] = crossings(pS, nv, c0, yr);
                    ok = isfinite(tLo) & isfinite(dLo);
                    if ~any(ok), continue; end
                    inP = inpolygon(real(z), imag(z), real(pP), imag(pP)); inS = inpolygon(real(z), imag(z), real(pS), imag(pS));
                    m = Lv(rw, g2 * ones(n, 1)) - Lv(rw, g1 * ones(n, 1)); mE = Ev(rw, g2 * ones(n, 1)) - Ev(rw, g1 * ones(n, 1));
                    o = find(ok); no = numel(o);
                    rg = 3 * ones(no, 1); rg(inP(o) & ~inS(o)) = 1; rg(inS(o) & ~inP(o)) = 2; rg(inP(o) & inS(o)) = 4;   % 1 target 2 distractor 3 background 4 overlap
                    X{end + 1, 1} = table(repmat(string(PN{ip}), no, 1), repmat(string(M), no, 1), repmat(k, no, 1), s.ch(keep(o)), s.area(keep(o)), ...
                        j * ones(no, 1), xr(o) / ppd, yr(o) / ppd, tLo(o) / ppd, tHi(o) / ppd, dLo(o) / ppd, dHi(o) / ppd, rg, m(o), mE(o), s.r(keep(o)) / ppd, ...
                        'VariableNames', {'pool', 'M', 'k', 'ch', 'area', 'lay', 's', 'h', 'tLo', 'tHi', 'dLo', 'dHi', 'rgn', 'v', 'vE', 'rDeg'}); %#ok<AGROW>
                    LAY{end + 1, 1} = table(string(PN{ip}), string(M), k, j, g2, nv, c0, 'VariableNames', {'pool', 'M', 'k', 'lay', 'g2', 'nv', 'c0'}); %#ok<AGROW>
                end
                fprintf('built %s %s %s\n', PN{ip}, M, tag);
            end
        end
    end
    X = vertcat(X{:}); LAY = vertcat(LAY{:});
    save(fo, 'X', 'LAY', 'SEL');
end
% mirror: same observation with the S animal as target
Xm = X; Xm.s = -X.s; Xm.v = -X.v; Xm.vE = -X.vE;
Xm.tLo = -X.dHi; Xm.tHi = -X.dLo; Xm.dLo = -X.tHi; Xm.dHi = -X.tLo;
r_ = Xm.rgn; Xm.rgn(r_ == 1) = 2; Xm.rgn(r_ == 2) = 1;
X.role = ones(height(X), 1); Xm.role = 2 * ones(height(Xm), 1);
XA = [X; Xm];
for ip = 1:numel(PN)
    for a = 1:3
        q = X(X.pool == PN{ip} & X.area == a, :);
        fprintf('%-6s %s: %6d RF x layout cross-sections, %4d sites (N %d / F %d); target extent %.1f..%.1f, distractor %.1f..%.1f deg (medians)\n', ...
            PN{ip}, AREAS{a}, height(q), numel(unique(q.M + "_" + string(q.ch))), numel(unique(q.ch(q.M == "N"))), numel(unique(q.ch(q.M == "F"))), ...
            median(q.tLo), median(q.tHi), median(q.dLo), median(q.dHi));
    end
end

%% ---------------- example: one RF, five layouts (as the sketch) ----------------
q = X(X.pool == "grey" & X.area == 1 & abs(X.s) <= 8, :);
[gk, mk, kk, chk] = findgroups(q.M, q.k, q.ch);
sc_ = splitapply(@(x, v) tcon(x, v), q.s, q.v, gk);      % contrast target side vs distractor side (t), >= 8 layouts each
[~, ib] = max(sc_); exM = char(mk(ib)); exK = kk(ib); exCh = chk(ib);
e = X(X.pool == "grey" & X.M == exM & X.k == exK & X.ch == exCh & abs(X.s) <= 8, :); e = sortrows(e, 's', 'descend');
pick = round(quantile(1:height(e), [0.03 0.25 0.5 0.75 0.97]));
tag = POOL.grey{exK}; ds = tag; ppd = PPD.(exM)(ds);
L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', exM, tag)), 'Dk'); Dk = L_.Dk;
R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', exM, ds)), 'stim'); st = R.stim; TPL = Dk.TPL;
zc = Dk.site.c(Dk.site.ch == exCh); zr = Dk.site.r(Dk.site.ch == exCh); zc = zc(1); zr = zr(1);
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 30 13], 'Color', 'w');
for i = 1:5
    row = e(pick(i), :); Lr = LAY(LAY.pool == "grey" & LAY.M == exM & LAY.k == exK & LAY.lay == row.lay, :);
    [pP, pS] = polys(st, Lr.g2, TPL); nv = Lr.nv; c0 = Lr.c0; tv = 1i * nv;
    col = mod(i - 1, 3); rr = floor((i - 1) / 3);
    ax = axes(fig, 'Units', 'centimeters', 'Position', [0.3 + col * 6.1, 6.6 - rr * 6.3, 5.8, 5.8]); hold(ax, 'on');
    patch(ax, real(pS), imag(pS), CD, 'EdgeColor', 'none', 'FaceAlpha', 0.9);
    patch(ax, real(pP), imag(pP), CT, 'EdgeColor', 'none', 'FaceAlpha', 0.9);
    y0 = imag(conj(nv) * zc); L = 600;
    dl = c0 * nv + tv * [-L L]; plot(ax, real(dl), imag(dl), '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.8);
    cs = c0 * nv + y0 * tv + nv * [-L L]; plot(ax, real(cs), imag(cs), 'k-', 'LineWidth', 1);
    th = linspace(0, 2 * pi, 50); plot(ax, real(zc + zr * exp(1i * th)), imag(zc + zr * exp(1i * th)), 'r-', 'LineWidth', 0.8);
    plot(ax, real(zc), imag(zc), 'o', 'MarkerFaceColor', [0.9 0.1 0.1], 'MarkerEdgeColor', 'k', 'MarkerSize', 5);
    ap = [pP; pS]; xr = [min(real(ap)) max(real(ap))]; yr = [min(imag(ap)) max(imag(ap))]; w = max(diff(xr), diff(yr)) / 2 + 15;
    axis(ax, 'equal'); xlim(ax, mean(xr) + [-w w]); ylim(ax, mean(yr) + [-w w]); axis(ax, 'off');
    text(ax, 0.02, 0.98, sprintf('%d', i), 'Units', 'normalized', 'FontSize', 11, 'FontWeight', 'bold', 'VerticalAlignment', 'top');
    text(ax, 0.98, 0.02, sprintf('x = %+.1f\\circ, T - D %+.2f', -row.s, row.v), 'Units', 'normalized', 'FontSize', 7, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
end
ax = axes(fig, 'Units', 'centimeters', 'Position', [19.6 7.0 9.6 5.0]); hold(ax, 'on');
em = e; em.s = -em.s; em.v = -em.v;
scatter(ax, -e.s, e.v, 12, [0.2 0.2 0.2], 'filled');
SE = -8:2:8; scn = SE(1:end - 1) + 1; all_ = e; [~, ~, b] = histcounts(-all_.s, SE);
mu = accumarray(b(b > 0), all_.v(b > 0), [numel(scn) 1], @mean, NaN); nn = accumarray(b(b > 0), 1, [numel(scn) 1]); mu(nn < 2) = NaN;
plot(ax, scn, mu, '-', 'Color', [0.1 0.3 0.7], 'LineWidth', 1.5);
for i = 1:5
    plot(ax, -e.s(pick(i)), e.v(pick(i)), 'o', 'MarkerFaceColor', [0.9 0.1 0.1], 'MarkerEdgeColor', 'k', 'MarkerSize', 6);
    text(ax, -e.s(pick(i)), e.v(pick(i)), sprintf('  %d', i), 'FontSize', 8, 'FontWeight', 'bold');
end
yl = ylim(ax); h = 0.05 * diff(yl);
rectangle(ax, 'Position', [-median(e.tHi) yl(1) median(e.tHi) - median(e.tLo) h], 'FaceColor', CT, 'EdgeColor', 'none');
rectangle(ax, 'Position', [-median(e.dHi) yl(1) median(e.dHi) - median(e.dLo) h], 'FaceColor', CD, 'EdgeColor', 'none'); ylim(ax, yl);
yline(ax, 0, 'Color', [0.78 0.78 0.78]); xline(ax, 0, '--', 'Color', [0.5 0.5 0.5]); fmt(ax); xlim(ax, [-8 8]);
xlabel(ax, 'position on the cross-section (deg; 0 = division line, - = target side, + = distractor side)', 'FontSize', 8); ylabel(ax, 'T - D (late)', 'FontSize', 8);
title(ax, sprintf('one V1 RF (monkey %s, %s, ch %d): %d layouts', exM, strrep(tag, '_', '\_'), exCh, height(e)), 'FontSize', 8, 'FontWeight', 'normal');
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [19.4 0.4 10.2 6.0], 'EdgeColor', 'none', 'FontSize', 7, 'String', ...
    {'Green = target, purple = distractor (this layout); dashed = division line between the animals (best linear separation);', ...
    'black = cross-section through the RF (red), orthogonal to the division line.', ...
    'Right: this RF in all its layouts (P animal target; the swapped-target version is the same point mirrored).', ...
    'Blue = mean per 2-deg bin. Bars = median extent of target (green) and distractor (purple) on the cross-section. Numbers = the five layouts shown.'});
exportgraphics(fig, fullfile(FIG, 'xs_example.png'), 'Resolution', 200); close(fig);

%% ---------------- group over RFs ----------------
SE = -10:0.5:10; sc = SE(1:end - 1) + 0.25;
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 30 16], 'Color', 'w');
for a = 1:3
    % top: raw position s
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.8 + (a - 1) * 9.6 8.8 8.4 5.6]); hold(ax, 'on');
    for ip = 1:numel(PN)
        q = XA(XA.pool == PN{ip} & XA.area == a, :);
        [mu, lo, hi] = prof(q.M, q.ch + 10000 * q.k, q.v, -q.s, SE, NBOOT); band(ax, sc, mu, lo, hi, PC(ip, :));
    end
    q = XA(XA.pool == "grey" & XA.area == a & XA.role == 1, :);
    yl = ylim(ax); h = 0.045 * diff(yl);
    rectangle(ax, 'Position', [-median(q.tHi) yl(1) median(q.tHi) - median(q.tLo) h], 'FaceColor', CT, 'EdgeColor', 'none');
    rectangle(ax, 'Position', [-median(q.dHi) yl(1) median(q.dHi) - median(q.dLo) h], 'FaceColor', CD, 'EdgeColor', 'none'); ylim(ax, yl);
    yline(ax, 0, 'Color', [0.78 0.78 0.78]); xline(ax, 0, '--', 'Color', [0.5 0.5 0.5]); xlim(ax, [-10 10]); fmt(ax);
    title(ax, AREAS{a}, 'FontSize', 9, 'FontWeight', 'normal');
    if a == 1, ylabel(ax, 'T - D (late)', 'FontSize', 8);
        for ip = 1:numel(PN), text(ax, 0.02, 0.97 - 0.08 * (ip - 1), PN{ip}, 'Units', 'normalized', 'Color', PC(ip, :), 'FontSize', 7, 'VerticalAlignment', 'top'); end
    end
    xlabel(ax, 'position on cross-section (deg from division line; target left, distractor right)', 'FontSize', 7);
    % bottom: position relative to the objects on that cross-section:
    % target -> [-1 0], between -> [0 1] (fraction of the gap; 0 if touching), distractor -> [1 2]
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.8 + (a - 1) * 9.6 1.4 8.4 5.6]); hold(ax, 'on');
    for ip = 1:numel(PN)
        q = XA(XA.pool == PN{ip} & XA.area == a, :);
        u = relpos(q);
        [mu, lo, hi] = prof(q.M, q.ch + 10000 * q.k, q.v, u, -1.5:0.125:2.5, NBOOT); band(ax, (-1.5:0.125:2.375) + 0.0625, mu, lo, hi, PC(ip, :));
    end
    yl = ylim(ax); h = 0.045 * diff(yl);
    rectangle(ax, 'Position', [-1 yl(1) 1 h], 'FaceColor', CT, 'EdgeColor', 'none'); rectangle(ax, 'Position', [1 yl(1) 1 h], 'FaceColor', CD, 'EdgeColor', 'none'); ylim(ax, yl);
    yline(ax, 0, 'Color', [0.78 0.78 0.78]); xline(ax, [0 1], ':', 'Color', [0.5 0.5 0.5]); xlim(ax, [-1.5 2.5]); fmt(ax);
    set(ax, 'XTick', [-1 0 1 2], 'XTickLabel', {'far edge', 'target edge', 'distr. edge', 'far edge'});
    if a == 1, ylabel(ax, 'T - D (late)', 'FontSize', 8); end
    xlabel(ax, 'position relative to the two objects on the cross-section', 'FontSize', 7);
end
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [1 14.6 28 1.3], 'EdgeColor', 'none', 'FontSize', 7, 'String', ...
    sprintf(['Cross-section through each RF, orthogonal to the division line between the two animals (lines SNR, N+F = mean of monkeys, 95%% CI over RFs). ' ...
    'Top: RF position in deg from the division line (target side left); bars = median target / distractor extent (grey pool). ' ...
    'Bottom: same RFs with position expressed relative to the objects on their own cross-section (inside target scaled to [-1 0], ' ...
    'between the two objects to [0 1], inside distractor to [1 2]; outside = deg beyond the far edge, scaled by the object width). ' ...
    'Every layout enters as measured and as its mirror, so curves are antisymmetric about the middle by construction.']));
exportgraphics(fig, fullfile(FIG, 'xs_profiles.png'), 'Resolution', 200);
exportgraphics(fig, fullfile(FIG, 'xs_profiles.pdf'), 'ContentType', 'vector'); close(fig);
% numbers for the log
for ip = 1:numel(PN)
    for a = 1:3
        q = XA(XA.pool == PN{ip} & XA.area == a, :); u = relpos(q);
        b = {u >= -1 & u < -0.5, u >= -0.5 & u < 0, u >= 0 & u < 0.25, u >= 0.25 & u < 0.5, u < -1 & u >= -1.5};
        lab = {'target far half', 'target near half', 'between, first quarter', 'between, second quarter', 'beyond target (open side)'};
        fprintf('%-6s %s:', PN{ip}, AREAS{a});
        for i = 1:numel(b)
            [mu, lo, hi] = site_mean(q.M(b{i}), q.ch(b{i}) + 10000 * q.k(b{i}), q.v(b{i}), NBOOT);
            fprintf(' | %s %+.3f [%+.3f %+.3f]', lab{i}, mu, lo, hi);
        end
        fprintf('\n');
    end
end
diary off

%% ===================================================================
function t = tcon(x, v)
a = v(x > 0.5); b = v(x < -0.5);
if numel(a) < 8 || numel(b) < 8, t = -Inf; return; end
t = (mean(a) - mean(b)) / sqrt(var(a) / numel(a) + var(b) / numel(b));
end

function u = relpos(q)
% piecewise position: target [-1 0] (0 = edge facing the distractor), between [0 1], distractor [1 2];
% beyond the target's far edge: -1 - extra / target width; beyond the distractor: 2 + extra / distractor width
u = nan(height(q), 1);
tw = q.tHi - q.tLo; dw = q.dHi - q.dLo;
% target lies on the + side: its near edge (facing the distractor) = tLo, far edge = tHi
gapL = q.dHi; gapR = q.tLo;                 % between = (dHi, tLo) when separated
sep = gapR > gapL;
x = q.s;
in = x >= q.tLo & x <= q.tHi; u(in) = -(x(in) - q.tLo(in)) ./ tw(in);
beyond = x > q.tHi; u(beyond) = -1 - (x(beyond) - q.tHi(beyond)) ./ tw(beyond);
ind = x >= q.dLo & x <= q.dHi; u(ind) = 1 + (q.dHi(ind) - x(ind)) ./ dw(ind);
bD = x < q.dLo; u(bD) = 2 + (q.dLo(bD) - x(bD)) ./ dw(bD);
bt = x > q.dHi & x < q.tLo & sep; u(bt) = (q.tLo(bt) - x(bt)) ./ (q.tLo(bt) - q.dHi(bt));
end

function [nv, c0] = division(pP, pS)
% best linear separation of the two filled shapes: LDA direction, threshold at fewest misclassified pixels
ap = [pP; pS]; xr = [min(real(ap)) max(real(ap))]; yr = [min(imag(ap)) max(imag(ap))];
st = max(diff(xr), diff(yr)) / 150;
[gx, gy] = meshgrid(xr(1):st:xr(2), yr(1):st:yr(2)); g = gx(:) + 1i * gy(:);
iP = inpolygon(gx(:), gy(:), real(pP), imag(pP)); iS = inpolygon(gx(:), gy(:), real(pS), imag(pS));
a = g(iP & ~iS); b = g(iS & ~iP);
A = [real(a) imag(a)]; Bm = [real(b) imag(b)];
Sw = cov(A) * (size(A, 1) - 1) + cov(Bm) * (size(Bm, 1) - 1);
w = Sw \ (mean(A, 1) - mean(Bm, 1))'; nv = (w(1) + 1i * w(2)) / norm(w);
pa = real(conj(nv) * a); pb = real(conj(nv) * b);
cand = sort([pa; pb]); cand = cand(1:5:end);
err = arrayfun(@(c) sum(pa < c) + sum(pb >= c), cand);
[~, i] = min(err); c0 = cand(i);
end

function [lo, hi] = crossings(poly, nv, c0, y)
% first and last crossing (s, px) of the lines {imag(conj(nv) z) = y} with the polygon outline
p = conj(nv) * poly(:); X = real(p).' - c0; Y = imag(p).';
Xb = X([2:end 1]); Yb = Y([2:end 1]);
cr = (Y - y) .* (Yb - y) <= 0 & (Y ~= Yb);
t = (y - Y) ./ (Yb - Y); xs = X + t .* (Xb - X); xs(~cr) = NaN;
lo = min(xs, [], 2, 'omitnan'); hi = max(xs, [], 2, 'omitnan');
nc = sum(cr, 2); lo(nc < 2) = NaN; hi(nc < 2) = NaN;
end

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w + st.bS(gi); end
pP = pP(:); pS = pS(:);
end

function [mu, lo, hi] = prof(M, ch, v, x, E, NB)
nb = numel(E) - 1; mu = nan(1, nb); lo = mu; hi = mu;
[~, ~, b] = histcounts(x, E);
for i = 1:nb
    g = b == i; if nnz(g) < 20, continue; end
    [mu(i), lo(i), hi(i)] = site_mean(M(g), ch(g), v(g), NB);
end
end

function [mu, lo, hi] = site_mean(M, ch, v, NB)
% N+F = mean of monkeys; site = monkey x channel(x dataset) mean; bootstrap sites within monkey
mu = NaN; lo = NaN; hi = NaN;
if numel(v) < 10, return; end
key = string(M) + "_" + string(ch); [uk, ~, g] = unique(key); sm = accumarray(g, v, [], @mean); mk = extractBefore(uk, "_");
c = {sm(mk == "N"), sm(mk == "F")}; c = c(cellfun(@numel, c) >= 3);
if isempty(c), return; end
mu = mean(cellfun(@mean, c));
bs = zeros(NB, 1);
for i = 1:NB, bs(i) = mean(cellfun(@(x) mean(x(randi(numel(x), numel(x), 1))), c)); end
lo = prctile(bs, 2.5); hi = prctile(bs, 97.5);
end

function band(ax, x, mu, lo, hi, col)
ok = isfinite(mu) & isfinite(lo); if ~any(ok), return; end
d = diff([0 ok 0]); s0 = find(d == 1); e0 = find(d == -1) - 1;
for r = 1:numel(s0)
    k = s0(r):e0(r);
    if numel(k) > 1, fill(ax, [x(k) fliplr(x(k))], [lo(k) fliplr(hi(k))], col, 'EdgeColor', 'none', 'FaceAlpha', 0.15); end
    plot(ax, x(k), mu(k), '-', 'Color', col, 'LineWidth', 1.5);
end
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5);
end
