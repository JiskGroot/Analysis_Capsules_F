%% xs_denoise.m
% Can the nat_xsection profile (monkey N, T = crocodile) be made less noisy by
% principled weighting or selection? Methods (all estimates are % of the on-T value):
%   M0 baseline        each unit's projections in a bin averaged; units averaged equally
%   M1 trial-weighted  projections weighted by their trial count; units weighted by the
%                      trials they contribute to the bin
%   M2 noise-weighted  units weighted by n / sigma^2, sigma^2 = the unit's residual variance of
%                      T - D around its own bin means (noisy channels count less)
%   M3 reliable units  units whose on-T modulation is positive (t > 2) in the OTHER half of the
%                      pictures (cross-validated selection; profile from the held-out half)
%   M4 noise-weighted + reliable units (M2 within M3)
%   M5 trimmed mean    20% trimmed mean over units (unweighted)
%   M6 noise-normalised each unit's T - D divided by its own noise SD (d'-like), units averaged equally
% None of these use the outer / between comparison to select or weight.
% Scores per background x area:
%   split-half reliability  correlation of the profile (all segments) from odd vs even pictures,
%                           Spearman-Brown corrected (for M3/M4 the selection of each half comes
%                           from the other half)
%   outer - between         estimate, 95% CI (bootstrap over units), CI width
% Output: results/dataset_pooling/gap/nat_xsection/xs_denoise.png, xs_denoise_stats.txt

NB = 500; rng(1);
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
FIG = fullfile(ROOT, 'results', 'dataset_pooling', 'gap', 'nat_xsection');
L_ = load(fullfile(FIG, 'xs_obs.mat')); X = L_.X; DS = L_.DS; AREAS = L_.AREAS;
PNL = {'grey', 'scene'};
XY = [3 4.5 6]; BWy = [0.25 0.5 0.75]; BWd = [0.25 0.375 0.5]; BWs = [0.1 0.125 0.2]; DMAX = 1.5;
MN = {'M0 baseline', 'M1 trial-weighted', 'M2 noise-weighted', 'M3 reliable units', 'M4 noise-wt + reliable', 'M5 trimmed mean', 'M6 noise-normalised units'}; NM = numel(MN);
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
fid = fopen(fullfile(FIG, 'xs_denoise_stats.txt'), 'w');
fprintf(fid, 'xs_denoise (monkey N): denoising methods for the nat_xsection profile. Reliability = odd vs even pictures, Spearman-Brown.\n');
REL = nan(2, 3, NM); DIF = nan(2, 3, NM, 3); NU = nan(2, 3, NM); PROF = cell(2, 3, NM);
for k = 1:2
    for a = 1:3
        Y = X{k}(X{k}.area == a, :);
        % bins: concatenated segments, plus the outer / between window cells
        [bin, nb, xcat, segOf] = make_bins(Y, a, XY, BWy, BWd, BWs, DMAX);
        w0 = max(0.5, median(Y.r)); if a == 3, w0 = 0.5; end; w1 = w0 + 1.5;
        cellOut = Y.cls == 1 & Y.dC >= w0 & Y.dC <= w1; cellBtw = Y.cls == 3 & Y.dC >= w0 & Y.dC <= w1;
        if numel(unique(Y.key(Y.onC))) >= 15, refRow = Y.onC; else, refRow = Y.cls == 2; end
        [uk, ~, uid] = unique(Y.key); nU = numel(uk);
        pid = Y.pic * 10 + Y.bk; odd = mod(Y.pic, 2) == 1;
        % per-unit noise: residual variance of T - D around the unit x bin means
        [g, gU] = findgroups(uid, bin); gm = splitapply(@mean, Y.v, g); res = Y.v - gm(g);
        nbU = accumarray(gU, 1, [nU 1]);                         % number of occupied cells per unit
        sig2 = accumarray(uid, res .^ 2, [nU 1]) ./ max(accumarray(uid, 1, [nU 1]) - nbU, 1);
        sig2(~isfinite(sig2) | sig2 <= 0) = median(sig2(isfinite(sig2) & sig2 > 0));
        % reliable units from each half: on-T modulation in that half, t > 2 (unit's projections as samples)
        relIn = @(hs) reliable(Y, uid, nU, refRow & hs);
        relOdd = relIn(odd); relEven = relIn(~odd);
        Wb = zeros(nU, NB); for i = 1:NB, Wb(:, i) = accumarray(randi(nU, nU, 1), 1, [nU 1]); end
        for m = 1:NM
            % full-data estimate (M3/M4: average of the two cross-validated folds)
            if m == 4 || m == 5
                f1 = estimate(Y, uid, nU, bin, nb, refRow, cellOut, cellBtw, ~odd, relOdd, m, sig2, Wb, 8);
                f2 = estimate(Y, uid, nU, bin, nb, refRow, cellOut, cellBtw, odd, relEven, m, sig2, Wb, 8);
                prof = mean([f1.prof; f2.prof], 1, 'omitnan'); d = (f1.d + f2.d) / 2; db = (f1.db + f2.db) / 2; nu = (f1.nu + f2.nu) / 2;
                pOdd = f2.prof; pEven = f1.prof;                    % each from its own half, selected on the other
            else
                F = estimate(Y, uid, nU, bin, nb, refRow, cellOut, cellBtw, true(height(Y), 1), true(nU, 1), m, sig2, Wb);
                prof = F.prof; d = F.d; db = F.db; nu = F.nu;
                pOdd = estimate(Y, uid, nU, bin, nb, refRow, cellOut, cellBtw, odd, true(nU, 1), m, sig2, [], 8).prof;
                pEven = estimate(Y, uid, nU, bin, nb, refRow, cellOut, cellBtw, ~odd, true(nU, 1), m, sig2, [], 8).prof;
            end
            ok = isfinite(pOdd) & isfinite(pEven);
            if nnz(ok) >= 4, r = corr(pOdd(ok)', pEven(ok)'); REL(k, a, m) = 2 * r / (1 + r); end
            DIF(k, a, m, :) = [d, prctile(db, [2.5 97.5])]; NU(k, a, m) = nu; PROF{k, a, m} = prof;
        end
        fprintf(fid, '\n%s %s (%d units; outer vs between window %.1f-%.1f deg from T edge)\n', PNL{k}, AREAS{a}, nU, w0, w1);
        for m = 1:NM
            fprintf(fid, '   %-24s reliability %5.2f   outer - between %+6.1f%% [%+6.1f %+6.1f] (CI width %5.1f)   units %5.1f\n', MN{m}, REL(k, a, m), ...
                DIF(k, a, m, 1), DIF(k, a, m, 2), DIF(k, a, m, 3), DIF(k, a, m, 3) - DIF(k, a, m, 2), NU(k, a, m));
        end
        S_{k, a} = struct('xcat', xcat, 'segOf', segOf); %#ok<SAGROW>
    end
end
fclose(fid); type(fullfile(FIG, 'xs_denoise_stats.txt'));

%% ---------------- figure ----------------
W = 18.3; H = 13.5;
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 W H], 'Color', 'w');
MC = [0.15 0.15 0.15; 0.45 0.45 0.45; 0.20 0.45 0.75; 0.85 0.45 0.10; 0.55 0.25 0.65; 0.30 0.65 0.40; 0.85 0.20 0.35];
for k = 1:2
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.5 + (k - 1) * 4.6, 8.0, 3.9, 4.3]); hold(ax, 'on');
    for m = 1:NM, bar(ax, (1:3) + (m - 4) * 0.11, squeeze(REL(k, :, m)), 0.12, 'FaceColor', MC(m, :), 'EdgeColor', 'none'); end
    fmt(ax); set(ax, 'XTick', 1:3, 'XTickLabel', AREAS); ylim(ax, [-0.2 1]); xlim(ax, [0.4 3.6]);
    title(ax, ['split-half reliability, ' PNL{k}], 'FontSize', 8, 'FontWeight', 'normal'); if k == 1, ylabel(ax, 'r (odd vs even pictures)', 'FontSize', 7.5); end
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.5 + (k - 1) * 4.6, 1.2, 3.9, 5.2]); hold(ax, 'on');
    plot(ax, [0.4 3.6], [0 0], '-', 'Color', [0.8 0.8 0.8]);
    for m = 1:NM
        x = (1:3) + (m - 4) * 0.11; d = squeeze(DIF(k, :, m, :));
        for a = 1:3, plot(ax, [x(a) x(a)], d(a, 2:3), '-', 'Color', MC(m, :), 'LineWidth', 0.9); end
        plot(ax, x, d(:, 1), 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', MC(m, :), 'MarkerEdgeColor', 'w', 'LineWidth', 0.3);
    end
    fmt(ax); set(ax, 'XTick', 1:3, 'XTickLabel', AREAS); xlim(ax, [0.4 3.6]);
    title(ax, ['outer ' char(8722) ' between, ' PNL{k}], 'FontSize', 8, 'FontWeight', 'normal'); if k == 1, ylabel(ax, '% of on-T modulation (95% CI)', 'FontSize', 7.5); end
end
axl = axes(fig, 'Units', 'centimeters', 'Position', [10.9 8.0 7.2 4.3], 'Visible', 'off'); hold(axl, 'on'); xlim(axl, [0 1]); ylim(axl, [0 1]);
for m = 1:NM
    y = 0.95 - (m - 1) * 0.13; patch(axl, [0 0.06 0.06 0], y + [-0.04 -0.04 0.04 0.04], MC(m, :), 'EdgeColor', 'none');
    text(axl, 0.09, y, MN{m}, 'FontSize', 7);
end
% profiles: baseline vs the most reliable method, V1 and V4, grey and scene
best = 7;                                                      % recommended: noise-normalised units (keeps all units, stable estimates)
for k = 1:2
    for a = 1:2
        ax = axes(fig, 'Units', 'centimeters', 'Position', [10.9 + (a - 1) * 3.75, 4.3 - (k - 1) * 3.1, 3.4, 2.4]); hold(ax, 'on');
        Sx = S_{k, a}; xx = 1:numel(Sx.xcat);
        plot(ax, xx([1 end]), [0 0], '-', 'Color', [0.8 0.8 0.8]);
        for sgm = 1:4
            q = Sx.segOf == sgm;
            plot(ax, xx(q), PROF{k, a, 1}(q), '-', 'Color', MC(1, :), 'LineWidth', 0.9);
            plot(ax, xx(q), PROF{k, a, best}(q), '-', 'Color', MC(best, :), 'LineWidth', 1.3);
        end
        fmt(ax); ylim(ax, [-160 180]); set(ax, 'XTick', [], 'YTick', [-100 0 100]); xlim(ax, [0.5 numel(xx) + 0.5]);
        title(ax, sprintf('%s %s', AREAS{a}, PNL{k}), 'FontSize', 7, 'FontWeight', 'normal');
        if k == 2, xlabel(ax, ['outer | T | T' char(8594) 'D | D'], 'FontSize', 6.5); end
    end
end
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [10.9 6.9 7.2 0.8], 'EdgeColor', 'none', 'FontSize', 7, 'String', ...
    sprintf('profiles: baseline (black) vs recommended (%s)', MN{best}));
exportgraphics(fig, fullfile(FIG, 'xs_denoise.png'), 'Resolution', 250); close(fig);

%% ===================================================================
function [bin, nb, xcat, segOf] = make_bins(Y, a, XY, BWy, BWd, BWs, DMAX)
E = {0:BWy(a):XY(a), 0:BWd(a):DMAX, 0:BWs(a):1, 0:BWd(a):DMAX};
XS = {Y.dC, -Y.dC, Y.s, -Y.dM};
bin = zeros(height(Y), 1); off = 0; xcat = []; segOf = [];
for c = 1:4
    [~, ~, b] = histcounts(XS{c}, E{c}); s = Y.cls == c & b > 0;
    if c == 1, b = numel(E{c}) - b; end                              % outer: far -> near T (as plotted)
    bin(s) = off + b(s); n = numel(E{c}) - 1; off = off + n;
    xcat = [xcat, (E{c}(1:end - 1) + E{c}(2:end)) / 2]; segOf = [segOf, c * ones(1, n)]; %#ok<AGROW>
end
nb = off;
end

function ok = reliable(Y, uid, nU, sel)
% unit's on-T modulation in the given rows: mean > 0 and t > 2 over its projections
n = accumarray(uid(sel), 1, [nU 1]); m = accumarray(uid(sel), Y.v(sel), [nU 1]) ./ max(n, 1);
v2 = accumarray(uid(sel), Y.v(sel) .^ 2, [nU 1]) ./ max(n, 1); sd = sqrt(max(v2 - m .^ 2, 0) .* n ./ max(n - 1, 1));
t = m ./ (sd ./ sqrt(max(n, 1))); ok = n >= 3 & t > 2;
end

function F = estimate(Y, uid, nU, bin, nb, refRow, cellOut, cellBtw, rows, uok, m, sig2, Wb, minU)
if nargin < 14, minU = 15; end
% per unit x cell means and weights -> population mean (% of the reference); bootstrap over units
% method index: 1 baseline, 2 trial-weighted, 3 noise-weighted, 4 reliable units, 5 noise-wt + reliable, 6 trimmed mean, 7 noise-normalised
if m == 2, wr = double(Y.nTr); else, wr = ones(height(Y), 1); end
vv = Y.v; if m == 7, vv = Y.v ./ sqrt(sig2(uid)); end
nc = nb + 3;                                                     % bins, outer cell, between cell, reference cell
C = zeros(height(Y), 3); C(:, 1) = bin; C(cellOut, 2) = nb + 1; C(cellBtw, 3) = nb + 2;
rowsU = rows & uok(uid);
SW = zeros(nU, nc); SV = SW; N = SW;
for j = 1:4
    if j <= 3, s = rowsU & C(:, j) > 0; cc = C(s, j); else, s = rowsU & refRow; cc = nc * ones(nnz(s), 1); end
    idx = sub2ind([nU nc], uid(s), cc);
    SW = SW + reshape(accumarray(idx, wr(s), [nU * nc 1]), nU, nc);
    SV = SV + reshape(accumarray(idx, wr(s) .* vv(s), [nU * nc 1]), nU, nc);
    N = N + reshape(accumarray(idx, 1, [nU * nc 1]), nU, nc);
end
MU = SV ./ SW; MU(N == 0) = NaN;
switch m
    case 2, WU = SW;
    case {3, 5}, WU = N ./ sig2;
    otherwise, WU = double(N > 0);
end
WU(N == 0) = 0;
if m == 6
    pm = trimmean_cols(MU, 20);
else
    pm = sum(WU .* nz(MU), 1) ./ sum(WU, 1);
end
cnt = sum(N > 0, 1); pm(cnt < minU) = NaN;
ref = pm(end); F.prof = 100 * pm(1:nb) / ref; F.d = 100 * (pm(nb + 1) - pm(nb + 2)) / ref; F.nu = mean(cnt(nb + 1:nb + 2));
F.db = [];
if ~isempty(Wb)
    NBt = size(Wb, 2); F.db = nan(1, NBt);
    for i = 1:NBt
        wb = Wb(:, i);
        if m == 6
            rep = repelem((1:nU)', wb); M_ = MU(rep, :); pb = trimmean_cols(M_(:, [nb + 1 nb + 2 nc]), 20);
        else
            pb = sum(wb .* WU(:, [nb + 1 nb + 2 nc]) .* nz(MU(:, [nb + 1 nb + 2 nc])), 1) ./ sum(wb .* WU(:, [nb + 1 nb + 2 nc]), 1);
        end
        F.db(i) = 100 * (pb(1) - pb(2)) / pb(3);
    end
end
end

function x = nz(x), x(~isfinite(x)) = 0; end

function t = trimmean_cols(M, pct)
t = nan(1, size(M, 2));
for j = 1:size(M, 2), v = M(isfinite(M(:, j)), j); if numel(v) >= 5, t(j) = trimmean(v, pct); end, end
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5, 'TickLength', [0.02 0.02]);
end
