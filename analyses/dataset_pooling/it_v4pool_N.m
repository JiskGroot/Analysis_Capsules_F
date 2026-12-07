%% it_v4pool_N.m
% Monkey N, dataset split used so far (code / Fig. 4): V4 = arrays 9-12,
% IT = arrays 13-16. How do the IT arrays compare with this V4 pool, from the
% IT array closest to V4 to the farthest?
% Every IT site is compared with the 5 V4 sites (arrays 9-12) whose RF
% centres are nearest to its own (location-matched, so foveal IT RFs are
% compared with foveal V4 RFs):
%   sizeRatio : log2(IT RF size / median size of those 5 V4 RFs)
%   overlap   : median Bhattacharyya coefficient with those 5 V4 RFs
%   respSim   : median ceiling-corrected correlation of the response profile
%               (8 shapes datasets, per-stimulus mean, window WIN, z-scored per
%               set; split-half reliability via odd/even trials) with those 5
% Baseline: each V4 site against the 5 nearest-RF V4 sites on the OTHER V4
% arrays (same rule, so "V4 vs V4" sets the ceiling).
% Cortical distance = photo distance (array widths, ~110 px) from each array
% to the nearest V4 array (9-12), from it_map_N.mat.
% Needs it_profile.mat, it_map_N.mat and the resp_N_<set>_hi.mat caches.
% Output: results/dataset_pooling/it_profile/it_v4pool_N_<WIN>.png/.pdf, it_v4pool_N_<WIN>.mat
%
% Inputs (workspace, optional): WIN ('early' 40-100 | 'late' 200-500), REL_TH (0.3), K (5)

if ~exist('WIN', 'var'), WIN = 'early'; end
if ~exist('REL_TH', 'var'), REL_TH = 0.3; end
if ~exist('K', 'var'), K = 5; end
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
FIG = fullfile(OUT, 'it_profile');
L = load(fullfile(FIG, 'it_profile.mat')); P = L.PROF.N;
MP = load(fullfile(FIG, 'it_map_N.mat')); POS = MP.POS;
img = imread(fullfile(FIG, 'N_array_map_photo.png'));
V4A = 9:12; ITA = 13:16; AW = 110;
SETS = {'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half', 'nat_9pos4', 'back_grid4', 'back_grid_half_NEW1'};
CV4 = [0.10 0.55 0.95]; CIT = [0.90 0.45 0.05];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');

%% cortical distance to the nearest V4 array
dist = zeros(16, 1); nearA = zeros(16, 1);
for a = ITA
    d = abs((POS(V4A, 1) - POS(a, 1)) + 1i * (POS(V4A, 2) - POS(a, 2))) / AW;
    [dist(a), j] = min(d); nearA(a) = V4A(j);
end
[~, o] = sort(dist(ITA)); ITO = ITA(o);

%% response profiles (cached)
cf = fullfile(FIG, sprintf('resp_profile_N_%s.mat', WIN));
if isfile(cf)
    load(cf, 'Cc', 'REL');
else
    hi = (513:1024)'; Xa = []; Xo = []; Xe = [];
    for k = 1:numel(SETS)
        R = load(fullfile(OUT, sprintf('resp_N_%s_hi.mat', SETS{k})), 'trialStim', 'Wearly', 'Wlate', 'Wbase', 'chans');
        assert(isequal(R.chans(:), hi));
        if strcmp(WIN, 'early'), W = double(R.Wearly) - double(R.Wbase); else, W = double(R.Wlate) - double(R.Wbase); end
        ts = R.trialStim(:); nS = max(ts); ordIn = zeros(size(ts)); cnt = zeros(nS, 1);
        for t = 1:numel(ts), cnt(ts(t)) = cnt(ts(t)) + 1; ordIn(t) = cnt(ts(t)); end
        keep = cnt(ts) >= 2; okS = find(cnt >= 2);
        mA = smean(W, ts, keep, nS); mO = smean(W, ts, keep & mod(ordIn, 2) == 1, nS); mE = smean(W, ts, keep & mod(ordIn, 2) == 0, nS);
        mA = mA(:, okS); mO = mO(:, okS); mE = mE(:, okS);
        mu = mean(mA, 2); sd = std(mA, 0, 2); sd(sd == 0) = NaN;
        Xa = [Xa, (mA - mu) ./ sd]; Xo = [Xo, (mO - mu) ./ sd]; Xe = [Xe, (mE - mu) ./ sd]; %#ok<AGROW>
    end
    rh = rowcorr(Xo, Xe); rel = 2 * rh ./ (1 + rh);
    REL = nan(1024, 1); REL(hi) = rel;
    Cc = nan(1024); Cc(hi, hi) = corr(Xa') ./ sqrt(max(rel, 0.01) * max(rel, 0.01)');
    save(cf, 'Cc', 'REL', 'SETS');
end
okR = REL >= REL_TH;

%% per-site, location-matched comparison with the V4 pool
v4rf = find(ismember(P.arr, V4A) & P.rfok);
sizeRatio = nan(1024, 1); overlap = nan(1024, 1); respSim = nan(1024, 1); srcArr = nan(1024, 1);
for i = find(ismember(P.arr, [V4A ITA]) & P.rfok)'
    pool = v4rf(P.arr(v4rf) ~= P.arr(i));                          % V4 sites on other arrays
    [~, o] = sort(abs(P.c(pool) - P.c(i))); nn = pool(o(1:K));
    sizeRatio(i) = log2(P.sz(i) / median(P.sz(nn)));
    s1 = P.sz(i) / 2; s2 = P.sz(nn) / 2; d = abs(P.c(i) - P.c(nn));
    overlap(i) = median(2 * s1 * s2 ./ (s1 ^ 2 + s2 .^ 2) .* exp(-d .^ 2 ./ (4 * (s1 ^ 2 + s2 .^ 2))));
    srcArr(i) = mode(P.arr(nn));
    if okR(i)
        nr = pool(okR(pool)); [~, o] = sort(abs(P.c(nr) - P.c(i))); nr = nr(o(1:min(K, end)));
        respSim(i) = median(Cc(i, nr));
    end
end

%% table + statistics
T = table();
for a = [V4A ITO]
    s = P.arr == a;
    T = [T; table(a, string(MP.REG{a}), dist(a), nearA(a), sum(s & P.rfok), median(P.sz(s & P.rfok)), median(abs(P.c(s & P.rfok))), ...
        2 ^ median(sizeRatio(s), 'omitnan'), median(overlap(s), 'omitnan'), sum(isfinite(respSim(s))), median(respSim(s), 'omitnan'), ...
        mode(srcArr(s)), 'VariableNames', {'array', 'sheet', 'distV4', 'nearestV4', 'nRF', 'rfSize', 'rfEcc', 'sizeX', 'overlap', ...
        'nResp', 'respSim', 'matchedV4arr'})]; %#ok<AGROW>
end
disp(T);
itS = ismember(P.arr, ITA); dS = dist(P.arr);
ST = struct();
for f = {'sizeRatio', 'overlap', 'respSim'}
    v = eval(f{1}); s = itS & isfinite(v);
    [r, p] = corr(dS(s), v(s), 'type', 'Spearman');
    v4 = ismember(P.arr, V4A) & isfinite(v); pv = ranksum(v(s), v(v4));
    ST.(f{1}) = [r p sum(s) pv];
    fprintf('%-9s IT sites vs distance rho %.2f (P %.2g, n %d); IT vs V4 ranksum P %.2g\n', f{1}, r, p, sum(s), pv);
end
save(fullfile(FIG, sprintf('it_v4pool_N_%s.mat', WIN)), 'T', 'ST', 'sizeRatio', 'overlap', 'respSim', 'srcArr', 'dist', 'nearA', 'REL_TH', 'K');

%% figure
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 18 15.5], 'Visible', 'off');
FS = 7; th = linspace(0, 2 * pi, 120);

% A: map, V4 pool outlined, arrows from each IT array to its nearest V4 array
ax = axes(fig, 'Units', 'centimeters', 'Position', [0.4 7.6 4.6 7.0]);
crop = img(60:1240, 470:1020, :); off = [469 59];
image(ax, crop); axis(ax, 'image', 'off'); hold(ax, 'on');
for a = V4A
    c = POS(a, :) - off; plot(ax, c(1) + 75 * cos(th), c(2) + 75 * sin(th), '-', 'Color', CV4, 'LineWidth', 2);
end
for a = ITA
    c1 = POS(a, :) - off; c2 = POS(nearA(a), :) - off;
    plot(ax, [c1(1) c2(1)], [c1(2) c2(2)], 'w-', 'LineWidth', 1.2);
    text(ax, c1(1) - 62, c1(2) + 30, sprintf('%.1f', dist(a)), 'Color', 'w', 'FontSize', 6.5, 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
end
title(ax, {'V4 pool = arrays 9-12 (blue rings)', 'white: distance to nearest V4 array'}, 'FontSize', FS, 'FontWeight', 'normal');
text(ax, -0.22, 1.07, 'A', 'Units', 'normalized', 'FontSize', 10, 'FontWeight', 'bold');

% B: RFs, V4 arrays (top row) and IT arrays by distance (bottom row), over the V4 pool
x0 = 5.6; y0 = 7.3; w = 2.85; h = 2.85; gx = 0.25; gy = 0.85; lim = 8;
ORDB = [V4A ITO];
for k = 1:8
    a = ORDB(k); r_ = floor((k - 1) / 4); c_ = mod(k - 1, 4);
    ax = axes(fig, 'Units', 'centimeters', 'Position', [x0 + c_ * (w + gx), y0 + (1 - r_) * (h + gy), w, h]); hold(ax, 'on');
    for i = v4rf'
        patch(ax, real(P.c(i)) + P.sz(i) / 2 * cos(th), imag(P.c(i)) + P.sz(i) / 2 * sin(th), CV4, 'FaceAlpha', 0.025, 'EdgeColor', 'none');
    end
    cc = CV4 * (a <= 12) + CIT * (a > 12);
    s = find(P.arr == a & P.rfok);
    for i = s', plot(ax, real(P.c(i)) + P.sz(i) / 2 * cos(th), imag(P.c(i)) + P.sz(i) / 2 * sin(th), 'Color', [cc 0.35], 'LineWidth', 0.4); end
    mc = median(real(P.c(s))) + 1i * median(imag(P.c(s))); ms = median(P.sz(s));
    plot(ax, real(mc) + ms / 2 * cos(th), imag(mc) + ms / 2 * sin(th), 'Color', cc * 0.75, 'LineWidth', 1.5);
    plot(ax, [-0.6 0.6], [0 0], 'k', [0 0], [-0.6 0.6], 'k', 'LineWidth', 0.8);
    plot(ax, [-7.2 -2.2], [-7.0 -7.0], 'k-', 'LineWidth', 1.5);           % 5 deg scale bar
    text(ax, -4.7, -6.3, '5°', 'FontSize', 6, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    set(ax, 'DataAspectRatio', [1 1 1], 'XLim', [-lim lim], 'YLim', [-lim lim], 'XTick', [], 'YTick', [], 'Box', 'on', ...
        'XColor', [0.6 0.6 0.6], 'YColor', [0.6 0.6 0.6]);
    if a <= 12, tt = sprintf('V4 pool: A%d', a); else, tt = sprintf('IT A%d  (%.1f from V4)', a, dist(a)); end
    title(ax, tt, 'FontSize', 6.5, 'FontWeight', 'normal', 'Color', cc * 0.8);
    if k == 1
        text(ax, -0.12, 1.30, 'B', 'Units', 'normalized', 'FontSize', 10, 'FontWeight', 'bold');
        text(ax, 0.12, 1.36, {'Top: the four arrays called V4 in the dataset. Bottom: IT arrays, nearest to farthest from V4.', ...
            'Thin = each channel''s THINGS RF; thick = median centre + size; shading = all V4-pool RFs; + = fixation'}, 'Units', 'normalized', 'FontSize', 6.5);
    end
end

% C-E: IT arrays by distance, with the V4 pool (V4 vs other V4 arrays) at x = 0
PAN = {'sizeRatio', {'RF size relative to V4 RFs', 'at the same location'}, 'IT RFs are larger than V4 at the same spot'; ...
       'overlap', {'RF overlap with V4 RFs', 'at the same location (BC)'}, 'RF overlap with local V4 drops'; ...
       'respSim', {'Response similarity to local V4', '(ceiling-corrected r)'}, 'Responses resemble local V4 less'};
rng(1);
for p = 1:3
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.4 + (p - 1) * 5.8, 1.2, 4.4, 4.6]); hold(ax, 'on');
    v = eval(PAN{p, 1});
    s = ismember(P.arr, V4A) & isfinite(v); y = v(s);
    scatter(ax, (rand(sum(s), 1) - 0.5) * 0.35, y, 5, CV4, 'filled', 'MarkerFaceAlpha', 0.25);
    ci = prctile(bootstrp(1000, @median, y), [2.5 97.5]);
    errorbar(ax, 0, median(y), median(y) - ci(1), ci(2) - median(y), 'k', 'LineWidth', 0.8, 'CapSize', 0);
    plot(ax, 0, median(y), 's', 'MarkerFaceColor', CV4, 'MarkerEdgeColor', 'k', 'MarkerSize', 6);
    text(ax, 0.25, median(y), 'V4', 'FontSize', 6, 'Color', CV4 * 0.8);
    med = nan(numel(ITO), 1);
    for k = 1:numel(ITO)
        a = ITO(k); s = P.arr == a & isfinite(v); if ~any(s), continue; end
        y = v(s); med(k) = median(y);
        scatter(ax, dist(a) + (rand(sum(s), 1) - 0.5) * 0.25, y, 5, CIT, 'filled', 'MarkerFaceAlpha', 0.3);
        ci = prctile(bootstrp(1000, @median, y), [2.5 97.5]);
        errorbar(ax, dist(a), median(y), median(y) - ci(1), ci(2) - median(y), 'k', 'LineWidth', 0.8, 'CapSize', 0);
        lab = sprintf('A%d', a); if sum(s) < 10, lab = sprintf('A%d (n=%d)', a, sum(s)); end
        text(ax, dist(a) + 0.15, median(y), lab, 'FontSize', 6);
    end
    plot(ax, dist(ITO), med, '-', 'Color', [CIT 0.6], 'LineWidth', 1);
    for k = 1:numel(ITO), plot(ax, dist(ITO(k)), med(k), 'o', 'MarkerFaceColor', CIT, 'MarkerEdgeColor', 'k', 'MarkerSize', 6); end
    if strcmp(PAN{p, 1}, 'sizeRatio')
        yline(ax, 0, ':', 'Color', [0.6 0.6 0.6]);
        set(ax, 'YLim', [-1.5 3.2], 'YTick', -1:3, 'YTickLabel', {'0.5×', '1×', '2×', '4×', '8×'});
    elseif strcmp(PAN{p, 1}, 'respSim')
        yline(ax, 0, '-', 'Color', [0.8 0.8 0.8]); ylim(ax, [-0.3 1.1]);
    else
        ylim(ax, [0 1.05]);
    end
    set(ax, 'FontSize', FS, 'TickDir', 'out', 'Box', 'off', 'XLim', [-0.5 4.6], 'XTick', 0:4);
    xlabel(ax, 'Distance to nearest V4 array (array widths)', 'FontSize', 7.5); ylabel(ax, PAN{p, 2}, 'FontSize', 7.5);
    title(ax, PAN{p, 3}, 'FontSize', 7.5, 'FontWeight', 'bold', 'Units', 'normalized', 'Position', [0.5 1.17 0]);
    r = ST.(PAN{p, 1});
    if strcmp(PAN{p, 1}, 'overlap'), sp = {0.04, 0.03, 'bottom', 'left'}; else, sp = {0.98, 1.0, 'top', 'right'}; end
    text(ax, sp{1}, sp{2}, sprintf('IT vs V4: P = %.1g\nIT sites vs distance \\rho = %.2f (P = %.1g)', r(4), r(1), r(2)), ...
        'Units', 'normalized', 'FontSize', 6, 'VerticalAlignment', sp{3}, 'HorizontalAlignment', sp{4}, 'Color', [0.35 0.35 0.35]);
    text(ax, -0.25, 1.12, char('C' + p - 1), 'Units', 'normalized', 'FontSize', 10, 'FontWeight', 'bold');
end
exportgraphics(fig, fullfile(FIG, sprintf('it_v4pool_N_%s.png', WIN)), 'Resolution', 300);
exportgraphics(fig, fullfile(FIG, sprintf('it_v4pool_N_%s.pdf', WIN)), 'ContentType', 'vector');
close(fig);

function m = smean(W, ts, sel, nS)
A = sparse(ts(sel), find(sel), 1, nS, numel(ts));
n = full(sum(A, 2)); m = (W * A') ./ max(n', 1); m(:, n == 0) = NaN;
end

function r = rowcorr(A, B)
ok = all(isfinite(A), 1) & all(isfinite(B), 1); A = A(:, ok); B = B(:, ok);
A = A - mean(A, 2); B = B - mean(B, 2);
r = sum(A .* B, 2) ./ sqrt(sum(A .^ 2, 2) .* sum(B .^ 2, 2));
end
