% coverage_along.m — can thick2 say anything about attentional modulation
% ALONG the capsule (junction -> tip) and how that differs between widths?
%
% For every area (V1 / V4 / IT) and width tier (1x / 2x / 3x) this script
%   1. takes every site x geometry where the RF centre lies on an arm (overlap
%      zone excluded), i.e. the RF projections over all stimulus presentations;
%   2. expresses the RF position in the arm frame: fraction of the arm from the
%      junction (0) to the tip (1), and in growth-cone units (distance / width);
%   3. counts responsive sites per 0.1-arm-fraction bin (coverage);
%   4. computes attended - distractor (A - D) per bin with a site bootstrap 95% CI
%      (day-balanced, colour-balanced within the geometry quartet [4g-3:4g]);
%   5. fits A - D vs arm fraction within each tier (pooled and within-site)
%      and the thin - thick slope difference, with site bootstrap CIs.
%
% Set MONKEY = 'N' (default) or 'F'. Outputs in results_thick[_F]/coverage_along/:
%   coverage_along_<M>.pdf/.png        main figure (rows a-e)
%   coverage_slopes_<M>.pdf/.png       slope forest plot
%   coverage_summary_<M>.txt           all numbers
%   coverage_along_<M>.mat             observation table + bootstrap results

if ~exist('MONKEY', 'var'), MONKEY = 'N'; end
root = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
addpath(fullfile(root, 'Analysis_Capsules-main'));
addpath(genpath(fullfile(root, 'Analysis_Capsules-main', 'core')));
addpath(genpath(fullfile(root, 'Analysis_Capsules-main', 'utils')));
if MONKEY == 'F', cfg = config_thick_F(); SNR_MIN = 0.1; else, cfg = config_thick(); SNR_MIN = 0.7; end
outDir = fullfile(cfg.resultsDir, 'coverage_along');
if ~exist(outDir, 'dir'), mkdir(outDir); end
MIN_SITES = 5;             % bins with fewer responsive sites are not estimated
NBOOT = 2000;
binEdges = 0:0.1:1;  nBin = numel(binEdges) - 1;  binCtr = binEdges(1:end-1) + 0.05;
win = [-150 0; 40 200; 150 250; 300 500];       % baseline, visual, early A-D, late A-D
winNames = {'150-250 ms', '300-500 ms'};
rng(1);

%% ---- stimuli, geometry, RFs ----
S   = load(fullfile(cfg.logsDir, cfg.tabFile), 'ALLCOORDS');  AC = S.ALLCOORDS;
m1  = matfile(fullfile(cfg.monkeyDir, cfg.normMUAFile));
m2  = matfile(fullfile(cfg.monkeyDir, cfg.trialsFile));  A = m2.ALLMAT;
rf  = load(cfg.rfFile);
xrf = rf.all_centrex(:);  yrf = rf.all_centrey(:);
W = 1024;  H = 768;  toPx = @(q) [q(1) + W/2, H/2 - q(2)];
chanArea = {cfg.chanV1(:), cfg.chanV4(:), cfg.chanIT(:)};  areaNames = {'V1', 'V4', 'IT'};
ppd = cfg.pixPerDeg;

nS = max(A(:, 1));  meta = zeros(nS, 8);
for k = 1:nS, r = A(find(A(:,1) == k, 1), :);  meta(k, :) = r(1:8); end
cone = meta(:, 3);  width = meta(:, 7);
nG = nS / 4;
P = struct();
for k = 1:nS
    c = AC.(sprintf('stim_%d', k));
    P(k).s = toPx(double(c.s(:)'));  P(k).tf = toPx(double(c.t_fig(:)'));  P(k).tb = toPx(double(c.t_back(:)'));
end
Larm = arrayfun(@(k) norm(P(k).tf - P(k).s), 1:nS)';

%% ---- day-balanced per-stimulus means, SNR, normalisation ----
days = unique(A(:, cfg.dayCol))';
MA = zeros(1024, nS, size(win, 1));  NW = zeros(1, nS);  VAR0 = zeros(1024, 1);  nV = 0;  NT = zeros(nS, 1);
for d = days
    [ma, msq, nt] = avg_byStim(m1, m2, win, 'days', d, 'dayCol', cfg.dayCol, 'expectedMaxStim', nS, 'verbose', false);
    has = nt(:)' > 0;  NT = NT + nt(:);
    MA(:, has, :) = MA(:, has, :) + ma(:, has, :);  NW(has) = NW(has) + 1;
    v0 = msq(:, has, 1) - ma(:, has, 1).^2;  VAR0 = VAR0 + mean(v0, 2, 'omitnan');  nV = nV + 1;
end
MA = MA ./ reshape(NW, 1, nS, 1);
base = mean(MA(:, :, 1), 2);  visR = mean(MA(:, :, 2), 2) - base;
snr = visR ./ sqrt(max(VAR0 / nV, eps));
Yn = (MA - base) ./ max(visR, eps);                 % 0 = baseline, 1 = visual response
respOK = snr >= SNR_MIN & visR > 0;

%% ---- observation table: site x geometry with the RF centre on an arm ----
O = struct('area', {}, 'ch', {}, 'tier', {}, 'frac', {}, 'perpN', {}, 'gc', {}, 'deg', {}, ...
           'shared', {}, 'resp', {}, 'tdE', {}, 'tdL', {}, 'nTr', {});
for ai = 1:3
    ch = chanArea{ai};
    p = [xrf(ch) + W/2, H/2 - yrf(ch)];
    for g = 1:nG
        ks = 4*g - 3 : 4*g;  k1 = ks(1);  w = width(k1);  s = P(k1).s;  L = Larm(k1);
        uT = (P(k1).tf - s) / L;  uD = (P(k1).tb - s) / L;
        nT = perp_toward(s, P(k1).tf, P(k1).tb);  nD = perp_toward(s, P(k1).tb, P(k1).tf);
        v = p - s;  aT = v * uT';  pT = v * nT';  aD = v * uD';  pD = v * nD';
        onT = seg_dist(aT, abs(pT), L) <= w/2;  onD = seg_dist(aD, abs(pD), L) <= w/2;
        for jj = find(xor(onT, onD) & ~isnan(p(:, 1)))'
            armIsFig = onT(jj);
            if armIsFig, al = aT(jj); pe = pT(jj); armEnd = P(k1).tf; else, al = aD(jj); pe = pD(jj); armEnd = P(k1).tb; end
            % within the quartet the site's arm is the target when it is that stimulus' fig arm
            isT = arrayfun(@(kq) norm(P(kq).tf - armEnd) < 1, ks);
            if nnz(isT) ~= 2, continue; end
            c = ch(jj);
            td = squeeze(mean(Yn(c, ks(isT), :), 2) - mean(Yn(c, ks(~isT), :), 2));
            O(end+1) = struct('area', ai, 'ch', c, 'tier', cone(k1), 'frac', al / L, 'perpN', pe / w, ...
                'gc', al / w, 'deg', al / ppd, 'shared', ~armIsFig, 'resp', respOK(c), ...
                'tdE', td(3), 'tdL', td(4), 'nTr', sum(NT(ks))); %#ok<SAGROW>
        end
    end
end
T = struct2table(O);
T.bin = min(max(floor(T.frac / 0.1) + 1, 1), nBin);   % cap ends (RF on the round cap) into the end bins
LW = arrayfun(@(c) median(Larm(cone == c) ./ width(cone == c)), 1:3);    % L/w per tier (16 / 8 / 5.3)

%% ---- coverage, bin means, slopes with site bootstrap ----
R = struct();
for ai = 1:3
    Ta = T(T.area == ai & T.resp, :);
    sites = unique(Ta.ch);  nSite = numel(sites);
    [~, sIdx] = ismember(Ta.ch, sites);
    obsOf = accumarray(sIdx, (1:height(Ta))', [nSite 1], @(x) {x});
    R(ai).nSitesBin = zeros(3, nBin);  R(ai).nObsBin = zeros(3, nBin);  R(ai).nTrBin = zeros(3, nBin);
    R(ai).nSitesAllBin = zeros(3, nBin);
    Tall = T(T.area == ai, :);
    for c = 1:3
        for b = 1:nBin
            q = Ta.tier == c & Ta.bin == b;
            R(ai).nSitesBin(c, b) = numel(unique(Ta.ch(q)));  R(ai).nObsBin(c, b) = nnz(q);  R(ai).nTrBin(c, b) = sum(Ta.nTr(q));
            R(ai).nSitesAllBin(c, b) = numel(unique(Tall.ch(Tall.tier == c & Tall.bin == b)));
        end
    end
    stat = @(tb) bin_and_slope(tb, nBin, MIN_SITES);
    R(ai).est = stat(Ta);
    bs = cell(NBOOT, 1);
    for ib = 1:NBOOT
        pick = obsOf(randi(nSite, nSite, 1));
        tb = Ta(vertcat(pick{:}), :);
        % resampled copies of a site count as separate sites for the within-site slope
        rep = repelem((1:nSite)', cellfun(@numel, pick));
        tb.ch = rep;
        bs{ib} = stat(tb);
    end
    R(ai).ci = boot_ci(bs, R(ai).est);
    R(ai).nSite = nSite;  R(ai).T = Ta;
end

%% ---- summary text ----
fid = fopen(fullfile(outDir, sprintf('coverage_summary_%s.txt', MONKEY)), 'w');
pr = @(varargin) dual_print(fid, varargin{:});
pr('Monkey %s thick2: coverage of the capsule by RF centres and A-D along the arm\n', MONKEY);
pr('Responsive: SNR >= %.2f; bins of 0.1 arm fraction; a bin is estimated if >= %d responsive sites; %d site bootstrap resamples\n', SNR_MIN, MIN_SITES, NBOOT);
pr('L/w per tier: %.1f / %.1f / %.1f\n\n', LW);
for ai = 1:3
    Ta = R(ai).T;  Tall = T(T.area == ai, :);
    pr('=== %s: %d responsive sites (%d site x geometry obs); all RF sites on an arm: %d ===\n', areaNames{ai}, R(ai).nSite, height(Ta), numel(unique(Tall.ch)));
    for c = 1:3
        q = Ta.tier == c;  qa = Tall.tier == c;
        cov = R(ai).nSitesBin(c, :) >= MIN_SITES;
        pr('%dx: arm fraction 5/50/95 pct = %.2f / %.2f / %.2f (all on-arm RFs) | GC 5/95 = %.1f-%.1f of 0-%.1f | deg 5/95 = %.1f-%.1f\n', c, ...
            prctile(Tall.frac(qa), [5 50 95]), prctile(Tall.gc(qa), [5 95]), LW(c), prctile(Tall.deg(qa), [5 95]));
        pr('    responsive sites per bin: %s  -> %d of %d bins estimable (%.0f%% of arm)\n', mat2str(R(ai).nSitesBin(c, :)), nnz(cov), nBin, 100 * nnz(cov) / nBin);
        pr('    first-30%%-of-arm bins (junction side): %d sites; last-30%% (tip side): %d sites (unique)\n', ...
            numel(unique(Ta.ch(q & Ta.bin <= 3))), numel(unique(Ta.ch(q & Ta.bin >= 8))));
        for wi = 1:2
            pr('    %s slope A-D per arm length: pooled %+.3f [%+.3f, %+.3f], within-site %+.3f [%+.3f, %+.3f] (%d sites with >=2 positions)\n', winNames{wi}, ...
                R(ai).est.slope(wi, c), R(ai).ci.slope(wi, c, :), R(ai).est.slopeW(wi, c), R(ai).ci.slopeW(wi, c, :), R(ai).est.nW(c));
        end
    end
    for wi = 1:2
        pr('    %s thin - thick slope difference: pooled %+.3f [%+.3f, %+.3f], within-site %+.3f [%+.3f, %+.3f]\n', winNames{wi}, ...
            R(ai).est.dslope(wi), R(ai).ci.dslope(wi, :), R(ai).est.dslopeW(wi), R(ai).ci.dslopeW(wi, :));
    end
    gcR = arrayfun(@(c) prctile(Tall.gc(Tall.tier == c), [5 95]), 1:3, 'UniformOutput', false);
    pr('    GC overlap (5-95 pct) thin vs thick: %s; thin vs 2x: %s; 2x vs thick: %s\n\n', ...
        ovl_str(gcR{1}, gcR{3}), ovl_str(gcR{1}, gcR{2}), ovl_str(gcR{2}, gcR{3}));
end
fclose(fid);
save(fullfile(outDir, sprintf('coverage_along_%s.mat', MONKEY)), 'T', 'R', 'LW', 'binEdges', 'SNR_MIN', 'MIN_SITES', '-v7.3');

%% ================= Figure 1: coverage + A-D along the arm =================
tierCol = [184 184 184; 102 102 102; 13 13 13] / 255;          % project tier colours thin / medium / thick
ink = [0.15 0.15 0.15];  muted = [0.45 0.45 0.45];
fs = 7;
set(groot, 'defaultAxesFontName', 'Arial', 'defaultTextFontName', 'Arial');
f1 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 1 18.3 23.5]);
tl = tiledlayout(f1, 5, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
yOff = [0.62 0.36 0.0];              % vertical placement of the 1x / 2x / 3x arm (true L/w aspect)
for ai = 1:3
    Tall = T(T.area == ai, :);
    % ---- a: straightened arms with every on-arm RF centre ----
    ax = nexttile(tl, ai);  hold(ax, 'on');  axis(ax, 'equal');
    for c = 1:3
        wd = 1 / LW(c);
        [xx, yy] = caps_poly([0 yOff(c)], [1 yOff(c)], wd);
        patch(ax, xx, yy, [1 1 1], 'EdgeColor', [0.55 0.55 0.55], 'LineWidth', 0.5);
        q = Tall.tier == c;
        scatter(ax, Tall.frac(q), yOff(c) + Tall.perpN(q) * wd, 3, tierCol(c, :), 'filled', 'MarkerFaceAlpha', 0.45);
        plot(ax, 0, yOff(c), 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', [0.98 0.85 0.1], 'MarkerEdgeColor', ink, 'LineWidth', 0.4);
        text(ax, 1.06 + wd/2, yOff(c), sprintf('%dx  n=%d', c, nnz(q)), 'FontSize', fs - 1, 'Color', ink, 'VerticalAlignment', 'middle');
    end
    xline(ax, [0.3 0.7], ':', 'Color', muted, 'LineWidth', 0.5);
    xlim(ax, [-0.12 1.42]);  ylim(ax, [-0.17 0.72]);
    set(ax, 'XTick', [0 0.5 1], 'XTickLabel', {'junction', '0.5', 'tip'}, 'YTick', [], 'YColor', 'none', 'FontSize', fs, 'TickDir', 'out', 'Box', 'off');
    title(ax, sprintf('%s: RF centres on an arm', areaNames{ai}), 'FontSize', fs + 1, 'FontWeight', 'normal');

    % ---- b: responsive sites per arm bin ----
    ax = nexttile(tl, 3 + ai);  hold(ax, 'on');
    N = R(ai).nSitesBin;
    imagesc(ax, binCtr, 1:3, min(N, 40));
    colormap(ax, [linspace(1, 0.03, 64)', linspace(1, 0.19, 64)', linspace(1, 0.42, 64)']);  clim(ax, [0 40]);   % sequential blue = count
    for c = 1:3
        for b = 1:nBin
            if N(c, b) >= 25, tc = [1 1 1]; else, tc = ink; end
            if N(c, b) < MIN_SITES, tc = [0.75 0.2 0.1]; end
            text(ax, binCtr(b), c, sprintf('%d', N(c, b)), 'HorizontalAlignment', 'center', 'FontSize', fs - 1, 'Color', tc);
        end
    end
    set(ax, 'YDir', 'reverse', 'YTick', 1:3, 'YTickLabel', {'1x', '2x', '3x'}, 'XTick', 0:0.2:1, 'FontSize', fs, 'TickDir', 'out', 'Layer', 'top');
    xlim(ax, [0 1]);  ylim(ax, [0.5 3.5]);
    xlabel(ax, 'position along arm (junction \rightarrow tip)');
    title(ax, sprintf('responsive sites per bin (red < %d)', MIN_SITES), 'FontSize', fs, 'FontWeight', 'normal');

    % ---- c: distance from junction in growth-cone units ----
    ax = nexttile(tl, 6 + ai);  hold(ax, 'on');
    for c = 1:3
        q = Tall.tier == c;
        histogram(ax, Tall.gc(q), 0:0.5:17, 'Normalization', 'probability', 'DisplayStyle', 'stairs', 'EdgeColor', tierCol(c, :), 'LineWidth', 1.2);
    end
    yl = ylim(ax);  yb = -yl(2) * [0.10 0.19 0.28];
    for c = 1:3
        plot(ax, [0 LW(c)], yb(c) * [1 1], '-', 'Color', [tierCol(c, :) 0.35], 'LineWidth', 2.5);
        pc = prctile(Tall.gc(Tall.tier == c), [5 95]);
        plot(ax, pc, yb(c) * [1 1], '-', 'Color', tierCol(c, :), 'LineWidth', 2.5);
    end
    ylim(ax, [yb(3) * 1.25, yl(2)]);  xlim(ax, [0 17]);
    set(ax, 'FontSize', fs, 'TickDir', 'out', 'Box', 'off', 'YTick', 0:0.1:1);
    xlabel(ax, 'distance from junction (px / width)');
    if ai == 1, ylabel(ax, 'fraction of RFs'); end
    title(ax, 'growth-cone distance (bars: arm vs 5-95% of RFs)', 'FontSize', fs, 'FontWeight', 'normal');
    if ai == 3, legend(ax, {'1x', '2x', '3x'}, 'Box', 'off', 'FontSize', fs - 1, 'Location', 'northeast'); end

    % ---- d / e: A - D along the arm ----
    for wi = 1:2
        ax = nexttile(tl, 9 + 3 * (wi - 1) + ai);  hold(ax, 'on');
        for c = 1:3
            mu = R(ai).est.binMean(wi, c, :);  lo = R(ai).ci.binMean(wi, c, :, 1);  hi = R(ai).ci.binMean(wi, c, :, 2);
            mu = mu(:)';  lo = lo(:)';  hi = hi(:)';  ok = ~isnan(mu);
            xo = binCtr + (c - 2) * 0.012;
            for b = find(ok), plot(ax, xo([b b]), [lo(b) hi(b)], '-', 'Color', tierCol(c, :), 'LineWidth', 0.8); end
            plot(ax, xo(ok), mu(ok), '-o', 'Color', tierCol(c, :), 'MarkerFaceColor', tierCol(c, :), 'MarkerEdgeColor', 'w', 'MarkerSize', 3.5, 'LineWidth', 1);
        end
        yline(ax, 0, '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5);
        xlim(ax, [0 1]);  set(ax, 'XTick', 0:0.2:1, 'FontSize', fs, 'TickDir', 'out', 'Box', 'off');
        if ai == 1, ylabel(ax, sprintf('A - D, %s (norm.)', winNames{wi})); end
        if wi == 2, xlabel(ax, 'position along arm (junction \rightarrow tip)'); end
        title(ax, sprintf('A - D %s (95%% CI, sites)', winNames{wi}), 'FontSize', fs, 'FontWeight', 'normal');
    end
end
lbl = 'abcde';
for r = 1:5
    ax = nexttile(tl, 3 * (r - 1) + 1);
    text(ax, -0.2, 1.12, lbl(r), 'Units', 'normalized', 'FontSize', 9, 'FontWeight', 'bold');
end
save_fig(f1, fullfile(outDir, sprintf('coverage_along_%s', MONKEY)), [18.3 23.5]);

%% ================= Figure 2: slope forest plot =================
f2 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18.3 7]);
tl2 = tiledlayout(f2, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for ai = 1:3
    ax = nexttile(tl2);  hold(ax, 'on');
    yy = 0;  ytl = {};  yt = [];
    for wi = 1:2
        for c = 1:3
            yy = yy + 1;
            e = R(ai).est.slopeW(wi, c);  ci = squeeze(R(ai).ci.slopeW(wi, c, :));
            plot(ax, ci, [yy yy], '-', 'Color', tierCol(c, :), 'LineWidth', 1.2);
            plot(ax, e, yy, 'o', 'MarkerFaceColor', tierCol(c, :), 'MarkerEdgeColor', 'w', 'MarkerSize', 5);
            e = R(ai).est.slope(wi, c);  ci = squeeze(R(ai).ci.slope(wi, c, :));
            plot(ax, ci, [yy yy] + 0.3, '-', 'Color', [tierCol(c, :) 0.5], 'LineWidth', 0.8);
            plot(ax, e, yy + 0.3, 'o', 'MarkerEdgeColor', tierCol(c, :), 'MarkerFaceColor', 'w', 'MarkerSize', 4);
            ytl{end+1} = sprintf('%dx, %s', c, winNames{wi}); yt(end+1) = yy + 0.15; %#ok<SAGROW>
        end
        yy = yy + 1;
        e = R(ai).est.dslopeW(wi);  ci = R(ai).ci.dslopeW(wi, :);
        plot(ax, ci, [yy yy], '-', 'Color', ink, 'LineWidth', 1.2);
        plot(ax, e, yy, 'd', 'MarkerFaceColor', ink, 'MarkerEdgeColor', 'w', 'MarkerSize', 5);
        ytl{end+1} = sprintf('1x - 3x, %s', winNames{wi}); yt(end+1) = yy; %#ok<SAGROW>
        yy = yy + 0.8;
    end
    xline(ax, 0, '-', 'Color', [0.7 0.7 0.7]);
    set(ax, 'YDir', 'reverse', 'YTick', yt, 'YTickLabel', ytl, 'FontSize', fs, 'TickDir', 'out', 'Box', 'off');
    if ai > 1, set(ax, 'YTickLabel', []); end
    ylim(ax, [0.3 yy]);
    title(ax, sprintf('%s (%d sites)', areaNames{ai}, R(ai).nSite), 'FontSize', fs + 1, 'FontWeight', 'normal');
end
xlabel(tl2, 'A - D change from junction to tip (slope per arm length; data span ~0.3-0.7 of the arm)', 'FontSize', fs);
title(tl2, sprintf('Monkey %s: A - D vs position within each width (filled = within-site, open = pooled; 95%% site-bootstrap CI)', MONKEY), 'FontSize', fs + 1);
save_fig(f2, fullfile(outDir, sprintf('coverage_slopes_%s', MONKEY)), [18.3 7]);
disp('done');

%% ================= helpers =================
function dual_print(fid, varargin)
fprintf(varargin{:});  fprintf(fid, varargin{:});
end

function st = bin_and_slope(tb, nBin, minSites)
% per window (early, late) x tier: bin means, pooled and within-site slopes
tdAll = [tb.tdE, tb.tdL];
st.binMean = nan(2, 3, nBin);  st.slope = nan(2, 3);  st.slopeW = nan(2, 3);  st.nW = zeros(1, 3);
for c = 1:3
    q = tb.tier == c;
    for b = 1:nBin
        qb = q & tb.bin == b;
        if numel(unique(tb.ch(qb))) >= minSites, st.binMean(:, c, b) = mean(tdAll(qb, :), 1)'; end
    end
    x = tb.frac(q);  [~, ~, g] = unique(tb.ch(q));
    mx = accumarray(g, x, [], @mean);  xc = x - mx(g);
    okg = accumarray(g, xc, [], @(v) any(abs(v) > 1e-9));  ok = okg(g) > 0;
    st.nW(c) = numel(unique(g(ok)));
    for wi = 1:2
        y = tdAll(q, wi);
        if numel(x) > 2, pf = polyfit(x, y, 1);  st.slope(wi, c) = pf(1); end
        my = accumarray(g, y, [], @mean);  yc = y - my(g);
        if any(ok), st.slopeW(wi, c) = sum(xc(ok) .* yc(ok)) / sum(xc(ok).^2); end
    end
end
st.dslope = st.slope(:, 1) - st.slope(:, 3);  st.dslopeW = st.slopeW(:, 1) - st.slopeW(:, 3);
end

function ci = boot_ci(bs, est)
f = fieldnames(est);
for i = 1:numel(f)
    if strcmp(f{i}, 'nW'), continue; end
    v = cellfun(@(s) s.(f{i}), bs, 'UniformOutput', false);
    if iscolumn(est.(f{i})), d = 2; else, d = ndims(est.(f{i})) + 1; end
    X = cat(d, v{:});
    ci.(f{i}) = cat(d, prctile(X, 2.5, d), prctile(X, 97.5, d));
end
end

function s = ovl_str(a, b)
o = min(a(2), b(2)) - max(a(1), b(1));
if o <= 0, s = sprintf('none (%.1f-%.1f vs %.1f-%.1f)', a, b); else, s = sprintf('%.1f GC units (%.1f-%.1f vs %.1f-%.1f)', o, a, b); end
end

function d = seg_dist(a, p, L)
d = p;  before = a < 0;  after = a > L;
d(before) = hypot(a(before), p(before));  d(after) = hypot(a(after) - L, p(after));
end
function n = perp_toward(s, t, o)
u = (t - s) / norm(t - s);  w = o - s;  wp = w - dot(w, u) * u;  n = wp / norm(wp);
end
function [xx, yy] = caps_poly(p1, p2, w)
r = w/2;  u = (p2 - p1) / norm(p2 - p1);  ang = atan2(u(2), u(1));
th1 = linspace(ang + pi/2, ang + 3*pi/2, 30);  th2 = linspace(ang - pi/2, ang + pi/2, 30);
xx = [p1(1) + r * cos(th1), p2(1) + r * cos(th2)];  yy = [p1(2) + r * sin(th1), p2(2) + r * sin(th2)];
end
function save_fig(f, base, sz)
f.PaperUnits = 'centimeters';  f.PaperSize = sz;  f.PaperPosition = [0 0 sz];
print(f, [base '.pdf'], '-dpdf', '-vector');
print(f, [base '.png'], '-dpng', '-r200');
end
