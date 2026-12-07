function G = en_gradient_N(varargin)
%EN_GRADIENT_N Does attentional modulation start near the junction and spread
% towards the end of the curve? Nilson lines, V1/V4.
%
% Each site x quartet sample gets its distance from the junction along its
% curve (Tall.T.along_GC, in stimulus widths). Samples are grouped in
% distance bins (equal counts) and three time courses are made per bin:
%   weight : sliding-average decoder weight of the sample's site (movie value)
%   tdq    : T - D of that site in that quartet, same 8-bin sliding window
%   tdq10  : T - D per 10-ms bin, 3-bin running mean (finer timing)
% Onset = half-rise time between the pre-stimulus level and the 300-500 ms
% level. Slope of onset on distance, bootstrap over sites.

p = inputParser;
p.addParameter('Monkey', 'N', @(x) any(strcmp(x, {'N', 'F'})));
p.addParameter('Hyper', 'insample', @(x) any(strcmp(x, {'insample', 'cv'})));
p.addParameter('NDistBins', 5, @(x) isnumeric(x) && isscalar(x));
p.addParameter('NBoot', 1000, @(x) isnumeric(x) && isscalar(x));
p.addParameter('Seed', 20261020, @(x) isnumeric(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

PP = en_paths(opt.Monkey);
outDir = PP.outDir;
S = load(fullfile(outDir, sprintf('en_timeresolved_%s_bin10_ma8_%s.mat', opt.Monkey, opt.Hyper)), 'EN');
EN = S.EN;
B = load(PP.baseFile, 'OUT');
BASE = B.OUT;
C = load(PP.cacheFile, 'binned', 'trialsAll', 'binWin');
rowOf = zeros(max(C.trialsAll), 1);
rowOf(C.trialsAll) = 1:numel(C.trialsAll);
binWin = C.binWin;
nBins = size(binWin, 1);
maWin = EN.maWin;
nMA = size(maWin, 1);
tMA = mean(maWin, 2);
t10 = mean(binWin, 2);

G = struct('hyper', opt.Hyper, 'tMA', tMA, 't10', t10, 'monkey', PP.name, 'areas', {PP.areas});
rng(opt.Seed, 'twister');
for area = PP.areas
    area = area{1}; %#ok<FXSET>
    D = BASE.(area);
    R = EN.(area);
    GG = en_geometry(opt.Monkey, area);
    Tall = GG.Tall;
    loc = D.siteIndexLocal(:);
    nS = numel(loc);

    % normalised responses (trial x site x bin), as in en_movie_compute_N
    rows = rowOf(D.trialIndex);
    base = double(D.baseline(loc))';
    scl = double(D.responseScale(loc))';
    Rn = (permute(double(C.binned(D.siteIndexGlobal(:), rows, :)), [2 1 3]) - base) ./ scl;
    role = D.canonicalSign .* D.classLabel;   % +1 target, -1 distractor, 0 unavailable

    % per site x quartet: distance from junction and T - D per 10-ms bin
    quartets = unique(D.quartet(:))';
    smp = struct('site', [], 'q', [], 'along', [], 'td', []);
    for q = quartets
        tr = D.quartet == q;
        members = quartetMembersOf(q);
        alongQ = nan(nS, numel(members));
        for m = 1:numel(members)
            Tq = Tall(members(m)).T;
            asg = string(Tq.assignment(loc));
            ok = (asg == "target" | asg == "distractor") & Tq.overlap(loc) == 0;
            a = double(Tq.along_GC(loc));
            a(~ok) = NaN;
            alongQ(:, m) = a;
        end
        along = mean(alongQ, 2, 'omitnan');
        rq = role(tr, :);
        isT = rq == 1;
        isD = rq == -1;
        use = sum(isT, 1)' >= 3 & sum(isD, 1)' >= 3 & isfinite(along);
        if ~any(use), continue; end
        Xq = Rn(tr, :, :);
        mT = squeeze(sum(Xq .* isT, 1) ./ sum(isT, 1));
        mD = squeeze(sum(Xq .* isD, 1) ./ sum(isD, 1));
        td = mT - mD;                              % site x bin
        s = find(use);
        smp.site = [smp.site; s];
        smp.q = [smp.q; repmat(q, numel(s), 1)];
        smp.along = [smp.along; along(s)];
        smp.td = [smp.td; td(s, :)];
    end
    nSmp = numel(smp.site);

    % sliding-window versions per sample
    tdMA = zeros(nSmp, nMA);
    for f = 1:nMA
        tdMA(:, f) = mean(smp.td(:, f:f + EN.maBins - 1), 2);
    end
    td10 = movmean(smp.td, 3, 2);
    wMA = R.maStd(smp.site, :);

    edges = quantile(smp.along, linspace(0, 1, opt.NDistBins + 1));
    edges(end) = edges(end) + eps;
    db = discretize(smp.along, edges);
    dCentre = accumarray(db, smp.along, [opt.NDistBins 1], @mean);

    measures = {'weight', wMA, tMA, maWin(:, 2) <= 0, maWin(:, 1) >= 300; ...
                'tdq', tdMA, tMA, maWin(:, 2) <= 0, maWin(:, 1) >= 300; ...
                'tdq10', td10, t10, binWin(:, 2) <= 0, binWin(:, 1) >= 300};
    A = struct('nSamples', nSmp, 'nSites', numel(unique(smp.site)), ...
        'edges', edges, 'dCentre', dCentre, 'along', smp.along, 'site', smp.site);
    % how much of the distance variation is within a site (across quartets)?
    [~, ~, si] = unique(smp.site);
    siteMean = accumarray(si, smp.along, [], @mean);
    A.fracVarWithinSite = sum((smp.along - siteMean(si)).^2) / sum((smp.along - mean(smp.along)).^2);
    A.medianSiteRange = median(accumarray(si, smp.along, [], @range));
    fprintf('  distance variance within site (across quartets): %.0f%%, median per-site range %.1f widths\n', ...
        100 * A.fracVarWithinSite, A.medianSiteRange);
    fprintf('\n%s: %d site x quartet samples, %d sites, along %.1f-%.1f widths\n', ...
        area, nSmp, A.nSites, min(smp.along), max(smp.along));
    for m = 1:size(measures, 1)
        [name, V, tt, pre, late] = measures{m, :};
        curves = binCurves(V, db, opt.NDistBins);
        t50 = arrayfun(@(k) halfRise(curves(k, :), tt, pre, late), 1:opt.NDistBins)';
        lateLvl = mean(curves(:, late), 2);
        slope = fitSlope(dCentre, t50);
        % bootstrap over sites
        sites = unique(smp.site);
        slopeB = nan(opt.NBoot, 1);
        t50B = nan(opt.NBoot, opt.NDistBins);
        for b = 1:opt.NBoot
            pick = sites(randi(numel(sites), numel(sites), 1));
            [~, ~, cnt] = unique(pick);
            w = accumarray(cnt, 1);
            [tf, ix] = ismember(smp.site, unique(pick));
            wS = zeros(nSmp, 1);
            wS(tf) = w(ix(tf));
            cB = binCurves(V, db, opt.NDistBins, wS);
            t50B(b, :) = arrayfun(@(k) halfRise(cB(k, :), tt, pre, late), 1:opt.NDistBins);
            slopeB(b) = fitSlope(dCentre, t50B(b, :)');
        end
        ci = prctile(slopeB, [2.5 97.5]);
        pPos = mean(slopeB <= 0);
        A.(name) = struct('curves', curves, 't', tt, 't50', t50, 't50CI', ...
            prctile(t50B, [2.5 97.5])', 'lateLevel', lateLvl, 'slope', slope, ...
            'slopeCI', ci, 'pSlopeNotPositive', pPos, 'slopeBoot', slopeB);
        fprintf('  %-6s t50 by distance bin [%s] ms | late level [%s] | slope %.2f ms/width [%.2f %.2f], P(slope<=0) %.3f\n', ...
            name, num2str(round(t50')), num2str(lateLvl', '%.3g '), slope, ci(1), ci(2), pPos);
    end
    G.(area) = A;
end

save(fullfile(outDir, sprintf('gradient_%s_%s.mat', opt.Monkey, opt.Hyper)), 'G', '-v7.3');
makeFigure(G, opt, fullfile(outDir, sprintf('gradient_%s_%s.png', opt.Monkey, opt.Hyper)));
end

function c = binCurves(V, db, nb, w)
if nargin < 4, w = ones(size(V, 1), 1); end
c = nan(nb, size(V, 2));
for k = 1:nb
    in = db == k & w > 0;
    c(k, :) = sum(V(in, :) .* w(in), 1) ./ sum(w(in));
end
end

function t = halfRise(y, tt, pre, late)
b = mean(y(pre));
l = mean(y(late));
t = NaN;
if ~(l > b), return; end
thr = b + 0.5 * (l - b);
above = y > thr;
run = 3;
for k = find(tt(:)' > 0 & above(:)')
    if k + run - 1 <= numel(y) && all(above(k:k + run - 1))
        if k > 1
            t = tt(k - 1) + (thr - y(k - 1)) / (y(k) - y(k - 1)) * (tt(k) - tt(k - 1));
        else
            t = tt(k);
        end
        return;
    end
end
end

function s = fitSlope(x, y)
ok = isfinite(y);
s = NaN;
if nnz(ok) >= 3
    c = polyfit(x(ok), y(ok), 1);
    s = c(1);
end
end

function m = quartetMembersOf(q)
block = floor((q - 1) / 2);
if mod(q, 2) == 1
    m = 8 * block + [1 2 5 6];
else
    m = 8 * block + [3 4 7 8];
end
end

function makeFigure(G, opt, outPng)
fig = figure('Color', 'w', 'Position', [40 40 700 * numel(G.areas) 900], 'Visible', 'off');
names = {'weight', 'tdq', 'tdq10'};
titles = {'decoder weight (80-ms avg)', 'T - D per site x quartet (80-ms avg)', 'T - D (10-ms bins, 30-ms smooth)'};
areas = G.areas;
for a = 1:numel(areas)
    A = G.(areas{a});
    cmap = parula(opt.NDistBins + 2);
    for m = 1:3
        M = A.(names{m});
        ax = subplot(3, 2 * numel(areas), (m - 1) * 2 * numel(areas) + (a - 1) * 2 + 1); hold(ax, 'on');
        for k = 1:opt.NDistBins
            y = M.curves(k, :);
            pre = M.t <= 0;
            late = M.t >= 340;
            yn = (y - mean(y(pre))) / (mean(y(late)) - mean(y(pre)));
            plot(ax, M.t, yn, 'Color', cmap(k, :), 'LineWidth', 1.3);
        end
        yline(ax, 0.5, ':', 'Color', [0.6 0.6 0.6]);
        xline(ax, 0, 'Color', [0.8 0.8 0.8]);
        xlim(ax, [-100 450]); ylim(ax, [-0.4 1.5]);
        title(ax, sprintf('%s: %s', areas{a}, titles{m}), 'FontSize', 9);
        if m == 3, xlabel(ax, 'Time (ms)'); end
        ylabel(ax, 'Normalised (pre 0, late 1)');
        if m == 1
            lg = arrayfun(@(k) sprintf('%.1f-%.1f w', A.edges(k), A.edges(k + 1)), ...
                1:opt.NDistBins, 'UniformOutput', false);
            legend(ax, lg, 'Location', 'northwest', 'Box', 'off', 'FontSize', 7);
        end
        set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 8);

        ax = subplot(3, 2 * numel(areas), (m - 1) * 2 * numel(areas) + (a - 1) * 2 + 2); hold(ax, 'on');
        errorbar(ax, A.dCentre, M.t50, M.t50 - M.t50CI(:, 1), M.t50CI(:, 2) - M.t50, ...
            'ko-', 'MarkerFaceColor', 'k', 'LineWidth', 1);
        ok = isfinite(M.t50);
        if nnz(ok) >= 2
            c = polyfit(A.dCentre(ok), M.t50(ok), 1);
            plot(ax, A.dCentre, polyval(c, A.dCentre), '-', 'Color', [0.85 0.2 0.2]);
        end
        title(ax, sprintf('slope %.1f ms/width [%.1f, %.1f]', M.slope, M.slopeCI), 'FontSize', 9);
        if m == 3, xlabel(ax, 'Distance from junction (stimulus widths)'); end
        ylabel(ax, 'Half-rise time (ms)');
        set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 8);
    end
end
sgtitle(fig, sprintf([G.monkey ' lines: does modulation start at the junction and spread outward? ' ...
    '(%s decoder; %d equal-count distance bins; 95%% CI = site bootstrap)'], G.hyper, opt.NDistBins), ...
    'FontSize', 11, 'FontWeight', 'bold');
print(fig, outPng, '-dpng', '-r130');
close(fig);
fprintf('Saved %s\n', outPng);
end
