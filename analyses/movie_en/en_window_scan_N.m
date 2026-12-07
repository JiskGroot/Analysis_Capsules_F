function W = en_window_scan_N(varargin)
%EN_WINDOW_SCAN_N Which sliding-average window shows the near-to-far onset
% gradient best? Nilson lines, V1/V4, in-sample decoder (or 'cv').
%
% For each window length L (in 10-ms bins), per site x quartet sample:
%   tdq     : T - D of the site in that quartet, averaged over L bins
%   contrib : raw decoder weight (averaged over L bins) x tdq = the site's
%             share of the target-minus-distractor decoder score there
% Samples are split by distance from the junction:
%   near (< NearMax widths) vs far (> FarMin widths): half-rise onsets and
%   their difference (far - near), site-bootstrap CI;
%   visibility = max over time of (normalised near - normalised far) divided
%   by its pre-stimulus SD (what one would see as a front in a frame);
%   slope of onset on distance over NDistBins equal-count bins.

p = inputParser;
p.addParameter('Monkey', 'N', @(x) any(strcmp(x, {'N', 'F'})));
p.addParameter('Hyper', 'insample', @(x) any(strcmp(x, {'insample', 'cv'})));
p.addParameter('Lengths', [1 2 4 6 8 12 16], @isnumeric);
p.addParameter('NearMax', 4, @isnumeric);
p.addParameter('FarMin', 6, @isnumeric);
p.addParameter('NDistBins', 5, @isnumeric);
p.addParameter('NBoot', 300, @isnumeric);
p.addParameter('Seed', 20261020, @isnumeric);
p.parse(varargin{:});
opt = p.Results;

PP = en_paths(opt.Monkey);
outDir = PP.outDir;
S = load(fullfile(outDir, sprintf('en_timeresolved_%s_bin10_ma8_%s.mat', opt.Monkey, opt.Hyper)), 'EN');
EN = S.EN;
binWin = EN.binWin;
nBins = size(binWin, 1);
rng(opt.Seed, 'twister');

W = struct('hyper', opt.Hyper, 'lengths', opt.Lengths, 'opt', opt, 'monkey', PP.name, 'areas', {PP.areas});
for area = PP.areas
    area = area{1}; %#ok<FXSET>
    Q = en_tdq_N(area, opt.Monkey);
    R = EN.(area);
    assert(isequal(Q.siteIndexLocal, R.siteIndexLocal), 'Site order mismatch.');
    [si, qi] = find(isfinite(Q.along));
    lin = sub2ind(size(Q.along), si, qi);
    along = Q.along(lin);
    td = reshape(Q.td, [], nBins);
    td = td(lin, :);
    ok = all(isfinite(td), 2);
    si = si(ok); along = along(ok); td = td(ok, :);
    nSmp = numel(si);
    distEdges = quantile(along, linspace(0, 1, opt.NDistBins + 1));
    distEdges(end) = distEdges(end) + eps;
    db = discretize(along, distEdges);
    dCentre = accumarray(db, along, [opt.NDistBins 1], @mean);
    grp = zeros(nSmp, 1);
    grp(along < opt.NearMax) = 1;
    grp(along > opt.FarMin) = 2;
    sites = unique(si);
    fprintf('\n%s: %d samples (%d near, %d far), %d sites\n', area, nSmp, ...
        nnz(grp == 1), nnz(grp == 2), numel(sites));

    for measure = {'tdq', 'contrib'}
        measure = measure{1}; %#ok<FXSET>
        res = struct('L', [], 'ms', [], 'dOnset', [], 'dOnsetCI', [], 'tNear', [], ...
            'tFar', [], 'visibility', [], 'visTime', [], 'slope', [], 'slopeCI', []);
        for L = opt.Lengths
            nF = nBins - L + 1;
            win = [binWin(1:nF, 1), binWin(L:nBins, 2)];
            tt = mean(win, 2);
            pre = win(:, 2) <= 0;
            late = win(:, 1) >= 300;
            V = slide(td, L);
            if strcmp(measure, 'contrib')
                V = slide(R.Braw, L);
                V = V(si, :) .* slide(td, L);
            end
            [m] = metrics(V, ones(nSmp, 1));
            dB = nan(opt.NBoot, 1);
            sB = nan(opt.NBoot, 1);
            for b = 1:opt.NBoot
                pick = sites(randi(numel(sites), numel(sites), 1));
                cnt = accumarray(pick, 1, [max(sites) 1]);
                mb = metrics(V, cnt(si));
                dB(b) = mb.dOnset;
                sB(b) = mb.slope;
            end
            res.L(end + 1, 1) = L;
            res.ms(end + 1, 1) = L * EN.binMs;
            res.dOnset(end + 1, 1) = m.dOnset;
            res.dOnsetCI(end + 1, :) = prctile(dB, [2.5 97.5]);
            res.tNear(end + 1, 1) = m.tNear;
            res.tFar(end + 1, 1) = m.tFar;
            res.visibility(end + 1, 1) = m.vis;
            res.visTime(end + 1, 1) = m.visTime;
            res.slope(end + 1, 1) = m.slope;
            res.slopeCI(end + 1, :) = prctile(sB, [2.5 97.5]);
            fprintf(['  %-7s %3d ms: onset near %5.0f far %5.0f, far-near %5.0f [%4.0f %4.0f] ms | ' ...
                'visibility %5.1f at %4.0f ms | slope %5.1f [%5.1f %5.1f] ms/width\n'], ...
                measure, L * EN.binMs, m.tNear, m.tFar, m.dOnset, res.dOnsetCI(end, :), ...
                m.vis, m.visTime, m.slope, res.slopeCI(end, :));
        end
        W.(area).(measure) = res;
    end
end

save(fullfile(outDir, sprintf('window_scan_%s_%s.mat', opt.Monkey, opt.Hyper)), 'W');
makeFigure(W, fullfile(outDir, sprintf('window_scan_%s_%s.png', opt.Monkey, opt.Hyper)));

    function m = metrics(V, w)
        cN = wmean(V, w .* (grp == 1));
        cF = wmean(V, w .* (grp == 2));
        m.tNear = halfRise(cN, tt, pre, late);
        m.tFar = halfRise(cF, tt, pre, late);
        m.dOnset = m.tFar - m.tNear;
        nN = (cN - mean(cN(pre))) / (mean(cN(late)) - mean(cN(pre)));
        nFar = (cF - mean(cF(pre))) / (mean(cF(late)) - mean(cF(pre)));
        dd = nN - nFar;
        sd = std(dd(pre));
        post = tt > 0 & tt < 400;
        [mx, ix] = max(dd(post) / sd);
        tp = tt(post);
        m.vis = mx;
        m.visTime = tp(ix);
        t50 = nan(opt.NDistBins, 1);
        for k = 1:opt.NDistBins
            t50(k) = halfRise(wmean(V, w .* (db == k)), tt, pre, late);
        end
        okk = isfinite(t50);
        m.slope = NaN;
        if nnz(okk) >= 3
            c = polyfit(dCentre(okk), t50(okk), 1);
            m.slope = c(1);
        end
    end
end

function M = slide(X, L)
nF = size(X, 2) - L + 1;
M = zeros(size(X, 1), nF);
for f = 1:nF
    M(:, f) = mean(X(:, f:f + L - 1), 2);
end
end

function c = wmean(V, w)
c = (w' * V) / sum(w);
end

function t = halfRise(y, tt, pre, late)
b = mean(y(pre));
l = mean(y(late));
t = NaN;
if ~(l > b), return; end
thr = b + 0.5 * (l - b);
above = y > thr;
for k = find(tt(:)' > 0 & above(:)')
    if k + 2 <= numel(y) && all(above(k:k + 2))
        if k > 1
            t = tt(k - 1) + (thr - y(k - 1)) / (y(k) - y(k - 1)) * (tt(k) - tt(k - 1));
        else
            t = tt(k);
        end
        return;
    end
end
end

function makeFigure(W, outPng)
fig = figure('Color', 'w', 'Position', [40 40 1300 330 * numel(W.areas)], 'Visible', 'off');
areas = W.areas;
nA = numel(areas);
col = struct('tdq', [0.2 0.2 0.2], 'contrib', [0.85 0.25 0.1]);
for a = 1:nA
    for m = {'tdq', 'contrib'}
        r = W.(areas{a}).(m{1});
        ax = subplot(nA, 3, (a - 1) * 3 + 1); hold(ax, 'on');
        errorbar(ax, r.ms, r.dOnset, r.dOnset - r.dOnsetCI(:, 1), r.dOnsetCI(:, 2) - r.dOnset, ...
            'o-', 'Color', col.(m{1}), 'MarkerFaceColor', col.(m{1}), 'LineWidth', 1.2);
        ylabel(ax, 'Onset far - near (ms)');
        title(ax, sprintf('%s: onset difference (far > %d vs near < %d widths)', ...
            areas{a}, W.opt.FarMin, W.opt.NearMax), 'FontSize', 9);
        ax2 = subplot(nA, 3, (a - 1) * 3 + 2); hold(ax2, 'on');
        plot(ax2, r.ms, r.visibility, 'o-', 'Color', col.(m{1}), ...
            'MarkerFaceColor', col.(m{1}), 'LineWidth', 1.2);
        ylabel(ax2, 'Max (near - far) / pre-stim SD');
        title(ax2, sprintf('%s: how visible is the front in one frame', areas{a}), 'FontSize', 9);
        ax3 = subplot(nA, 3, (a - 1) * 3 + 3); hold(ax3, 'on');
        errorbar(ax3, r.ms, r.slope, r.slope - r.slopeCI(:, 1), r.slopeCI(:, 2) - r.slope, ...
            'o-', 'Color', col.(m{1}), 'MarkerFaceColor', col.(m{1}), 'LineWidth', 1.2);
        ylabel(ax3, 'Onset slope (ms per width)');
        title(ax3, sprintf('%s: onset vs distance, %d bins', areas{a}, W.opt.NDistBins), 'FontSize', 9);
    end
    for k = 1:3
        ax = subplot(nA, 3, (a - 1) * 3 + k);
        yline(ax, 0, 'Color', [0.7 0.7 0.7]);
        set(ax, 'XScale', 'log', 'XTick', W.lengths * 10, 'Box', 'off', 'TickDir', 'out', 'FontSize', 8);
        xlim(ax, [8 200]);
        if a == nA, xlabel(ax, 'Sliding window (ms)'); end
        if k == 1 && a == 1
            legend(ax, {'T - D per site x quartet', 'decoder contribution'}, ...
                'Location', 'northwest', 'Box', 'off', 'FontSize', 8);
        end
    end
end
sgtitle(fig, sprintf([W.monkey ' lines: sliding-window length vs visibility of the junction-to-end gradient (%s decoder; 95%% CI site bootstrap)'], W.hyper), ...
    'FontSize', 11, 'FontWeight', 'bold');
print(fig, outPng, '-dpng', '-r130');
close(fig);
fprintf('Saved %s\n', outPng);
end
