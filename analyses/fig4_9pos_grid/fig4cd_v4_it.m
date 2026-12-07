%% fig4cd_v4_it.m
% Fig. 4c,d: attention modulation in V4 (c) and IT (d) during the
% complex-stimulus experiment (Fig. 3, dataset comp_back100), monkey N and F.
% Top: population response with the targeted RF on the attended (green) or
% distractor (purple) object. Bottom: modulation (attended - distractor) with
% the model fit (black) and its latency (arrow, shaded = SEM).
%
% Rebuild of Paolo's growth_cones_MUA_half_pre_V4.m / _pre_IT.m:
%   - channels: area range, min-over-days SNR >= 2; all correct trials,
%     whichever array the stimulus was positioned on (RFs too large to centre)
%   - per-site latency: latency fit on the baseline-subtracted, padded,
%     smooth(50) site modulation; fits with adjusted R^2 <= 0.5 rejected;
%     "SEM of the latency across sites" = SEM of the accepted site latencies
%   - population latency: latency fit on the smooth(40) population modulation
% Changes:
%   0. Fits use latencyfit_fixed.m. In the original latencyfit4AM the start
%      point is never applied (set() on a fitoptions value), so each fit
%      starts at random and latencies change between runs. The original
%      population latency is printed as median [range] over 10 seeds.
%   1. Both V4 and IT are computed (Paolo's two scripts both select rois==3,
%      i.e. IT; the V4 panels needed a manual edit).
%   2. The population curve is baseline-subtracted and padded with its late
%      mean (the original padded with the late maximum, which pulls the
%      plateau up). The original population latency is printed alongside.
%   3. The Wilcoxon signed-rank test in the legend is computed: per-site
%      mean modulation in WIN against 0. Latency is only marked if p < 0.05.
%   4. A jackknife SE of the population latency (leave one site out) is
%      reported as a check on the per-site SEM.
%   5. Shaded SEM across sites on all traces.
%
% Inputs (workspace, optional): SNR_TH, TRIALS ('all' | 'v1'), WIN,
%   LAT_ERR ('site_sem' | 'jackknife'), DO_JACKKNIFE, OUT_DIR
% Needs: fig4cd_build_cache.m output, latencyfit_fixed.m, latencyfit4AM.m
%        (for the comparison), Curve Fitting Toolbox

if ~exist('SNR_TH', 'var'),       SNR_TH = 2; end
if ~exist('TRIALS', 'var'),       TRIALS = 'all'; end          % 'v1': only trials positioned on V1 arrays
if ~exist('WIN', 'var'),          WIN = [200 500]; end
if ~exist('LAT_ERR', 'var'),      LAT_ERR = 'site_sem'; end
if ~exist('DO_JACKKNIFE', 'var'), DO_JACKKNIFE = true; end
if ~exist('OUT_DIR', 'var'),      OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
addpath('\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\code_utils');   % latencyfit4AM
T_PLOT = [-100 500];
DISP_SMOOTH_MS = 20;    % gaussian smoothing for display only
COL_ATT = [46 184 84] / 255;
COL_DIS = [140 71 184] / 255;
GREY = [200 200 200] / 255;
MONKEYS = 'NF';
AREAS = {'V4', 'IT'};

%% compute
R = struct([]);
for mi = 1:2
    C = load(fullfile(OUT_DIR, sprintf('fig4_cache_%s_comp.mat', MONKEYS(mi))));
    tb = double(C.tb(:))';
    tbPad = (tb(1):tb(end) + 200) / 1000;
    useT = true(size(C.targets));
    if strcmp(TRIALS, 'v1'), useT = C.targets <= 8; end
    w = C.nTrials(useT, :);                                          % trial-weighted mean over targets
    for ai = 1:2
        rows = strcmp(C.chanArea, AREAS{ai}) & C.SNR_day >= SNR_TH;
        X = double(C.chanMean(rows, useT, :, :));                    % site x target x fg x t
        sig = zeros(sum(rows), 2, numel(tb));
        for fg = 1:2
            wf = reshape(w(:, fg) / sum(w(:, fg)), 1, [], 1);
            sig(:, fg, :) = sum(squeeze(X(:, :, fg, :)) .* wf, 2, 'omitnan');
        end
        att = squeeze(sig(:, 2, :));
        dis = squeeze(sig(:, 1, :));
        modu = att - dis;
        modu = modu - mean(modu(:, tb < 0), 2);
        nS = size(modu, 1);

        % per-site latency (Paolo)
        late = tb > 400;
        siteLat = nan(nS, 1); siteRs = nan(nS, 1);
        for s = 1:nS
            y = [modu(s, :), repmat(mean(modu(s, late)), 1, 200)];
            [l, ~, rs] = latencyfit_fixed(smooth(y, 50), tbPad);
            siteRs(s) = rs;
            if rs > 0.5, siteLat(s) = l * 1000; end
        end

        % population latency
        popFit = @(m) fit_pop(m, tb, tbPad, late);
        [popLat, yf] = popFit(mean(modu, 1));
        mOld = mean(att - dis, 1);                                   % original: no baseline, late max, t >= -100
        y = smooth(mOld(tb >= -100), 40);
        y = [y; repmat(max(y(late(tb >= -100))), 200, 1)];
        ws = warning('off');                                         % 'no start point' on every fit
        oldLats = zeros(1, 10);
        for seed = 1:10
            rng(seed);
            oldLats(seed) = 1000 * latencyfit4AM(y, tbPad(tbPad >= -0.1), 2, 0);
        end
        warning(ws);
        oldLat = median(oldLats);

        jkSE = NaN;
        if DO_JACKKNIFE
            jk = arrayfun(@(s) popFit(mean(modu([1:s - 1, s + 1:nS], :), 1)), 1:nS);
            jkSE = sqrt((nS - 1) / nS * sum((jk - mean(jk)).^2));
        end

        inWin = tb >= WIN(1) & tb <= WIN(2);
        siteMod = mean(modu(:, inWin), 2);
        p = signrank(siteMod);

        r = struct('monkey', MONKEYS(mi), 'area', AREAS{ai}, 'nSites', nS, 'arrays', ...
            unique(ceil(C.chanIdx(rows) / 64))', 'tb', tb, 'att', att, 'dis', dis, 'modu', modu, ...
            'popLat', popLat, 'yf', yf(1:numel(tb)), 'oldLat', oldLat, 'oldMin', min(oldLats), 'oldMax', max(oldLats), 'siteLat', siteLat, 'siteRs', siteRs, ...
            'siteSEM', std(siteLat, 'omitnan') / sqrt(sum(~isnan(siteLat))), 'nFit', sum(~isnan(siteLat)), ...
            'jkSE', jkSE, 'siteMod', siteMod, 'p', p, 'nTrials', sum(w, 1));
        R = [R, r]; %#ok<AGROW>
    end
end

%% report
fprintf('\nFig. 4c,d  comp_back100  SNR>=%g  trials=%s  window %d-%d ms\n', SNR_TH, TRIALS, WIN);
fprintf('  monkey area | sites (arrays)          | trials att/dist | mod %d-%d (median) p      | pop lat | orig: median [range] | site lat mean +- SEM (n fits) | jackknife SE\n', WIN);
for r = R
    fprintf('  %s      %s   | %3d %-19s | %5d / %5d     | %+.3f  p = %.2g | %3.0f ms | %3.0f [%3.0f-%3.0f] ms     | %3.0f +- %4.1f ms (%d)          | %4.1f ms\n', ...
        r.monkey, r.area, r.nSites, mat2str(r.arrays), r.nTrials(2), r.nTrials(1), median(r.siteMod), r.p, ...
        r.popLat, r.oldLat, r.oldMin, r.oldMax, mean(r.siteLat, 'omitnan'), r.siteSEM, r.nFit, r.jkSE);
end

%% figure: c = V4, d = IT; within each, monkey N left, monkey F right
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 9]);
tl = tiledlayout(fig, 5, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
tKeep = tb >= T_PLOT(1) & tb <= T_PLOT(2);
t = tb(tKeep);
sm = @(x) smoothdata(x, 2, 'gaussian', DISP_SMOOTH_MS);
order = [1 3 2 4];                                    % R index: N-V4 N-IT F-V4 F-IT -> V4N V4F ITN ITF
yl = zeros(2, 2); ylm = zeros(2, 2);
for k = 1:4
    r = R(order(k));
    a = sm(r.att); d = sm(r.dis); m = sm(r.modu);
    sem = @(x) std(x, 0, 1) / sqrt(size(x, 1));

    axT = nexttile(tl, k, [3 1]); hold(axT, 'on');
    shade(axT, t, mean(d(:, tKeep)), sem(d(:, tKeep)), COL_DIS);
    shade(axT, t, mean(a(:, tKeep)), sem(a(:, tKeep)), COL_ATT);
    plot(axT, t, mean(d(:, tKeep)), 'Color', COL_DIS, 'LineWidth', 1.5);
    plot(axT, t, mean(a(:, tKeep)), 'Color', COL_ATT, 'LineWidth', 1.5);
    title(axT, sprintf('Monkey %s', r.monkey), 'FontSize', 8, 'FontWeight', 'normal');
    text(axT, 0.98, 0.97, sprintf('n = %d', r.nSites), 'Units', 'normalized', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 7);
    if mod(k, 2) == 1, ylabel(axT, 'Normalized MUA', 'FontSize', 8); end
    axs(1, k) = axT; %#ok<SAGROW>

    axM = nexttile(tl, 12 + k, [2 1]); hold(axM, 'on');
    mu = mean(m(:, tKeep)); se = sem(m(:, tKeep));
    shade(axM, t, mu, se, COL_ATT);
    plot(axM, t, mu, 'Color', COL_ATT, 'LineWidth', 1.5);
    plot(axM, t, r.yf(tKeep), 'k', 'LineWidth', 1);
    if mod(k, 2) == 1, ylabel(axM, 'Modulation', 'FontSize', 8); end
    xlabel(axM, 'Time (ms)', 'FontSize', 8);
    axs(2, k) = axM; %#ok<SAGROW>

    g = ceil(k / 2);
    yl(g, :) = [min(yl(g, 1), min(axT.YLim(1))), max(yl(g, 2), axT.YLim(2))];
    ylm(g, :) = [min(ylm(g, 1), min(mu - se)), max(ylm(g, 2), max(mu + se))];
end
for k = 1:4
    g = ceil(k / 2);
    r = R(order(k));
    axT = axs(1, k); axM = axs(2, k);
    ylim(axT, [-0.05 yl(g, 2)]);
    ylim(axM, [min(-0.02, ylm(g, 1)) ylm(g, 2) * 1.35]);
    for ax = [axT axM]
        xline(ax, 0, '--', 'Color', [.6 .6 .6], 'LineWidth', 0.5);
        xlim(ax, T_PLOT);
        set(ax, 'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off', ...
            'XTick', -100:100:500, 'XTickLabel', {'', '0', '', '200', '', '400', ''}, ...
            'XTickLabelRotation', 0, 'LineWidth', 0.5, 'Layer', 'top');
    end
    yline(axM, 0, 'Color', GREY, 'LineWidth', 0.5);
    set(axT, 'XTickLabel', []);
    if k == 1
        text(axT, 0.98, 0.30, 'Attended', 'Units', 'normalized', 'Color', COL_ATT * 0.8, ...
            'HorizontalAlignment', 'right', 'FontSize', 7);
        text(axT, 0.98, 0.20, 'Distractor', 'Units', 'normalized', 'Color', COL_DIS, ...
            'HorizontalAlignment', 'right', 'FontSize', 7);
    end
    if r.p < 0.05
        e = r.siteSEM; if strcmp(LAT_ERR, 'jackknife'), e = r.jkSE; end
        yTop = axM.YLim(2);
        patch(axM, r.popLat + [-e e e -e], [axM.YLim(1) axM.YLim(1) yTop yTop], COL_ATT, ...
            'FaceAlpha', 0.15, 'EdgeColor', 'none');
        plot(axM, r.popLat, 0.9 * yTop, 'v', 'MarkerFaceColor', COL_ATT, 'MarkerEdgeColor', 'none', 'MarkerSize', 5);
        text(axM, r.popLat + e + 12, 0.9 * yTop, sprintf('%.0f ms', r.popLat), 'FontSize', 7, ...
            'Color', COL_ATT * 0.7, 'VerticalAlignment', 'middle');
    else
        text(axM, 0.98, 0.9, 'n.s.', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontSize', 7);
    end
end
% panel letters and area names on a header row above each pair of columns
tl.OuterPosition = [0 0 1 0.92];
drawnow;
for g = 1:2
    x0 = axs(1, 2 * g - 1).Position(1);
    x1 = sum(axs(1, 2 * g).Position([1 3]));
    annotation(fig, 'textbox', [max(0, x0 - 0.07) 0.925 0.05 0.07], 'String', char('b' + g), 'EdgeColor', 'none', ...
        'FontName', 'Arial', 'FontSize', 10, 'FontWeight', 'bold', 'VerticalAlignment', 'middle');
    annotation(fig, 'textbox', [x0 0.925 x1 - x0 0.07], 'String', AREAS{g}, 'EdgeColor', 'none', ...
        'FontName', 'Arial', 'FontSize', 9, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    annotation(fig, 'line', [x0 x1], [0.93 0.93], 'LineWidth', 0.5, 'Color', [.3 .3 .3]);
end
set(fig, 'Renderer', 'painters');

tag = 'fig4cd_v4_it';
if ~strcmp(TRIALS, 'all'), tag = [tag '_' TRIALS]; end
exportgraphics(fig, fullfile(OUT_DIR, [tag '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(OUT_DIR, [tag '.png']), 'Resolution', 300);

S = struct2table(rmfield(R, {'tb', 'att', 'dis', 'modu', 'yf', 'siteLat', 'siteRs', 'siteMod', 'arrays', 'nTrials'}));
S.medianMod = arrayfun(@(r) median(r.siteMod), R)';
S.siteLatMean = arrayfun(@(r) mean(r.siteLat, 'omitnan'), R)';
writetable(S, fullfile(OUT_DIR, [tag '_stats.csv']));
save(fullfile(OUT_DIR, [tag '.mat']), 'R', 'SNR_TH', 'TRIALS', 'WIN');
fprintf('  saved %s.{pdf,png,mat,_stats.csv}\n', fullfile(OUT_DIR, tag));

%% helpers
function [lat, yf] = fit_pop(m, tb, tbPad, late)
% latency of a population modulation curve: smooth(40), pad with late mean
y = smooth(m, 40);
y = [y; repmat(mean(y(late)), 200, 1)];
[lat, ~, ~, ~, yf] = latencyfit_fixed(y, tbPad);
lat = lat * 1000;
end

function shade(ax, t, mu, se, col)
patch(ax, [t fliplr(t)], [mu + se fliplr(mu - se)], col, 'FaceAlpha', 0.25, 'EdgeColor', 'none');
end
