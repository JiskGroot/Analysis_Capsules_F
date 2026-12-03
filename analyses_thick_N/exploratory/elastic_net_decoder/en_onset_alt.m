% en_onset_alt.m
% Extended Data robustness of the attention-onset measure (Fig_width_main d, e, h, i).
% Four onset measures on the same in-sample elastic-net output (en_insample.m; N SNR 0.7,
% F SNR 0.1), per monkey x area x width, all with the same statistics:
%   1 shared-slope logistic t0      (main figure; from en_insample)
%   2 free-slope logistic t0        (own steepness per width; from en_insample)
%   3 half of own plateau           first time the image-mean output (30-ms running mean)
%                                   crosses 50% of that width's own 300-500 ms level,
%                                   sustained >= 30 ms; linear interpolation between bins
%   4 half of thick plateau         same, but every width must reach 50% of the THICK
%                                   width's 300-500 ms level; not reached by 500 ms = '>500'
% Measures 3-4: image bootstrap (1,000; widths resampled separately) for 95% CIs, width-label
% permutation (1,000) for thin vs thick. Onsets not reached within the window are set to
% 500 ms for the CI / permutation (a conservative bound) and their fraction is reported.
% Output: results_thick/elastic_net_decoder/en_onset_alt.txt, en_onset_alt.mat, en_onset_alt.pdf/.png

capsRoot = 'C:/Users/groot2/Documents/belangrijk/2026/Capsules';
files = {fullfile(capsRoot, 'results_thick', 'elastic_net_decoder', 'en_insample_N_snr0.7.mat'), ...
         fullfile(capsRoot, 'results_thick_F', 'elastic_net_decoder', 'en_insample_F_snr0.1.mat')};
mons = {'N', 'F'};  areas = {'V1', 'V4', 'IT'};
mNames = {'Shared-slope logistic', 'Free-slope logistic', 'Half own plateau', 'Half thick plateau'};
NBOOT = 1000;  NPERM = 1000;  CAP = 500;  rng(20261021, 'twister');
R = struct();
for mi = 1:2
    L = load(files{mi});  O = L.OUT;  tC = O.tC(:);
    for ai = 1:3
        A = O.(areas{ai});
        assert(isfield(A, 'imgMean'), 'Rerun en_insample.m (per-image output missing)');
        X = struct('t0', nan(4, 3), 'ci', nan(4, 3, 2), 'diff', nan(4, 1), 'diffCI', nan(4, 2), 'p', nan(4, 1), 'cens', zeros(4, 3));
        for k = 1:2
            fnm = {'shared', 'free'};  F = A.fit.(fnm{k});
            X.t0(k, :) = F.t0;  X.ci(k, :, :) = permute(F.ci, [3 2 1]);
            X.diff(k) = F.diff;  X.diffCI(k, :) = F.diffCI;  X.p(k) = F.pPerm;  X.cens(k, :) = F.fitFail;
        end
        im = A.imgMean;  tier = A.imgTier;  w = A.imgN;
        Y0 = curves(im, tier, w, 1:numel(tier));
        for k = 3:4
            mode = k - 2;                                     % 1 own, 2 thick
            t0 = cross_all(Y0, tC, mode);  X.t0(k, :) = t0;
            bt = nan(NBOOT, 3);
            for b = 1:NBOOT
                pick = [];
                for t = 1:3, idx = find(tier == t);  pick = [pick; idx(randi(numel(idx), numel(idx), 1))]; end %#ok<AGROW>
                bt(b, :) = cross_all(curves(im, tier, w, pick), tC, mode);
            end
            X.cens(k, :) = mean(isnan(bt), 1);
            btc = bt;  btc(isnan(btc)) = CAP;
            X.ci(k, :, :) = permute(prctile(btc, [2.5 97.5]), [3 2 1]);
            d0 = capv(t0(1), CAP) - capv(t0(3), CAP);  X.diff(k) = d0;  X.diffCI(k, :) = prctile(btc(:, 1) - btc(:, 3), [2.5 97.5]);
            use = find(tier == 1 | tier == 3);  lab0 = tier(use);  nul = nan(NPERM, 1);
            for p = 1:NPERM
                tp = tier;  tp(use) = lab0(randperm(numel(lab0)));
                tt = cross_all(curves(im, tp, w, 1:numel(tp)), tC, mode);
                nul(p) = capv(tt(1), CAP) - capv(tt(3), CAP);
            end
            X.p(k) = (1 + nnz(abs(nul) >= abs(d0))) / (1 + NPERM);
        end
        R.(mons{mi}).(areas{ai}) = X;
    end
end
outDir = fullfile(capsRoot, 'results_thick', 'elastic_net_decoder');
save(fullfile(outDir, 'en_onset_alt.mat'), 'R', 'mNames');

%% ---- table ---------------------------------------------------------------------
fid = fopen(fullfile(outDir, 'en_onset_alt.txt'), 'w');
for f = [1 fid]
    fprintf(f, 'Attention onset, four measures (in-sample EN; N SNR 0.7, F SNR 0.1). t0 thin / medium / thick (ms); thin - thick [95%% CI], P\n');
    fprintf(f, '(measures 3-4: ">500" = not reached in the window; cens = fraction of bootstrap samples not reaching it, thin/med/thick;\n measures 1-2: cens = fraction of failed bootstrap fits)\n');
    for mi = 1:2
        for ai = 1:3
            X = R.(mons{mi}).(areas{ai});
            fprintf(f, '\n%s %s\n', mons{mi}, areas{ai});
            for k = 1:4
                fprintf(f, '  %-22s %s / %s / %s   thin-thick %+5.0f [%4.0f, %4.0f]  P = %.3f   cens %s\n', mNames{k}, ...
                    fmt(X.t0(k, 1)), fmt(X.t0(k, 2)), fmt(X.t0(k, 3)), X.diff(k), X.diffCI(k, :), X.p(k), mat2str(round(X.cens(k, :), 2)));
            end
        end
    end
end
fclose(fid);

%% ---- Extended Data figure ----------------------------------------------------------
ST.colTier = [184 184 184; 102 102 102; 13 13 13] / 255;  ST.edgeTier = [120 120 120; 60 60 60; 0 0 0] / 255;
W = 183;  H = 100;
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W / 10 H / 10], 'Renderer', 'painters', 'InvertHardcopy', 'off', 'Visible', 'off');
set(fig, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', 6, 'DefaultTextFontSize', 6);
colX = [16 58 100 142];  colW = 37;  rowY = [9 56];  rowH = 33;  off = [-0.22 0 0.22];  yl = [100 560];
for mi = 1:2
    for k = 1:4
        ax = axes(fig, 'Units', 'centimeters', 'Position', [colX(k), H - rowY(mi) - rowH, colW, rowH] / 10);  hold(ax, 'on');
        set(ax, 'TickDir', 'out', 'TickLength', [0.025 0.025], 'LineWidth', 0.5, 'Box', 'off', 'XColor', [0.15 0.15 0.15], 'YColor', [0.15 0.15 0.15]);
        plot(ax, [0.5 3.5], [CAP CAP], ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
        for ai = 1:3
            X = R.(mons{mi}).(areas{ai});  t0 = X.t0(k, :);  ci = squeeze(X.ci(k, :, :));
            tp = t0;  tp(isnan(tp)) = CAP;
            plot(ax, ai + off, tp, '-', 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5);
            for t = 1:3
                plot(ax, (ai + off(t)) * [1 1], ci(t, :), '-', 'Color', ST.colTier(t, :), 'LineWidth', 0.8);
                if isfinite(t0(t))
                    plot(ax, ai + off(t), t0(t), 'o', 'MarkerSize', 3.2, 'MarkerFaceColor', ST.colTier(t, :), 'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.3);
                else
                    plot(ax, ai + off(t), CAP, '^', 'MarkerSize', 3.2, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.6);
                end
            end
            yB = min(max(ci([1 3], :), [], 'all') + 18, yl(2) - 25);
            plot(ax, ai + [off(1) off(1) off(3) off(3)], yB + [-6 0 0 -6], '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 0.5);
            text(ax, ai, yB + 2, stars(X.p(k)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 5.5);
        end
        xlim(ax, [0.5 3.5]);  ylim(ax, yl);  ax.XTick = 1:3;  ax.XTickLabel = areas;  ax.YTick = 100:100:500;
        if k == 1
            ylabel(ax, 'Onset (ms)', 'FontSize', 7);
            text(ax, -0.36, 0.5, sprintf('Monkey %s', mons{mi}), 'Units', 'normalized', 'Rotation', 90, 'FontSize', 7, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
        else
            ax.YTickLabel = {};
        end
        if mi == 1, title(ax, mNames{k}, 'FontSize', 7, 'FontWeight', 'normal'); end
    end
end
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [16 1 165 5] / 10, 'VerticalAlignment', 'bottom', 'Margin', 0, 'EdgeColor', 'none', 'FontSize', 5.5, 'Color', [0.35 0.35 0.35], ...
    'String', ['Thin / medium / thick (light to dark); bars, 95% CI (image bootstrap); ' char(9651) ', not reached by 500 ms; thin vs thick, width-label permutation']);
fig.PaperUnits = 'centimeters';  fig.PaperSize = [W H] / 10;  fig.PaperPosition = [0 0 W H] / 10;
print(fig, fullfile(outDir, 'en_onset_alt.pdf'), '-dpdf', '-vector');  print(fig, fullfile(outDir, 'en_onset_alt.png'), '-dpng', '-r300');
close(fig);

%% =============================================================================
function Y = curves(im, tier, w, pick)
% image-weighted mean output per width (as en_insample), 30-ms running mean
Y = zeros(size(im, 2), 3);
for t = 1:3
    s = pick(tier(pick) == t);
    Y(:, t) = movmean((w(s)' * im(s, :))' / sum(w(s)), 3);
end
end

function t0 = cross_all(Y, tC, mode)
late = tC > 300 & tC < 500;  plat = mean(Y(late, :), 1);  t0 = nan(1, 3);
for t = 1:3
    if mode == 1, thr = 0.5 * plat(t); else, thr = 0.5 * plat(3); end
    if ~(thr > 0), continue; end
    t0(t) = cross1(Y(:, t), tC, thr);
end
end

function tc = cross1(y, tC, thr)
tc = NaN;  ok = y(:) >= thr & tC(:) >= 0;
for i = find(ok)'
    if i + 2 <= numel(y) && all(ok(i:i + 2))
        if i > 1 && y(i - 1) < thr, tc = tC(i - 1) + (thr - y(i - 1)) / (y(i) - y(i - 1)) * (tC(i) - tC(i - 1)); else, tc = tC(i); end
        return;
    end
end
end

function v = capv(v, cap)
if isnan(v), v = cap; end
end

function s = fmt(v)
if isnan(v), s = ' >500'; else, s = sprintf('%5.0f', v); end
end

function s = stars(p)
if ~isfinite(p), s = ''; elseif p <= 0.0011, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; else, s = 'n.s.'; end
end
