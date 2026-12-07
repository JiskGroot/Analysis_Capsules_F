%% gA_gc_latency.m
% Latency of the attentional modulation as a function of how far along the
% object the RF lies from the cue: Paolo's per-dataset growth-cone analysis
% (_code/growth_cones_MUA_v2.m), redone per dataset and for the pooled
% group-A datasets, V1, monkeys N and F.
%
% Paolo's recipe (per dataset): V1 sites of the targeted array (SNR >= 2),
% correct trials, split by growth-cone condition GC 2 / 4 / 6 (the designed
% RF position along the attended object, ALLMAT col 3); population trace of
% attended (fg 2) minus distractor (fg 1); smoothed, baseline-subtracted,
% padded with the late level, and fitted with latencyfit4AM (2 Gaussians +
% cumulative Gaussian, latency = time the fit reaches 33% of its maximum).
% Here the latency fit is latencyfit_fixed.m (the original ignored its start
% point). Responses come from resp_<M>_<DS>.mat (10-ms bins, -100-500 ms),
% interpolated to 1 ms; sites are weighted equally (Paolo weighted arrays).
%
% Three versions:
%   A. per dataset, designed GC labels                (= Paolo, per dataset)
%   B. pooled over the five sets, designed GC labels  (unit = site x dataset)
%   C. pooled, TRUE distance: every V1 site whose true RF lies on one object
%      only (gA_<M>.mat from gA_attention.m), binned by the geodesic distance
%      of its RF from the start cue (fraction of the longest path)
% 95% CI: bootstrap over sites (channels; the same draw for all datasets).
% Output: results/dataset_pooling/gA/gA_gc_latency_<M>.png, gA_gc_latency.mat
%
% Inputs (workspace, optional): MONKEYS, NBOOT

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('NBOOT', 'var'), NBOOT = 300; end
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'fig4_9pos_grid'));   % latencyfit_fixed
OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
FIG = fullfile(OUT, 'gA');
SETS = {'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half'};
COLS = [0.35 0.35 0.35; 0.18 0.55 0.34; 0.80 0.52 0.12; 0.20 0.45 0.75; 0.62 0.30 0.55];
GCS = [2 4 6]; SNR_TH = 2;
DB = [0 0.25 0.5 0.75 1];                      % true-distance bins (fraction of longest path)
RES = struct();
for M = MONKEYS
    %% A + B: designed GC labels
    U = struct('ds', [], 'ch', [], 'gc', [], 'tr', []);   % unit traces: site x dataset x GC (att - dis)
    for k = 1:numel(SETS)
        R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, SETS{k})), 'stim', 'stimMean', 'SNR_day', 'tbin');
        tbin = double(R.tbin); st = R.stim;
        for a = unique(st.arr(st.arr <= 8))'                    % V1 arrays only (N array 101 = array 10)
            ch = 64 * (a - 1) + (1:64); ch = ch(R.SNR_day(ch) >= SNR_TH);
            for g = GCS
                i2 = find(st.arr == a & st.cones == g & st.fg == 2); i1 = find(st.arr == a & st.cones == g & st.fg == 1);
                if isempty(i2) || isempty(i1) || isempty(ch), continue; end
                w2 = st.nTr(i2) / sum(st.nTr(i2)); w1 = st.nTr(i1) / sum(st.nTr(i1));
                X2 = squeeze(sum(double(R.stimMean(ch, i2, :)) .* reshape(w2, 1, [], 1), 2));
                X1 = squeeze(sum(double(R.stimMean(ch, i1, :)) .* reshape(w1, 1, [], 1), 2));
                X2 = reshape(X2, numel(ch), []); X1 = reshape(X1, numel(ch), []);
                n = numel(ch);
                U.ds = [U.ds; k * ones(n, 1)]; U.ch = [U.ch; ch(:)]; U.gc = [U.gc; g * ones(n, 1)];
                U.tr = [U.tr; X2 - X1];
            end
        end
    end
    % latencies: per dataset (A) and pooled (B), with site bootstrap
    LA = nan(numel(SETS) + 1, numel(GCS)); LACI = nan(numel(SETS) + 1, numel(GCS), 2); AMP = LA; TRA = cell(numel(SETS) + 1, numel(GCS));
    [uch, ~, ci_] = unique(U.ch); nCh = numel(uch);
    rng(21); DRAW = randi(nCh, nCh, NBOOT);
    for k = 1:numel(SETS) + 1
        for gi = 1:numel(GCS)
            s = U.gc == GCS(gi) & (U.ds == k | k > numel(SETS));
            if ~any(s), continue; end
            tr = mean(U.tr(s, :), 1);
            [LA(k, gi), TRA{k, gi}] = lat_of(tr, tbin);
            AMP(k, gi) = mean(tr(tbin >= 200 & tbin <= 500));
            bl = nan(NBOOT, 1);
            for b = 1:NBOOT
                cw = accumarray(DRAW(:, b), 1, [nCh 1]);
                w = cw(ci_(s));
                if sum(w) == 0, continue; end
                bl(b) = lat_of(sum(U.tr(s, :) .* w, 1) / sum(w), tbin);
            end
            LACI(k, gi, :) = prctile(bl, [2.5 97.5]);
        end
    end
    %% C: true distance along the object, all V1 sites with the RF on one object
    G = load(fullfile(FIG, sprintf('gA_%s.mat', M)), 'O', 'TC', 'tbin');
    O = G.O; TC = G.TC;
    nb = numel(DB) - 1;
    LC = nan(1, nb); LCCI = nan(nb, 2); AC = LC; TRC = cell(1, nb); NC = zeros(1, nb);
    [uc2, ~, ci2] = unique(O.ch); n2 = numel(uc2); DRAW2 = randi(n2, n2, NBOOT);
    for q = 1:nb
        s = find(O.dn >= DB(q) & O.dn < DB(q + 1));
        [us, ~, si] = unique(ci2(s));                         % per-site mean trace in this bin
        S = zeros(numel(us), size(TC, 2));
        for b = 1:size(TC, 2), S(:, b) = accumarray(si, TC(s, b), [], @mean); end
        NC(q) = numel(us);
        tr = mean(S, 1);
        [LC(q), TRC{q}] = lat_of(tr, tbin);
        AC(q) = mean(tr(tbin >= 200 & tbin <= 500));
        bl = nan(NBOOT, 1);
        for b = 1:NBOOT
            cw = accumarray(DRAW2(:, b), 1, [n2 1]); w = cw(us);
            if sum(w) == 0, continue; end
            bl(b) = lat_of(sum(S .* w, 1) / sum(w), tbin);
        end
        LCCI(q, :) = prctile(bl, [2.5 97.5]);
    end
    RES.(M) = struct('LA', LA, 'LACI', LACI, 'AMP', AMP, 'LC', LC, 'LCCI', LCCI, 'AC', AC, 'NC', NC, 'tbin', tbin);
    fprintf('\nmonkey %s, V1, latency of attended - distractor (ms) [95%% CI over sites]\n', M);
    fprintf('  designed GC:          GC2                   GC4                   GC6\n');
    for k = 1:numel(SETS) + 1
        if k <= numel(SETS), nm = SETS{k}; else, nm = 'pooled A'; end
        fprintf('  %-13s', nm);
        for gi = 1:3, fprintf('  %4.0f [%4.0f %4.0f] %+.3f', LA(k, gi), LACI(k, gi, :), AMP(k, gi)); end
        fprintf('\n');
    end
    fprintf('  true distance (fraction of path): %s\n', mat2str(DB));
    fprintf('  latency %s, CI low %s, high %s, amplitude %s, sites %s\n', mat2str(round(LC)), mat2str(round(LCCI(:, 1)')), ...
        mat2str(round(LCCI(:, 2)')), mat2str(round(AC, 3)), mat2str(NC));

    %% figure
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 18 11], 'Visible', 'off', ...
        'DefaultAxesFontName', 'Arial', 'DefaultAxesFontSize', 7, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
    % top row: pooled traces per GC (B) and per true-distance bin (C)
    gcol = [0.70 0.85 0.72; 0.30 0.68 0.42; 0.05 0.40 0.18];
    ax = subplot(2, 3, 1); hold(ax, 'on');
    for gi = 1:3, plot(ax, tbin, TRA{end, gi}.y, 'Color', gcol(gi, :), 'LineWidth', 1.3); end
    for gi = 1:3, xline(ax, LA(end, gi), '-', 'Color', gcol(gi, :)); end
    yline(ax, 0, 'Color', [.7 .7 .7]); set(ax, 'XLim', [-100 500]);
    xlabel(ax, 'Time (ms)'); ylabel(ax, 'Attended - distractor');
    title(ax, 'Pooled A, designed GC', 'FontWeight', 'normal');
    legend(ax, {'GC 2 (near cue)', 'GC 4', 'GC 6 (far)'}, 'Location', 'northwest', 'Box', 'off', 'FontSize', 6);
    ax = subplot(2, 3, 2); hold(ax, 'on');
    dcol = interp1([0 1], [0.75 0.88 0.78; 0.05 0.35 0.15], linspace(0, 1, nb));
    for q = 1:nb, plot(ax, tbin, TRC{q}.y, 'Color', dcol(q, :), 'LineWidth', 1.3); xline(ax, LC(q), '-', 'Color', dcol(q, :)); end
    yline(ax, 0, 'Color', [.7 .7 .7]); set(ax, 'XLim', [-100 500]);
    xlabel(ax, 'Time (ms)');
    title(ax, 'Pooled A, true distance from cue', 'FontWeight', 'normal');
    legend(ax, arrayfun(@(q) sprintf('%.2f-%.2f', DB(q), DB(q + 1)), 1:nb, 'UniformOutput', false), 'Location', 'northwest', ...
        'Box', 'off', 'FontSize', 6);
    % latency summaries
    ax = subplot(2, 3, 3); hold(ax, 'on');
    xc = (DB(1:end - 1) + DB(2:end)) / 2;
    errorbar(ax, xc, LC, LC - LCCI(:, 1)', LCCI(:, 2)' - LC, 'ko-', 'MarkerFaceColor', 'k', 'MarkerSize', 4, 'LineWidth', 1.1);
    set(ax, 'XLim', [0 1]); xlabel(ax, 'True distance from cue (fraction)'); ylabel(ax, 'Latency (ms)');
    title(ax, 'C. Latency vs true distance', 'FontWeight', 'normal');
    ax = subplot(2, 3, [4 5]); hold(ax, 'on');
    for k = 1:numel(SETS) + 1
        if k <= numel(SETS), col = COLS(k, :); lw = 0.9; else, col = [0 0 0]; lw = 1.8; end
        off = (k - 3.5) * 0.06;
        errorbar(ax, (1:3) + off, LA(k, :), LA(k, :) - squeeze(LACI(k, :, 1)), squeeze(LACI(k, :, 2)) - LA(k, :), 'o-', ...
            'Color', col, 'MarkerFaceColor', col, 'MarkerSize', 3.5, 'LineWidth', lw, 'CapSize', 2);
    end
    set(ax, 'XTick', 1:3, 'XTickLabel', {'GC 2', 'GC 4', 'GC 6'}, 'XLim', [0.6 3.4]);
    ylabel(ax, 'Latency (ms)');
    legend(ax, [SETS, {'pooled A'}], 'Location', 'eastoutside', 'Box', 'off', 'FontSize', 6, 'Interpreter', 'none');
    title(ax, 'A + B. Latency per designed GC: each dataset and pooled', 'FontWeight', 'normal');
    ax = subplot(2, 3, 6); hold(ax, 'on');
    for k = 1:numel(SETS) + 1
        if k <= numel(SETS), col = COLS(k, :); lw = 0.9; else, col = [0 0 0]; lw = 1.8; end
        plot(ax, 1:3, AMP(k, :), 'o-', 'Color', col, 'MarkerFaceColor', col, 'MarkerSize', 3.5, 'LineWidth', lw);
    end
    set(ax, 'XTick', 1:3, 'XTickLabel', {'GC 2', 'GC 4', 'GC 6'}, 'XLim', [0.6 3.4]); yline(ax, 0, 'Color', [.7 .7 .7]);
    ylabel(ax, 'Modulation 200-500 ms'); title(ax, 'Amplitude per GC', 'FontWeight', 'normal');
    sgtitle(fig, sprintf('Monkey %s, V1: latency of the attentional modulation along the object', M), 'FontSize', 8);
    exportgraphics(fig, fullfile(FIG, sprintf('gA_gc_latency_%s.png', M)), 'Resolution', 250); close(fig);
end
save(fullfile(FIG, 'gA_gc_latency.mat'), 'RES', 'SETS', 'GCS', 'DB', 'NBOOT');

function [lat, T] = lat_of(tr, tbin)
% Paolo's preprocessing on 1-ms samples: interpolate, smooth 40 ms, subtract
% the pre-stimulus mean, pad 200 ms with the late level, fit.
t1 = ceil(tbin(1)):floor(tbin(end));
y = interp1(tbin, tr, t1, 'linear', 'extrap');
y = movmean(y, 40);
y = y - mean(y(t1 < 0));
late = t1 > 400;
yp = [y, repmat(max(y(late)), 1, 200)]; tp = (t1(1):t1(end) + 200) / 1000;
try
    [l, ~, ~, ~, yf] = latencyfit_fixed(yp, tp);
    lat = l * 1000;
catch
    lat = NaN; yf = nan(size(yp));
end
T = struct('y', interp1(t1, y, tbin), 'yf', yf);
end
