%% spread_compare.m
% Template enhancement or propagation? One "wavefront" view for every data set:
% lines, morph 2, morph 3, silhouette, natural pictures on grey, natural pictures
% in a scene, and chimeras (no-template control).
%
% Predictions
%   propagation (growth-cone tracing): modulation starts at the start cue and
%     reaches distant parts later -> onset rises with distance from the cue
%     (slope = 1 / spread speed, ms per deg); tilted front in the heatmap.
%   template enhancement: the whole object is lifted at once -> onset is the
%     same at every distance (slope 0); vertical front.
%
% Observations: one site x one layout, RF centre on one object (arm), the RF disc
% not reaching the other object; m(t) = that object attended - other attended.
%   lines       gL[_V4]_<M>.mat  (lines_tc.m)       d = along the arm from s
%   morph 2-4   gC[_V4]_<M>.mat  (gA_attention 'C') d = geodesic from start cue
%   natural     gI[_V4]_<M>.mat  (gA_attention 'I') grey = comp_nat, scene = comp_back100 + comp_half
%   chimera     gH[_V4]_<M>.mat  (gA_attention 'H') comp_half + grid_half chimeras
% Every observation's -100-0 ms level is subtracted; curves smoothed 5 x 10 ms.
% Heatmap: site mean per distance window (DWIN deg, step 0.5) divided by its own
%   300-500 ms level (each row runs 0 -> 1), so only the timing is compared.
%   Rows whose late level is < 1/3 of the data set's best row are greyed out.
% Slope: precision-weighted (1 / bootstrap variance) line over the used bins; bins with a
%   late level < 1/3 of the data set's best bin are left out.
% Onset per 2-deg distance bin: the half-rise time (first time >= 40 ms at half the
%   300-500 ms level for 3 bins) of the data set's pooled curve, plus the time shift
%   that best aligns that pooled curve with the bin's curve (least squares over
%   0-500 ms, free amplitude, -200..200 ms in 2-ms steps). Uses the whole rise, so
%   it is far less noisy than a threshold crossing per bin. Slope: least-squares line of onset on distance
%   over the bins with >= MINS sites and late level > 0 in 95% of site bootstraps;
%   95% CI from NBOOT site bootstraps (slope refitted on every draw).
% Output: results/dataset_pooling/spread_compare/spread_<M>.png, spread_stats_<M>.txt

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('NBOOT', 'var'), NBOOT = 1000; end
if ~exist('MINS', 'var'), MINS = 8; end
DWIN = 2; DSTEP = 0.5; SMOOTH = 5; BIN = 2;
RES = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
OUT = fullfile(RES, 'spread_compare'); if ~isfolder(OUT), mkdir(OUT); end
FBAD_V1 = [20 24 27 30 31 32 35 37 39 40 45 46 47 48 51 52 53 54 55 56 60 61 62 63 64];
NAMES = {'lines', 'morph 2', 'morph 3', 'silhouette', 'natural, grey', 'natural, scene', 'chimera'};
COL = [0.10 0.10 0.10; 0.62 0.70 0.86; 0.30 0.45 0.75; 0.08 0.16 0.45; 0.40 0.70 0.35; 0.10 0.42 0.20; 0.85 0.45 0.10];
ATAGS = {'', '_V4'}; ANAME = {'V1', 'V4'};
rng(1);

for M = MONKEYS
    DS = cell(numel(NAMES), 2);                % {data set, area} -> struct d, ch, TC
    for a = 1:2
        at = ATAGS{a};
        f = fullfile(RES, 'gL', sprintf('gL%s_%s.mat', at, M));
        if isfile(f), L = load(f); DS{1, a} = struct('d', L.O.d, 'ch', L.O.ch, 'TC', L.TC); end
        DS(2:4, a) = load_g(fullfile(RES, 'gC', sprintf('gC%s_%s.mat', at, M)), {1, 2, 3}, M, a, FBAD_V1);
        DS(5:6, a) = load_g(fullfile(RES, 'gI', sprintf('gI%s_%s.mat', at, M)), {1, [2 3]}, M, a, FBAD_V1);
        DS(7, a) = load_g(fullfile(RES, 'gH', sprintf('gH%s_%s.mat', at, M)), {[3 4]}, M, a, FBAD_V1);
    end
    tb = -95:10:495;
    late = tb >= 300 & tb <= 500;
    % common distance axis
    allD = []; for k = 1:numel(DS), if ~isempty(DS{k}), allD = [allD; DS{k}.d]; end, end %#ok<AGROW>
    DMAX = min(16, ceil(prctile(allD, 97)));
    dctr = DWIN / 2:DSTEP:DMAX - DWIN / 2; bctr = BIN / 2:BIN:DMAX - BIN / 2;

    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 46 28], 'Visible', 'off');
    tl = tiledlayout(fig, 3, 8, 'TileSpacing', 'compact', 'Padding', 'compact');
    fid = fopen(fullfile(OUT, sprintf('spread_stats_%s.txt', M)), 'w');
    fprintf(fid, 'spread_compare, monkey %s. Onset per %g-deg distance bin = half-rise of the pooled curve + least-squares lag of the bin curve.\n', M, BIN);
    fprintf(fid, 'Slope of onset on distance (ms/deg), 95%% CI from %d site bootstraps. Bins used: >= %d sites, late level > 0 in 95%% of draws.\n', NBOOT, MINS);
    RESU = struct();
    for a = 1:2
        % schematic predictions (first column)
        ax = nexttile(tl, (a - 1) * 8 + 1);
        draw_schematic(ax, a, tb, dctr);
        for k = 1:numel(NAMES)
            ax = nexttile(tl, (a - 1) * 8 + 1 + k);
            Q = DS{k, a};
            if isempty(Q) || numel(unique(Q.ch)) < MINS
                axis(ax, 'off'); text(ax, 0.5, 0.5, 'too few sites', 'Units', 'normalized', 'HorizontalAlignment', 'center', 'Color', [0.5 0.5 0.5]);
                if a == 1, title(ax, NAMES{k}, 'Color', COL(k, :)); end
                continue
            end
            TC = Q.TC - mean(Q.TC(:, tb < 0), 2); TC = movmean(TC, SMOOTH, 2);
            [uch, ~, si] = unique(Q.ch); nS = numel(uch);
            % heatmap rows (site means per distance window)
            H = nan(numel(dctr), numel(tb)); Lv = nan(numel(dctr), 1);
            for r = 1:numel(dctr)
                in = abs(Q.d - dctr(r)) <= DWIN / 2;
                if numel(unique(si(in))) < MINS, continue; end
                sm = site_mean(TC(in, :), si(in), nS);
                H(r, :) = mean(sm, 1, 'omitnan'); Lv(r) = mean(H(r, late));
            end
            Hn = H ./ Lv; weak = Lv < max(Lv) / 3 | ~(Lv > 0);
            Hn(weak, :) = NaN;
            imagesc(ax, tb, dctr, Hn, 'AlphaData', ~isnan(Hn)); hold(ax, 'on'); set(ax, 'YDir', 'normal', 'Color', [0.88 0.88 0.88]);
            clim(ax, [0 1]);
            colormap(ax, cmap_green());
            % onsets per distance bin + bootstrap
            nb = numel(bctr); on = nan(nb, 1); onB = nan(nb, NBOOT); lvB = nan(nb, NBOOT); nsb = zeros(nb, 1);
            SMB = cell(nb, 1);
            for b = 1:nb
                in = Q.d >= bctr(b) - BIN / 2 & Q.d < bctr(b) + BIN / 2;
                nsb(b) = numel(unique(si(in)));
                if nsb(b) < MINS, continue; end
                SMB{b} = site_mean(TC(in, :), si(in), nS);
            end
            SMA = site_mean(TC(Q.d <= DMAX, :), si(Q.d <= DMAX), nS);      % reference: all distances pooled
            ref = mean(SMA, 1, 'omitnan'); t50 = onset_of(ref, tb, late);
            for b = 1:nb
                if isempty(SMB{b}), continue; end
                on(b) = t50 + lag_fit(mean(SMB{b}, 1, 'omitnan'), ref, tb);
            end
            for bt = 1:NBOOT
                pick = randi(nS, nS, 1);
                rB = mean(SMA(pick, :), 1, 'omitnan'); t50B = onset_of(rB, tb, late);
                for b = 1:nb
                    if isempty(SMB{b}), continue; end
                    cB = mean(SMB{b}(pick, :), 1, 'omitnan');
                    lvB(b, bt) = mean(cB(late)); onB(b, bt) = t50B + lag_fit(cB, rB, tb);
                end
            end
            lvb = nan(nb, 1); for b = 1:nb, if ~isempty(SMB{b}), lvb(b) = mean(mean(SMB{b}(:, late), 1, 'omitnan')); end, end
            use = nsb >= MINS & mean(lvB > 0, 2) >= 0.95 & isfinite(on) & lvb >= max(lvb) / 3;
            ci = prctile(onB, [2.5 97.5], 2);
            wt = 1 ./ max(var(onB, 0, 2, 'omitnan'), 10 ^ 2);              % bootstrap precision of each bin's onset
            [sl, ic] = fitline(bctr(use), on(use), wt(use));
            slB = nan(NBOOT, 1);
            for bt = 1:NBOOT, slB(bt) = fitline(bctr(use), onB(use, bt), wt(use)); end
            slCI = prctile(slB, [2.5 97.5]); p0 = min(1, 2 * min(mean(slB <= 0), mean(slB >= 0)));
            for b = find(use)'
                plot(ax, ci(b, :), bctr(b) * [1 1], '-', 'Color', [0.9 0.2 0.6], 'LineWidth', 1);
                plot(ax, on(b), bctr(b), 'o', 'MarkerFaceColor', [0.9 0.2 0.6], 'MarkerEdgeColor', 'w', 'MarkerSize', 5);
            end
            if nnz(use) >= 2, plot(ax, ic + sl * [0 DMAX], [0 DMAX], '--', 'Color', [0.9 0.2 0.6], 'LineWidth', 1); end
            xlim(ax, [-50 500]); ylim(ax, [0 DMAX]); xline(ax, 0, ':', 'Color', [0.4 0.4 0.4]);
            set(ax, 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
            if a == 1, title(ax, NAMES{k}, 'Color', COL(k, :), 'FontSize', 9); end
            text(ax, 0.98, 0.04, sprintf('%+.1f ms/deg\n[%+.1f %+.1f]', sl, slCI), 'Units', 'normalized', ...
                'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 7, 'Color', [0.6 0.05 0.4], 'FontWeight', 'bold');
            text(ax, 0.02, 0.98, sprintf('%d sites', nS), 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 6, 'Color', [0.3 0.3 0.3]);
            if k == numel(NAMES) && a == 1
                cb = colorbar(ax); cb.Label.String = 'fraction of late modulation'; cb.FontSize = 7;
            end
            if a == 2, xlabel(ax, 'time (ms)', 'FontSize', 8); end
            RESU(k, a).name = NAMES{k}; RESU(k, a).bctr = bctr(use); RESU(k, a).on = on(use); RESU(k, a).ci = ci(use, :);
            RESU(k, a).ic = ic; RESU(k, a).sl = sl; RESU(k, a).slCI = slCI; RESU(k, a).nS = nS; RESU(k, a).p = p0;
            fprintf(fid, '%s %-15s %4d sites %6d obs  slope %+6.1f ms/deg [%+6.1f %+6.1f] P %.3f  | onsets', ANAME{a}, NAMES{k}, nS, numel(Q.d), sl, slCI, p0);
            for b = find(use)', fprintf(fid, '  %g deg %d ms', bctr(b), round(on(b))); end
            fprintf(fid, '\n');
        end
    end
    % bottom row: wavefronts and slopes
    for a = 1:2
        ax = nexttile(tl, 16 + (a - 1) * 3 + 1, [1 3]); hold(ax, 'on');
        hl = gobjects(0); nl = {};
        for k = 1:numel(NAMES)
            if size(RESU, 1) < k || size(RESU, 2) < a || isempty(RESU(k, a).sl) || numel(RESU(k, a).on) < 2, continue; end
            Rr = RESU(k, a); off = (k - 4) * 0.1;
            plot(ax, Rr.bctr + off, Rr.on, 'o', 'Color', COL(k, :), 'MarkerFaceColor', COL(k, :), 'MarkerSize', 3.5);
            xx = [min(Rr.bctr) max(Rr.bctr)];
            plot(ax, xx, Rr.ic + Rr.sl * xx, '-', 'Color', COL(k, :), 'LineWidth', 2);
            hl(end + 1) = plot(ax, nan, nan, '-o', 'Color', COL(k, :), 'MarkerFaceColor', COL(k, :)); nl{end + 1} = NAMES{k}; %#ok<SAGROW>
        end
        xlabel(ax, 'distance from start cue (deg)', 'FontSize', 8); ylabel(ax, 'half-rise time (ms)', 'FontSize', 8);
        text(ax, 0.98, 0.03, 'dots = distance bins, lines = precision-weighted fits', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontSize', 6, 'Color', [0.4 0.4 0.4]);
        title(ax, sprintf('%s wavefront: flat = template, rising = propagation', ANAME{a}), 'FontSize', 9);
        set(ax, 'FontSize', 7, 'TickDir', 'out', 'Box', 'off'); xlim(ax, [0 DMAX]); ylim(ax, [100 400]);
        if a == 1, legend(ax, hl, nl, 'Location', 'northwest', 'FontSize', 6, 'Box', 'off', 'NumColumns', 2); end
    end
    ax = nexttile(tl, 23, [1 2]); hold(ax, 'on');
    for a = 1:2
        for k = 1:numel(NAMES)
            if size(RESU, 1) < k || size(RESU, 2) < a || isempty(RESU(k, a).sl), continue; end
            Rr = RESU(k, a); y = k + (a - 1.5) * 0.3;
            plot(ax, min(max(Rr.slCI, -25), 35), [y y], '-', 'Color', COL(k, :), 'LineWidth', 1.5);
            if a == 1, mf = COL(k, :); else, mf = 'w'; end
            plot(ax, Rr.sl, y, 'o', 'Color', COL(k, :), 'MarkerFaceColor', mf, 'MarkerSize', 6, 'LineWidth', 1.2);
        end
    end
    xline(ax, 0, '-', 'template', 'Color', [0.5 0.5 0.5], 'FontSize', 7, 'LabelVerticalAlignment', 'bottom');
    set(ax, 'YDir', 'reverse', 'YTick', 1:numel(NAMES), 'YTickLabel', NAMES, 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
    ylim(ax, [0.4 numel(NAMES) + 0.6]); xlabel(ax, 'onset slope (ms per deg)', 'FontSize', 8);
    title(ax, 'filled V1, open V4 (95% CI)', 'FontSize', 9);
    xlim(ax, [-25 35]);
    title(tl, sprintf('Monkey %s: does modulation start everywhere at once (template) or travel from the start cue (propagation)?', M), 'FontSize', 11, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(OUT, sprintf('spread_%s.png', M)), 'Resolution', 200);
    close(fig); fclose(fid);
    save(fullfile(OUT, sprintf('spread_%s.mat', M)), 'RESU', 'NAMES', 'bctr', 'DMAX');
    fprintf('saved spread_%s.png\n', M);
end

%% ===================================================================
function out = load_g(f, groups, M, a, FBAD_V1)
out = cell(numel(groups), 1);
if ~isfile(f), return; end
D = load(f, 'O', 'TC', 'ppd');
ppd = D.ppd; if M == 'F', ppd(:) = 22.85; end
d = D.O.d .* D.O.sc ./ ppd(D.O.ds)';
ok = isfinite(d) & all(isfinite(D.TC), 2);
if M == 'F' && a == 1, ok = ok & ~ismember(D.O.ch, FBAD_V1); end
for g = 1:numel(groups)
    in = ok & ismember(D.O.ds, groups{g});
    out{g} = struct('d', d(in), 'ch', D.O.ch(in), 'TC', D.TC(in, :));
end
end

function sm = site_mean(X, si, nS)
cnt = accumarray(si, 1, [nS 1]);
sm = zeros(nS, size(X, 2));
for t = 1:size(X, 2), sm(:, t) = accumarray(si, X(:, t), [nS 1]); end
sm = sm ./ cnt; sm(cnt == 0, :) = NaN;
end

function t0 = onset_of(c, tb, late)
lv = mean(c(late)); t0 = NaN;
if ~(lv > 0), return; end
above = c >= lv / 2 & tb >= 40;
run3 = above & [above(2:end) false] & [above(3:end) false false];
i = find(run3, 1);
if ~isempty(i), t0 = tb(i); end
end

function lag = lag_fit(c, F, tb)
% time shift of the reference curve F that best matches c (0-500 ms, free amplitude)
w = tb >= 0 & tb <= 500; best = inf; lag = NaN; F = F(:)'; c = c(:)';
for L = -200:2:200
    Fs = interp1(tb, F, tb - L, 'linear', NaN);
    Fs(tb - L < tb(1)) = 0; Fs(tb - L > tb(end)) = F(end);
    x = Fs(w); y = c(w); A = (x * y') / (x * x');
    if ~(A > 0), continue; end
    e = sum((y - A * x) .^ 2);
    if e < best, best = e; lag = L; end
end
end

function [sl, ic] = fitline(x, y, w)
x = x(:); y = y(:); w = sqrt(w(:)); ok = isfinite(y);
if nnz(ok) < 2, sl = NaN; ic = NaN; return; end
p = ([x(ok) ones(nnz(ok), 1)] .* w(ok)) \ (y(ok) .* w(ok)); sl = p(1); ic = p(2);
end

function c = cmap_green()
n = 256; t = linspace(0, 1, n)';
c = [1 1 1] .* (1 - t) + [0.08 0.45 0.22] .* t;
end

function draw_schematic(ax, a, tb, dctr)
[T, D] = meshgrid(tb, dctr);
if a == 1, t0 = 130 + 0 * D; ttl = 'prediction: template'; else, t0 = 120 + 18 * D; ttl = 'prediction: propagation'; end
H = 1 ./ (1 + exp(-(T - t0) / 15));
imagesc(ax, tb, dctr, H); set(ax, 'YDir', 'normal'); colormap(ax, cmap_green()); clim(ax, [0 1]); hold(ax, 'on');
plot(ax, t0(:, 1), dctr, '--', 'Color', [0.9 0.2 0.6], 'LineWidth', 1);
xlim(ax, [-50 500]); ylim(ax, [0 max(dctr) + 1]);
title(ax, ttl, 'FontSize', 9); ylabel(ax, 'distance from start cue (deg)', 'FontSize', 8);
set(ax, 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
ANM = {'V1', 'V4'};
text(ax, -0.42, 0.5, ANM{a}, 'Units', 'normalized', 'HorizontalAlignment', 'center', 'FontSize', 14, 'FontWeight', 'bold');
end
