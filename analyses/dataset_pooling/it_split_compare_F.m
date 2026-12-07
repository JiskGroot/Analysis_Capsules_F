%% it_split_compare_F.m
% Monkey F: compare the two V4/IT array splits.
%   code split  : V4 arrays 14-16, IT 9-13 (Paolo / Fig. 4c,d; used so far)
%   table split : V4 array 16 only, IT 9-15 (handwritten 'Figaro's implant'
%                 table, data/Figaro/Surgery 2023-12-05/IMG_2859, IMG_2865)
% Needs it_profile.mat + it_profile_tsplit.mat (it_array_profile.m) and
% gA/gA_areas.mat + gA/gA_areas_tsplit.mat (gA_areas.m, F_SPLIT='table').
% Output: results/dataset_pooling/it_profile/it_split_compare_F.png

OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
FIG = fullfile(OUT, 'it_profile');
P0 = load(fullfile(FIG, 'it_profile.mat')); P1 = load(fullfile(FIG, 'it_profile_tsplit.mat'));
A0 = load(fullfile(OUT, 'gA', 'gA_areas.mat')); A1 = load(fullfile(OUT, 'gA', 'gA_areas_tsplit.mat'));
P = P0.PROF.F; A = P.A;
SPL = {'Code split (V4 = 14-16)', 'Table split (V4 = 16)'};
CV4 = [0.20 0.45 0.80]; CIT = [0.85 0.40 0.10]; CV1 = [0.15 0.55 0.30];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 18 15], 'Visible', 'off', ...
    'DefaultAxesFontSize', 7, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
tl = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

%% row 1: per-array values (arrays 9-16), coloured by area under each split
Ah = A(A.array >= 9, :);
VAR = {'rfSize', 'RF size (deg)'; 'onsetLat', 'Visual onset (ms)'; 'attLate', 'Attention 200-500 ms'};
for v = 1:3
    ax = nexttile(tl); hold(ax, 'on');
    for i = 1:height(Ah)
        a = Ah.array(i); y = Ah.(VAR{v, 1})(i);
        c0 = CIT; if ismember(a, 14:16), c0 = CV4; end
        c1 = CIT; if a == 16, c1 = CV4; end
        bar(ax, i - 0.18, y, 0.34, 'FaceColor', c0, 'EdgeColor', 'none');
        bar(ax, i + 0.18, y, 0.34, 'FaceColor', 1 - 0.5 * (1 - c1), 'EdgeColor', c1, 'LineWidth', 0.6);
        fprintf('array %d: code %s, table %s\n', a, mat2str(c0), mat2str(c1));
    end
    set(ax, 'XTick', 1:height(Ah), 'XTickLabel', string(Ah.array), 'XLim', [0.4 height(Ah) + 0.6]);
    xlabel(ax, 'Array (array 14: < 3 good sites)'); ylabel(ax, VAR{v, 2});
    if v == 1, title(ax, 'Left bar: code split, right bar: table split', 'FontWeight', 'normal'); end
end

%% row 2: attention time course per area (pool A), both splits
tb = A0.RES.F_IT.tbin;
for s = 1:2
    if s == 1, R = A0.RES; else, R = A1.RES; end
    ax = nexttile(tl); hold(ax, 'on');
    NM = {'F_V1_targeted', 'F_V4', 'F_IT'}; CC = [CV1; CV4; CIT]; LB = {'V1 targeted', 'V4', 'IT'};
    for k = 1:3
        X = R.(NM{k}); y = X.tc(end, :); e = X.tcse(end, :);
        fill(ax, [tb fliplr(tb)], [y + e fliplr(y - e)], CC(k, :), 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        plot(ax, tb, y, 'Color', CC(k, :), 'LineWidth', 1.3, 'DisplayName', sprintf('%s (%d sites)', LB{k}, X.nSite(end)));
    end
    yline(ax, 0, 'Color', [.75 .75 .75], 'HandleVisibility', 'off'); xline(ax, 0, ':', 'HandleVisibility', 'off');
    set(ax, 'XLim', [-100 500], 'YLim', [-0.05 0.2]); xlabel(ax, 'Time (ms)'); ylabel(ax, 'P attended - S attended');
    title(ax, SPL{s}, 'FontWeight', 'normal'); legend(ax, 'Location', 'northwest', 'Box', 'off', 'FontSize', 6);
end
% late estimates with 95% CI
ax = nexttile(tl); hold(ax, 'on');
for s = 1:2
    if s == 1, R = A0.RES; else, R = A1.RES; end
    V = R.F_V4; I = R.F_IT; xo = (s - 1) * 0.25 - 0.125;
    errorbar(ax, 1 + xo, V.est(end), V.est(end) - V.CI(end, 1), V.CI(end, 2) - V.est(end), 'o', 'Color', CV4, ...
        'MarkerFaceColor', CV4 * (s == 1) + [1 1 1] * (s == 2), 'CapSize', 3);
    errorbar(ax, 2 + xo, I.est(end), I.est(end) - I.CI(end, 1), I.CI(end, 2) - I.est(end), 'o', 'Color', CIT, ...
        'MarkerFaceColor', CIT * (s == 1) + [1 1 1] * (s == 2), 'CapSize', 3);
end
set(ax, 'XTick', [1 2], 'XTickLabel', {'V4', 'IT'}, 'XLim', [0.5 2.5]); ylabel(ax, 'Attention 200-500 ms (95% CI)');
title(ax, 'Filled: code split, open: table split', 'FontWeight', 'normal');

%% row 3: IT site relations under both splits
for s = 1:2
    if s == 1, Q = P0.PROF.F; else, Q = P1.PROF.F; end
    ax = nexttile(tl); hold(ax, 'on');
    good = Q.snr >= P0.SNR_TH; it = Q.area == 3 & good & Q.rfok & isfinite(Q.lat);
    itA = unique(Q.arr(it))'; cm = lines(numel(itA));
    for k = 1:numel(itA)
        ss = it & Q.arr == itA(k);
        scatter(ax, Q.lat(ss), Q.sz(ss), 10, cm(k, :), 'filled', 'MarkerFaceAlpha', 0.7, 'DisplayName', sprintf('array %d', itA(k)));
    end
    xlabel(ax, 'Visual onset (ms)'); ylabel(ax, 'IT RF size (deg)');
    title(ax, sprintf('%s: IT n = %d, rho %.2f (P %.2g)', strtok(SPL{s}, '('), sum(it), Q.rho(1, 1), Q.rho(1, 2)), 'FontWeight', 'normal');
    lg = legend(ax, 'Location', 'northwest', 'Box', 'off', 'FontSize', 5.5); lg.ItemTokenSize = [6 6];
end
ax = nexttile(tl); axis(ax, 'off');
txt = {'Table split moves array 15 (and 14) to IT.', '', ...
    sprintf('Array 15: RF %.1f°, ecc %.1f°, onset %.0f ms', A.rfSize(A.array == 15), A.rfEcc(A.array == 15), A.onsetLat(A.array == 15)), ...
    sprintf('Array 16: RF %.1f°, ecc %.1f°, onset %.0f ms', A.rfSize(A.array == 16), A.rfEcc(A.array == 16), A.onsetLat(A.array == 16)), ...
    sprintf('Array 13: RF %.1f°, ecc %.1f°, onset %.0f ms', A.rfSize(A.array == 13), A.rfEcc(A.array == 13), A.onsetLat(A.array == 13)), ...
    sprintf('IT arrays 9-12: onset %.0f-%.0f ms', min(A.onsetLat(ismember(A.array, 9:12))), max(A.onsetLat(ismember(A.array, 9:12))))};
text(ax, 0, 0.9, txt, 'FontSize', 7, 'VerticalAlignment', 'top');
title(tl, 'Monkey F: code split vs surgery-table split of arrays 9-16', 'FontSize', 8);
exportgraphics(fig, fullfile(FIG, 'it_split_compare_F.png'), 'Resolution', 220); close(fig);
