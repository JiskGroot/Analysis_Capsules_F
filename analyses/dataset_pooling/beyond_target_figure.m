%% beyond_target_figure.m
% Publication figure (Nature double column, 183 mm) for beyond_target.m.
% Reads results/dataset_pooling/gap/beyond_target/bt_obs_lines.mat (built by
% beyond_target.m) and writes fig/bt_figure.pdf/.png + bt_figure_stats.txt.
%
%  a  schematic of the measure
%  b  T - D vs RF position from the target outline (RF radii), normalised to
%     the on-target level, grey background vs natural scene (city + jungle),
%     V1 / V4 / IT; RFs never reach the distractor
%  c  background-only RFs (x 1.5-4) as % of on-target; filled = late
%     (200-500 ms), open = early (40-100 ms) stimulus control
%  d  grey background, RFs 1-2 radii outside the target: distractor > 2 radii
%     beyond the RF edge vs within 1 radius (just outside the RF)
% Statistics: site = monkey x dataset x channel; mean over sites per monkey,
% N + F = mean of the monkeys; 95% CI from a site bootstrap (within monkey),
% paired across conditions.

if ~exist('NBOOT', 'var'), NBOOT = 2000; end
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
D = fullfile(ROOT, 'results', 'dataset_pooling', 'gap', 'beyond_target');
FIG = fullfile(D, 'fig'); if ~isfolder(FIG), mkdir(FIG); end
load(fullfile(D, 'bt_obs_lines.mat'), 'X');
rng(7);
X.site = X.M + "_" + string(X.k) + "_" + string(X.ch);
X.seesD = X.fO > 0; X.clr = X.xO - 1;
X.bg = repmat("scene", height(X), 1); X.bg(X.pool == "grey") = "grey";
X = X(~X.seesD, :);                                    % RF disc never reaches the distractor
AREAS = {'V1', 'V4', 'IT'}; BG = ["grey", "scene"]; BGL = {'Grey background', 'Natural scene'};
C.grey = [0.15 0.15 0.15]; C.scene = [0.18 0.44 0.71];
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62]; CZ = [0.78 0.78 0.78];
FS = 7; FL = 8; LW = 1.0;

%% ---------------- statistics ----------------
S = struct(); fid = fopen(fullfile(FIG, 'bt_figure_stats.txt'), 'w');
fprintf(fid, 'beyond_target_figure %s, NBOOT %d\n', datestr(now), NBOOT);
for b = 1:2
    for a = 1:3
        q = X(X.bg == BG(b) & X.area == a, :);
        on = q.x >= -3 & q.x <= -1; bgo = q.x >= 1.5 & q.x <= 4;
        far = q.x >= 1 & q.x <= 2 & q.clr > 2; near = q.x >= 1 & q.x <= 2 & q.clr <= 1;
        st = boot_set(q, {on, bgo, far, near}, NBOOT);       % late means + CIs, paired
        ste = boot_set(q, {on, bgo}, 0, 'vE');
        r.on = st.m(1); r.ratio = st.r(2, :); r.early = ste.m(2) / st.m(1);
        r.far = st.r(3, :); r.near = st.r(4, :); r.dnf = st.d43;
        r.nOn = st.n(1); r.nBg = st.n(2); r.nFar = st.n(3); r.nNear = st.n(4);
        S.(BG(b))(a) = r;
        fprintf(fid, '%-5s %s: on-target %+.3f (%d sites); background-only %.0f%% [%.0f %.0f] (%d sites), early %.0f%%; x 1-2 far %.0f%% [%.0f %.0f] (%d), near %.0f%% [%.0f %.0f] (%d), near-far %+.0f%% [%+.0f %+.0f]\n', ...
            BG(b), AREAS{a}, r.on, r.nOn, 100 * r.ratio, r.nBg, 100 * r.early, 100 * r.far, r.nFar, 100 * r.near, r.nNear, 100 * r.dnf);
    end
end
fclose(fid); type(fullfile(FIG, 'bt_figure_stats.txt'));

%% ---------------- figure ----------------
W = 18.3; H = 15.2;
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 W H], 'Color', 'w', ...
    'PaperUnits', 'centimeters', 'PaperSize', [W H], 'PaperPosition', [0 0 W H]);
set(fig, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', FS);
letter = @(x, y, s) annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [x y - 0.5 0.6 0.5], 'String', s, ...
    'EdgeColor', 'none', 'FontSize', 10, 'FontWeight', 'bold', 'FontName', 'Arial', 'Margin', 0, 'VerticalAlignment', 'top');
GRY = [0.35 0.35 0.35];

% ---- a: schematic (units = RF radii; RF radius = 1). Target edge at 0, distractor edge at G ----
G = 12;
ax = axes(fig, 'Units', 'centimeters', 'Position', [1.2 11.35 16.0 3.6]); hold(ax, 'on'); axis(ax, 'equal'); axis(ax, 'off');
ang = linspace(0, 2 * pi, 200);
patch(ax, [1 G - 1 G - 1 1], [-1.6 -1.6 2.4 2.4], [0.5 0.5 0.5], 'FaceAlpha', 0.08, 'EdgeColor', 'none');
patch(ax, -2.6 + 2.6 * cos(ang), 2.0 * sin(ang) .* (1 + 0.05 * cos(3 * ang)), CT, 'EdgeColor', 'none');
patch(ax, G + 2.6 + 2.6 * cos(ang), 2.0 * sin(ang) .* (1 + 0.05 * sin(2 * ang)), CD, 'EdgeColor', 'none');
rf = [-1.8 0; 0 0; 3.2 0; G - 3.2 0; G 0; G + 1.8 0];
for i = 1:size(rf, 1)
    plot(ax, rf(i, 1) + cos(ang), rf(i, 2) + sin(ang), 'k-', 'LineWidth', 0.6);
    plot(ax, rf(i, 1), rf(i, 2), 'k.', 'MarkerSize', 5);
end
text(ax, -2.6, 2.55, 'Target', 'FontSize', FS, 'Color', CT, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
text(ax, G + 2.6, 2.55, 'Distractor', 'FontSize', FS, 'Color', CD, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
text(ax, G / 2, 1.7, 'RFs that see only background', 'FontSize', 6, 'HorizontalAlignment', 'center', 'Color', GRY);
% two position axes: from the target edge (left to right) and from the distractor edge (right to left)
yA = -2.4;
plot(ax, [-3 G / 2 - 0.3], [yA yA], '-', 'Color', CT, 'LineWidth', 0.6);
plot(ax, [G / 2 + 0.3 G + 3], [yA yA], '-', 'Color', CD, 'LineWidth', 0.6);
for tk = [-2 0 2 4]
    plot(ax, [tk tk], yA + [0 0.3], '-', 'Color', CT, 'LineWidth', 0.6); text(ax, tk, yA - 0.6, sprintf('%d', tk), 'FontSize', 6, 'HorizontalAlignment', 'center', 'Color', CT);
    plot(ax, G - [tk tk], yA + [0 0.3], '-', 'Color', CD, 'LineWidth', 0.6); text(ax, G - tk, yA - 0.6, sprintf('%d', tk), 'FontSize', 6, 'HorizontalAlignment', 'center', 'Color', CD);
end
text(ax, 1, yA - 1.5, ['target-aligned: RF radii from target edge ' char(8594)], 'FontSize', 6, 'HorizontalAlignment', 'center', 'Color', CT);
text(ax, G - 1, yA - 1.5, [char(8592) ' distractor-aligned: RF radii from distractor edge'], 'FontSize', 6, 'HorizontalAlignment', 'center', 'Color', CD);
xlim(ax, [-5.6 G + 5.6]); ylim(ax, [-4.4 3.0]);
letter(0.15, H - 0.1, 'a');

% ---- b: profiles, target-aligned (left) and distractor-aligned (right, reversed axis) per area ----
XE = -3:0.5:5; xc = XE(1:end - 1) + 0.25; YL = [-1.4 1.4];
pw = 2.6; pg = 0.12; px0 = 1.55; pstep = 5.65; by = 6.45; bh = 3.35;
for a = 1:3
    for side = 1:2                                       % 1 = target-aligned, 2 = distractor-aligned
        ax = axes(fig, 'Units', 'centimeters', 'Position', [px0 + (a - 1) * pstep + (side - 1) * (pw + pg), by, pw, bh]); hold(ax, 'on');
        sg = 3 - 2 * side;                                % distractor-aligned = same observations, roles swapped: T - D -> -(T - D)
        patch(ax, [1 5 5 1], YL([1 1 2 2]), [0.5 0.5 0.5], 'FaceAlpha', 0.08, 'EdgeColor', 'none');
        if side == 1, oc = CT; else, oc = CD; end
        patch(ax, [-3 0 0 -3], YL(1) + [0 0 0.1 0.1], oc, 'EdgeColor', 'none');
        yline(ax, 0, '-', 'Color', CZ, 'LineWidth', 0.5); yline(ax, sg, ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
        xline(ax, 0, '-', 'Color', CZ, 'LineWidth', 0.5);
        for b = 1:2
            q = X(X.bg == BG(b) & X.area == a, :);
            [mu, lo, hi] = prof(q, XE, NBOOT); nrm = S.(BG(b))(a).on;
            if side == 1, band(ax, xc, mu / nrm, lo / nrm, hi / nrm, C.(BG(b)), LW);
            else, band(ax, xc, -mu / nrm, -hi / nrm, -lo / nrm, C.(BG(b)), LW); end
        end
        xlim(ax, [-3 5]); ylim(ax, YL); fmtax(ax, FS);
        set(ax, 'XTick', [0 2 4], 'YTick', [-1 -0.5 0 0.5 1]);
        if side == 2, set(ax, 'XDir', 'reverse', 'YColor', 'none'); end
        if ~(a == 1 && side == 1), set(ax, 'YTickLabel', []); end
        if side == 1, xlabel(ax, 'RF radii from target', 'FontSize', 6.5, 'Color', CT); else, xlabel(ax, 'RF radii from distractor', 'FontSize', 6.5, 'Color', CD); end
        if a == 1 && side == 1, ylabel(ax, {['T ' char(8722) ' D modulation'], '(fraction of on-target)'}, 'FontSize', FL); end
    end
    annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [px0 + (a - 1) * pstep, by + bh + 0.05, 2 * pw + pg, 0.45], 'String', AREAS{a}, ...
        'EdgeColor', 'none', 'FontSize', FL, 'FontName', 'Arial', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Margin', 0);
end
for b = 1:2
    annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [13.6 + (b - 1) * 2.3, by + bh + 0.55, 2.3, 0.35], 'String', BGL{b}, ...
        'EdgeColor', 'none', 'FontSize', 6.5, 'FontName', 'Arial', 'Color', C.(BG(b)), 'Margin', 0);
end
letter(0.15, by + bh + 0.85, 'b');

% ---- c: background-only modulation ----
ax = axes(fig, 'Units', 'centimeters', 'Position', [1.55 0.8 6.9 3.3]); hold(ax, 'on');
yline(ax, 0, '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5); yline(ax, 100, ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
for a = 1:3
    for b = 1:2
        r = S.(BG(b))(a); xx = a + (b - 1.5) * 0.34;
        bar(ax, xx, 100 * r.ratio(1), 0.3, 'FaceColor', C.(BG(b)), 'EdgeColor', 'none');
        plot(ax, [xx xx], 100 * max(min(r.ratio(2:3), 1.3), -1.0), 'k-', 'LineWidth', 0.6);
        plot(ax, xx, 100 * r.early, 'o', 'MarkerSize', 3, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'w', 'LineWidth', 0.5);
        if r.nBg < 100, text(ax, xx + 0.17, -93, sprintf('n = %d', r.nBg), 'FontSize', 5, 'HorizontalAlignment', 'left', 'Color', GRY); end
    end
end
set(ax, 'XTick', 1:3, 'XTickLabel', AREAS, 'YTick', -100:50:100); xlim(ax, [0.45 3.55]); ylim(ax, [-100 150]); fmtax(ax, FS);
ylabel(ax, {'Background-only RFs', '(% of on-target)'}, 'FontSize', FL);
for b = 1:2
    patch(ax, 0.55 + [0 0.08 0.08 0], 140 - 17 * (b - 1) + [-5 -5 5 5], C.(BG(b)), 'EdgeColor', 'none');
    text(ax, 0.68, 140 - 17 * (b - 1), BGL{b}, 'FontSize', 6, 'VerticalAlignment', 'middle');
end
plot(ax, 2.2, 140, 'o', 'MarkerSize', 3, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'w', 'LineWidth', 0.5);
text(ax, 2.3, 140, ['early window (40' char(8211) '100 ms)'], 'FontSize', 6, 'VerticalAlignment', 'middle');
letter(0.15, 4.85, 'c');

% ---- d: distractor just outside the RF (grey background) ----
ax = axes(fig, 'Units', 'centimeters', 'Position', [11.0 0.8 6.9 3.3]); hold(ax, 'on');
yline(ax, 0, '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5); yline(ax, 100, ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
for a = 1:3
    r = S.grey(a); x1 = a - 0.17; x2 = a + 0.17;
    plot(ax, [x1 x2], 100 * [r.far(1) r.near(1)], '-', 'Color', [0.65 0.65 0.65], 'LineWidth', 0.6);
    plot(ax, [x1 x1], 100 * r.far(2:3), '-', 'Color', C.grey, 'LineWidth', 0.6); plot(ax, [x2 x2], 100 * r.near(2:3), '-', 'Color', CD, 'LineWidth', 0.6);
    plot(ax, x1, 100 * r.far(1), 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', C.grey, 'MarkerEdgeColor', 'w', 'LineWidth', 0.4);
    plot(ax, x2, 100 * r.near(1), 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', CD, 'MarkerEdgeColor', 'w', 'LineWidth', 0.4);
    if r.dnf(3) < 0 || r.dnf(2) > 0
        yb = 100 * max(r.far(3), r.near(3)) + 6;
        plot(ax, [x1 x1 x2 x2], yb + [-2 0 0 -2], 'k-', 'LineWidth', 0.5);
        text(ax, a, yb + 1, '*', 'FontSize', 9, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
end
set(ax, 'XTick', 1:3, 'XTickLabel', AREAS, 'YTick', 0:25:125); xlim(ax, [0.45 3.55]); ylim(ax, [-5 165]); fmtax(ax, FS);
ylabel(ax, {['RFs 1' char(8211) '2 radii outside target'], '(% of on-target)'}, 'FontSize', FL);
text(ax, 0.55, 158, 'Grey background', 'FontSize', 6, 'FontWeight', 'bold', 'Color', GRY, 'VerticalAlignment', 'middle');
plot(ax, 0.6, 142, 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', C.grey, 'MarkerEdgeColor', 'w'); text(ax, 0.7, 142, 'distractor > 2 radii beyond RF', 'FontSize', 6, 'VerticalAlignment', 'middle');
plot(ax, 0.6, 128, 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', CD, 'MarkerEdgeColor', 'w'); text(ax, 0.7, 128, 'distractor just outside RF', 'FontSize', 6, 'VerticalAlignment', 'middle');
letter(9.6, 4.85, 'd');

print(fig, fullfile(FIG, 'bt_figure.pdf'), '-dpdf', '-painters');
print(fig, fullfile(FIG, 'bt_figure.png'), '-dpng', '-r300');
close(fig);

%% ===================================================================
function st = boot_set(q, masks, NB, fld)
% per-site means for each mask; N+F mean of monkeys; ratios to mask 1; paired site bootstrap
if nargin < 4, fld = 'v'; end
[u, ~, sid] = unique(q.site); mk = 1 + (extractBefore(u, "_") == "F"); ns = numel(u); K = numel(masks);
V = nan(ns, K); st.n = zeros(1, K);
for k = 1:K
    g = masks{k}; V(:, k) = accumarray(sid(g), q.(fld)(g), [ns 1], @mean, NaN); st.n(k) = nnz(isfinite(V(:, k)));
end
w = ones(ns, 1); st.m = arrayfun(@(k) wpool(V(:, k), mk, w), 1:K);
st.r = nan(K, 3); st.r(:, 1) = st.m(:) / st.m(1); st.d43 = [NaN NaN NaN];
if K >= 4, st.d43(1) = (st.m(4) - st.m(3)) / st.m(1); end
if NB == 0, return; end
bs = nan(NB, K);
for i = 1:NB, w = rsw(mk); bs(i, :) = arrayfun(@(k) wpool(V(:, k), mk, w), 1:K); end
R = bs ./ bs(:, 1);
st.r(:, 2:3) = prctile(R, [2.5 97.5])';
if K >= 4, st.d43(2:3) = prctile(R(:, 4) - R(:, 3), [2.5 97.5]); end
end

function m = wpool(v, mk, w)
c = [];
for M = 1:2
    s = mk == M & isfinite(v) & w > 0;
    if nnz(s) >= 3, c(end + 1) = sum(w(s) .* v(s)) / sum(w(s)); end %#ok<AGROW>
end
m = mean(c); if isempty(c), m = NaN; end
end

function w = rsw(mk)
w = zeros(numel(mk), 1);
for M = 1:2
    s = find(mk == M); if isempty(s), continue; end
    w = w + accumarray(s(randi(numel(s), numel(s), 1)), 1, [numel(mk) 1]);
end
end

function [mu, lo, hi] = prof(q, E, NB)
nb = numel(E) - 1; mu = nan(1, nb); lo = mu; hi = mu;
[~, ~, b] = histcounts(q.x, E);
for i = 1:nb
    g = b == i; if nnz(g) < 20, continue; end
    [u, ~, gg] = unique(q.site(g)); sm = accumarray(gg, q.v(g), [], @mean); mk = 1 + (extractBefore(u, "_") == "F");
    if numel(sm) < 8, continue; end
    mu(i) = wpool(sm, mk, ones(numel(sm), 1));
    bs = zeros(NB, 1); for k = 1:NB, bs(k) = wpool(sm, mk, rsw(mk)); end
    lo(i) = prctile(bs, 2.5); hi(i) = prctile(bs, 97.5);
end
end

function band(ax, x, mu, lo, hi, col, lw)
ok = isfinite(mu) & isfinite(lo); if ~any(ok), return; end
d = diff([0 ok 0]); s0 = find(d == 1); e0 = find(d == -1) - 1;
for r = 1:numel(s0)
    k = s0(r):e0(r);
    if numel(k) > 1, fill(ax, [x(k) fliplr(x(k))], [lo(k) fliplr(hi(k))], col, 'EdgeColor', 'none', 'FaceAlpha', 0.18); end
    plot(ax, x(k), mu(k), '-', 'Color', col, 'LineWidth', lw);
end
end

function fmtax(ax, fs)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', fs, 'LineWidth', 0.5, 'TickLength', [0.02 0.02], 'XColor', 'k', 'YColor', 'k', 'Layer', 'top');
end
