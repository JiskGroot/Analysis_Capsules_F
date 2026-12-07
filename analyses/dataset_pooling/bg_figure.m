%% bg_figure.m
% Main figure: does attentional modulation stay in the target object, or does it
% extend into the background up to the distractor?  Uses bg_extent.m outputs.
%
% Key RFs: "clear background" = the whole RF disc lies on the background, touching
% neither object, and the RF is nearer the target (dT < dD). Their T - D cannot
% come from the object entering the RF.
% Predictions for these RFs (T - D as % of the on-target value):
%   object-bound          0 at every distance
%   fixed reach           a [exp(-dT/L) - exp(-dD/L)]: falls with absolute distance
%   until the distractor  high wherever the RF is nearer the target; the extent
%                         scales with the target-distractor separation, so it is a
%                         function of relative position s = dT / (dT + dD) only:
%                         a [1 - 2 Phi((s - 0.5)/sigma)]
% Model comparison: 10-fold cross-validation over electrodes (each electrode =
% one monkey x channel, pooled over data sets), electrode-weighted least squares.
% Stats: per bin, mean over observations per electrode, mean over electrodes per
% monkey, mean of the two monkeys; 95% CI by bootstrapping electrodes within
% monkey (1,000). On-target reference recomputed in every bootstrap sample.
% Pooled curves use the animal sets (grey: comp_nat, nat_9pos4; scene: comp_back100,
% comp_half, back_grid4, back_grid_half_NEW1); lines_dist (N only) is shown per
% data set in the summary and in its own supplementary figure.
% Output: results/dataset_pooling/gap/bg_extent/fig/bge_main.pdf/.png, bge_stats.txt

NB = 1000; rng(1);
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
CACHE = fullfile(OUT, 'sameobj', 'cache'); RD = fullfile(OUT, 'gap', 'bg_extent'); FIG = fullfile(RD, 'fig');
if ~isfolder(FIG), mkdir(FIG); end
DSL = {'comp_nat', 'nat_9pos4', 'lines_dist', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
POOLED = {'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
AREAS = {'V1', 'V4', 'IT'}; PN = {'grey', 'scene'}; PNL = {'Grey background', 'Natural scene'};
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62]; CZ = [0.82 0.82 0.82]; CK = [0.12 0.12 0.12]; CE = [0.55 0.55 0.55];
CG = [0.12 0.12 0.12]; CS = [0.20 0.45 0.75];
GAPC = {[0.78 0.84 0.92; 0.45 0.60 0.80; 0.13 0.30 0.58], [0.80 0.80 0.80; 0.52 0.52 0.52; 0.15 0.15 0.15]};   % gap small -> large
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');

%% ---------------- load ----------------
X = cell(numel(DSL), 1);
for k = 1:numel(DSL), L_ = load(fullfile(RD, sprintf('bge_obs_%s.mat', DSL{k})), 'X'); X{k} = L_.X; end
X = vertcat(X{:});
for v_ = {'dT', 'dD', 'fT', 'fD', 'late', 'lateSw', 'early', 'earlySw', 'r'}, X.(v_{1}) = double(X.(v_{1})); end
X.key = X.M + "_" + string(X.ch); X.mk = 1 + (X.M == "F");
X.v = X.late - X.lateSw; X.vE = X.early - X.earlySw;
X.on = X.fT == 1 & X.fD == 0;
X.clear = X.fT == 0 & X.fD == 0 & X.dT > 0 & X.dD > 0 & X.dT < X.dD;
X.s = X.dT ./ (X.dT + X.dD); X.G = X.dT + X.dD;
X.inPool = ismember(X.ds, POOLED);
fid = fopen(fullfile(FIG, 'bge_stats.txt'), 'w');
pf = @(varargin) fprintf(fid, varargin{:});
pf('bg_extent: late 200-500 ms T - D (same picture, roles swapped), %% of on-target. Clear background = RF disc touches neither object, RF nearer the target.\n');
pf('Electrode = monkey x channel (pooled over data sets); mean of monkeys; 95%% CI bootstrap electrodes within monkey (%d).\n', NB);

%% ---------------- numbers: pooled per background x area ----------------
XL = {[0.5 4], [1 6], [3 11]}; BW = [0.5 0.75 1.5];          % x range and bin width (deg) per area
RES = [];
for p = 1:2
    for a = 1:3
        Q = X(X.inPool & X.pool == PN{p} & X.area == a, :);
        on = Q.on; cl = Q.clear;
        gmed = median(Q.G(cl)); GE = [0 gmed inf];
        [ref, refci] = bstat(Q, on, [], NB);
        refE = bstat(Q, on, on, 0, 'vE');
        [bgv, bgci] = bstat(Q, cl, on, NB);
        [bgE, bgEci] = bstat(Q, cl, on, NB, 'vE');
        E = XL{a}(1):BW(a):XL{a}(2); xc = E(1:end - 1) + BW(a) / 2;
        P = struct('m', [], 'lo', [], 'hi', []); P = repmat(P, 1, 2);
        for g = 1:2
            sel = cl & Q.G >= GE(g) & Q.G < GE(g + 1);
            [P(g).m, P(g).lo, P(g).hi] = bprof(Q, sel, on, Q.dT, E, NB, 'v');
        end
        PE = bprof(Q, cl, on, Q.dT, E, 0, 'vE');
        MC = models(Q(cl, :), ref, NB);
        R_ = struct('ref', ref, 'refci', refci, 'refE', refE, 'bg', bgv, 'bgci', bgci, 'bgE', bgE, 'bgEci', bgEci, 'gmed', gmed, ...
            'E', E, 'xc', xc, 'P', {P}, 'PE', PE, 'MC', MC, 'nE', numel(unique(Q.key(cl))), 'nObs', nnz(cl), 'nEon', numel(unique(Q.key(on))));
        if isempty(RES), RES = R_; else, RES(p, a) = R_; end
        pf('\n%s %s: on-target T - D %+.4f [%+.4f %+.4f] (%d electrodes); on-target early = %.1f%% of late\n', PN{p}, AREAS{a}, ref, refci, R_.nEon, refE);
        pf('   clear background, nearer the target: late %5.1f%% [%5.1f %5.1f], early %5.1f%% [%5.1f %5.1f]; %d electrodes, %d obs\n', ...
            bgv, bgci, bgE, bgEci, R_.nE, R_.nObs);
        pf('   median gap (RF-centre dT + dD) %.1f deg; vs distance from target edge (bins %s deg):\n', gmed, mat2str(E));
        pf('      distractor near: %s\n      distractor far : %s\n      early (all)    : %s\n', sprintf('%6.0f', P(1).m), sprintf('%6.0f', P(2).m), sprintf('%6.0f', PE));
        pf('   CV R^2 (x100; object-bound = 0): fixed reach %.2f [%.2f %.2f] (L = %.2f deg), until the distractor %.2f [%.2f %.2f] (sigma = %.3f); until - fixed %+.2f [%+.2f %+.2f]\n', ...
            100 * MC.r2(1), 100 * MC.r2ci(:, 1), MC.L, 100 * MC.r2(2), 100 * MC.r2ci(:, 2), MC.sig, 100 * MC.d, 100 * MC.dci);
    end
end
% per data set (incl. lines_dist)
DSR = nan(numel(DSL), 3, 2);
pf('\nPer data set, clear background (%% of that data set''s on-target value):\n');
for k = 1:numel(DSL)
    for a = 1:3
        Q = X(X.ds == DSL{k} & X.area == a, :);
        if numel(unique(Q.key(Q.clear))) < 10, continue; end
        DSR(k, a, 1) = bstat(Q, Q.clear, Q.on, 0); DSR(k, a, 2) = bstat(Q, Q.clear, Q.on, 0, 'vE');
        pf('   %-20s %s  late %6.1f%%  early %6.1f%%  (%d electrodes, %d obs)\n', DSL{k}, AREAS{a}, DSR(k, a, 1), DSR(k, a, 2), numel(unique(Q.key(Q.clear))), nnz(Q.clear));
    end
end
save(fullfile(FIG, 'bge_results.mat'), 'RES', 'DSR', 'DSL');

%% ---------------- figure ----------------
W = 18.3; H = 13.8;
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 W H], 'Color', 'w', 'PaperUnits', 'centimeters', ...
    'PaperSize', [W H], 'PaperPosition', [0 0 W H], 'Renderer', 'painters');
plab = @(x, y, s) annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [x y - 0.5 0.6 0.5], 'String', s, 'EdgeColor', 'none', ...
    'FontSize', 10, 'FontWeight', 'bold', 'Margin', 0, 'VerticalAlignment', 'top');
CN = [0.62 0.74 0.88]; CF = [0.10 0.29 0.56];                  % distractor near / far (grey rows)
CNs = [0.72 0.72 0.72]; CFs = [0.20 0.20 0.20];                % same, natural-scene rows

% ---- a: hypotheses (cartoon + prediction for clear-background RFs)
yA = 9.35; HT = {'Object-bound', 'Fixed reach', 'Until the distractor'};
for h = 1:3
    x0 = 0.55 + (h - 1) * 3.2;
    ax = axes(fig, 'Units', 'centimeters', 'Position', [x0, yA + 2.05, 2.95, 1.75], 'Visible', 'off'); hold(ax, 'on');
    xlim(ax, [0 10]); ylim(ax, [0 3]);
    xx = linspace(0, 10, 300); yy = linspace(0, 3, 90); [XX, YY] = meshgrid(xx, yy);
    dT_ = max(sqrt((XX - 2.2) .^ 2 + (YY - 1.5) .^ 2 / 1.3) - 0.9, 0); dD_ = max(sqrt((XX - 7.8) .^ 2 + (YY - 1.5) .^ 2 / 1.3) - 0.9, 0);
    switch h
        case 1, F = double(dT_ == 0);
        case 2, F = exp(-dT_ / 1.2) .* (dD_ > 0);
        case 3, F = (dT_ < dD_) .* (0.75 + 0.25 * (dT_ == 0));
    end
    imagesc(ax, xx, yy, F); colormap(ax, [linspace(1, 0.96, 64)', linspace(1, 0.78, 64)', linspace(1, 0.50, 64)']); clim(ax, [0 1]);
    t_ = linspace(0, 2 * pi, 80);
    plot(ax, 2.2 + 0.9 * cos(t_), 1.5 + 0.9 * 1.14 * sin(t_), '-', 'Color', CT, 'LineWidth', 1.2);
    fill(ax, 7.8 + 0.9 * cos(t_), 1.5 + 0.9 * 1.14 * sin(t_), [1 1 1], 'EdgeColor', CD, 'LineWidth', 1.2);
    text(ax, 2.2, 1.5, 'T', 'FontSize', 7, 'Color', CT, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    text(ax, 7.8, 1.5, 'D', 'FontSize', 7, 'Color', CD, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    text(ax, 5, 3.3, HT{h}, 'FontSize', 7.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    ax = axes(fig, 'Units', 'centimeters', 'Position', [x0 + 0.55, yA + 0.45, 2.3, 1.3]); hold(ax, 'on');
    plot(ax, [0 5], [0 0], '-', 'Color', CZ, 'LineWidth', 0.5);
    Gs = [3.5 9];
    for gi = 1:2
        G_ = Gs(gi); d = linspace(0.35, min(G_ / 2, 5), 100);
        switch h
            case 1, y = zeros(size(d));
            case 2, y = 100 * (exp(-d / 1.3) - exp(-(G_ - d) / 1.3)) / (1 - exp(-G_ / 1.3));
            case 3, y = 100 * (1 - 2 * normcdf((d / G_ - 0.5) / 0.05));
        end
        cc = CN; if gi == 2, cc = CF; end
        plot(ax, d, y, '-', 'Color', cc, 'LineWidth', 1.3);
    end
    fmt(ax); xlim(ax, [0 5]); ylim(ax, [-15 115]); set(ax, 'XTick', [], 'YTick', [0 100]);
    xlabel(ax, 'Distance from T', 'FontSize', 7);
    if h == 1, ylabel(ax, ['T' char(8722) 'D (%)'], 'FontSize', 7); end
end
axl = axes(fig, 'Units', 'centimeters', 'Position', [0.55, yA - 0.35, 9.4, 0.35], 'Visible', 'off'); hold(axl, 'on'); xlim(axl, [0 1]); ylim(axl, [0 1]);
plot(axl, [0.06 0.11], [0.5 0.5], '-', 'Color', CN, 'LineWidth', 1.3); text(axl, 0.125, 0.5, 'distractor near (small gap)', 'FontSize', 6.5);
plot(axl, [0.47 0.52], [0.5 0.5], '-', 'Color', CF, 'LineWidth', 1.3); text(axl, 0.535, 0.5, 'distractor far (large gap)', 'FontSize', 6.5);
plab(0.05, H - 0.1, 'a');

% ---- b: example picture with clear-background V1 RFs
[I, pT, pD, zc, rc, sv, ppd, gv] = example_pic(X, CACHE, OUT);
ax = axes(fig, 'Units', 'centimeters', 'Position', [10.55, yA - 0.35, 7.45, 4.1]); hold(ax, 'on');
if ~isempty(I), image(ax, 'XData', (1:size(I, 2)) - size(I, 2) / 2, 'YData', size(I, 1) / 2 - (1:size(I, 1)), 'CData', I); end
plot(ax, real([pD; pD(1)]), imag([pD; pD(1)]), '-', 'Color', CD, 'LineWidth', 1.1);
plot(ax, real([pT; pT(1)]), imag([pT; pT(1)]), '-', 'Color', CT, 'LineWidth', 1.1);
t_ = exp(1i * linspace(0, 2 * pi, 60));
[~, ord] = sort(sv, 'descend');
for i = ord(:)'
    plot(ax, real(zc(i) + rc(i) * t_), imag(zc(i) + rc(i) * t_), '-', 'Color', [1 0.86 0.30], 'LineWidth', 0.6);
end
ap = [pT; pD; zc + rc; zc - rc]; xr = [min(real(ap)) max(real(ap))]; yr = [min(imag(ap)) max(imag(ap))];
w = max(diff(xr), diff(yr) * 7.45 / 4.1) / 2 * 1.08; cx = mean(xr); cy = mean(yr);
axis(ax, 'equal'); xlim(ax, cx + [-w w]); ylim(ax, cy + [-w w] * 4.1 / 7.45); axis(ax, 'off');
plot(ax, cx + w * 0.94 - [2 * ppd 0], (cy - w * 4.1 / 7.45 * 0.88) * [1 1], 'w-', 'LineWidth', 1.8);
text(ax, cx + w * 0.94 - ppd, cy - w * 4.1 / 7.45 * 0.88, ['2' char(176)], 'Color', 'w', 'FontSize', 6.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
text(ax, 0, 1.01, 'V1 RFs on clear background (touching neither animal)', 'Units', 'normalized', 'Color', [0.25 0.25 0.25], 'FontSize', 6.5, 'VerticalAlignment', 'bottom');
plab(10.1, H - 0.1, 'b');

% ---- c, d: T - D vs distance from the target edge, distractor near vs far
hR = 2.4; wB = 4.7; gx = 0.85; yC = 4.95; yD = 1.0;
for p = 1:2
    cn = CN; cf = CF; if p == 2, cn = CNs; cf = CFs; end
    for a = 1:2
        R = RES(p, a); yy_ = yC; if p == 2, yy_ = yD; end
        ax = axes(fig, 'Units', 'centimeters', 'Position', [1.5 + (a - 1) * (wB + gx), yy_, wB, hR]); hold(ax, 'on');
        plot(ax, XL{a}, [0 0], '-', 'Color', CZ, 'LineWidth', 0.5); plot(ax, XL{a}, [100 100], ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.6);
        band(ax, R.xc, R.P(1).m, R.P(1).lo, R.P(1).hi, cn, 1.3);
        band(ax, R.xc, R.P(2).m, R.P(2).lo, R.P(2).hi, cf, 1.3);
        plot(ax, R.xc, R.PE, '--', 'Color', CE, 'LineWidth', 0.8);
        fmt(ax); xlim(ax, XL{a}); ylim(ax, [-110 190]); set(ax, 'YTick', [-100 -50 0 50 100 150]);
        if p == 1, title(ax, AREAS{a}, 'FontSize', 8, 'FontWeight', 'normal'); end
        xlabel(ax, ['RF centre to target edge (' char(176) ')'], 'FontSize', 7.5);
        if a == 1, ylabel(ax, {PNL{p}, ['T' char(8722) 'D (% of on target)']}, 'FontSize', 7.5); end
        text(ax, XL{a}(2), 187, sprintf('gap < %.0f%s', R.gmed, char(176)), 'FontSize', 6.5, 'Color', cn, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
        text(ax, XL{a}(2), 163, sprintf('gap > %.0f%s', R.gmed, char(176)), 'FontSize', 6.5, 'Color', cf, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
        if a == 1, text(ax, XL{a}(1) + 0.03 * diff(XL{a}), -107, ['dashed: 40' char(8211) '100 ms'], 'FontSize', 6.5, 'Color', CE, 'VerticalAlignment', 'bottom'); end
    end
end
plab(0.05, yC + hR + 0.75, 'c'); plab(0.05, yD + hR + 0.45, 'd');

% ---- e: clear-background modulation per area, grey vs scene; f: model comparison
yE = yC; hE = hR;
ax = axes(fig, 'Units', 'centimeters', 'Position', [13.45, yE, 4.55, hE]); hold(ax, 'on');
plot(ax, [0.5 3.5], [0 0], '-', 'Color', CZ, 'LineWidth', 0.5); plot(ax, [0.5 3.5], [100 100], ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.6);
off = [-0.17 0.17]; pc_ = {CG, CS};
gds = find(ismember(DSL, {'comp_nat', 'nat_9pos4', 'lines_dist'})); sds = setdiff(1:numel(DSL), gds);
for p = 1:2
    dsi = gds; if p == 2, dsi = sds; end
    for a = 1:3
        R = RES(p, a); x = a + off(p); v_ = DSR(dsi, a, 1); v_ = v_(isfinite(v_));
        scatter(ax, x + 0.09 + linspace(-0.03, 0.03, numel(v_)), v_, 6, pc_{p}, 'o', 'MarkerEdgeColor', pc_{p}, 'LineWidth', 0.4);
        plot(ax, [x x] - 0.03, R.bgci, '-', 'Color', pc_{p}, 'LineWidth', 1.0);
        plot(ax, x - 0.03, R.bg, 'o', 'MarkerSize', 4.8, 'MarkerFaceColor', pc_{p}, 'MarkerEdgeColor', 'w', 'LineWidth', 0.4);
        plot(ax, x - 0.03, R.bgE, 'd', 'MarkerSize', 3.6, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', pc_{p}, 'LineWidth', 0.7);
    end
end
fmt(ax); xlim(ax, [0.5 3.5]); ylim(ax, [-110 190]); set(ax, 'XTick', 1:3, 'XTickLabel', AREAS, 'YTick', [-100 -50 0 50 100 150]);
ylabel(ax, {'Clear background', ['T' char(8722) 'D (% of on target)']}, 'FontSize', 7.5);
text(ax, 0.58, 187, 'grey', 'FontSize', 6.5, 'Color', CG, 'VerticalAlignment', 'top');
text(ax, 1.05, 187, 'natural scene', 'FontSize', 6.5, 'Color', CS, 'VerticalAlignment', 'top');
plot(ax, 0.64, 150, 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', [0.4 0.4 0.4], 'MarkerEdgeColor', 'none'); text(ax, 0.72, 150, ['200' char(8211) '500'], 'FontSize', 6, 'Color', [0.4 0.4 0.4]);
plot(ax, 1.55, 150, 'd', 'MarkerSize', 3.2, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.4 0.4 0.4]); text(ax, 1.63, 150, ['40' char(8211) '100 ms'], 'FontSize', 6, 'Color', [0.4 0.4 0.4]);
plot(ax, 2.6, 150, 'o', 'MarkerSize', 2.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.4 0.4 0.4]); text(ax, 2.68, 150, 'data set', 'FontSize', 6, 'Color', [0.4 0.4 0.4]);
plab(12.6, yE + hE + 0.75, 'e');
ax = axes(fig, 'Units', 'centimeters', 'Position', [13.45, yD, 4.55, hR]); hold(ax, 'on');
MCOL = [0.62 0.62 0.62; 0.20 0.20 0.20];
for p = 1:2
    for a = 1:3
        MC = RES(p, a).MC; x0 = a + (p - 1.5) * 0.42;
        for mi = 1:2
            x = x0 + (mi - 1.5) * 0.15;
            bar(ax, x, 100 * MC.r2(mi), 0.14, 'FaceColor', MCOL(mi, :), 'EdgeColor', 'none');
            plot(ax, [x x], 100 * MC.r2ci(:, mi), '-', 'Color', pc_{p}, 'LineWidth', 0.8);
        end
    end
end
plot(ax, [0.5 3.5], [0 0], '-', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.5);
fmt(ax); xlim(ax, [0.5 3.5]); set(ax, 'XTick', [1 2 3] - 0.18, 'XTickLabel', {}, 'YTick', 0:4:16); ylim(ax, [-1 20]);
set(ax, 'XTick', sort([(1:3) - 0.21, (1:3) + 0.21]), 'XTickLabel', repmat({'grey', 'scene'}, 1, 3), 'XTickLabelRotation', 0, 'FontSize', 6);
ylabel(ax, {'Cross-validated R^2 (%)', '(object-bound = 0)'}, 'FontSize', 7.5);
for a = 1:3, text(ax, a, 20, AREAS{a}, 'FontSize', 7.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top'); end
text(ax, 0.55, 17.2, [char(9632) ' fixed reach'], 'FontSize', 6.5, 'Color', MCOL(1, :) * 0.85, 'Interpreter', 'none');
text(ax, 0.55, 15.4, [char(9632) ' until the distractor'], 'FontSize', 6.5, 'Color', MCOL(2, :), 'Interpreter', 'none');
plab(12.6, yD + hR + 0.75, 'f');

print(fig, fullfile(FIG, 'bge_main.pdf'), '-dpdf', '-painters');
print(fig, fullfile(FIG, 'bge_main.png'), '-dpng', '-r300');
close(fig);

%% ---------------- supplementary: every data set separately ----------------
DSN = {'comp\_nat (grey)', 'nat\_9pos4 (grey)', 'lines\_dist (grey, N)', 'comp\_back100 (scene)', 'comp\_half (scene)', 'back\_grid4 (scene)', 'back\_grid\_half\_NEW1 (scene)'};
W2 = 18.3; H2 = 21.6; NB2 = 500;
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 W2 H2], 'Color', 'w', 'PaperUnits', 'centimeters', ...
    'PaperSize', [W2 H2], 'PaperPosition', [0 0 W2 H2], 'Renderer', 'painters');
pf([newline 'Supplementary, per data set: clear background vs distance, distractor near / far (median gap of that set)' newline]);
for k = 1:numel(DSL)
    isg = ismember(DSL{k}, {'comp_nat', 'nat_9pos4', 'lines_dist'}); cn = CN; cf = CF; if ~isg, cn = CNs; cf = CFs; end
    for a = 1:2
        Q = X(X.ds == DSL{k} & X.area == a, :); cl = Q.clear; on = Q.on;
        gm = median(Q.G(cl)); E = XL{a}(1):BW(a):XL{a}(2); xc = E(1:end - 1) + BW(a) / 2;
        ax = axes(fig, 'Units', 'centimeters', 'Position', [2.3 + (a - 1) * 8.2, H2 - 0.55 - k * 2.85, 7.2, 2.05]); hold(ax, 'on');
        plot(ax, XL{a}, [0 0], '-', 'Color', CZ, 'LineWidth', 0.5); plot(ax, XL{a}, [100 100], ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.6);
        for g = 1:2
            sel = cl & ((g == 1 & Q.G < gm) | (g == 2 & Q.G >= gm));
            [m_, l_, h_] = bprof(Q, sel, on, Q.dT, E, NB2, 'v');
            cc_ = cn; nm_ = 'near'; if g == 2, cc_ = cf; nm_ = 'far '; end
            band(ax, xc, m_, l_, h_, cc_, 1.2);
            pf(['   %-20s %s %s: %s' newline], DSL{k}, AREAS{a}, nm_, sprintf('%6.0f', m_));
        end
        mE = bprof(Q, cl, on, Q.dT, E, 0, 'vE'); plot(ax, xc, mE, '--', 'Color', CE, 'LineWidth', 0.8);
        fmt(ax); xlim(ax, XL{a}); ylim(ax, [-150 250]); set(ax, 'YTick', [-100 0 100 200], 'Clipping', 'on');
        if k == 1, title(ax, AREAS{a}, 'FontSize', 8, 'FontWeight', 'normal'); end
        if k == numel(DSL), xlabel(ax, ['RF centre to target edge (' char(176) ')'], 'FontSize', 7.5); end
        if a == 1, ylabel(ax, {DSN{k}, ['T' char(8722) 'D (%)']}, 'FontSize', 7); end
        text(ax, XL{a}(2), 245, sprintf('gap < %.0f%s', gm, char(176)), 'FontSize', 6, 'Color', cn, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
        text(ax, XL{a}(2), 195, sprintf('gap > %.0f%s', gm, char(176)), 'FontSize', 6, 'Color', cf, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
    end
end
print(fig, fullfile(FIG, 'bge_supp_datasets.pdf'), '-dpdf', '-painters');
print(fig, fullfile(FIG, 'bge_supp_datasets.png'), '-dpng', '-r300');
close(fig); fclose(fid);
type(fullfile(FIG, 'bge_stats.txt'));
%% ===================================================================
function [mu, ci, bs] = bstat(Q, sel, onsel, NB, fld)
% mean of field (default v) over sel: electrode means -> monkey means -> mean of monkeys.
% If onsel is given, expressed as % of the on-target mean (ratio inside every bootstrap sample).
if nargin < 5, fld = 'v'; end
[mu, ci, bs] = deal(NaN, [NaN NaN], []);
[uk, ~, eid] = unique(Q.key); ne = numel(uk); emk = accumarray(eid, Q.mk, [ne 1], @max);
ev = accumarray(eid(sel), Q.(fld)(sel), [ne 1], @mean, NaN);
if ~isempty(onsel), er = accumarray(eid(onsel), Q.v(onsel), [ne 1], @mean, NaN); else, er = ev; end
f = @(w) stat_w(ev, emk, w) / (isempty(onsel) + ~isempty(onsel) * stat_w(er, emk, w) / 100);
mu = f(ones(ne, 1));
if NB > 0
    bs = nan(NB, 1);
    for i = 1:NB, bs(i) = f(rsw(emk)); end
    ci = prctile(bs, [2.5 97.5]);
end
end

function m = stat_w(ev, emk, w)
c = [];
for M = 1:2
    s = emk == M & isfinite(ev) & w > 0;
    if nnz(s) >= 5, c(end + 1) = sum(w(s) .* ev(s)) / sum(w(s)); end %#ok<AGROW>
end
m = mean(c); if isempty(c), m = NaN; end
end

function w = rsw(emk)
w = zeros(numel(emk), 1);
for M = 1:2
    s = find(emk == M); if isempty(s), continue; end
    w = w + accumarray(s(randi(numel(s), numel(s), 1)), 1, [numel(emk) 1]);
end
end

function [m, lo, hi] = bprof(Q, sel, onsel, x, E, NB, fld)
nb = numel(E) - 1; m = nan(1, nb); lo = m; hi = m;
[~, ~, b] = histcounts(x, E);
for i = 1:nb
    s = sel & b == i;
    [uk, ~, eid] = unique(Q.key(s)); emk = Q.mk(s); emk = accumarray(eid, emk, [], @max);
    cnt = accumarray(emk, 1, [2 1]); if any(cnt(unique(Q.mk)) < 6), continue; end
    [m(i), ci] = bstat(Q, s, onsel, NB, fld); lo(i) = ci(1); hi(i) = ci(2);
end
end

function MC = models(Q, ref, NB)
% cross-validated comparison on clear-background RFs (nearer the target), y in % of on-target
y = 100 * Q.v / ref; dT = Q.dT; dD = Q.dD; s = Q.s;
[uk, ~, eid] = unique(Q.key); ne = numel(uk);
w = 1 ./ accumarray(eid, 1); w = w(eid);                       % every electrode weighs equally
LG = exp(linspace(log(0.2), log(30), 40)); SG = exp(linspace(log(0.01), log(1), 40));
X1 = @(L) exp(-dT / L) - exp(-dD / L);
X2 = @(sg) 1 - 2 * normcdf((s - 0.5) / sg);
fold = mod(randperm(ne)', 10) + 1; fold = fold(eid);
pred = zeros(numel(y), 2);
for f = 1:10
    tr = fold ~= f; te = ~tr;
    [~, x1] = gridfit(X1, LG, y, w, tr); pred(te, 1) = x1(te);
    [~, x2] = gridfit(X2, SG, y, w, tr); pred(te, 2) = x2(te);
end
e2 = (y - pred) .^ 2; ss = sum(w .* y .^ 2);
MC.r2 = 1 - sum(w .* e2) / ss;
de = accumarray(eid, w .* (e2(:, 1) - e2(:, 2))); dn = accumarray(eid, w .* y .^ 2);
e1 = accumarray(eid, w .* e2(:, 1)); e2s = accumarray(eid, w .* e2(:, 2));
MC.d = sum(de) / sum(dn); bs = zeros(NB, 3);
for i = 1:NB, b = randi(ne, ne, 1); bs(i, :) = [sum(de(b)) / sum(dn(b)), 1 - sum(e1(b)) / sum(dn(b)), 1 - sum(e2s(b)) / sum(dn(b))]; end
MC.dci = prctile(bs(:, 1), [2.5 97.5]); MC.r2ci = prctile(bs(:, 2:3), [2.5 97.5]);
all_ = true(numel(y), 1);
MC.L = gridfit(X1, LG, y, w, all_); MC.sig = gridfit(X2, SG, y, w, all_);
end

function [best, pr] = gridfit(Xf, grid, y, w, tr)
sse = inf; best = NaN; pr = [];
for g = grid
    x = Xf(g); a = sum(w(tr) .* x(tr) .* y(tr)) / sum(w(tr) .* x(tr) .^ 2);
    e = sum(w(tr) .* (y(tr) - a * x(tr)) .^ 2);
    if e < sse, sse = e; best = g; pr = a * x; end
end
end

function [I, pT, pD, zc, rc, sv, ppd, gv] = example_pic(X, CACHE, OUT)
% F comp_nat picture with the most clear-background V1 RFs nearer the target
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
M = 'F'; ds = 'comp_nat'; ppd = 22.85;
q = X(X.ds == ds & X.M == M & X.area == 1 & X.clear, :);
q = q(q.r > 0.7 * median(q.r) & q.r < 1.3 * median(q.r), :);
[g, kk] = findgroups(q(:, {'pic', 'A'})); n = accumarray(g, 1); [~, bi] = max(n);
qq = q(g == bi, :); pic = kk.pic(bi); A = kk.A(bi);
L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = L_.Dk; s = Dk.site;
R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim'); st = R.stim;
key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
i2 = find(st.fg == 2); i1 = find(st.fg == 1);
[f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
gi = pairs(pic, A);
cP = st.cls(pairs(pic, 1)); cS = 3 - cP; g1 = pairs(pic, 1);
pP = st.aP(g1) * Dk.TPL(cP).w(:) + st.bP(g1);
if st.refl(g1), pS = st.aS(g1) * conj(Dk.TPL(cS).w(:)) + st.bS(g1); else, pS = st.aS(g1) * Dk.TPL(cS).w(:) + st.bS(g1); end
if A == 1, pT = pP; pD = pS; else, pT = pS; pD = pP; end
SNR_TH = 0.5; keep = find(s.snr >= SNR_TH & ~s.noisy);
zc = s.c(keep(qq.site)); rc = s.r(keep(qq.site)); sv = qq.s; gv = qq.G;
Cv = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)), 'T'); zz = Cv.T.z(R.trialStim == gi); I = [];
if ~isempty(zz)
    f = sprintf('%s_stims%smonkey%s%s%s%s%03d.bmp', B, filesep, M, filesep, 'comp_nat', filesep, mode(zz));
    if isfile(f), I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end, end
end
end

function band(ax, x, m, lo, hi, col, lw)
ok = isfinite(m); if ~any(ok), return; end
d = diff([0 ok 0]); st = find(d == 1); en = find(d == -1) - 1;
for r = 1:numel(st)
    k = st(r):en(r); okc = k(isfinite(lo(k)));
    if numel(okc) > 1, fill(ax, [x(okc) fliplr(x(okc))], [lo(okc) fliplr(hi(okc))], col, 'EdgeColor', 'none', 'FaceAlpha', 0.2); end
    plot(ax, x(k), m(k), '-', 'Color', col, 'LineWidth', lw);
    if numel(k) == 1, plot(ax, x(k), m(k), 'o', 'MarkerSize', 3, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'none'); end
end
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5, 'TickLength', [0.02 0.02]);
end
