%% xs_box.m
% Outer vs between background, one value per unit (monkey N; nat_xsection classes).
% For every unit: mean T - D (crocodile target - monkey target, 200-500 ms) over all its
% projections (picture pairs) whose RF lies on the outer side of T, and separately between
% T and D, with the RF centre 0.1-4 deg from the crocodile's edge. Values in % of the
% population on-T value (same scale as xs_nat.png; no per-unit normalisation).
% Background classes as in nat_xsection: V1/V4 RF disc clear of both animals, IT RF centre.
% Distance matching: per unit, outer and between are averaged over the same distance bins
% (V1 0.5, V4/IT 0.75 deg), so both values come from identical distances to T.
% Stats: units with both values -> paired mean difference (bootstrap 95% CI over units)
% and Wilcoxon signed-rank test; all units -> rank-sum test.
% Output: results/dataset_pooling/gap/nat_xsection/xs_box.png/.pdf, xs_box_stats.txt

rng(1); NB = 2000; WIN = [0.1 4]; BWM = [0.5 0.75 0.75];        % distance-matching bin width per area (deg)
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
FIG = fullfile(ROOT, 'results', 'dataset_pooling', 'gap', 'nat_xsection');
if ~exist('MONK', 'var'), MONK = 'N'; end
SFX = ''; if MONK == 'F', SFX = '_F'; end
if ~exist('CENTRE', 'var'), CENTRE = MONK == 'F'; end          % must match the nat_xsection run that wrote xs_obs
if CENTRE && MONK ~= 'F', SFX = [SFX '_centre']; end
if exist('POOL', 'var') && any(cellfun(@numel, POOL) > 1), SFX = [SFX '_pool']; end   % must match nat_xsection
if ~exist('RAW', 'var'), RAW = false; end                     % true: T - D in normMUA (no division by the on-T value)
OSFX = SFX; if RAW, OSFX = [SFX '_raw']; end
if RAW, NF = '%+8.4f'; UN = ''; else, NF = '%6.1f'; UN = '%%'; end
UTXT = '%% of the population on-T value'; if RAW, UTXT = 'normMUA'; end
L_ = load(fullfile(FIG, ['xs_obs' SFX '.mat'])); X = L_.X; AREAS = L_.AREAS;
PNL = {'Grey background', 'Natural scene'};
CY = [0.96 0.78 0.10]; CO = [0.96 0.52 0.10]; CK = [0.15 0.15 0.15];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
fid = fopen(fullfile(FIG, ['xs_box_stats' OSFX '.txt']), 'w');
fprintf(fid, ['xs_box (monkey ' MONK '): per-unit mean T - D, RF centre %.1f-%.1f deg from the crocodile edge; ' UTXT '.\n'], WIN);
R = cell(2, 3);
for k = 1:2
    for a = 1:3
        Y = X{k}(X{k}.area == a, :);
        [uk, ~, uid] = unique(Y.key); nU = numel(uk);
        if numel(unique(Y.key(Y.onC))) >= 15, rs = Y.onC; else, rs = Y.cls == 2; end
        ref = mean(accumarray(uid(rs), Y.v(rs), [nU 1], @mean, NaN), 'omitnan');
        inW = Y.dC >= WIN(1) & Y.dC <= WIN(2);
        so = Y.cls == 1 & inW; sb = Y.cls == 3 & inW;
        sc = 100 / ref; if RAW, sc = 1; end                       % scale: % of on-T, or raw normMUA
        vo0 = sc * accumarray(uid(so), Y.v(so), [nU 1], @mean, NaN);      % unmatched (reported only)
        vb0 = sc * accumarray(uid(sb), Y.v(sb), [nU 1], @mean, NaN);
        % distance-matched: per unit, distance bins in which it has both outer and between projections;
        % outer and between are each averaged over exactly those bins
        db = floor((Y.dC - WIN(1)) / BWM(a)) + 1; nbin = ceil(diff(WIN) / BWM(a));
        Mo = accumarray([uid(so) db(so)], Y.v(so), [nU nbin], @mean, NaN);
        Mb = accumarray([uid(sb) db(sb)], Y.v(sb), [nU nbin], @mean, NaN);
        cm = isfinite(Mo) & isfinite(Mb); Mo(~cm) = NaN; Mb(~cm) = NaN;
        vo = sc * mean(Mo, 2, 'omitnan'); vb = sc * mean(Mb, 2, 'omitnan');
        no = accumarray([uid(so) db(so)], 1, [nU nbin]); nb_ = accumarray([uid(sb) db(sb)], 1, [nU nbin]);
        no = sum(no .* cm, 2); nb_ = sum(nb_ .* cm, 2);
        dmo = median(Y.dC(so)); dmb = median(Y.dC(sb));
        both = isfinite(vo) & isfinite(vb); d = vo(both) - vb(both);
        bs = zeros(NB, 1); nd = numel(d); for i = 1:NB, bs(i) = mean(d(randi(nd, nd, 1))); end
        pW = signrank(d); pR = ranksum(vo(isfinite(vo)), vb(isfinite(vb)));
        R{k, a} = struct('vo', vo, 'vb', vb, 'both', both, 'd', mean(d), 'dci', prctile(bs, [2.5 97.5]), 'pW', pW, 'pR', pR, ...
            'medD', median(d), 'no', no, 'nb', nb_, 'ref', ref);
        fprintf(fid, '\n%s %s (reference %+.4f normMUA)\n', PNL{k}, AREAS{a}, ref);
        b0 = isfinite(vo0) & isfinite(vb0);
        fprintf(fid, ['   unmatched: outer ' NF UN ', between ' NF UN ' (means over units); median distance from T edge outer %.2f, between %.2f deg; outer - between ' NF UN ' (%d units)\n'], ...
            mean(vo0, 'omitnan'), mean(vb0, 'omitnan'), dmo, dmb, mean(vo0(b0) - vb0(b0)), nnz(b0));
        fprintf(fid, '   distance-matched (%.2f deg bins):\n', BWM(a));
        fprintf(fid, ['   outer:   %3d units, median ' NF UN ', mean ' NF UN ', median %d projections per unit\n'], nnz(isfinite(vo)), median(vo, 'omitnan'), mean(vo, 'omitnan'), median(no(no > 0)));
        fprintf(fid, ['   between: %3d units, median ' NF UN ', mean ' NF UN ', median %d projections per unit\n'], nnz(isfinite(vb)), median(vb, 'omitnan'), mean(vb, 'omitnan'), median(nb_(nb_ > 0)));
        fprintf(fid, ['   units with both (%d): outer - between mean ' NF UN ' [' NF ' ' NF '], median ' NF UN ', signed-rank p = %.2g; all units rank-sum p = %.2g\n'], ...
            nd, mean(d), prctile(bs, [2.5 97.5]), median(d), pW, pR);
    end
end
fclose(fid); type(fullfile(FIG, ['xs_box_stats' OSFX '.txt']));

%% ---------------- figure ----------------
W = 18.3; H = 9.3;
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 W H], 'Color', 'w', 'PaperUnits', 'centimeters', ...
    'PaperSize', [W H], 'PaperPosition', [0 0 W H], 'Renderer', 'painters');
for a = 1:3
    YL = [-300 400];
    if RAW
        allv = [R{1, a}.vo; R{1, a}.vb; R{2, a}.vo; R{2, a}.vb]; allv = allv(isfinite(allv));
        lim = prctile(allv, [3 97]); lim = [min(lim(1), -0.1 * lim(2)), max(lim(2), 1.3 * max([R{1, a}.ref R{2, a}.ref]))];
        YL = lim + [-0.08 0.25] * diff(lim);
    end
    rg = diff(YL);
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.6 + (a - 1) * 5.65, 1.95, 4.9, 6.2]); hold(ax, 'on');
    plot(ax, [0.3 4.7], [0 0], '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5);
    for k = 1:2
        Q = R{k, a}; xo = 1 + (k - 1) * 2.4; xb = xo + 1;
        refL = 100; if RAW, refL = Q.ref; end
        plot(ax, [xo - 0.45 xb + 0.45], [refL refL], ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.6);
        % paired lines (units with both)
        idx = find(Q.both);
        for i = idx', plot(ax, [xo xb], clip([Q.vo(i) Q.vb(i)], YL), '-', 'Color', [0.85 0.85 0.85 0.35], 'LineWidth', 0.25); end
        boxdots(ax, xo, Q.vo, CY, YL); boxdots(ax, xb, Q.vb, CO, YL);
        % significance bracket
        yb = YL(2) - 0.057 * rg; plot(ax, [xo xo xb xb], yb - [0.017 0 0 0.017] * rg, '-', 'Color', CK, 'LineWidth', 0.5);
        if RAW, dtxt = sprintf('%s  %+.3f', pstar(Q.pW), Q.d); else, dtxt = sprintf('%s  %+.0f%%', pstar(Q.pW), Q.d); end
        text(ax, (xo + xb) / 2, yb + 0.006 * rg, dtxt, 'FontSize', 6.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        text(ax, (xo + xb) / 2, YL(1) - 0.10 * diff(YL), strrep(PNL{k}, ' background', ''), 'FontSize', 7, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
    end
    fmt(ax); xlim(ax, [0.3 4.7]); ylim(ax, YL); set(ax, 'XTick', [1 2 3.4 4.4], 'XTickLabel', {'outer', 'between', 'outer', 'between'});
    if ~RAW, set(ax, 'YTick', -200:100:400); end
    title(ax, AREAS{a}, 'FontSize', 8.5, 'FontWeight', 'normal');
    ylab = ['T' char(8722) 'D per unit (% of on-T)']; if RAW, ylab = ['T' char(8722) 'D per unit (normMUA)']; end
    if a == 1, ylabel(ax, {ylab, sprintf('RF centre %.1f%s%.0f%s from T edge, distance-matched', WIN(1), char(8211), WIN(2), char(176))}, 'FontSize', 7.5); end
    if a == 3 || CENTRE, text(ax, 4.65, YL(1) + 0.015 * rg, 'RF centre only', 'FontSize', 6, 'Color', [0.45 0.45 0.45], 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom'); end
end
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [1.5 0.05 16.6 0.75], 'EdgeColor', 'none', 'FontSize', 6.3, 'Color', [0.35 0.35 0.35], 'String', ...
    ['Box: median and quartiles; whiskers: 1.5 IQR; dots: units (values beyond the axis drawn at the edge); diamond: mean. Grey lines: units with both. ' ...
     'Bracket: outer ' char(8722) ' between (mean over units with both), Wilcoxon signed-rank: * p<0.05, ** p<0.01, *** p<0.001, n.s. Dotted: on-T level.']);
print(fig, fullfile(FIG, ['xs_box' OSFX '.pdf']), '-dpdf', '-painters');
print(fig, fullfile(FIG, ['xs_box' OSFX '.png']), '-dpng', '-r300'); close(fig);

%% ===================================================================
function boxdots(ax, x, v, col, YL)
v = v(isfinite(v)); if isempty(v), return; end
q = prctile(v, [25 50 75]); iq = q(3) - q(1);
lo = min(v(v >= q(1) - 1.5 * iq)); hi = max(v(v <= q(3) + 1.5 * iq));
jit = (rand(numel(v), 1) - 0.5) * 0.36;
vc = clip(v, YL); out = v < YL(1) | v > YL(2);
scatter(ax, x + jit(~out), vc(~out), 6, col * 0.85, 'filled', 'MarkerFaceAlpha', 0.45, 'MarkerEdgeColor', 'none');
scatter(ax, x + jit(out), vc(out), 8, col * 0.85, '^', 'filled', 'MarkerFaceAlpha', 0.7, 'MarkerEdgeColor', 'none');
w = 0.28;
patch(ax, x + [-w w w -w], [q(1) q(1) q(3) q(3)], col, 'FaceAlpha', 0.35, 'EdgeColor', col * 0.7, 'LineWidth', 0.8);
plot(ax, x + [-w w], [q(2) q(2)], '-', 'Color', col * 0.55, 'LineWidth', 1.4);
plot(ax, [x x], [q(3) hi], '-', 'Color', col * 0.7, 'LineWidth', 0.8); plot(ax, [x x], [lo q(1)], '-', 'Color', col * 0.7, 'LineWidth', 0.8);
plot(ax, x + [-0.1 0.1], [hi hi], '-', 'Color', col * 0.7, 'LineWidth', 0.8); plot(ax, x + [-0.1 0.1], [lo lo], '-', 'Color', col * 0.7, 'LineWidth', 0.8);
plot(ax, x, clip(mean(v), YL), 'd', 'MarkerSize', 4, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', col * 0.5, 'LineWidth', 0.8);
end

function v = clip(v, YL), e = 0.012 * diff(YL); v = min(max(v, YL(1) + e), YL(2) - e); end

function s = pstar(p)
if p < 0.001, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; else, s = 'n.s.'; end
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5, 'TickLength', [0.015 0.015]);
end
