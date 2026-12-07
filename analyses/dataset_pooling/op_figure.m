%% op_figure.m
% One figure per data set for obj_portrait.m (activity vs RF position relative
% to target and distractor, closest-point frame).
%   a  example picture: every V1 RF centre coloured by where it falls; closest-point
%      lines (to target, to distractor) for three RFs; key and coordinate sketch
%   b  late response along target -> between -> distractor (p), V1 / V4 / IT;
%      dashed = early (40-100 ms) response, i.e. visual drive
%   c  outer side (RF not facing the other object): response vs distance from the
%      near object's edge; green = the near object is the target, purple = it is
%      the distractor (same RFs, same pictures, roles swapped)
% Stats: site mean per bin, mean over sites per monkey, N+F = mean of monkeys;
% shading = 95% CI (bootstrap over sites within monkey, 1000).
% Output: results/dataset_pooling/gap/obj_portrait/op_<ds>.pdf/.png, op_stats.txt
% Inputs (workspace, optional): DSL (cell of data sets)

if ~exist('DSL', 'var'), DSL = {'comp_nat', 'nat_9pos4', 'lines_dist', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}; end
NB = 1000;
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
CACHE = fullfile(OUT, 'sameobj', 'cache'); FIG = fullfile(OUT, 'gap', 'obj_portrait');
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
AREAS = {'V1', 'V4', 'IT'};
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62]; CB = [0.85 0.45 0.12]; CW = [0.13 0.52 0.68]; CZ = [0.80 0.80 0.80];
CK = [0.12 0.12 0.12]; CE = [0.55 0.55 0.55];
% curve groups by the other object's distance (row 1 = shading of the reference object)
GCD = [CT; 0.33 0.12 0.47; CD; 0.74 0.60 0.84; CK];      % from the target: distractor on / <1.5 / 1.5-4 / >4 deg
GCT = [CD; 0.05 0.36 0.18; CT; 0.55 0.78 0.60; CK];      % from the distractor: target ...
FRN = {'target', 'distractor'}; GN = {'on it', '<1.5', '1.5-4', '>4'}; SDN = {'between', 'outer'};
% example picture per data set: monkey, bitmap folder ('' = draw silhouettes), city filter (0 = none), px/deg
EX = struct('comp_nat', {{'F', 'comp_nat', 0, 22.85}}, 'nat_9pos4', {{'N', '9pos_nat', 0, 25.86}}, 'lines_dist', {{'N', '', 0, 25.86}}, ...
    'comp_back100', {{'F', 'comp_back100', 2, 22.85}}, 'comp_half', {{'F', 'comp_half', 2, 22.85}}, ...
    'back_grid4', {{'F', '', 0, 22.85}}, 'back_grid_half_NEW1', {{'F', 'back_grid_half_NEW', 0, 25.62}});
TTL = struct('comp_nat', 'comp\_nat (grey background)', 'nat_9pos4', 'nat\_9pos4 (grey background)', ...
    'lines_dist', 'lines\_dist (grey background, two parallel capsules; monkey N)', 'comp_back100', 'comp\_back100 (natural scene: city and jungle)', ...
    'comp_half', 'comp\_half (natural scene: city and jungle)', 'back_grid4', 'back\_grid4 (natural scene: city)', ...
    'back_grid_half_NEW1', 'back\_grid\_half\_NEW1 (natural scene: city)');
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
fid = fopen(fullfile(FIG, 'op_stats.txt'), 'w');
fprintf(fid, 'obj_portrait: late (200-500 ms) response, site means, N+F = mean of monkeys, 95%% CI site bootstrap within monkey.\n');
rng(1);

for k = 1:numel(DSL)
    ds = DSL{k};
    L_ = load(fullfile(FIG, sprintf('op_obs_%s.mat', ds)), 'X'); X = L_.X;
    X.mk = 1 + (X.M == "F"); X.key = X.M + "_" + string(X.ch);
    for v_ = {'late', 'early', 'dT', 'dD', 'p', 'cosang'}, X.(v_{1}) = double(X.(v_{1})); end
    % swapped condition: same site, same picture pair, other object as target
    X = sortrows(X, {'M', 'site', 'lay', 'A'}); [gg, ~] = findgroups(X.M, X.site, X.lay);
    assert(all(accumarray(gg, 1) == 2), 'every RF x picture pair must appear with both targets');
    sw = reshape(flipud(reshape(1:height(X), 2, [])), [], 1);
    assert(all(gg(sw) == gg));
    X.lateSw = X.late(sw); X.earlySw = X.early(sw);
    bgd = X.dT >= 0 & X.dD >= 0;
    X.rgn = zeros(height(X), 1); X.rgn(X.dT < 0) = 1; X.rgn(X.dD < 0) = 2;
    X.rgn(bgd & X.cosang <= -0.5) = 3; X.rgn(bgd & X.cosang >= 0.5) = 4;
    nM = numel(unique(X.M));

    W = 18.3; H = 17.9;
    fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 W H], 'Color', 'w', 'PaperUnits', 'centimeters', ...
        'PaperSize', [W H], 'PaperPosition', [0 0 W H], 'Renderer', 'painters');
    plab = @(x, y, s) annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [x y 0.6 0.5], 'String', s, 'EdgeColor', 'none', ...
        'FontSize', 10, 'FontWeight', 'bold', 'Margin', 0, 'VerticalAlignment', 'top');
    annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [0.6 H - 0.62 14 0.5], 'String', TTL.(ds), 'EdgeColor', 'none', ...
        'FontSize', 8, 'Margin', 0, 'VerticalAlignment', 'top');

    %% ---- a: example picture
    yA = 11.85; hA = 5.2; wA = 7.4;
    ex = EX.(ds); [Mx, fold, bk, ppd] = ex{:};
    ax = axes(fig, 'Units', 'centimeters', 'Position', [0.5, yA, wA, hA]); hold(ax, 'on');
    [pT, pD, zc, rgn, I, nT, nD, rex] = example_layout(ds, Mx, fold, bk, X, CACHE, OUT, B, ROOT);
    if ~isempty(I)
        image(ax, 'XData', (1:size(I, 2)) - size(I, 2) / 2, 'YData', size(I, 1) / 2 - (1:size(I, 1)), 'CData', I);
    else
        patch(ax, 2000 * [-1 1 1 -1], 2000 * [-1 -1 1 1], [0.5 0.5 0.5], 'EdgeColor', 'none');
        patch(ax, real(pD), imag(pD), [0.30 0.30 0.30], 'EdgeColor', 'none'); patch(ax, real(pT), imag(pT), [0.30 0.30 0.30], 'EdgeColor', 'none');
    end
    plot(ax, real([pD; pD(1)]), imag([pD; pD(1)]), '-', 'Color', CD, 'LineWidth', 1.2);
    plot(ax, real([pT; pT(1)]), imag([pT; pT(1)]), '-', 'Color', CT, 'LineWidth', 1.2);
    RC = [CZ; CT; CD; CB; CW]; % rgn 0..4
    for r_ = 0:4
        g = rgn == r_;
        scatter(ax, real(zc(g)), imag(zc(g)), 9, RC(r_ + 1, :), 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.3);
    end
    % two example RFs (one between, one outer side): RF disc and closest-point lines
    i3 = 1;
    for rr = [3 4]
        g = find(rgn == rr & abs(zc - nT) < abs(zc - nD) & rex > 0.7 * median(rex) & rex < 1.3 * median(rex)); if isempty(g), continue; end
        if rr == 3, [~, ix] = max(min(abs(zc(g) - nT(g)), abs(zc(g) - nD(g)))); i3 = g(ix);
        else, dd_ = abs(zc(g) - nT(g)) ./ rex(g); sc_ = abs(zc(g) - zc(i3)) ./ rex(g); sc_(dd_ < 1 | dd_ > 3) = -inf; [~, ix] = max(sc_); end
        i = g(ix); t_ = exp(1i * linspace(0, 2 * pi, 60));
        plot(ax, real(zc(i) + rex(i) * t_), imag(zc(i) + rex(i) * t_), '-', 'Color', 'w', 'LineWidth', 0.9);
        plot(ax, real([nT(i) zc(i)]), imag([nT(i) zc(i)]), '-', 'Color', 'w', 'LineWidth', 1.8);
        plot(ax, real([nD(i) zc(i)]), imag([nD(i) zc(i)]), '-', 'Color', 'w', 'LineWidth', 1.8);
        plot(ax, real([nT(i) zc(i)]), imag([nT(i) zc(i)]), '-', 'Color', CT, 'LineWidth', 0.9);
        plot(ax, real([nD(i) zc(i)]), imag([nD(i) zc(i)]), '-', 'Color', CD, 'LineWidth', 0.9);
        plot(ax, real(zc(i)), imag(zc(i)), 'o', 'MarkerSize', 5, 'MarkerFaceColor', RC(rr + 1, :), 'MarkerEdgeColor', 'w', 'LineWidth', 0.6);
    end
    ap = [pT; pD]; xr = [min(real(ap)) max(real(ap))]; yr = [min(imag(ap)) max(imag(ap))];
    w = max(diff(xr), diff(yr) * wA / hA) / 2 * 1.12; cx = mean(xr); cy = mean(yr);
    axis(ax, 'equal'); xlim(ax, cx + [-w w]); ylim(ax, cy + [-w w] * hA / wA); axis(ax, 'off');
    sbc = [1 1 1]; plot(ax, cx + w * 0.95 - [2 * ppd 0], (cy - w * hA / wA * 0.92) * [1 1], '-', 'Color', sbc, 'LineWidth', 1.8);
    text(ax, cx + w * 0.95 - ppd, cy - w * hA / wA * 0.92, ['2' char(176)], 'Color', sbc, 'FontSize', 6.5, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    % key (RF classes and curves)
    axk = axes(fig, 'Units', 'centimeters', 'Position', [8.2, yA, 4.2, hA], 'Visible', 'off'); hold(axk, 'on'); xlim(axk, [0 1]); ylim(axk, [0 1]);
    text(axk, 0, 1, 'V1 RF centre', 'FontSize', 7.5, 'VerticalAlignment', 'top');
    KL = {'on the target', 'on the distractor', 'between the objects', 'outer side', 'background, other'};
    KC = [CT; CD; CB; CW; CZ];
    for i = 1:5
        y = 0.88 - (i - 1) * 0.075;
        plot(axk, 0.05, y, 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', KC(i, :), 'MarkerEdgeColor', 'none');
        text(axk, 0.13, y, KL{i}, 'FontSize', 7);
    end
    text(axk, 0, 0.44, {'Curves: the other object is', '(b: distractor, c: target)'}, 'FontSize', 7, 'VerticalAlignment', 'top');
    GL = {'under the RF centre', ['< 1.5' char(176) ' away'], ['1.5' char(8211) '4' char(176)], ['> 4' char(176)]};
    for i = 1:4
        y = 0.27 - (i - 1) * 0.06;
        plot(axk, [0 0.045], [y y], '-', 'Color', GCD(i + 1, :), 'LineWidth', 1.4);
        plot(axk, [0.06 0.105], [y y], '-', 'Color', GCT(i + 1, :), 'LineWidth', 1.4);
        text(axk, 0.13, y, GL{i}, 'FontSize', 6.5);
    end
    y = 0.27 - 4 * 0.06; plot(axk, [0 0.105], [y y], '--', 'Color', CE, 'LineWidth', 0.9); text(axk, 0.13, y, ['all, 40' char(8211) '100 ms'], 'FontSize', 6.5);
    text(axk, 0, -0.02, 'Shading: 95% CI (sites)', 'FontSize', 6.5, 'Color', [0.4 0.4 0.4]);
    % coordinate sketch: closest points, between vs outer side
    axs = axes(fig, 'Units', 'centimeters', 'Position', [12.7, yA, 5.3, hA], 'Visible', 'off'); hold(axs, 'on');
    xlim(axs, [0 1]); ylim(axs, [0 1]); daspect(axs, [1 hA / 5.3 * 5.3 / hA 1]);
    text(axs, 0, 1, 'RF position', 'FontSize', 7.5, 'VerticalAlignment', 'top');
    t_ = linspace(0, 2 * pi, 60); yc_ = 0.66;
    fill(axs, 0.40 + 0.09 * cos(t_), yc_ + 0.13 * sin(t_), CT, 'EdgeColor', 'none');
    fill(axs, 0.90 + 0.09 * cos(t_), yc_ + 0.13 * sin(t_), CD, 'EdgeColor', 'none');
    text(axs, 0.40, yc_, 'T', 'FontSize', 7, 'Color', 'w', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
    text(axs, 0.90, yc_, 'D', 'FontSize', 7, 'Color', 'w', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
    % between RF
    plot(axs, [0.49 0.60], [yc_ yc_], '-', 'Color', CT, 'LineWidth', 0.9); plot(axs, [0.60 0.81], [yc_ yc_], '-', 'Color', CD, 'LineWidth', 0.9);
    plot(axs, 0.60, yc_, 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', CB, 'MarkerEdgeColor', 'none');
    text(axs, 0.545, yc_ + 0.03, 'd_T', 'FontSize', 6.5, 'Color', CT, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(axs, 0.705, yc_ + 0.03, 'd_D', 'FontSize', 6.5, 'Color', CD, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    % outer RF
    plot(axs, [0.31 0.16], [yc_ yc_], '-', 'Color', CT, 'LineWidth', 0.9);
    plot(axs, 0.16, yc_, 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', CW, 'MarkerEdgeColor', 'none');
    plot(axs, [0.16 0.81], yc_ - [0.20 0.20], ':', 'Color', CD, 'LineWidth', 0.9);
    plot(axs, [0.16 0.16], yc_ - [0 0.20], ':', 'Color', CD, 'LineWidth', 0.9); plot(axs, [0.81 0.81], yc_ - [0 0.20], ':', 'Color', CD, 'LineWidth', 0.9);
    text(axs, 0.60, yc_ + 0.17, 'between', 'FontSize', 6.5, 'Color', CB, 'HorizontalAlignment', 'center');
    text(axs, 0.16, yc_ + 0.17, 'outer', 'FontSize', 6.5, 'Color', CW, 'HorizontalAlignment', 'center');
    text(axs, 0, 0.36, {'d_T, d_D: distance from the RF centre to the', 'closest point of each outline (< 0 inside).', ...
        'Between: the two closest points lie on opposite', 'sides of the RF (\geq 120\circ); outer side: same side', ...
        ['(\leq 60\circ). T' char(8722) 'D: response with this target'], 'minus the same picture with the roles swapped.'}, ...
        'FontSize', 6.5, 'VerticalAlignment', 'top', 'Color', [0.25 0.25 0.25]);
    plab(0.05, H - 0.05, 'a');

    %% ---- b, c: T - D vs distance from the target / from the distractor, split by the other object's distance; d: between vs outer
    % every RF x picture pair enters twice (either object as target); v = response in
    % that condition - response with the roles swapped (same RF, same picture)
    hR = 2.4; wB = 4.85; gx = 0.9; yD = 0.95; yC = yD + hR + 1.3; yB = yC + hR + 1.3;
    EC = -1.5:0.5:5; ccx = EC(1:end - 1) + 0.25;
    GE = [-inf 0 1.5 4 inf]; NG = 4;                          % other object: RF on it / < 1.5 / 1.5-4 / > 4 deg
    fprintf(fid, '\n==== %s ====\n', ds);
    for a = 1:3
        q = X(X.area == a, :); rmed = median(q.rDeg(q.rgn > 0));
        v = q.late - q.lateSw; vE = q.early - q.earlySw;
        ref = wmean(q.key, q.mk, v, q.rgn == 1);
        fprintf(fid, '%s: on-target T - D %+.3f (%d sites), median RF radius %.2f deg\n', AREAS{a}, ref, numel(unique(q.key)), rmed);
        for fr = 1:2                                           % 1 from target, 2 from distractor
            ax = axes(fig, 'Units', 'centimeters', 'Position', [1.5 + (a - 1) * (wB + gx), yB - (fr - 1) * (hR + 1.3), wB, hR]); hold(ax, 'on');
            if fr == 1, x = q.dT; o = q.dD; GC = GCD; else, x = q.dD; o = q.dT; GC = GCT; end
            yl = [-175 175];
            patch(ax, [EC(1) 0 0 EC(1)], yl([1 1 2 2]), GC(1, :), 'FaceAlpha', 0.07, 'EdgeColor', 'none');
            plot(ax, EC([1 end]), [0 0], '-', 'Color', CZ, 'LineWidth', 0.5);
            plot(ax, rmed * [1 1], yl, ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.6);
            for gi = NG:-1:1
                g = o >= GE(gi) & o < GE(gi + 1);
                if gi == 1, g = o < 0; end
                [m_, l_, h_] = prof_w(q.key(g), q.mk(g), 100 * v(g) / ref, x(g), EC, NB);
                band(ax, ccx, m_, l_, h_, GC(gi + 1, :), '-', 1.2);
                fprintf(fid, '   from %s, other object %-10s: %s\n', FRN{fr}, GN{gi}, sprintf('%5.0f', m_));
            end
            mE = prof_w(q.key, q.mk, 100 * vE / ref, x, EC, 0);
            plot(ax, ccx, mE, '--', 'Color', CE, 'LineWidth', 0.8);
            fmt(ax); xlim(ax, EC([1 end])); ylim(ax, yl); set(ax, 'XTick', -1:5, 'YTick', [-100 0 100]);
            text(ax, -0.75, yl(2), ['on ' FRN{fr}], 'FontSize', 6.5, 'Color', GC(1, :), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
            xlabel(ax, ['Distance from the ' FRN{fr} ' edge (' char(176) ')'], 'FontSize', 7.5);
            if fr == 1, title(ax, AREAS{a}, 'FontSize', 8, 'FontWeight', 'normal'); end
            if a == 1, ylabel(ax, {['T' char(8722) 'D (% of'], 'on target)'}, 'FontSize', 8); end
            if a == 1, text(ax, rmed + 0.08, yl(1) + 0.03 * diff(yl), 'RF radius', 'FontSize', 6, 'Color', [0.5 0.5 0.5], 'VerticalAlignment', 'bottom'); end
        end
        % d: between vs outer side (from the target; the RF never touches the distractor: other object >= 0)
        ax = axes(fig, 'Units', 'centimeters', 'Position', [1.5 + (a - 1) * (wB + gx), yD, wB, hR]); hold(ax, 'on');
        yl = [-60 160];
        patch(ax, [EC(1) 0 0 EC(1)], yl([1 1 2 2]), CT, 'FaceAlpha', 0.07, 'EdgeColor', 'none');
        plot(ax, EC([1 end]), [0 0], '-', 'Color', CZ, 'LineWidth', 0.5);
        plot(ax, rmed * [1 1], yl, ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.6);
        SD = [3 4]; SCc = {CB, CW};
        for si = 1:2
            g = q.rgn == 1 | (q.rgn == SD(si) & q.dT < q.dD);
            [m_, l_, h_] = prof_w(q.key(g), q.mk(g), 100 * v(g) / ref, q.dT(g), EC, NB);
            k = ccx > 0 | si == 1; cc_ = SCc{si};
            band(ax, ccx(k), m_(k), l_(k), h_(k), cc_, '-', 1.2);
            s_ = q.rgn == SD(si) & q.dT < q.dD & q.dT >= 0.5 & q.dT <= 2.5;
            [mm, mci] = sboot_w(q.key(s_), q.mk(s_), 100 * v(s_) / ref, NB); mmE = wmean(q.key, q.mk, 100 * vE / ref, s_);
            fprintf(fid, '   %-8s 0.5-2.5 deg from target edge: %4.0f%% [%4.0f %4.0f] of on-target, early %4.0f%%, %d obs\n', ...
                SDN{si}, mm, mci, mmE, nnz(s_));
        end
        fmt(ax); xlim(ax, EC([1 end])); ylim(ax, yl); set(ax, 'XTick', -1:5, 'YTick', [0 50 100 150]);
        xlabel(ax, ['Distance from the target edge (' char(176) ')'], 'FontSize', 7.5);
        if a == 1, ylabel(ax, {['T' char(8722) 'D (% of'], 'on target)'}, 'FontSize', 8); end
        if a == 2
            text(ax, 4.9, 150, 'between the objects', 'FontSize', 6.5, 'Color', CB, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
            text(ax, 4.9, 128, 'outer side', 'FontSize', 6.5, 'Color', CW, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
        end
    end
    plab(0.05, yB + hR + 0.55, 'b'); plab(0.05, yC + hR + 0.35, 'c'); plab(0.05, yD + hR + 0.35, 'd');
    print(fig, fullfile(FIG, sprintf('op_%s.pdf', ds)), '-dpdf', '-painters');
    print(fig, fullfile(FIG, sprintf('op_%s.png', ds)), '-dpng', '-r300');
    close(fig);
    fprintf('figure %s done (%d monkey(s))\n', ds, nM);
end
fclose(fid);
type(fullfile(FIG, 'op_stats.txt'));

%% ===================================================================
function [pT, pD, zc, rgn, I, nT, nD, rex] = example_layout(ds, M, fold, bk, X, CACHE, OUT, B, ROOT)
% picture with the most even spread of V1 RF centres over the four regions
q = X(X.M == M & X.area == 1, :);
[g, kk] = findgroups(q(:, {'lay', 'A'})); best = -1;
for i = 1:height(kk)
    r = q.rgn(g == i); sc = min(accumarray(r + 1, 1, [5 1])' .* [0 1 1 1 1] + [inf 0 0 0 0]);
    if sc > best, best = sc; bi = i; end
end
lay = kk.lay(bi); A = kk.A(bi); I = [];
if strcmp(ds, 'lines_dist')
    L_ = load(fullfile(ROOT, 'results', 'dataset_pooling', 'gap', 'lines_dist', 'ld_obs.mat'), 'LAYT', 'site');
    Lt = L_.LAYT; s = L_.site; zall = s.c; v1 = find(s.area == 1);
    pP = capsule(Lt.sA(lay), Lt.tA(lay), Lt.w(lay)); pS = capsule(Lt.sBl(lay), Lt.tBl(lay), Lt.w(lay));
    % centre the frame on the screen centre (fixation at 0)
else
    L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = L_.Dk; s = Dk.site;
    R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim'); st = R.stim;
    key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
    i2 = find(st.fg == 2 & Dk.cnt > 0); i1 = find(st.fg == 1 & Dk.cnt > 0);
    [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
    gi = pairs(lay, A);
    [pP, pS] = polys(st, pairs(lay, 1), Dk.TPL);
    zall = s.c; v1 = unique(q.site);
    if ~isempty(fold)
        Cv = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)), 'T'); keepT = true(height(Cv.T), 1);
        fb = fullfile(CACHE, sprintf('bk_%s_%s.mat', M, ds));
        if bk > 0 && isfile(fb), K_ = load(fb, 'AL8'); keepT = K_.AL8(Cv.T.trial) == bk; end
        zz = Cv.T.z(R.trialStim == gi & keepT);
        if ~isempty(zz)
            f = sprintf('%s_stims%smonkey%s%s%s%s%03d.bmp', B, filesep, M, filesep, fold, filesep, mode(zz));
            if isfile(f), I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end, end
        end
    end
end
if A == 1, pT = pP; pD = pS; else, pT = pS; pD = pP; end
zc = zall(v1); rex = s.r(v1);
iT = inpolygon(real(zc), imag(zc), real(pT), imag(pT)); iD = inpolygon(real(zc), imag(zc), real(pD), imag(pD));
[dT, nT] = near_poly(zc, pT); [dD, nD] = near_poly(zc, pD);
c_ = real((nT - zc) .* conj(nD - zc)) ./ (abs(nT - zc) .* abs(nD - zc));
rgn = zeros(numel(zc), 1); rgn(iT) = 1; rgn(iD) = 2; bg = ~iT & ~iD;
rgn(bg & c_ <= -0.5) = 3; rgn(bg & c_ >= 0.5) = 4;
keep = ~(iT & iD); zc = zc(keep); rgn = rgn(keep); nT = nT(keep); nD = nD(keep); rex = rex(keep);
end

function [mu, lo, hi] = prof_w(key, mk, v, x, E, NB)
% per bin: site means -> mean per monkey -> mean of monkeys; bootstrap sites within monkey
nb = numel(E) - 1; mu = nan(1, nb); lo = mu; hi = mu;
[~, ~, b] = histcounts(x, E);
for i = 1:nb
    g = b == i; if nnz(g) < 10, continue; end
    [uk, ia, sid] = unique(key(g)); sm = accumarray(sid, v(g), [], @mean); smk = mk(g); smk = smk(ia);
    cnt = accumarray(smk, 1, [2 1]);
    if sum(cnt >= 8) == 0, continue; end
    use = find(cnt >= 8)';
    mu(i) = mean(arrayfun(@(m) mean(sm(smk == m)), use));
    if NB > 0
        bs = zeros(NB, numel(use));
        for j = 1:numel(use)
            x_ = sm(smk == use(j)); n = numel(x_); bs(:, j) = mean(x_(randi(n, n, NB)), 1)';
        end
        bs = mean(bs, 2); lo(i) = prctile(bs, 2.5); hi(i) = prctile(bs, 97.5);
    end
end
end

function [mu, ci] = sboot_w(key, mk, v, NB)
[~, ia, sid] = unique(key); sm = accumarray(sid, v, [], @mean); smk = mk(ia);
use = find(accumarray(smk, 1, [2 1]) >= 5)'; ci = [NaN NaN];
if isempty(use), mu = NaN; return; end
mu = mean(arrayfun(@(m) mean(sm(smk == m)), use));
bs = zeros(NB, numel(use));
for j = 1:numel(use), x_ = sm(smk == use(j)); n = numel(x_); bs(:, j) = mean(x_(randi(n, n, NB)), 1)'; end
ci = prctile(mean(bs, 2), [2.5 97.5]);
end

function m = wmean(key, mk, v, sel)
[~, ia, sid] = unique(key(sel)); sm = accumarray(sid, v(sel), [], @mean); smk = mk(sel); smk = smk(ia);
c = []; for M = 1:2, if nnz(smk == M) >= 5, c(end + 1) = mean(sm(smk == M)); end, end %#ok<AGROW>
m = mean(c); if isempty(c), m = NaN; end
end

function [d, ci] = pairdiff(key, mk, v, sA, sB, NB)
% mean over sites of (mean v in sA) - (mean v in sB), sites with both; per monkey, then mean of monkeys
[uk, ~, sid] = unique(key); ns = numel(uk);
a = accumarray(sid(sA), v(sA), [ns 1], @mean, NaN); b = accumarray(sid(sB), v(sB), [ns 1], @mean, NaN);
smk = accumarray(sid, mk, [ns 1], @max);
dd = a - b; ok = isfinite(dd); ci = [NaN NaN];
use = find(accumarray(smk(ok), 1, [2 1]) >= 5)';
d = mean(arrayfun(@(m) mean(dd(ok & smk == m)), use)); if isempty(use), d = NaN; return; end
if NB > 0
    bs = zeros(NB, numel(use));
    for j = 1:numel(use)
        x_ = dd(ok & smk == use(j)); n = numel(x_); bs(:, j) = mean(x_(randi(n, n, NB)), 1)';
    end
    ci = prctile(mean(bs, 2), [2.5 97.5]);
end
end

function band(ax, x, mu, lo, hi, col, ls, lw)
ok = isfinite(mu); if ~any(ok), return; end
d = diff([0 ok 0]); st = find(d == 1); en = find(d == -1) - 1;
for r = 1:numel(st)
    k = st(r):en(r);
    okc = k(isfinite(lo(k)));
    if numel(okc) > 1, fill(ax, [x(okc) fliplr(x(okc))], [lo(okc) fliplr(hi(okc))], col, 'EdgeColor', 'none', 'FaceAlpha', 0.18); end
    plot(ax, x(k), mu(k), ls, 'Color', col, 'LineWidth', lw);
end
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5, 'TickLength', [0.02 0.02]);
end

function p = capsule(a, b, w)
u = (b - a) / abs(b - a); th = linspace(-pi / 2, pi / 2, 40);
p = [b + (w / 2) * u .* exp(1i * th), a - (w / 2) * u .* exp(1i * th)].';
end

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w + st.bS(gi); end
pP = pP(:); pS = pS(:);
end

function [d, q] = near_poly(p, poly)
a = poly(:); b = a([2:end 1]); ab = b - a; L2 = abs(ab) .^ 2; L2(L2 == 0) = eps;
d = inf(numel(p), 1); q = complex(nan(numel(p), 1));
for s = 1:numel(a)
    t = real((p - a(s)) .* conj(ab(s))) / L2(s); t = min(max(t, 0), 1);
    c = a(s) + t * ab(s); dd = abs(p - c); u = dd < d;
    d(u) = dd(u); q(u) = c(u);
end
end
