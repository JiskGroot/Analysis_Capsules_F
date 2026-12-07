%% it_v4_gradient_N.m
% Monkey N: how RFs and V4-likeness change with cortical distance from V4.
% One summary figure:
%   A  implant map (Blackrock sheet photo) with distance rings around A11 (V4)
%   B  RFs of every array in the visual field, ordered by distance from A11,
%      with the A11 (V4) RFs underneath for reference
%   C  RF size relative to a V4 (A11) RF at the same eccentricity (log2 ratio
%      from a linear size-eccentricity fit to the A11 sites, it_v4_similarity.m)
%   D  RF position: distance of each RF centre from the median A11 RF centre
%   E  similarity to V4: response-profile correlation with the 5 A11 sites
%      with the nearest RFs (8 shapes datasets, 40-100 ms, ceiling-corrected
%      for split-half reliability; from it_v4_similarity.m)
% Distance = photo distance between array centres in array widths (the
% squares in the photo are ~110 px wide).
% Needs it_profile.mat (it_array_profile.m), it_map_N.mat (it_array_map_N.m),
% it_v4_sim_early.mat (it_v4_similarity.m, WIN = 'early').
% Output: results/dataset_pooling/it_profile/it_v4_gradient_N.png / .pdf

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
FIG = [ROOT 'results\dataset_pooling\it_profile'];
L = load(fullfile(FIG, 'it_profile.mat')); P = L.PROF.N;
MP = load(fullfile(FIG, 'it_map_N.mat')); POS = MP.POS;
S = load(fullfile(FIG, 'it_v4_sim_early.mat')); Q = S.SIM.N;
img = imread(fullfile(FIG, 'N_array_map_photo.png'));
REF = 11; AW = 110;                                                % px per array width in the photo
arrs = 9:16;
dist = abs((POS(:, 1) - POS(REF, 1)) + 1i * (POS(:, 2) - POS(REF, 2))) / AW;
[~, o] = sort(dist(arrs)); ORD = arrs(o);                          % 11 10 12 9 13 14 15 16
REG = MP.REG;
CV4 = [0.10 0.55 0.95]; CMIX = [0.15 0.70 0.30]; CIT = [0.90 0.45 0.05];
colOf = @(a) (strcmp(REG{a}, 'V4')) * CV4 + strcmp(REG{a}, 'IT/V4') * CMIX + strcmp(REG{a}, 'IT') * CIT;
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
rng(1);

% per-site measures
rfV4 = P.arr == REF & P.rfok;
cV4 = median(real(P.c(rfV4))) + 1i * median(imag(P.c(rfV4)));    % typical A11 RF centre
offV4 = abs(P.c - cV4);                                            % RF centre offset from it (deg)
M = struct('size', Q.sizeRatio, 'off', offV4, 'sim', Q.respSim);
SEL = struct('size', P.rfok, 'off', P.rfok, 'sim', isfinite(Q.respSim));
M.sim(P.arr == REF) = NaN;                                         % A11 vs itself: use the within-V4 value below
withinV4 = median(Q.respSimAll(P.arr == REF), 'omitnan');          % A11 site vs the other A11 sites

% statistics: Spearman over arrays (medians) and over sites, test arrays only (A11 excluded for E)
st = struct();
for f = {'size', 'off', 'sim'}
    v = M.(f{1}); sel = SEL.(f{1}) & ismember(P.arr, arrs) & isfinite(v);
    if strcmp(f{1}, 'sim'), sel = sel & P.arr ~= REF; end
    d = dist(P.arr(sel)); [rs, ps] = corr(d, v(sel), 'type', 'Spearman');
    aa = unique(P.arr(sel)); med = arrayfun(@(a) median(v(sel & P.arr == a)), aa);
    [ra, pa] = corr(dist(aa), med, 'type', 'Spearman');
    st.(f{1}) = [rs ps ra pa numel(aa)];
end

%% figure
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 18 15.5], 'Visible', 'off');
FS = 7;

% --- A: implant map with distance rings
ax = axes(fig, 'Units', 'centimeters', 'Position', [0.4 7.6 4.6 7.0]);
crop = img(60:1240, 470:1020, :); off = [469 59];
image(ax, crop); axis(ax, 'image', 'off'); hold(ax, 'on');
th = linspace(0, 2 * pi, 200); c0 = POS(REF, :) - off;
for r = 1:6
    plot(ax, c0(1) + r * AW * cos(th), c0(2) + r * AW * sin(th), ':', 'Color', [1 1 1], 'LineWidth', 0.8);
    text(ax, c0(1) - r * AW * cos(pi / 4) - 4, c0(2) - r * AW * sin(pi / 4) - 4, sprintf('%d', r), 'Color', 'w', ...
        'FontSize', 6, 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
end
xlim(ax, [1 size(crop, 2)]); ylim(ax, [1 size(crop, 1)]);
title(ax, {'Implant map (N)', 'rings: distance from V4 array A11'}, 'FontSize', FS, 'FontWeight', 'normal');
text(ax, -0.02, 1.07, 'A', 'Units', 'normalized', 'FontSize', 10, 'FontWeight', 'bold');

% --- B: RFs per array, ordered by distance
x0 = 5.6; y0 = 7.3; w = 2.85; h = 2.85; gx = 0.25; gy = 0.85; lim = 8;
for k = 1:numel(ORD)
    a = ORD(k); r_ = floor((k - 1) / 4); c_ = mod(k - 1, 4);
    ax = axes(fig, 'Units', 'centimeters', 'Position', [x0 + c_ * (w + gx), y0 + (1 - r_) * (h + gy), w, h]); hold(ax, 'on');
    for i = find(rfV4)'
        patch(ax, real(P.c(i)) + P.sz(i) / 2 * cos(th), imag(P.c(i)) + P.sz(i) / 2 * sin(th), CV4, ...
            'FaceAlpha', 0.04, 'EdgeColor', 'none');
    end
    if a ~= REF
        for i = find(P.arr == a & P.rfok)'
            plot(ax, real(P.c(i)) + P.sz(i) / 2 * cos(th), imag(P.c(i)) + P.sz(i) / 2 * sin(th), 'Color', [colOf(a) 0.35], 'LineWidth', 0.4);
        end
    else
        for i = find(rfV4)'
            plot(ax, real(P.c(i)) + P.sz(i) / 2 * cos(th), imag(P.c(i)) + P.sz(i) / 2 * sin(th), 'Color', [CV4 0.35], 'LineWidth', 0.4);
        end
    end
    s = P.arr == a & P.rfok; mc = median(real(P.c(s))) + 1i * median(imag(P.c(s))); ms = median(P.sz(s));
    plot(ax, real(mc) + ms / 2 * cos(th), imag(mc) + ms / 2 * sin(th), 'Color', colOf(a) * 0.75, 'LineWidth', 1.5);
    plot(ax, [-0.6 0.6], [0 0], 'k', [0 0], [-0.6 0.6], 'k', 'LineWidth', 0.8);
    set(ax, 'DataAspectRatio', [1 1 1], 'XLim', [-lim lim], 'YLim', [-lim lim], 'XTick', [], 'YTick', [], 'Box', 'on', ...
        'XColor', [0.6 0.6 0.6], 'YColor', [0.6 0.6 0.6]);
    title(ax, sprintf('A%d  %s  (%.1f)', a, REG{a}, dist(a)), 'FontSize', 6.5, 'FontWeight', 'normal', 'Color', colOf(a) * 0.8);
    if k == 1
        text(ax, -0.12, 1.30, 'B', 'Units', 'normalized', 'FontSize', 10, 'FontWeight', 'bold');
        text(ax, 0.12, 1.36, {'RFs in the visual field, ordered by distance from A11 (array widths, in brackets).', ...
            'Blue shading = A11 V4 RFs; thick circle = median RF; + = fixation; each panel \pm8°'}, 'Units', 'normalized', 'FontSize', 6.5);
    end
end

% --- C-E: measures against distance
PAN = {'size', {'RF size relative to V4', 'at same eccentricity'}, 'RFs grow away from V4'; ...
       'off', 'RF centre offset from V4 RFs (deg)', 'RFs move off the V4 location'; ...
       'sim', {'Response similarity to V4', '(ceiling-corrected r)'}, 'Only A11''s neighbour A12 is V4-like'};
for p = 1:3
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.4 + (p - 1) * 5.8, 1.2, 4.4, 4.6]); hold(ax, 'on');
    f = PAN{p, 1}; v = M.(f);
    if strcmp(f, 'sim'), yline(ax, 0, '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5); end
    for a = arrs
        s = P.arr == a & SEL.(f) & isfinite(v);
        if strcmp(f, 'sim') && a == REF
            plot(ax, 0, withinV4, 's', 'MarkerFaceColor', CV4, 'MarkerEdgeColor', 'k', 'MarkerSize', 6);
            text(ax, 0.25, withinV4, 'V4 vs V4', 'FontSize', 6, 'Color', CV4 * 0.8);
            continue;
        end
        if ~any(s), continue; end
        y = v(s); jit = (rand(sum(s), 1) - 0.5) * 0.25;
        scatter(ax, dist(a) + jit, y, 5, colOf(a), 'filled', 'MarkerFaceAlpha', 0.3);
        bm = bootstrp(1000, @median, y); ci = prctile(bm, [2.5 97.5]);
        errorbar(ax, dist(a), median(y), median(y) - ci(1), ci(2) - median(y), 'k', 'LineWidth', 0.8, 'CapSize', 0);
        plot(ax, dist(a), median(y), 'o', 'MarkerFaceColor', colOf(a), 'MarkerEdgeColor', 'k', 'MarkerSize', 6, 'LineWidth', 0.5);
        if a == 14 && strcmp(f, 'sim'), text(ax, dist(a) - 0.18, median(y), '14', 'FontSize', 6, 'HorizontalAlignment', 'right');
        else, text(ax, dist(a) + 0.18, median(y), sprintf('%d', a), 'FontSize', 6); end
        if sum(s) < 10, text(ax, dist(a), min(y) - 0.04 * diff(ylim(ax)), sprintf('n=%d', sum(s)), 'FontSize', 5, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Color', [0.4 0.4 0.4]); end
    end
    set(ax, 'FontSize', FS, 'TickDir', 'out', 'Box', 'off', 'XLim', [-0.4 6.4], 'XTick', 0:6);
    xlabel(ax, 'Distance from V4 array A11 (array widths)', 'FontSize', 7.5); ylabel(ax, PAN{p, 2}, 'FontSize', 7.5);
    title(ax, PAN{p, 3}, 'FontSize', 7.5, 'FontWeight', 'bold', 'Units', 'normalized', 'Position', [0.5 1.17 0]);
    r = st.(f);
    if strcmp(f, 'off'), sp = [0.98 0.02 0]; else, sp = [0.02 1.0 1]; end
    text(ax, sp(1), sp(2), sprintf('arrays \\rho = %.2f (P = %.2g, n = %d)\nsites \\rho = %.2f (P = %.1g)', r(3), r(4), r(5), r(1), r(2)), ...
        'Units', 'normalized', 'FontSize', 6, 'VerticalAlignment', char(sp(3) * 'top   ' + (1 - sp(3)) * 'bottom'), ...
        'HorizontalAlignment', char(sp(3) * 'left ' + (1 - sp(3)) * 'right'), 'Color', [0.35 0.35 0.35]);
    text(ax, -0.25, 1.12, char('C' + p - 1), 'Units', 'normalized', 'FontSize', 10, 'FontWeight', 'bold');
    if strcmp(f, 'size')
        yline(ax, 0, ':', 'Color', [0.6 0.6 0.6]);
        set(ax, 'YLim', [-1.5 2.6], 'YTick', -1:2, 'YTickLabel', {'0.5×', '1×', '2×', '4×'});
    end
    if strcmp(f, 'sim')
        ylim(ax, [-0.25 1.05]);
        text(ax, 2.4, 0.80, {'A12 sees the same patch as A11;', 'A9/A10 are as close but foveal', '(another part of the visual field)'}, ...
            'FontSize', 5.5, 'Color', [0.3 0.3 0.3]);
    end
end
exportgraphics(fig, fullfile(FIG, 'it_v4_gradient_N.png'), 'Resolution', 300);
exportgraphics(fig, fullfile(FIG, 'it_v4_gradient_N.pdf'), 'ContentType', 'vector');
close(fig);
disp(struct2table(structfun(@(x) x, st, 'UniformOutput', false), 'AsArray', true));
