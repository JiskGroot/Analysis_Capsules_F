% region_figures.m
% Nature-format figures for the fixed-RF-region analysis of the thick2 data.
% Needs region_compute.m + region_decode.m for both monkeys.
%
%   Fig. 1   (monkey N)  design, region, responses, attentional modulation
%   Fig. 2   (monkey N)  population decoding of attention and width
%   ED 1/2   (monkey F)  as Fig. 1 / Fig. 2
%   ED 3     region map: every stimulus family, both monkeys
%   ED 4     IT (RFs cover the whole stimulus: not region specific), both monkeys
%
% Output: results_thick/region_fig/ (N, ED3, ED4) and results_thick_F/region_fig/ (F)
% exact-size vector PDFs (183 mm wide) + 300 dpi PNGs.

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules';
MK   = {'N', 'F'};
% UNIT_MODE 'region' (default) or 'array' (units = channels of the array each
% family was built for, see region_compute.m); array outputs get suffix _array
if ~exist('UNIT_MODE', 'var'), UNIT_MODE = 'region'; end
if strcmpi(UNIT_MODE, 'array'), sfx = '_array'; else, sfx = ''; end
DIRS = {fullfile(ROOT, 'results_thick', 'region_fig'), fullfile(ROOT, 'results_thick_F', 'region_fig')};
% monkeys whose results exist (ED 3 / ED 4 need both)
have = cellfun(@(d) exist(fullfile(d, ['region_results' sfx '.mat']), 'file') == 2, DIRS);
for mi = find(have)
    Ci = load(fullfile(DIRS{mi}, ['region_cache' sfx '.mat']));
    Ci.isArray = strcmpi(UNIT_MODE, 'array');
    C(mi) = orderfields(rmfield_if(Ci, {'ARRMAP', 'UNIT_MODE'}));   %#ok<SAGROW>
    Rz(mi) = load(fullfile(DIRS{mi}, ['region_results' sfx '.mat']), 'RES', 'P', 'tC', 'MONKEY'); %#ok<SAGROW>
end
ST = style();

% Fig. 1 / Fig. 2 for N, the same layout as ED 1 / ED 2 for F
names = {{['region_Fig1_N' sfx], ['region_Fig2_N' sfx]}, {['region_ED1_F' sfx], ['region_ED2_F' sfx]}};
for mi = find(have)
    fig_overview(C(mi), Rz(mi), ST, fullfile(DIRS{mi}, names{mi}{1}));
    fig_decoding(C(mi), Rz(mi), ST, fullfile(DIRS{mi}, names{mi}{2}));
end
if all(have)
    fig_region_map(C, Rz, ST, fullfile(DIRS{1}, ['region_ED3_regions' sfx]));
    fig_IT(C, Rz, ST, fullfile(DIRS{1}, ['region_ED4_IT' sfx]));
    fig_per_family(C, Rz, ST, fullfile(DIRS{1}, ['region_ED5_perfamily' sfx]));
end
fprintf('Done.\n');

%% =============================================================================
function ST = style()
ST.colA    = [46 184 84] / 255;
ST.colD    = [140 71 184] / 255;
ST.colCue  = [255 214 0] / 255;
ST.colTier = [184 184 184; 102 102 102; 13 13 13] / 255;
ST.edgeTier = [120 120 120; 60 60 60; 0 0 0] / 255;
ST.tierName = {'Thin', 'Medium', 'Thick'};
ST.fsTick = 6;  ST.fsLab = 7;  ST.fsAnn = 6;  ST.fsSmall = 5;
ST.lw = 1.0;  ST.ref = [0.6 0.6 0.6];  ST.grey = [0.4 0.4 0.4];
ST.xlimT = [-100 500];
end

%% =============================================================================
%  Fig. 1 / ED 1: design, region, responses and attentional modulation
%  =============================================================================
function fig_overview(C, Rz, ST, base)
W = 183;  H = 150;
fig = new_fig(W, H);
R = {Rz.RES.R};
mk = C.MONKEY;
selU = region_units(C, Rz);

% ---- a: the stimulus at three widths (family with most V1 region units) ----
nPerFam = accumarray([C.U(selU{1}).fam]', 1, [numel(C.FAM) 1]);
[~, fi] = max(nPerFam);
F = C.FAM(fi);  ppd = C.ppd;
ext = [];
for c = 1:3
    g = F.geo(c);
    ext = [ext; g.P1; g.P2; g.P3; g.P4]; %#ok<AGROW>
end
ext = ext / ppd;
pad = 0.5;
xl = [min(ext(:,1)) - pad, max(ext(:,1)) + pad];  yl = [min(ext(:,2)) - pad, max(ext(:,2)) + pad];
span = max(diff(xl), diff(yl));
xl = mean(xl) + [-1 1] * span / 2;  yl = mean(yl) + [-1 1] * span / 2;
uFam = selU{1}([C.U(selU{1}).fam] == fi);
for c = 1:3
    ax = mm_axes(fig, 4 + (c-1) * 37, 7, 35, 35, H);
    g = F.geo(c);  w = g.width / ppd;
    draw_caps(ax, g.P1/ppd, g.P2/ppd, w, ST.colD);
    draw_caps(ax, g.P1/ppd, g.P3/ppd, w, ST.colA);
    plot(ax, g.P1(1)/ppd, g.P1(2)/ppd, 'o', 'MarkerSize', 3.2, 'MarkerFaceColor', ST.colCue, 'MarkerEdgeColor', [0.3 0.3 0.3], 'LineWidth', 0.3);
    plot(ax, [g.P2(1) g.P3(1)]/ppd, [g.P2(2) g.P3(2)]/ppd, 'o', 'MarkerSize', 2.2, 'MarkerFaceColor', ST.colCue, 'MarkerEdgeColor', [0.3 0.3 0.3], 'LineWidth', 0.3);
    if ~C.isArray, circle(ax, F.mid/ppd, Rz.P.R_DEG(1), [0 0 0], 0.6, '--'); end
    plot(ax, [C.U(uFam).rfx]/ppd, [C.U(uFam).rfy]/ppd, '.', 'Color', [0 0 0], 'MarkerSize', 3);
    plot(ax, 0, 0, '+', 'Color', [0.85 0 0], 'MarkerSize', 4, 'LineWidth', 0.6);
    axis(ax, 'equal');  xlim(ax, xl);  ylim(ax, yl);  axis(ax, 'off');
    text(ax, 0.5, 1.02, sprintf('%s (%.1f%s)', ST.tierName{c}, w, char(176)), 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', ST.fsLab);
    if c == 1
        text(ax, g.P1(1)/ppd - 0.4, g.P1(2)/ppd, 'Junction (cue)', 'FontSize', ST.fsSmall, 'HorizontalAlignment', 'right');
        sb = [xl(1) + 0.3, yl(1) + 0.4];
        plot(ax, sb(1) + [0 2], sb(2) * [1 1], 'k-', 'LineWidth', 0.8);
        text(ax, sb(1) + 1, sb(2) + 0.25, ['2' char(176)], 'FontSize', ST.fsSmall, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
end
% legend line under a
lgY = 44.5;
lax = mm_axes(fig, 4, lgY, 109, 4, H);  axis(lax, 'off');  xlim(lax, [0 1]);  ylim(lax, [0 1]);
patch(lax, [0.00 0.03 0.03 0.00], [0.3 0.3 0.7 0.7], ST.colA, 'EdgeColor', 'none');
text(lax, 0.035, 0.5, 'Attended', 'FontSize', ST.fsSmall);
patch(lax, [0.14 0.17 0.17 0.14], [0.3 0.3 0.7 0.7], ST.colD, 'EdgeColor', 'none');
text(lax, 0.175, 0.5, 'Distractor', 'FontSize', ST.fsSmall);
plot(lax, 0.30, 0.5, 'k.', 'MarkerSize', 4);
if C.isArray
    text(lax, 0.31, 0.5, sprintf('V1 RF centres, array %d (n = %d)', C.U(uFam(1)).arr, numel(uFam)), 'FontSize', ST.fsSmall);
else
    text(lax, 0.31, 0.5, sprintf('V1 RF centres in region (n = %d)', numel(uFam)), 'FontSize', ST.fsSmall);
end
if ~C.isArray
    th = linspace(0, 2*pi, 40);
    plot(lax, 0.62 + 0.012 * cos(th), 0.5 + 0.38 * sin(th), 'k--', 'LineWidth', 0.5);
    text(lax, 0.645, 0.5, sprintf('Region (%.1f%s)', Rz.P.R_DEG(1), char(176)), 'FontSize', ST.fsSmall);
end
plot(lax, 0.81, 0.5, '+', 'Color', [0.85 0 0], 'MarkerSize', 4, 'LineWidth', 0.6);
text(lax, 0.825, 0.5, 'Fixation', 'FontSize', ST.fsSmall);

% ---- b: zoom on the region, the three widths overlaid ----
ax = mm_axes(fig, 124, 7, 35, 35, H);
zr = 1.7;  m = F.mid / ppd;
for c = 3:-1:1
    g = F.geo(c);
    draw_caps_outline(ax, g.P1/ppd, g.P3/ppd, g.width/ppd, ST.edgeTier(c,:), 0.9);
end
if ~C.isArray, circle(ax, m, Rz.P.R_DEG(1), [0 0 0], 0.6, '--'); end
plot(ax, [C.U(uFam).rfx]/ppd, [C.U(uFam).rfy]/ppd, '.', 'Color', [0 0 0], 'MarkerSize', 3);
plot(ax, m(1), m(2), 'kx', 'MarkerSize', 4, 'LineWidth', 0.6);
axis(ax, 'equal');  xlim(ax, m(1) + [-zr zr]);  ylim(ax, m(2) + [-zr zr]);
ax.XTick = [];  ax.YTick = [];  box(ax, 'on');  ax.LineWidth = 0.4;  ax.XColor = ST.grey;  ax.YColor = ST.grey;
dCue = mean(F.L) / 2 / ppd;
if C.isArray, ttl = 'Array RFs, widths overlaid'; else, ttl = 'Region, widths overlaid'; end
text(ax, 0.5, 1.02, ttl, 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', 'FontSize', ST.fsLab);
wDeg = arrayfun(@(c) F.geo(c).width / ppd, 1:3);
txt = arrayfun(@(c) sprintf('%s  %.1f widths', ST.tierName{c}, dCue / wDeg(c)), 1:3, 'UniformOutput', false);
for c = 1:3
    text(ax, 1.05, 0.80 - 0.13 * (c - 1), txt{c}, 'Units', 'normalized', 'FontSize', ST.fsSmall, ...
        'Color', ST.edgeTier(c, :));
end
text(ax, 1.05, 0.98, sprintf('Junction distance %.1f%s', dCue, char(176)), 'Units', 'normalized', 'FontSize', ST.fsSmall);
text(ax, 1.05, 0.90, '= object widths:', 'Units', 'normalized', 'FontSize', ST.fsSmall, 'Color', ST.grey);

% ---- c: V1 responses, attended vs distractor, per width ----
yTop = 58;  h = 26;
V = R{1};
yMax = max([V.muA(:); V.muD(:)]);
yLim = [-0.15, ceil(yMax * 1.15 * 5) / 5];
for c = 1:3
    ax = mm_axes(fig, 14 + (c-1) * 36, yTop, 32, h, H);
    plot_AD(ax, V, c, ST, yLim, c == 1);
    title(ax, ST.tierName{c}, 'FontSize', ST.fsLab, 'FontWeight', 'normal');
    if c == 1, ylabel(ax, {'V1', 'Normalized response'}, 'FontSize', ST.fsLab); else, ax.YTickLabel = {}; end
    xlabel(ax, 'Time (ms)', 'FontSize', ST.fsLab);
end

% ---- d: visual response per width (within unit) ----
ax = mm_axes(fig, 132, yTop, 26, h, H);
plot_width_summary(ax, R(1:2), 'visResp', 'p_vis_31', ST);
ylabel(ax, {'Visual response', '(40-120 ms)'}, 'FontSize', ST.fsLab);
area_legend(ax, R(1:2), ST);

% ---- e: attentional modulation per width (V1, V4) ----
yTop = 102;  h = 30;
for ai = 1:2
    ax = mm_axes(fig, 14 + (ai-1) * 36, yTop, 32, h, H);
    plot_mod(ax, R{ai}, ST, 'AD');
    title(ax, sprintf('%s (n = %d)', R{ai}.area, R{ai}.nUnits), 'FontSize', ST.fsLab, 'FontWeight', 'bold');
    if ai == 1, ylabel(ax, {'Attended - distractor', '(normalized)'}, 'FontSize', ST.fsLab); end
    xlabel(ax, 'Time (ms)', 'FontSize', ST.fsLab);
end

% ---- f: late modulation per width ----
ax = mm_axes(fig, 95, yTop, 24, h, H);
plot_width_summary(ax, R(1:2), 'lateAD', 'p_lateAD_31', ST);
ylabel(ax, {'Attentional modulation', '(300-500 ms)'}, 'FontSize', ST.fsLab);

% ---- g: modulation latency per width ----
ax = mm_axes(fig, 136, yTop, 30, h, H);
plot_latency(ax, R(1:2), 'halfAD', 'halfADCI', 'p_halfAD', 'sigAD', ST);
ylabel(ax, 'Modulation latency (ms)', 'FontSize', ST.fsLab);
tier_legend(ax, ST);

letters(fig, H, {'a', 1.5, 2; 'b', 119, 2; 'c', 1.5, 52; 'd', 121, 52; 'e', 1.5, 96; 'f', 84, 96; 'g', 125, 96});
footer(fig, W, H, mk);
export_exact(fig, base, W, H);
end

%% =============================================================================
%  Fig. 2 / ED 2: population decoding
%  =============================================================================
function fig_decoding(C, Rz, ST, base)
W = 183;  H = 100;
fig = new_fig(W, H);
R = {Rz.RES.R};
mk = C.MONKEY;

% ---- a: width decoding ----
yTop = 8;  h = 28;
for ai = 1:2
    ax = mm_axes(fig, 14 + (ai-1) * 31, yTop, 27, h, H);
    plot_width_decoding(ax, R{ai}, ST);
    title(ax, R{ai}.area, 'FontSize', ST.fsLab, 'FontWeight', 'bold');
    if ai == 1, ylabel(ax, {'Width decoding', 'accuracy'}, 'FontSize', ST.fsLab); else, ax.YTickLabel = {}; end
    xlabel(ax, 'Time (ms)', 'FontSize', ST.fsLab);
end

% ---- b: attention decoding per width ----
for ai = 1:2
    ax = mm_axes(fig, 89 + (ai-1) * 47, yTop, 42, h, H);
    plot_mod(ax, R{ai}, ST, 'DEC');
    title(ax, sprintf('%s (n = %d)', R{ai}.area, R{ai}.nUnits), 'FontSize', ST.fsLab, 'FontWeight', 'bold');
    if ai == 1, ylabel(ax, {'Attention decoding', 'accuracy'}, 'FontSize', ST.fsLab); end
    xlabel(ax, 'Time (ms)', 'FontSize', ST.fsLab);
end

% ---- c: decoding latency ----
yTop = 58;  h = 30;
ax = mm_axes(fig, 14, yTop, 34, h, H);
plot_latency(ax, R(1:2), 'halfDec', 'halfDecCI', 'p_halfDec', 'sigAtt', ST);
ylabel(ax, 'Decoding latency (ms)', 'FontSize', ST.fsLab);
tier_legend(ax, ST);

% ---- d: cross-width generalisation ----
for ai = 1:2
    ax = mm_axes(fig, 84 + (ai-1) * 38, yTop, 28, 28, H);
    plot_gen(ax, R{ai}, ST, ai == 1, gen_lim(R(1:2)));
    title(ax, R{ai}.area, 'FontSize', ST.fsLab, 'FontWeight', 'bold');
end
% colour bar
cax = mm_axes(fig, 162, yTop + 2, 2.5, 24, H);
cm = gen_cmap();  lim = gen_lim(R(1:2));
imagesc(cax, [0 1], linspace(lim(1), lim(2), 64)', linspace(lim(1), lim(2), 64)');
colormap(cax, cm);  clim(cax, lim);  axis(cax, 'tight');
cax.XTick = [];  cax.YAxisLocation = 'right';  cax.YDir = 'normal';
cax.YTick = round(linspace(lim(1), lim(2), 3), 2);
ylabel(cax, 'Accuracy', 'FontSize', ST.fsSmall);

letters(fig, H, {'a', 1.5, 2; 'b', 77, 2; 'c', 1.5, 52; 'd', 74, 52});
footer(fig, W, H, mk);
export_exact(fig, base, W, H);
end

%% =============================================================================
%  ED 3: every stimulus family with its region (both monkeys)
%  =============================================================================
function fig_region_map(C, Rz, ST, base)
W = 183;  H = 128;
fig = new_fig(W, H);
cols = 6;  cw = 28;  ch = 28;
k = 0;
for mi = 1:2
    selU = region_units(C(mi), Rz(mi));
    ppd = C(mi).ppd;
    for fi = 1:numel(C(mi).FAM)
        k = k + 1;
        r = ceil(k / cols);  cI = mod(k - 1, cols) + 1;
        ax = mm_axes(fig, 3 + (cI - 1) * 30, 6 + (r - 1) * 40, cw, ch, H);
        F = C(mi).FAM(fi);
        for c = 3:-1:1
            g = F.geo(c);
            draw_caps_outline(ax, g.P1/ppd, g.P2/ppd, g.width/ppd, lighten(ST.colD, 0.45), 0.4);
            draw_caps_outline(ax, g.P3/ppd, g.P4/ppd, g.width/ppd, lighten(ST.colD, 0.45), 0.4);
            draw_caps_outline(ax, g.P1/ppd, g.P3/ppd, g.width/ppd, ST.colTier(c,:), 0.6);
        end
        if ~C(mi).isArray, circle(ax, F.mid/ppd, Rz(mi).P.R_DEG(1), [0 0 0], 0.5, '--'); end
        plot(ax, F.mid(1)/ppd, F.mid(2)/ppd, 'kx', 'MarkerSize', 3, 'LineWidth', 0.5);
        u1 = selU{1}([C(mi).U(selU{1}).fam] == fi);
        u2 = selU{2}([C(mi).U(selU{2}).fam] == fi);
        plot(ax, [C(mi).U(u1).rfx]/ppd, [C(mi).U(u1).rfy]/ppd, '.', 'Color', [0 0 0], 'MarkerSize', 2.5);
        plot(ax, [C(mi).U(u2).rfx]/ppd, [C(mi).U(u2).rfy]/ppd, 's', 'Color', [0.85 0.33 0.1], 'MarkerSize', 1.6, 'LineWidth', 0.4);
        plot(ax, 0, 0, '+', 'Color', [0.85 0 0], 'MarkerSize', 3, 'LineWidth', 0.5);
        axis(ax, 'equal');  xlim(ax, [-7 7]);  ylim(ax, [-7 7]);  axis(ax, 'off');
        text(ax, 0.5, 1.0, sprintf('Monkey %s, family %d', C(mi).MONKEY, F.id), 'Units', 'normalized', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', ST.fsSmall);
        text(ax, 0.5, -0.02, sprintf('V1 %d, V4 %d units', numel(u1), numel(u2)), 'Units', 'normalized', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', ST.fsSmall, 'Color', ST.grey);
    end
end
% key
ax = mm_axes(fig, 3 + 30 * 0, 6 + 2 * 40 + 1, 150, 5, H);  axis(ax, 'off');  xlim(ax, [0 1]);  ylim(ax, [0 1]);
for c = 1:3
    plot(ax, [0.0 0.03] + (c-1) * 0.09, [0.5 0.5], '-', 'Color', ST.colTier(c,:), 'LineWidth', 1.5);
    text(ax, 0.033 + (c-1) * 0.09, 0.5, ST.tierName{c}, 'FontSize', ST.fsSmall);
end
text(ax, 0.28, 0.5, 'shared capsule (passes through the region at every width)', 'FontSize', ST.fsSmall);
plot(ax, [0.62 0.65], [0.5 0.5], '-', 'Color', lighten(ST.colD, 0.45), 'LineWidth', 1);
text(ax, 0.655, 0.5, 'other arms', 'FontSize', ST.fsSmall);
plot(ax, 0.74, 0.5, 'k.', 'MarkerSize', 4);  text(ax, 0.75, 0.5, 'V1', 'FontSize', ST.fsSmall);
plot(ax, 0.79, 0.5, 's', 'Color', [0.85 0.33 0.1], 'MarkerSize', 2);  text(ax, 0.80, 0.5, 'V4 RF centres', 'FontSize', ST.fsSmall);
export_exact(fig, base, W, H);
end

%% =============================================================================
%  ED 4: IT (both monkeys)
%  =============================================================================
function fig_IT(C, Rz, ST, base)
W = 183;  H = 52;
fig = new_fig(W, H);
for mi = 1:2
    R = Rz(mi).RES(3).R;
    x0 = 14 + (mi - 1) * 92;
    ax = mm_axes(fig, x0, 8, 36, 30, H);
    plot_mod(ax, R, ST, 'AD');
    title(ax, sprintf('Monkey %s IT (n = %d)', C(mi).MONKEY, R.nUnits), 'FontSize', ST.fsLab, 'FontWeight', 'bold');
    ylabel(ax, {'Attended - distractor', '(normalized)'}, 'FontSize', ST.fsLab);
    xlabel(ax, 'Time (ms)', 'FontSize', ST.fsLab);
    ax = mm_axes(fig, x0 + 44, 8, 36, 30, H);
    plot_mod(ax, R, ST, 'DEC');
    title(ax, 'Attention decoding', 'FontSize', ST.fsLab, 'FontWeight', 'normal');
    ylabel(ax, 'Accuracy', 'FontSize', ST.fsLab);
    xlabel(ax, 'Time (ms)', 'FontSize', ST.fsLab);
end
letters(fig, H, {'a', 1.5, 2; 'b', 93.5, 2});
export_exact(fig, base, W, H);
end

%% =============================================================================
%  ED 5: every family (array) separately, both monkeys
%  =============================================================================
function fig_per_family(C, Rz, ST, base)
W = 183;  H = 100;
fig = new_fig(W, H);
meas = {'lateAD', 'Attentional modulation (300-500 ms)'; 'visResp', 'Visual response (40-120 ms)'};
for mi = 1:2
    for ai = 1:2
        R = Rz(mi).RES(ai).R;
        for q = 1:2
            ax = mm_axes(fig, 14 + (ai - 1) * 88 + (q - 1) * 44, 8 + (mi - 1) * 46, 30, 30, H);
            if isfield(R, 'tooFew') && R.tooFew
                text(ax, 0.5, 0.5, sprintf('Too few units (n = %d)', R.nUnits), 'Units', 'normalized', ...
                    'HorizontalAlignment', 'center', 'FontSize', ST.fsAnn, 'Color', ST.grey);
                axis(ax, 'off');  continue;
            end
            v = R.(meas{q, 1});  fams = unique(R.fam);
            cols = lines(numel(fams));
            for k = 1:numel(fams)
                u = R.fam == fams(k);
                m = mean(v(u, :), 1);  e = std(v(u, :), 0, 1) / sqrt(nnz(u));
                errorbar(ax, (1:3) + (k - (numel(fams) + 1) / 2) * 0.04, m, e, '-o', 'Color', cols(k, :), ...
                    'MarkerSize', 2.5, 'MarkerFaceColor', cols(k, :), 'LineWidth', 0.7, 'CapSize', 0);
                lbl = sprintf('fam %d', C(mi).FAM(fams(k)).id);
                if isfield(R, 'arr'), lbl = sprintf('%s (a%d), n=%d', lbl, R.arr(find(u, 1)), nnz(u)); else, lbl = sprintf('%s, n=%d', lbl, nnz(u)); end
                text(ax, 3.12, m(3), lbl, 'FontSize', 4.5, 'Color', cols(k, :), 'VerticalAlignment', 'middle');
            end
            plot(ax, 1:3, mean(v, 1), '-', 'Color', [0 0 0], 'LineWidth', 1.4);
            plot(ax, [0.6 3.4], [0 0], ':', 'Color', ST.ref, 'LineWidth', 0.5);
            xlim(ax, [0.6 3.4]);  ax.XTick = 1:3;  ax.XTickLabel = {'1x', '2x', '3x'};
            title(ax, sprintf('Monkey %s %s', C(mi).MONKEY, R.area), 'FontSize', ST.fsLab, 'FontWeight', 'bold');
            ylabel(ax, meas{q, 2}, 'FontSize', ST.fsSmall + 1);
            if mi == 2, xlabel(ax, 'Object width', 'FontSize', ST.fsLab); end
        end
    end
end
letters(fig, H, {'a', 1.5, 2; 'b', 1.5, 48});
export_exact(fig, base, W, H);
end

%% =============================================================================
%  Panels
%  =============================================================================
function plot_AD(ax, R, c, ST, yLim, labels)
tt = tvec(R);
mA = movmean(R.muA(:, c), 3);  mD = movmean(R.muD(:, c), 3);
plot(ax, [0 0], yLim, '--', 'Color', ST.ref, 'LineWidth', 0.5);
fill(ax, [tt; flipud(tt)], [mA; flipud(mD)], ST.colA, 'FaceAlpha', 0.25, 'EdgeColor', 'none');
plot(ax, tt, mD, '-', 'Color', ST.colD, 'LineWidth', ST.lw);
plot(ax, tt, mA, '-', 'Color', ST.colA, 'LineWidth', ST.lw);
ySig = yLim(2) - 0.04 * diff(yLim);
draw_runs(ax, tt, R.sigAD(:, c), ySig, [0.2 0.2 0.2], 1.2);
iOn = find(R.sigAD(:, c), 1);
if ~isempty(iOn)
    text(ax, tt(iOn), ySig - 0.05 * diff(yLim), sprintf('%.0f ms', tt(iOn)), 'FontSize', ST.fsSmall, ...
        'Color', [0.2 0.2 0.2], 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
end
xlim(ax, ST.xlimT);  ylim(ax, yLim);  ax.XTick = 0:200:400;
text(ax, 0.98, 0.06, sprintf('n = %d', R.nUnits), 'Units', 'normalized', 'HorizontalAlignment', 'right', ...
    'FontSize', ST.fsAnn, 'Color', ST.grey);
if labels
    text(ax, 0.98, 0.26, 'Attended', 'Units', 'normalized', 'Color', ST.colA, 'FontSize', ST.fsAnn, 'HorizontalAlignment', 'right');
    text(ax, 0.98, 0.16, 'Distractor', 'Units', 'normalized', 'Color', ST.colD, 'FontSize', ST.fsAnn, 'HorizontalAlignment', 'right');
    text(ax, -95, ySig, 'A > D', 'FontSize', ST.fsSmall, 'Color', [0.2 0.2 0.2], 'VerticalAlignment', 'middle');
end
end

function plot_mod(ax, R, ST, what)
% what = 'AD' (attended - distractor) or 'DEC' (attention decoding accuracy)
tt = tvec(R);
if isfield(R, 'tooFew') && R.tooFew
    text(ax, 0.5, 0.5, sprintf('Too few units (n = %d)', R.nUnits), 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'FontSize', ST.fsAnn, 'Color', ST.grey);
    xlim(ax, ST.xlimT);  return;
end
switch what
    case 'AD'
        Y = movmean(R.muAD, 3);  E = movmean(R.semAD, 3);  sig = R.sigAD;
        lat = R.halfAD;  ci = R.halfADCI;  base = 0;
        lo = min(Y(:) - E(:));  hi = max(Y(:) + E(:));
        yLim = [min(-0.06, lo) - 0.55 * (hi - min(lo, 0)), hi * 1.18];
    case 'DEC'
        Y = movmean(R.accAtt, 3);  E = zeros(size(Y));  sig = R.sigAtt;
        lat = R.halfDec;  ci = R.halfDecCI;  base = 0.5;
        hi = max(Y(:));
        yLim = [0.5 - 0.55 * (hi - 0.5) - 0.04, hi + 0.18 * (hi - 0.5)];
end
plot(ax, [0 0], yLim, '--', 'Color', ST.ref, 'LineWidth', 0.5);
plot(ax, ST.xlimT, [base base], '-', 'Color', [0.85 0.85 0.85], 'LineWidth', 0.5);
if strcmp(what, 'DEC')
    plot(ax, ST.xlimT, R.chanceAtt * [1 1], ':', 'Color', ST.grey, 'LineWidth', 0.5);
end
for c = 1:3
    if any(E(:, c))
        fill(ax, [tt; flipud(tt)], [Y(:,c) + E(:,c); flipud(Y(:,c) - E(:,c))], lighten(ST.colTier(c,:), 0.5), ...
            'FaceAlpha', 0.35, 'EdgeColor', 'none');
    end
end
for c = 1:3
    plot(ax, tt, Y(:, c), '-', 'Color', ST.colTier(c, :), 'LineWidth', ST.lw);
end
% significance bars (stacked, one per width)
for c = 1:3
    yS = yLim(2) - (0.03 + 0.045 * (c - 1)) * diff(yLim);
    draw_runs(ax, tt, sig(:, c), yS, ST.colTier(c, :), 1.0);
end
% latency + 95% CI below the baseline
rowY = base - (0.10 + [0 0.09 0.18]) * diff(yLim);
for c = 1:3
    if ~isfinite(lat(c)) || ~any(sig(:, c)), continue; end   % latency only for significant widths
    plot(ax, ci(c, :), rowY(c) * [1 1], '-', 'Color', ST.colTier(c,:), 'LineWidth', 0.9);
    plot(ax, lat(c), rowY(c), 'o', 'MarkerSize', 2.6, 'MarkerFaceColor', ST.colTier(c,:), ...
        'MarkerEdgeColor', ST.edgeTier(c,:), 'LineWidth', 0.3);
    text(ax, min(ci(c, 2), 480) + 10, rowY(c), sprintf('%.0f', lat(c)), 'FontSize', ST.fsSmall, ...
        'Color', ST.edgeTier(c, :), 'VerticalAlignment', 'middle');
end
xlim(ax, ST.xlimT);  ylim(ax, yLim);  ax.XTick = 0:200:400;
if strcmp(what, 'DEC'), ax.YTick = 0.5:0.1:1; end
end

function plot_width_decoding(ax, R, ST)
tt = tvec(R);
if isfield(R, 'tooFew') && R.tooFew, xlim(ax, ST.xlimT); return; end
y = movmean(R.accWid, 3);
yLim = [0.2 1.02];
plot(ax, [0 0], yLim, '--', 'Color', ST.ref, 'LineWidth', 0.5);
plot(ax, ST.xlimT, [1 1] / 3, '-', 'Color', [0.85 0.85 0.85], 'LineWidth', 0.5);
plot(ax, ST.xlimT, R.chanceWid * [1 1], ':', 'Color', ST.grey, 'LineWidth', 0.5);
plot(ax, tt, y, '-', 'Color', [0 0 0], 'LineWidth', ST.lw);
draw_runs(ax, tt, R.sigWid, 0.985, [0.2 0.2 0.2], 1.0);
if isfinite(R.halfWid)
    text(ax, R.halfWid + 15, 0.30, sprintf('%.0f ms', R.halfWid), 'FontSize', ST.fsSmall, 'Color', [0.2 0.2 0.2]);
    plot(ax, R.halfWid * [1 1], [0.24 0.36], '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 0.5);
end
xlim(ax, ST.xlimT);  ylim(ax, yLim);  ax.XTick = 0:200:400;  ax.YTick = [1/3 0.6 1];
ax.YTickLabel = {'0.33', '0.6', '1'};
end

function plot_width_summary(ax, Rs, fld, pfld, ST)
% mean +- s.e.m. across units per width; V1 solid / circles, V4 dashed / squares
mk = {'o', 's'};  ls = {'-', '--'};  off = [-0.07 0.07];
yAll = [];
for ai = 1:numel(Rs)
    R = Rs{ai};
    if isfield(R, 'tooFew') && R.tooFew, continue; end
    v = R.(fld);  m = mean(v, 1);  e = std(v, 0, 1) / sqrt(size(v, 1));
    x = (1:3) + off(ai);
    plot(ax, x, m, ls{ai}, 'Color', [0.55 0.55 0.55], 'LineWidth', 0.6);
    for c = 1:3
        plot(ax, x(c) * [1 1], m(c) + [-e(c) e(c)], '-', 'Color', ST.edgeTier(c,:), 'LineWidth', 0.7);
        plot(ax, x(c), m(c), mk{ai}, 'MarkerSize', 3.2, 'MarkerFaceColor', ST.colTier(c,:), ...
            'MarkerEdgeColor', ST.edgeTier(c,:), 'LineWidth', 0.3);
    end
    yAll = [yAll, m + e, m - e]; %#ok<AGROW>
end
yLim = [min(0, min(yAll)), max(yAll) * 1.35];
for ai = 1:numel(Rs)
    R = Rs{ai};
    if isfield(R, 'tooFew') && R.tooFew, continue; end
    yB = yLim(2) - (0.06 + 0.11 * (ai - 1)) * diff(yLim);
    text(ax, 2, yB, sprintf('%s %s', R.area, p_stars(R.(pfld))), 'FontSize', ST.fsSmall, ...
        'HorizontalAlignment', 'center', 'Color', [0.2 0.2 0.2]);
end
xlim(ax, [0.6 3.4]);  ylim(ax, yLim);
ax.XTick = 1:3;  ax.XTickLabel = {'1x', '2x', '3x'};
xlabel(ax, 'Object width', 'FontSize', ST.fsLab);
end

function area_legend(ax, Rs, ST)
mk = {'o', 's'};  ls = {'-', '--'};
for ai = 1:numel(Rs)
    yy = 0.10 + 0.11 * (numel(Rs) - ai);
    plot(ax, [0.63 0.77], ylim_frac(ax, yy) * [1 1], ls{ai}, 'Color', [0.55 0.55 0.55], 'LineWidth', 0.6);
    plot(ax, 0.70, ylim_frac(ax, yy), mk{ai}, 'MarkerSize', 3, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.3 0.3 0.3], 'LineWidth', 0.3);
    text(ax, 0.82, ylim_frac(ax, yy), Rs{ai}.area, 'FontSize', ST.fsSmall, 'VerticalAlignment', 'middle');
end
end

function y = ylim_frac(ax, f)
yl = ylim(ax);  y = yl(1) + f * diff(yl);
end

function plot_latency(ax, Rs, fld, cifld, pfld, sigfld, ST)
off = [-0.22 0 0.22];  yAll = [];
for ai = 1:numel(Rs)
    R = Rs{ai};
    if isfield(R, 'tooFew') && R.tooFew, continue; end
    L = R.(fld);  CI = R.(cifld);  x = ai + off;
    L(~any(R.(sigfld), 1)') = NaN;                         % no latency without significant modulation
    ok = isfinite(L);
    plot(ax, x(ok), L(ok), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.5);
    for c = 1:3
        if ~isfinite(L(c)), continue; end
        plot(ax, x(c) * [1 1], CI(c, :), '-', 'Color', ST.colTier(c,:), 'LineWidth', 0.8);
        plot(ax, x(c), L(c), 'o', 'MarkerSize', 3.4, 'MarkerFaceColor', ST.colTier(c,:), ...
            'MarkerEdgeColor', ST.edgeTier(c,:), 'LineWidth', 0.3);
    end
    yAll = [yAll; reshape(CI(ok, :), [], 1)]; %#ok<AGROW>
end
yAll = yAll(isfinite(yAll));
if isempty(yAll), yAll = [100; 400]; end
yLim = [floor(min(yAll) / 50) * 50, ceil(max(yAll) * 1.12 / 50) * 50];
for ai = 1:numel(Rs)
    R = Rs{ai};
    if isfield(R, 'tooFew') && R.tooFew
        text(ax, ai, yLim(1) + 0.1 * diff(yLim), sprintf('n = %d', R.nUnits), 'FontSize', ST.fsSmall, ...
            'HorizontalAlignment', 'center', 'Color', ST.grey);
        continue;
    end
    CI = R.(cifld);  p = R.(pfld)(1);
    okT = any(R.(sigfld), 1);
    if ~(okT(1) && okT(3))
        text(ax, ai, yLim(2) - 0.05 * diff(yLim), 'n/a', 'FontSize', ST.fsSmall, 'HorizontalAlignment', 'center', 'Color', ST.grey);
        continue;
    end
    yB = max(max(CI(okT, :))) + 0.04 * diff(yLim);
    plot(ax, ai + [off(1) off(1) off(3) off(3)], yB + [-0.015 0 0 -0.015] * diff(yLim), '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 0.5);
    text(ax, ai, yB + 0.005 * diff(yLim), p_stars(p), 'FontSize', ST.fsAnn, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom');
end
xlim(ax, [0.5 numel(Rs) + 0.5]);  ylim(ax, yLim);
ax.XTick = 1:numel(Rs);  ax.XTickLabel = cellfun(@(r) r.area, Rs, 'UniformOutput', false);
end

function tier_legend(ax, ST)
for c = 1:3
    t = text(ax, 1.04, 0.95 - 0.12 * (c - 1), ['  ' ST.tierName{c}], 'Units', 'normalized', ...
        'FontSize', ST.fsSmall, 'VerticalAlignment', 'middle'); %#ok<NASGU>
    yl = ylim(ax);  xl = xlim(ax);
    plot(ax, xl(2) + 0.05 * diff(xl), yl(1) + (0.95 - 0.12 * (c - 1)) * diff(yl), 'o', 'MarkerSize', 3, ...
        'MarkerFaceColor', ST.colTier(c,:), 'MarkerEdgeColor', ST.edgeTier(c,:), 'LineWidth', 0.3, 'Clipping', 'off');
end
end

function plot_gen(ax, R, ST, showLabels, lim)
if isfield(R, 'tooFew') && R.tooFew, axis(ax, 'off'); return; end
G = R.genAtt;  cm = gen_cmap();
imagesc(ax, 1:3, 1:3, G);  colormap(ax, cm);  clim(ax, lim);
axis(ax, 'image');  ax.YDir = 'reverse';
for i = 1:3
    for j = 1:3
        f = (G(i,j) - lim(1)) / diff(lim);
        tc = [0 0 0];  if f > 0.6, tc = [1 1 1]; end
        text(ax, j, i, sprintf('%.2f', G(i,j)), 'HorizontalAlignment', 'center', 'FontSize', ST.fsSmall, 'Color', tc);
    end
end
ax.XTick = 1:3;  ax.YTick = 1:3;  ax.XTickLabel = {'1x', '2x', '3x'};  ax.YTickLabel = {'1x', '2x', '3x'};
ax.TickLength = [0 0];  box(ax, 'on');
xlabel(ax, 'Test width', 'FontSize', ST.fsLab);
if showLabels, ylabel(ax, 'Train width', 'FontSize', ST.fsLab); end
end

function cm = gen_cmap()
lo = [1 1 1];  hi = [20 110 50] / 255;
f = linspace(0, 1, 64)';  cm = lo + f .* (hi - lo);
end

function lim = gen_lim(Rs)
v = [];
for i = 1:numel(Rs), if ~(isfield(Rs{i}, 'tooFew') && Rs{i}.tooFew), v = [v; Rs{i}.genAtt(:)]; end, end %#ok<AGROW>
lim = [0.5, max(0.75, ceil(max(v) * 20) / 20)];
end

%% =============================================================================
%  Helpers
%  =============================================================================
function sel = region_units(C, Rz)
% the units used in region_decode.m (stored there as R.unitIdx)
sel = cell(1, 3);
for ai = 1:3
    R = Rz.RES(ai).R;
    if isfield(R, 'unitIdx') && ~isempty(R.unitIdx), sel{ai} = R.unitIdx;
    elseif C.isArray, sel{ai} = find([C.U.respOK] & [C.U.area] == ai);
    else, sel{ai} = find([C.U.respOK] & [C.U.area] == ai & [C.U.distDeg] <= Rz.P.R_DEG(ai));
    end
end
end

function S = rmfield_if(S, f)
S = rmfield(S, intersect(fieldnames(S), f));
end

function tt = tvec(R) %#ok<INUSD>
tt = (-195:10:495)';
end

function fig = new_fig(W, H)
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W/10 H/10], ...
    'Renderer', 'painters', 'InvertHardcopy', 'off');
set(fig, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', ...
    'DefaultAxesFontSize', 6, 'DefaultTextFontSize', 6);
end

function ax = mm_axes(fig, x, yTop, w, h, H)
ax = axes(fig, 'Units', 'centimeters', 'Position', [x, H - yTop - h, w, h] / 10);
hold(ax, 'on');
ax.FontName = 'Arial';  ax.FontSize = 6;  ax.TickDir = 'out';  ax.TickLength = [0.025 0.025];
ax.LineWidth = 0.5;  ax.Box = 'off';  ax.XColor = [0.15 0.15 0.15];  ax.YColor = [0.15 0.15 0.15];
ax.Layer = 'top';  ax.Color = 'none';
end

function letters(fig, H, L)
ax = axes(fig, 'Units', 'centimeters', 'Position', [0 0 fig.Position(3) H/10], 'Visible', 'off');
xlim(ax, [0 fig.Position(3) * 10]);  ylim(ax, [0 H]);  hold(ax, 'on');
for k = 1:size(L, 1)
    text(ax, L{k, 2}, H - L{k, 3}, L{k, 1}, 'FontSize', 8, 'FontWeight', 'bold', 'FontName', 'Arial', ...
        'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
end
end

function footer(fig, W, H, mk) %#ok<INUSD>
ax = axes(fig, 'Units', 'centimeters', 'Position', [0 0 W/10 H/10], 'Visible', 'off');
xlim(ax, [0 W]);  ylim(ax, [0 H]);
text(ax, W - 2, 2, sprintf('Monkey %s', mk), 'FontSize', ST_small(), 'Color', [0.5 0.5 0.5], ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
end

function s = ST_small()
s = 5;
end

function draw_caps(ax, p1, p2, w, col)
[xx, yy] = caps_poly(p1, p2, w);
patch(ax, xx, yy, col, 'EdgeColor', 'none');
end

function draw_caps_outline(ax, p1, p2, w, col, lw)
[xx, yy] = caps_poly(p1, p2, w);
plot(ax, [xx xx(1)], [yy yy(1)], '-', 'Color', col, 'LineWidth', lw);
end

function [xx, yy] = caps_poly(p1, p2, w)
r = w / 2;  u = (p2 - p1) / norm(p2 - p1);  ang = atan2(u(2), u(1));
th1 = linspace(ang + pi/2, ang + 3*pi/2, 30);  th2 = linspace(ang - pi/2, ang + pi/2, 30);
xx = [p1(1) + r * cos(th1), p2(1) + r * cos(th2)];
yy = [p1(2) + r * sin(th1), p2(2) + r * sin(th2)];
end

function circle(ax, c, r, col, lw, ls)
th = linspace(0, 2*pi, 80);
plot(ax, c(1) + r * cos(th), c(2) + r * sin(th), ls, 'Color', col, 'LineWidth', lw);
end

function draw_runs(ax, tt, mask, y, col, lw)
mask = mask(:)';  d = diff([0 mask 0]);  on = find(d == 1);  offI = find(d == -1) - 1;
dt = median(diff(tt)) / 2;
for k = 1:numel(on)
    plot(ax, [tt(on(k)) - dt, tt(offI(k)) + dt], [y y], '-', 'Color', col, 'LineWidth', lw);
end
end

function s = p_stars(p)
if ~isfinite(p), s = 'n/a';
elseif p <= 0.001, s = '***';
elseif p < 0.01, s = '**';
elseif p < 0.05, s = '*';
else, s = 'n.s.';
end
end

function c = lighten(c, f)
c = 1 - (1 - c) * (1 - f);
end

function export_exact(fig, base, W, H)
fig.PaperUnits = 'centimeters';  fig.PaperSize = [W H] / 10;  fig.PaperPosition = [0 0 W H] / 10;
print(fig, [base '.pdf'], '-dpdf', '-vector');
print(fig, [base '.png'], '-dpng', '-r300');
fprintf('Saved %s.pdf/.png\n', base);
end
