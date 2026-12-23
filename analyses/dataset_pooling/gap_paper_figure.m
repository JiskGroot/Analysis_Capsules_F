%% gap_paper_figure.m
% Paper figure (2026-12-03): attention just outside the target, split by the space to the distractor.
% One figure per monkey (Nilson, Figaro). Columns: lines | grey background (comp_nat) | natural
% scene (comp_back100). Rows:
%   a  example stimulus with the V1 (small dots) and V4 (diamonds) RF centres coloured by label
%   b-d V1, V4, IT: late (200-500 ms) T - D vs the RF centre's distance from the target edge
%       (trace, 0-3 deg; on T inside the edge), and per-site means 0-2 deg outside T (box plot)
% Labels (RF centre rule; lines_gap.m / animals_gap.m, RF frames checked in frame_verify*.m):
%   animals (LABEL axes, default): each animal = a line along its long axis, as the lines. on T | outer side of T
%   (far side of T's line from D, alongside T) | between T and D (inside the wedge between the two lines, alongside
%   both), close (gap <= 4 deg) | between, far (gap > 4 deg); lines: inside the angle. gap = edge-to-edge T-D distance.
% Statistics (crossed bootstrap): sites AND layouts/pictures resampled independently (NB draws);
%   a site's value = mean over its observations (weighted by the picture draw); group value = mean
%   over sites. 95% CIs and two-sided bootstrap P for differences (same draws for both groups),
%   Holm-corrected over the 3 comparisons per panel. A group needs >= MINL pictures in 0-2 deg to be
%   tested (otherwise drawn faded, "few pictures"); trace bins need >= MINS sites and >= 3 pictures.
% Check written to the stats file: close-between restricted to RFs whose disc does not reach D.
% POOLED (default, 2026-12-03): grey = comp_nat + nat_9pos4, scene = comp_back100 + comp_half + back_grid4 +
%   back_grid_half_NEW1 (animals_gap.m POOLED). Layout = data set x picture; city and jungle versions of a
%   picture are one layout. Sites = units (monkey_channel), pooled across data sets. Examples from comp_nat /
%   comp_back100. Stats file adds the 40-100 ms T - D per group and the late / early values per data set.
% SEL = 'day5' (workspace, 2026-12-23): animal sets with SNR_day >= 5 units (animals_gap.m); suffix _day5.
%   The lines column always keeps its own lines SNR rule (N 0.7, F 0.5).
% Output (pooled): gpf_<M>_pool.png/.pdf, gpf_stats_<M>_pool.txt
% Output: results/dataset_pooling/gap/paper_fig/gpf_<M>.png/.pdf, gpf_stats_<M>.txt

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
RES = [ROOT 'results\']; DM = [ROOT 'data\data_mat\'];
OUT = fullfile(RES, 'dataset_pooling'); CACHE = fullfile(OUT, 'sameobj', 'cache');
GAPD = fullfile(OUT, 'gap'); OUTD = fullfile(GAPD, 'paper_fig'); if ~isfolder(OUTD), mkdir(OUTD); end
L_ = load(fullfile(GAPD, 'lines_gap', 'lg_obs.mat'), 'O', 'LFIT'); O = L_.O; LFIT = L_.LFIT;
if ~exist('POOLED', 'var'), POOLED = true; end
PSFX = ''; if POOLED, PSFX = '_pool'; end
if ~exist('LSFX', 'var'), LSFX = '_ax'; end                     % animal label rule: '_ax' axis lines (default), '' angle rule
PSFX = [PSFX LSFX];
if ~exist('SEL', 'var'), SEL = 'max'; end; if ~exist('MIN_TR', 'var'), MIN_TR = 0; end
if strcmp(SEL, 'day5'), PSFX = [PSFX '_day5']; end; if MIN_TR > 0, PSFX = sprintf('%s_tr%d', PSFX, MIN_TR); end
EXDS = {'comp_nat', 'comp_back100'};
A_ = load(fullfile(GAPD, 'animals_gap', ['ag_obs' PSFX '.mat']), 'ALL'); ALL = A_.ALL;
NB = 2000; GE = 4; WIN = [0 2]; WIN1 = [0 1]; XMAX = 3; MINL = 5; MINLB = 3;
XB = struct('N', 0.25, 'F', 0.5); MINS = struct('N', 5, 'F', 3); PPD = struct('N', 25.86, 'F', 22.85);
MNAME = struct('N', 'Monkey N', 'F', 'Monkey F');
CT = [46 184 84] / 255; CD = [140 71 184] / 255; CO = [0.26 0.47 0.76]; CC = [0.98 0.65 0.28]; CF = [0.60 0.27 0.05];
COLS = [CT; CO; CC; CF]; GN = {'on T', 'outer side of T', sprintf('between, close (gap %s %d%s)', char(8804), GE, char(176)), sprintf('between, far (gap > %d%s)', GE, char(176))};
GS = {'on T', 'outer', 'close', 'far'};
AREAS = {'V1', 'V4', 'IT'}; DSN = {'Lines', 'Grey background', 'Natural scene'}; DSF = {'lines', 'grey', 'scene'};
YL = {'T - D (norm.)', 'T - D (normMUA)', 'T - D (normMUA)'};
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
MINUS = char(8722);

for M = 'NF'
    rng(7);
    fid = fopen(fullfile(OUTD, sprintf('gpf_stats_%s%s.txt', M, PSFX)), 'w');
    fprintf(fid, 'gap_paper_figure, %s. Late (200-500 ms) T - D. Crossed bootstrap (%d draws: sites x layouts/pictures).\n', MNAME.(M), NB);
    fprintf(fid, 'Groups: on T (all on-T RFs) | outer side of T | between close (gap <= %d deg) | between far; window = RF centre %d-%d deg outside the T edge.\n', GE, WIN);
    fprintf(fid, 'P = two-sided crossed-bootstrap P of the difference of group means; Holm over the 3 comparisons. Groups with < %d pictures not tested.\n', MINL);
    fprintf(fid, 'Unit rule, animal sets: %s; min trials per condition %d. Lines: lines SNR (N 0.7, F 0.5).\n', SEL, MIN_TR);
    S = {O(O.M == M, :), ALL{M == 'NF', 1}, ALL{M == 'NF', 2}};
    if M == 'F'                                                    % broken-RF Figaro V1 channels (array 1), out everywhere (2026-12-11)
        FBAD_V1 = [20 24 27 30 31 32 35 37 39 40 45 46 47 48 51 52 53 54 55 56 60 61 62 63 64];
        for d = 1:3, bad = S{d}.area == 1 & ismember(S{d}.ch, FBAD_V1); fprintf(fid, '%s: %d V1 rows from broken-RF channels removed\n', DSF{d}, nnz(bad)); S{d} = S{d}(~bad, :); end
    end
    for d = 2:3
        if ~ismember('lay', S{d}.Properties.VariableNames), S{d}.lay = S{d}.pic * 10 + S{d}.bk; end
        S{d}.sk = S{d}.key;                                            % site = unit, pooled across data sets
        fprintf(fid, '%s: data sets %s\n', DSF{d}, strjoin(cellstr(unique(S{d}.ds))', ', '));
    end
    S{1}.sk = string(S{1}.site);
    for d = 1:3, S{d}.grp = grpof(S{d}, GE); end
    fig = figure('Units', 'centimeters', 'Position', [1 1 18 24.4], 'Color', 'w', 'Visible', 'off');
    X0 = 1.2 + (0:2) * 5.9; YR = [12.0 7.4 2.8]; RH = 3.1; TW = 2.65; BX = 3.4; BW = 1.55;
    % ------------------------------------------------------------ a: example stimuli
    for d = 1:3
        ax = axes(fig, 'Units', 'centimeters', 'Position', [X0(d) + 0.05, 17.95, 4.85, 4.85]); hold(ax, 'on');
        if d == 1, info = ex_lines(ax, M, S{1}, LFIT.(M), RES, DM, COLS, CD, PPD.(M));
        else, info = ex_animal(ax, M, S{d}(S{d}.ds == EXDS{d - 1}, :), CACHE, OUT, COLS, CD, PPD.(M)); end
        text(ax, 0.5, 1.035, DSN{d}, 'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 9, 'FontWeight', 'bold');
        text(ax, 0.5, -0.02, info, 'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 6, 'Color', [0.3 0.3 0.3], 'Interpreter', 'none');
    end
    % legend row
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.2 16.15 16.6 0.95], 'Visible', 'off'); hold(ax, 'on'); xlim(ax, [0 1]); ylim(ax, [0 1]);
    xs = 0;
    for g = 1:4
        plot(ax, xs + [0 0.03], [0.72 0.72], '-', 'Color', COLS(g, :), 'LineWidth', 2.2); text(ax, xs + 0.037, 0.72, GN{g}, 'FontSize', 7);
        xs = xs + [0.085 0.15 0.235 0.22]; xs = xs(g);
    end
    scatter(ax, 0.005, 0.12, 12, [0.5 0.5 0.5], 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.3); text(ax, 0.016, 0.12, 'V1 RF centre', 'FontSize', 6.5);
    scatter(ax, 0.125, 0.12, 22, [0.5 0.5 0.5], 'd', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.3); text(ax, 0.137, 0.12, 'V4 RF centre', 'FontSize', 6.5);
    scatter(ax, 0.245, 0.12, 14, CD, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.3); text(ax, 0.256, 0.12, 'on D', 'FontSize', 6.5);
    scatter(ax, 0.315, 0.12, 14, [1 1 1], 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.3); text(ax, 0.326, 0.12, 'not used', 'FontSize', 6.5);
    text(ax, 0.62, 0.12, ['T outline green (crocodile), D purple (monkey); + fixation; bar 2' char(176)], 'FontSize', 6.5);
    % ------------------------------------------------------------ b-d: traces + box plots
    for a = 1:3
        for d = 1:3
            q = S{d}(S{d}.area == a, :);
            axT = axes(fig, 'Units', 'centimeters', 'Position', [X0(d), YR(a), TW, RH]); hold(axT, 'on');
            axB = axes(fig, 'Units', 'centimeters', 'Position', [X0(d) + BX, YR(a), BW, RH]); hold(axB, 'on');
            if isempty(q), set([axT axB], 'Visible', 'off'); continue; end
            [~, ~, sid] = unique(q.sk); [~, ~, lid] = unique(q.lay); nS = max(sid); nL = max(lid);
            WS = bootw(nS, NB); WL = bootw(nL, NB);
            inw = q.dT >= WIN(1) & q.dT < WIN(2); in3 = q.dT >= 0 & q.dT <= XMAX;
            % pictures per group (0-2 deg; on T: any)
            nPic = zeros(1, 4); for g = 1:4, sl = q.grp == g & (g == 1 | inw); nPic(g) = numel(unique(q.lay(sl))); end
            okG = nPic >= MINL;
            % ---- trace
            yline(axT, 0, '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5); xline(axT, 0, '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.6);
            rmed = median(q.r); xline(axT, rmed, ':', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.6);
            for g = [4 3 2 1]
                if g == 1, ed = -1:XB.(M):0; else, ed = 0:XB.(M):XMAX; end
                xc = (ed(1:end - 1) + ed(2:end)) / 2; bi = discretize(q.dT, ed); m = nan(size(xc)); lo = m; hi = m;
                for b = 1:numel(xc)
                    sl = q.grp == g & bi == b;
                    if numel(unique(sid(sl))) < MINS.(M) || numel(unique(lid(sl))) < MINLB, continue; end
                    [m(b), bb] = cboot(q.v, sid, lid, sl, WS, WL); lo(b) = prctile(bb, 2.5); hi(b) = prctile(bb, 97.5);
                end
                band(axT, xc, m, lo, hi, COLS(g, :), okG(g));
            end
            xlim(axT, [-1 XMAX]); set(axT, 'XTick', -1:XMAX); fmt(axT);
            if a == 3, xlabel(axT, ['Distance from T edge (' char(176) ')'], 'FontSize', 8); end
            ylabel(axT, strrep(YL{d}, '-', MINUS), 'FontSize', 7);
            % ---- box plot (0-2 deg) + crossed-bootstrap tests
            fprintf(fid, '\n%s %s %s: %d sites, %d layouts/pictures, median RF radius %.2f deg\n', M, DSF{d}, AREAS{a}, nS, nL, rmed);
            BB = cell(1, 4); SV = cell(1, 4); MM = nan(1, 4);
            for w_ = 1:2
                if w_ == 1, ww = WIN; else, ww = WIN1; end
                inww = q.dT >= ww(1) & q.dT < ww(2); bbw = cell(1, 4);
                fprintf(fid, '  window %d-%d deg:\n', ww);
                for g = 1:4
                    sl = q.grp == g & (g == 1 | inww);
                    [m_, bb, sv, ns_, nl_] = cboot(q.v, sid, lid, sl, WS, WL); bbw{g} = bb;
                    if w_ == 1, BB{g} = bb; SV{g} = sv; MM(g) = m_; end
                    fprintf(fid, '    %-34s %+.4f [%+.4f %+.4f]  (%d sites, %d pictures)\n', GN{g}, m_, prctile(bb, [2.5 97.5]), ns_, nl_);
                end
                P = cmp3(bbw, nPicW(q, inww, MINL));
                for k = 1:3
                    if isnan(P.p(k)), fprintf(fid, '    %-6s - %-6s not tested (few pictures)\n', GS{P.pr(k, 1)}, GS{P.pr(k, 2)}); continue; end
                    fprintf(fid, '    %-6s - %-6s %+.4f [%+.4f %+.4f]  P %.4f, Holm %.4f\n', GS{P.pr(k, 1)}, GS{P.pr(k, 2)}, P.d(k), P.ci(k, :), P.p(k), P.ph(k));
                end
            end
            % check: close-between RFs whose disc does not reach D
            sl = q.grp == 3 & inw & q.dD > q.r; [m_, bb, ~, ns_, nl_] = cboot(q.v, sid, lid, sl, WS, WL);
            if ns_ > 0 && ~isempty(BB{4}), dd = bb - BB{4}; pf = min(1, 2 * min(mean(dd <= 0), mean(dd >= 0)));
                fprintf(fid, '  check (0-2 deg): close, RF disc clear of D: %+.4f [%+.4f %+.4f] (%d sites, %d pictures); minus far %+.4f, P %.4f\n', m_, prctile(bb, [2.5 97.5]), ns_, nl_, mean(dd, 'omitnan'), pf);
            end
            % 40-100 ms T - D per group (onset; should be ~0) and late / early per data set
            fprintf(fid, '  40-100 ms T - D, window %d-%d deg:', WIN);
            for g = 1:4, [mE, bE] = cboot(q.vE, sid, lid, q.grp == g & (g == 1 | inw), WS, WL); fprintf(fid, '  %s %+.4f [%+.4f %+.4f]', GS{g}, mE, prctile(bE, [2.5 97.5])); end
            fprintf(fid, '\n');
            if d > 1
                for ds_ = unique(q.ds)'
                    fprintf(fid, '    %-20s', ds_);
                    for g = 1:4
                        sl = q.ds == ds_ & q.grp == g & (g == 1 | inw); [mL, ~, ~, nsL, nlL] = cboot(q.v, sid, lid, sl, WS(:, 1), WL(:, 1)); mE = cboot(q.vE, sid, lid, sl, WS(:, 1), WL(:, 1));
                        fprintf(fid, '  %s %+.4f/%+.4f (%d s, %d p)', GS{g}, mL, mE, nsL, nlL);
                    end
                    fprintf(fid, '   [late/early]\n');
                end
            end
            P = cmp3(BB, okG);
            drawbox(axB, SV, MM, BB, P, COLS, okG, nPic);
            if a == 1, title(axB, [num2str(WIN(1)) char(8211) num2str(WIN(2)) char(176) ' outside T'], 'FontSize', 6.5, 'FontWeight', 'normal'); end
        end
    end
    % panel letters
    axL = axes(fig, 'Units', 'normalized', 'Position', [0 0 1 1], 'Visible', 'off'); xlim(axL, [0 18]); ylim(axL, [0 24.4]);
    text(axL, 0.2, 23.2, 'a', 'FontSize', 10, 'FontWeight', 'bold');
    for a = 1:3, text(axL, 0.2, YR(a) + RH + 0.5, char('a' + a), 'FontSize', 10, 'FontWeight', 'bold'); text(axL, 0.62, YR(a) + RH + 0.5, AREAS{a}, 'FontSize', 9, 'FontWeight', 'bold'); end
    text(axL, 9, 24.05, MNAME.(M), 'FontSize', 10, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    fclose(fid);
    exportgraphics(fig, fullfile(OUTD, sprintf('gpf_%s%s.png', M, PSFX)), 'Resolution', 300);
    exportgraphics(fig, fullfile(OUTD, sprintf('gpf_%s%s.pdf', M, PSFX)), 'ContentType', 'vector');
    close(fig);
end
fprintf('done: %s\n', OUTD);

%% ===================================================================
function g = grpof(q, GE)
% 1 on T, 2 outer side of T, 3 between close, 4 between far, 5 on D, 0 other
g = zeros(height(q), 1); g(q.cls == 2) = 1; g(q.cls == 1) = 2;
b3 = q.cls == 3; g(b3 & q.gap <= GE) = 3; g(b3 & q.gap > GE) = 4; g(q.cls == 4) = 5;
end

function ok = nPicW(q, inw, MINL)
ok = false(1, 4);
for g = 1:4, sl = q.grp == g & (g == 1 | inw); ok(g) = numel(unique(q.lay(sl))) >= MINL; end
end

function [m, bb, sv, nS_, nL_] = cboot(v, sid, lid, sel, WS, WL)
% crossed bootstrap of the mean over sites of per-site means (sites and layouts resampled)
nS = size(WS, 1); nL = size(WL, 1); ok = sel & isfinite(v);
m = NaN; bb = nan(1, size(WS, 2)); sv = []; nS_ = 0; nL_ = 0;
if ~any(ok), return; end
Sm = sparse(sid(ok), lid(ok), v(ok), nS, nL); Cn = sparse(sid(ok), lid(ok), 1, nS, nL);
ms = full(Sm * WL) ./ full(Cn * WL); fin = isfinite(ms); ms(~fin) = 0;
bb = sum(WS .* ms, 1) ./ sum(WS .* fin, 1);
m0 = full(sum(Sm, 2)) ./ full(sum(Cn, 2)); f0 = isfinite(m0);
sv = m0(f0); m = mean(sv); nS_ = nnz(f0); nL_ = numel(unique(lid(ok)));
end

function P = cmp3(BB, okG)
P.pr = [2 3; 2 4; 3 4]; P.d = nan(3, 1); P.ci = nan(3, 2); P.p = nan(3, 1); P.ph = nan(3, 1);
for k = 1:3
    i = P.pr(k, 1); j = P.pr(k, 2);
    if ~okG(i) || ~okG(j) || isempty(BB{i}) || isempty(BB{j}), continue; end
    dd = BB{i} - BB{j}; dd = dd(isfinite(dd));
    P.d(k) = mean(dd); P.ci(k, :) = prctile(dd, [2.5 97.5]);
    P.p(k) = max(min(1, 2 * min(mean(dd <= 0), mean(dd >= 0))), 1 / numel(dd));
end
t = find(isfinite(P.p)); [ps, o] = sort(P.p(t)); n = numel(ps); ph = zeros(n, 1);
for r = 1:n, ph(r) = min(1, max(ps(1:r) .* (n - (1:r)' + 1))); end
P.ph(t(o)) = ph;
end

function W = bootw(n, NB)
W = zeros(n, NB); for b = 1:NB, W(:, b) = accumarray(randi(n, n, 1), 1, [n 1]); end
end

function band(ax, x, m, lo, hi, col, solid)
ok = isfinite(m); if ~any(ok), return; end
if solid, ls = '-'; lw = 1.5; fa = 0.2; else, ls = ':'; lw = 1.0; fa = 0.08; end
d = diff([0 ok 0]); st = find(d == 1); en = find(d == -1) - 1;
for r = 1:numel(st)
    k = st(r):en(r); okc = k(isfinite(lo(k)));
    if numel(okc) > 1, fill(ax, [x(okc) fliplr(x(okc))], [lo(okc) fliplr(hi(okc))], col, 'EdgeColor', 'none', 'FaceAlpha', fa); end
    plot(ax, x(k), m(k), ls, 'Color', col, 'LineWidth', lw);
    if numel(k) == 1, plot(ax, x(k), m(k), 'o', 'Color', col, 'MarkerFaceColor', col, 'MarkerSize', 2.5); end
end
end

function drawbox(ax, SV, MM, BB, P, COLS, okG, nPic)
allv = vertcat(SV{:}); if isempty(allv), set(ax, 'Visible', 'off'); return; end
yl = prctile(allv, [1 99]); yl = yl + [-0.08 0.08] * diff(yl);
yline(ax, 0, '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5);
for g = 1:4
    v = SV{g}; if isempty(v), continue; end
    c = COLS(g, :); fa = 0.35; ea = 1; if ~okG(g), fa = 0.1; ea = 0.4; end
    jx = g + (rand(numel(v), 1) - 0.5) * 0.42; vin = v >= yl(1) & v <= yl(2);
    scatter(ax, jx(vin), v(vin), 3, [0.55 0.55 0.55], 'filled', 'MarkerFaceAlpha', 0.45);
    qq = prctile(v, [25 50 75]); wl = prctile(v, [5 95]);
    plot(ax, [g g], [wl(1) qq(1)], '-', 'Color', [c ea], 'LineWidth', 0.8); plot(ax, [g g], [qq(3) wl(2)], '-', 'Color', [c ea], 'LineWidth', 0.8);
    fill(ax, g + [-0.3 0.3 0.3 -0.3], [qq(1) qq(1) qq(3) qq(3)], c, 'FaceAlpha', fa, 'EdgeColor', c, 'EdgeAlpha', ea, 'LineWidth', 0.8);
    plot(ax, g + [-0.3 0.3], qq(2) * [1 1], '-', 'Color', [c * 0.6 ea], 'LineWidth', 1.0);
    ci = prctile(BB{g}, [2.5 97.5]); plot(ax, [g g] + 0.42, ci, '-', 'Color', [0 0 0 ea], 'LineWidth', 0.8);
    plot(ax, g + 0.42, MM(g), 'o', 'MarkerSize', 3, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 0.6);
end
% brackets: outer-close, outer-far, close-far
top = yl(2); step = 0.1 * diff(yl); hb = top;
lv = [1 3 2];                                               % stacking level per comparison
for k = [3 1 2]
    i = P.pr(k, 1); j = P.pr(k, 2);
    if isnan(P.p(k)), continue; end
    y = top + lv(k) * step - 0.4 * step; hb = max(hb, y + step);
    plot(ax, [i i j j], y + [-0.25 0 0 -0.25] * step, '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 0.5);
    text(ax, (i + j) / 2, y + 0.05 * step, stars(P.ph(k)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 6.5);
end
for g = 1:4, text(ax, g, yl(1), sprintf('%d', nPic(g)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 5, 'Color', [0.35 0.35 0.35]); end
ylim(ax, [yl(1) - 0.07 * diff(yl), hb + 0.2 * step]); xlim(ax, [0.4 4.75]);
set(ax, 'XTick', 1:4, 'XTickLabel', {'on T', 'outer', 'close', 'far'}, 'XTickLabelRotation', 45);
fmt(ax);
end

function s = stars(p)
if p < 0.001, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; else, s = 'n.s.'; end
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5, 'TickLength', [0.025 0.025], 'Layer', 'top');
end

% ------------------------------------------------------------------- examples
function info = ex_lines(ax, M, Q, FIT, RES, DM, COLS, CD, ppd)
G_ = load([RES sprintf('Tall_IT_lines_%s.mat', M)]); AC = G_.ALLCOORDS;
if isfield(G_, 'ALLTAB'), TAB = double(G_.ALLTAB); else, TAB = double(G_.RTAB384); end
nSt = size(TAB, 1); cz = @(q) double(q(1)) + 1i * double(q(2));
s = complex(nan(nSt, 1)); tF = s; tB = s;
for k = 1:nSt, c = AC.(sprintf('stim_%d', k)); s(k) = cz(c.s); tF(k) = cz(c.t_fig); tB(k) = cz(c.t_back); end
w = TAB(:, 7); att = TAB(:, 4);
% same layout key as lines_gap.m (there in screen px, y down: identical grouping)
sY = complex(real(s) + 512, 384 - imag(s)); fY = complex(real(tF) + 512, 384 - imag(tF)); bY = complex(real(tB) + 512, 384 - imag(tB));
e1 = min([fY bY], [], 2, 'ComparisonMethod', 'real'); e2 = fY + bY - e1;
key = round([real(sY) imag(sY) real(e1) imag(e1) real(e2) imag(e2) w]); [~, ~, lay] = unique(key, 'rows');
assert(max(lay) == max(Q.lay), 'layout numbering differs from lines_gap.m');
% choose the layout with the most even V4 label mix (on T, outer, close, far)
q4 = Q(Q.area == 2, :); sc = zeros(max(lay), 1);
for L = 1:max(lay), n = accumarray(q4.grp(q4.lay == L) + 1, 1, [6 1]); sc(L) = min(n(2:5)) * 1000 + sum(n(2:5)); end
[~, L] = max(sc);
ii = find(lay == L); i2 = ii(att(ii) == 2); T_ = tF(i2(1)); D_ = tF(ii(1)) + tB(ii(1)) - T_; S_ = s(ii(1)); W_ = w(ii(1));
fill(ax, [-512 512 512 -512], [-384 -384 384 384], [0.5 0.5 0.5], 'EdgeColor', 'none');
pT = capsule(S_, T_, W_); pD = capsule(S_, D_, W_);
fill(ax, real(pD), imag(pD), [0.22 0.22 0.22], 'EdgeColor', CD, 'LineWidth', 1.2);
fill(ax, real(pT), imag(pT), [0.22 0.22 0.22], 'EdgeColor', COLS(1, :), 'LineWidth', 1.2);
TH = load([DM sprintf('THINGS_RF1s_%s.mat', M)]);
for a = [2 1]
    r_ = Q(Q.area == a & Q.lay == L, :);
    zt = double(TH.all_centrex(r_.ch)) + 1i * double(TH.all_centrey(r_.ch)); z = FIT(1) * zt(:) + FIT(2);
    rfmarks(ax, z, r_.grp, a, COLS, CD);
end
pts = [pT; pD; 0]; info = finish_ex(ax, pts, ppd, [-512 512 -384 384], T_, D_);
info = sprintf('layout %d', L);
end

function info = ex_animal(ax, M, Q, CACHE, OUT, COLS, CD, ppd)
ds = char(Q.ds(1));
q4 = Q(Q.area == 2, :); [g, kk] = findgroups(q4(:, {'pic', 'bk'}));
% clear examples: score = smallest class count, where outer RFs only count when D lies straight behind T
% (angle closest-T / RF / closest-D < 45 deg) and ambiguous outer RFs (>= 45 deg) are penalised
sc = splitapply(@(c, an) min([nnz(c == 1), nnz(c == 2 & an < 45), nnz(c == 3), nnz(c == 4)]) * 1000 + nnz(ismember(c, 1:4)) - 200 * nnz(c == 2 & an >= 45), q4.grp, q4.angTD, g);
[~, b] = max(sc); pic = kk.pic(b); bk = kk.bk(b);
Dk = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = Dk.Dk; s = Dk.site;
keep = find(s.snr >= -inf & ~s.noisy);
[I, pC, pM] = loadpic(M, ds, pic, bk, Dk, CACHE, OUT);
if ~isempty(I), image(ax, 'XData', (1:size(I, 2)) - size(I, 2) / 2, 'YData', size(I, 1) / 2 - (1:size(I, 1)), 'CData', I); end
plot(ax, real([pM; pM(1)]), imag([pM; pM(1)]), '-', 'Color', CD, 'LineWidth', 1.0);
plot(ax, real([pC; pC(1)]), imag([pC; pC(1)]), '-', 'Color', COLS(1, :), 'LineWidth', 1.0);
for a = [2 1]
    r_ = Q(Q.area == a & Q.pic == pic & Q.bk == bk, :);
    rfmarks(ax, s.c(keep(r_.site)), r_.grp, a, COLS, CD);
end
if isempty(I), lim = [-512 512 -384 384]; else, lim = [-size(I, 2) size(I, 2) -size(I, 1) size(I, 1)] / 2; end
finish_ex(ax, [pC; pM; 0], ppd, lim, [], []);
bkn = ''; if strcmp(ds, 'comp_back100'), if bk == 2, bkn = ', city'; else, bkn = ', jungle'; end, end
info = sprintf('%s picture %d%s', ds, pic, bkn);
end

function rfmarks(ax, z, grp, a, COLS, CD)
if a == 1, mk = 'o'; sz = 10; else, mk = 'd'; sz = 20; end
oth = ~ismember(grp, 1:5);
scatter(ax, real(z(oth)), imag(z(oth)), sz * 0.8, [1 1 1], mk, 'filled', 'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.3);
b = grp == 5; scatter(ax, real(z(b)), imag(z(b)), sz, CD, mk, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.3);
for gg = [1 2 4 3]
    b = grp == gg; scatter(ax, real(z(b)), imag(z(b)), sz, COLS(gg, :), mk, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.3);
end
end

function info = finish_ex(ax, pts, ppd, lim, T_, D_)
info = '';
xr = [min(real(pts)) max(real(pts))]; yr = [min(imag(pts)) max(imag(pts))]; h = max(diff(xr), diff(yr)) / 2 * 1.1;
xl = mean(xr) + [-h h]; yl = mean(yr) + [-h h];
sh = max(0, lim(1) - xl(1)) - max(0, xl(2) - lim(2)); xl = xl + sh; sh = max(0, lim(3) - yl(1)) - max(0, yl(2) - lim(4)); yl = yl + sh;
xl = [max(xl(1), lim(1)) min(xl(2), lim(2))]; yl = [max(yl(1), lim(3)) min(yl(2), lim(4))];
plot(ax, [-9 9], [0 0], 'w-', 'LineWidth', 1.1); plot(ax, [0 0], [-9 9], 'w-', 'LineWidth', 1.1);
x1 = xl(2) - 0.05 * diff(xl); y1 = yl(1) + 0.05 * diff(yl);
plot(ax, x1 - [2 * ppd 0], [y1 y1], 'w-', 'LineWidth', 1.8);
if ~isempty(T_)
    text(ax, real(T_), imag(T_), ' T', 'Color', [46 184 84] / 255, 'FontSize', 8, 'FontWeight', 'bold', 'VerticalAlignment', 'bottom');
    text(ax, real(D_), imag(D_), ' D', 'Color', [140 71 184] / 255, 'FontSize', 8, 'FontWeight', 'bold', 'VerticalAlignment', 'bottom');
end
axis(ax, 'equal'); xlim(ax, xl); ylim(ax, yl); set(ax, 'XTick', [], 'YTick', [], 'Box', 'on', 'XColor', [0.6 0.6 0.6], 'YColor', [0.6 0.6 0.6]);
end

function p = capsule(a, b, w)
u = (b - a) / abs(b - a); th = linspace(-pi / 2, pi / 2, 30);
p = [b + (w / 2) * u .* exp(1i * th), a - (w / 2) * u .* exp(1i * th)].';
end

function [I, pC, pM] = loadpic(M, ds, pic, bk, Dk, CACHE, OUT)
% as animals_gap_examples.m
R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim'); st = R.stim;
key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
i2 = find(st.fg == 2); i1 = find(st.fg == 1);
[f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
g1 = pairs(pic, 1); cP = st.cls(g1); cS = 3 - cP;
pP = st.aP(g1) * Dk.TPL(cP).w(:) + st.bP(g1);
if st.refl(g1), pS = st.aS(g1) * conj(Dk.TPL(cS).w(:)) + st.bS(g1); else, pS = st.aS(g1) * Dk.TPL(cS).w(:) + st.bS(g1); end
if cP == 1, pC = pP; pM = pS; gi = pairs(pic, 1); else, pC = pS; pM = pP; gi = pairs(pic, 2); end
I = [];
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
Cv = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)), 'T'); keepT = true(height(Cv.T), 1);
if strcmp(ds, 'comp_back100'), K_ = load(fullfile(CACHE, sprintf('bk_%s_%s.mat', M, ds)), 'AL8'); keepT = K_.AL8(Cv.T.trial) == bk; end
zz = Cv.T.z(R.trialStim == gi & keepT);
if ~isempty(zz)
    f = sprintf('%s_stims%smonkey%s%s%s%s%03d.bmp', B, filesep, M, filesep, ds, filesep, mode(zz));
    if isfile(f), I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end, end
end
end
