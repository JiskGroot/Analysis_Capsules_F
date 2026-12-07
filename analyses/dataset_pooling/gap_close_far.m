%% gap_close_far.m
% The first degrees outside the target (2026-12-03). Late (200-500 ms) T - D as a function of the
% RF centre's distance from the target edge (0-3 deg), for
%   outer side of T   background on the side facing away from D (no distractor in that direction)
%   between, close    between T and D, gap <= 3 deg
%   between, medium   gap 3-6 deg
%   between, far      gap > 6 deg
% (workspace GE / GN / SFX override the gap groups, e.g. GE = [0 4 inf] for close / far)
% gap = edge-to-edge distance through the RF (dT + dD of that RF), so a "close" RF has D within 3 deg.
% Inside T (x < 0) = RFs on T; purple band = RFs on D; dotted = median RF radius.
% Columns: lines (lines_gap.m, canonical layouts) | grey animals (comp_nat) | natural scene (comp_back100)
% (animals_gap.m; each picture in its own geometry). Labels by RF centre, as in those scripts.
% Values: lines = normalised response (movie normalisation); animals = normMUA.
% Site = unit; per-site bin means -> mean over sites; 95% CI from 1000 site bootstraps.
% Counts in each legend: number of layouts / pictures that contribute to that group within 0-3 deg.
% Output: results/dataset_pooling/gap/close_far/cf_<M>.png/.pdf, cf_stats_<M>.txt

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
GAPD = fullfile(ROOT, 'results', 'dataset_pooling', 'gap');
OUTD = fullfile(GAPD, 'close_far'); if ~isfolder(OUTD), mkdir(OUTD); end
L_ = load(fullfile(GAPD, 'lines_gap', 'lg_obs.mat'), 'O'); O = L_.O;
A_ = load(fullfile(GAPD, 'animals_gap', 'ag_obs.mat'), 'ALL'); ALL = A_.ALL;
NB = 1000; rng(1);
AREAS = {'V1', 'V4', 'IT'}; DSN = {'lines', 'grey animals (comp\_nat)', 'natural scene (comp\_back100)'}; DSF = {'lines', 'grey', 'scene'};
if ~exist('GE', 'var'), GE = [0 3 6 inf]; GN = {'close (<=3 deg)', 'medium (3-6 deg)', 'far (>6 deg)'}; end   % workspace override allowed
if ~exist('SFX', 'var'), SFX = ''; end                            % output suffix
nG = numel(GE) - 1;
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62]; CY = [0.80 0.62 0.00];
CG = [0.99 0.72 0.40; 0.93 0.45 0.05; 0.55 0.25 0.02]; if nG == 2, CG = CG([1 3], :); end
XB = struct('N', 0.25, 'F', 0.5); MINS = struct('N', 5, 'F', 3); XMAX = 3;
WIN = [0 1; 1 2; 2 3];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');

for M = 'NF'
    fid = fopen(fullfile(OUTD, sprintf('cf_stats_%s%s.txt', M, SFX)), 'w');
    fprintf(fid, 'gap_close_far, monkey %s: late T - D vs distance of the RF centre from the T edge; site means, 95%% CI site bootstrap (%d).\n', M, NB);
    fprintf(fid, 'gap = dT + dD of the RF (edge to edge through the RF). lines: normalised response; animals: normMUA.\n');
    S = {O(O.M == M, :), ALL{M == 'NF', 1}, ALL{M == 'NF', 2}};
    fig = figure('Units', 'centimeters', 'Position', [1 1 24 19], 'Color', 'w', 'Visible', 'off');
    for d = 1:3
        Y = S{d};
        if d == 1, Y.key = string(Y.site); else, Y.lay = Y.pic * 10 + Y.bk; end
        for a = 1:3
            q = Y(Y.area == a, :); if isempty(q), continue; end
            [~, ~, sid] = unique(q.key); nS = max(sid); Wb = bootw(nS, NB); mn = MINS.(M);
            grp = zeros(height(q), 1); grp(q.cls == 1) = 1;
            b3 = q.cls == 3; gi = discretize(q.gap, GE); grp(b3) = 1 + gi(b3);       % 2 close, 3 medium, 4 far
            in3 = q.dT >= 0 & q.dT <= XMAX;
            ax = subplot(3, 3, 3 * (a - 1) + d); hold(ax, 'on');
            % references: on T (inside, x < 0) and on D (band)
            [dm, dci] = smean(q.v, sid, Wb, q.cls == 4);
            if isfinite(dm), fill(ax, [-1 XMAX XMAX -1], [dci(1) dci(1) dci(2) dci(2)], CD, 'EdgeColor', 'none', 'FaceAlpha', 0.15); plot(ax, [-1 XMAX], [dm dm], '-', 'Color', CD, 'LineWidth', 0.8); end
            yline(ax, 0, '-', 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5); xline(ax, 0, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
            rmed = median(q.r); xline(ax, rmed, ':', 'Color', [0.4 0.4 0.4]);
            [m0, l0, h0, x0] = prof(q.v, sid, Wb, q.cls == 2, q.dT, -1:XB.(M):0, mn); band(ax, x0, m0, l0, h0, CT, 1.6);
            lab = {sprintf('\\color[rgb]{%.2f %.2f %.2f}on T', CT)};
            cols = [CY; CG];
            for g = nG + 1:-1:1
                sl = grp == g;
                [m1, l1, h1, x1] = prof(q.v, sid, Wb, sl, q.dT, 0:XB.(M):XMAX, mn);
                band(ax, x1, m1, l1, h1, cols(g, :), 1.6 + 0.4 * (g == 1));
            end
            for g = 1:nG + 1
                sl = grp == g & in3; nL = numel(unique(q.lay(sl)));
                if g == 1, nm = 'outer side of T'; else, nm = ['between, ' GN{g - 1}]; end
                lab{end + 1} = sprintf('\\color[rgb]{%.2f %.2f %.2f}%s (%d)', cols(g, :), nm, nL); %#ok<SAGROW>
            end
            lab{end + 1} = sprintf('\\color[rgb]{%.2f %.2f %.2f}on D', CD);
            xlim(ax, [-1 XMAX]); fmt(ax);
            if a == 3, xlabel(ax, 'RF centre distance from T edge (deg)'); end
            if d == 1, ylabel(ax, {AREAS{a}, 'T - D (normalised)'}); elseif d == 2, ylabel(ax, 'T - D (normMUA)'); end
            if a == 1, title(ax, DSN{d}, 'FontSize', 8.5, 'FontWeight', 'normal'); end
            text(ax, 0.99, 0.99, lab, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 5.5);
            % ---- statistics
            fprintf(fid, '\n%s %s %s: %d sites, median RF radius %.2f deg\n', M, DSF{d}, AREAS{a}, nS, rmed);
            [mT, ciT] = smean(q.v, sid, Wb, q.cls == 2);
            fprintf(fid, '   on T %+.4f [%+.4f %+.4f]; on D %+.4f [%+.4f %+.4f]\n', mT, ciT, dm, dci);
            for w = 1:size(WIN, 1)
                inw = q.dT >= WIN(w, 1) & q.dT < WIN(w, 2); bb = cell(nG + 1, 1);
                fprintf(fid, '   %d-%d deg from T edge:\n', WIN(w, :));
                for g = 1:nG + 1
                    sl = grp == g & inw;
                    if g == 1, nm = 'outer side of T'; else, nm = ['between, ' GN{g - 1}]; end
                    [m_, ci_, bb{g}, n_] = smean(q.v, sid, Wb, sl); mE = smean(q.vE, sid, [], sl);
                    fprintf(fid, '      %-26s late %+.4f [%+.4f %+.4f]  early %+.4f  (%d sites, %d points, %d layouts/pictures)\n', nm, m_, ci_, mE, n_, nnz(sl), numel(unique(q.lay(sl))));
                end
                for g = 2:nG + 1
                    if ~isempty(bb{1}) && ~isempty(bb{g}), dd = bb{1} - bb{g}; fprintf(fid, '      outer - between %-17s %+.4f [%+.4f %+.4f]\n', GN{g - 1}, mean(dd), prctile(dd, [2.5 97.5])); end
                end
            end
        end
    end
    fclose(fid);
    sgtitle(fig, sprintf(['Monkey %s: late T ' char(8722) ' D in the first degrees outside the target; between RFs grouped by the T' char(8211) 'D gap (number of layouts/pictures)'], M), 'FontSize', 9);
    exportgraphics(fig, fullfile(OUTD, sprintf('cf_%s%s.png', M, SFX)), 'Resolution', 250);
    exportgraphics(fig, fullfile(OUTD, sprintf('cf_%s%s.pdf', M, SFX)), 'ContentType', 'vector');
    close(fig);
end
fprintf('done: %s\n', OUTD);

%% ===================================================================
function [m, lo, hi, xc] = prof(v, sid, Wb, sel, x, edges, mn)
xc = (edges(1:end - 1) + edges(2:end)) / 2; nb = numel(xc); m = nan(1, nb); lo = m; hi = m;
bi = discretize(x, edges); ok = sel & isfinite(bi) & isfinite(v);
if ~any(ok), return; end
nS = max(sid);
SM = accumarray([sid(ok) bi(ok)], v(ok), [nS nb], @mean, NaN);
for b = 1:nb
    f = isfinite(SM(:, b)); if nnz(f) < mn, continue; end
    m(b) = mean(SM(f, b));
    if ~isempty(Wb), w = Wb(f, :); bb = (SM(f, b)' * w) ./ max(sum(w, 1), eps); lo(b) = prctile(bb, 2.5); hi(b) = prctile(bb, 97.5); end
end
end

function [m, ci, bb, n] = smean(v, sid, Wb, sel)
m = NaN; ci = [NaN NaN]; bb = []; n = 0; ok = sel & isfinite(v); if ~any(ok), return; end
nS = max(sid); s = accumarray(sid(ok), v(ok), [nS 1], @mean, NaN); f = isfinite(s); n = nnz(f);
m = mean(s(f)); if isempty(Wb), return; end
w = Wb(f, :); bb = (s(f)' * w) ./ max(sum(w, 1), eps); ci = prctile(bb, [2.5 97.5]);
end

function W = bootw(n, NB)
W = zeros(n, NB); for b = 1:NB, W(:, b) = accumarray(randi(n, n, 1), 1, [n 1]); end
end

function band(ax, x, m, lo, hi, col, lw)
ok = isfinite(m); if ~any(ok), return; end
d = diff([0 ok 0]); st = find(d == 1); en = find(d == -1) - 1;
for r = 1:numel(st)
    k = st(r):en(r); okc = k(isfinite(lo(k)));
    if numel(okc) > 1, fill(ax, [x(okc) fliplr(x(okc))], [lo(okc) fliplr(hi(okc))], col, 'EdgeColor', 'none', 'FaceAlpha', 0.18); end
    plot(ax, x(k), m(k), '-', 'Color', col, 'LineWidth', lw);
    if numel(k) == 1, plot(ax, x(k), m(k), 'o', 'Color', col, 'MarkerFaceColor', col, 'MarkerSize', 3); end
end
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5, 'TickLength', [0.02 0.02]);
end
