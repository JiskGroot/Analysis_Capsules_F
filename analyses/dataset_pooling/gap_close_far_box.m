%% gap_close_far_box.m
% Boxplots for gap_close_far.m: per-site mean late T - D of RFs whose centre lies 0-1 deg or 0-2 deg
% outside the target edge, per condition:
%   outer side of T | between, close (gap <= 3 deg) | medium (3-6) | far (> 6)
% with on T and on D (RF centre on the object) as reference boxes.
% One value per site and condition (mean over its RF x picture points in the window).
% Box = median and quartiles, whiskers = 1.5 IQR, white dot = mean, grey dots = sites.
% Statistics (box_stats_<M>.txt): n sites / layouts, mean [95% site-bootstrap CI], and Wilcoxon
% signed-rank tests on sites that have both conditions (outer vs each between group, close vs far).
% Columns: lines | grey animals (comp_nat) | natural scene (comp_back100), each 0-1 and 0-2 deg.
% Output: results/dataset_pooling/gap/close_far/box_<M>.png/.pdf, box_stats_<M>.txt

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
GAPD = fullfile(ROOT, 'results', 'dataset_pooling', 'gap');
OUTD = fullfile(GAPD, 'close_far'); if ~isfolder(OUTD), mkdir(OUTD); end
L_ = load(fullfile(GAPD, 'lines_gap', 'lg_obs.mat'), 'O'); O = L_.O;
A_ = load(fullfile(GAPD, 'animals_gap', 'ag_obs.mat'), 'ALL'); ALL = A_.ALL;
NB = 1000; rng(1);
AREAS = {'V1', 'V4', 'IT'}; DSN = {'lines', 'grey animals', 'natural scene'}; DSF = {'lines', 'grey', 'scene'};
if ~exist('GE', 'var'), GE = [0 3 6 inf]; GN = {'close (<=3 deg)', 'medium (3-6 deg)', 'far (>6 deg)'}; end   % workspace override allowed
if ~exist('SFX', 'var'), SFX = ''; end
nG = numel(GE) - 1; nC = nG + 3; WIN = [1 2];
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62]; CY = [0.80 0.62 0.00];
CG = [0.99 0.72 0.40; 0.93 0.45 0.05; 0.55 0.25 0.02];
if nG == 2, CG = CG([1 3], :); end
GS = cellfun(@(x) strtok(x), GN, 'UniformOutput', false);          % short names: close / medium / far
CNAME = [{'on T', 'outer'}, GS, {'on D'}];
CNL = [{'on T', 'outer side of T'}, strcat({'between, '}, GN), {'on D'}];
COLS = [CT; CY; CG; CD];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');

for M = 'NF'
    fid = fopen(fullfile(OUTD, sprintf('box_stats_%s%s.txt', M, SFX)), 'w');
    fprintf(fid, 'gap_close_far_box, monkey %s: per-site mean late T - D, RF centre 0-1 / 0-2 deg outside the T edge.\n', M);
    fprintf(fid, 'mean [95%% CI, %d site bootstraps]; median; p = Wilcoxon signed-rank on sites with both conditions.\n', NB);
    S = {O(O.M == M, :), ALL{M == 'NF', 1}, ALL{M == 'NF', 2}};
    fig = figure('Units', 'centimeters', 'Position', [1 1 32 19], 'Color', 'w', 'Visible', 'off');
    for d = 1:3
        Y = S{d};
        if d == 1, Y.key = string(Y.site); else, Y.lay = Y.pic * 10 + Y.bk; end
        for a = 1:3
            q = Y(Y.area == a, :); if isempty(q), continue; end
            [~, ~, sid] = unique(q.key); nS = max(sid);
            grp = zeros(height(q), 1); grp(q.cls == 1) = 2;
            b3 = q.cls == 3; gi = discretize(q.gap, GE); grp(b3) = 2 + gi(b3);       % 3 close, 4 medium, 5 far
            for w = 1:2
                inw = q.dT >= 0 & q.dT < WIN(w);
                sel = [{q.cls == 2}, arrayfun(@(g) grp == g & inw, 2:2 + nG, 'UniformOutput', false), {q.cls == 4}];
                V = nan(nS, nC); nL = zeros(1, nC);
                for c = 1:nC
                    ok = sel{c} & isfinite(q.v);
                    V(:, c) = accumarray(sid(ok), q.v(ok), [nS 1], @mean, NaN); nL(c) = numel(unique(q.lay(ok)));
                end
                % ---- plot
                ax = subplot(3, 6, 6 * (a - 1) + 2 * (d - 1) + w); hold(ax, 'on');
                yline(ax, 0, '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.5);
                for c = 1:nC
                    v = V(isfinite(V(:, c)), c); if isempty(v), continue; end
                    fa = 0.55; if c == 1 || c == nC, fa = 0.25; end
                    xj = c + (rand(numel(v), 1) - 0.5) * 0.45;
                    scatter(ax, xj, v, 3, [0.55 0.55 0.55], 'filled', 'MarkerFaceAlpha', 0.35);
                    boxchart(ax, c * ones(numel(v), 1), v, 'BoxFaceColor', COLS(c, :), 'BoxFaceAlpha', fa, 'BoxEdgeColor', COLS(c, :) * 0.8, ...
                        'WhiskerLineColor', COLS(c, :) * 0.8, 'MarkerStyle', 'none', 'BoxWidth', 0.6, 'LineWidth', 0.8);
                    plot(ax, c, mean(v), 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 0.5);
                end
                vv = V(isfinite(V)); if isempty(vv), continue; end
                yl = prctile(vv, [3 97]); yl = yl + [-0.35 0.12] * diff(yl);      % clip extreme sites; room for counts
                ylim(ax, yl); xlim(ax, [0.4 nC + 0.6]);
                for c = 1:nC                                                       % counts: sites (layouts/pictures)
                    v = V(isfinite(V(:, c)), c); if isempty(v), continue; end
                    text(ax, c, yl(1) + 0.02 * diff(yl), sprintf('%d\n(%d)', numel(v), nL(c)), 'FontSize', 4.8, 'HorizontalAlignment', 'center', ...
                        'VerticalAlignment', 'bottom', 'Color', [0.35 0.35 0.35]);
                end
                set(ax, 'XTick', 1:nC, 'XTickLabel', CNAME, 'XTickLabelRotation', 45); fmt(ax);
                title(ax, sprintf('%s, 0-%d deg', DSN{d}, WIN(w)), 'FontSize', 7, 'FontWeight', 'normal');
                if d == 1 && w == 1, ylabel(ax, {AREAS{a}, 'T - D (normalised)'}); elseif d > 1 && w == 1, ylabel(ax, 'T - D (normMUA)'); end
                % ---- statistics
                Wb = bootw(nS, NB);
                fprintf(fid, '\n%s %s %s, 0-%d deg (%d sites total)\n', M, DSF{d}, AREAS{a}, WIN(w), nS);
                for c = 1:nC
                    v = V(:, c); f = isfinite(v); if ~any(f), fprintf(fid, '   %-27s n/a\n', CNL{c}); continue; end
                    bb = (v(f)' * Wb(f, :)) ./ max(sum(Wb(f, :), 1), eps);
                    fprintf(fid, '   %-27s mean %+.4f [%+.4f %+.4f]  median %+.4f  (%d sites, %d layouts/pictures)\n', CNL{c}, mean(v(f)), prctile(bb, [2.5 97.5]), median(v(f)), nnz(f), nL(c));
                end
                for pr = [[2 * ones(1, nG); 3:2 + nG], [3; 2 + nG]]
                    f = isfinite(V(:, pr(1))) & isfinite(V(:, pr(2)));
                    if nnz(f) >= 5
                        p = signrank(V(f, pr(1)), V(f, pr(2)));
                        fprintf(fid, '   %-7s - %-7s paired: %+.4f (median diff %+.4f), %d sites, p = %.2g\n', CNAME{pr(1)}, CNAME{pr(2)}, mean(V(f, pr(1)) - V(f, pr(2))), median(V(f, pr(1)) - V(f, pr(2))), nnz(f), p);
                    else
                        fprintf(fid, '   %-7s - %-7s paired: < 5 sites with both\n', CNAME{pr(1)}, CNAME{pr(2)});
                    end
                end
            end
        end
    end
    fclose(fid);
    sgtitle(fig, sprintf(['Monkey %s: late T ' char(8722) ' D per site, RF centre 0' char(8211) '1 / 0' char(8211) '2 deg outside the target (numbers: sites, (layouts/pictures)); on T / on D = reference'], M), 'FontSize', 9);
    exportgraphics(fig, fullfile(OUTD, sprintf('box_%s%s.png', M, SFX)), 'Resolution', 250);
    exportgraphics(fig, fullfile(OUTD, sprintf('box_%s%s.pdf', M, SFX)), 'ContentType', 'vector');
    close(fig);
end
fprintf('done: %s\n', OUTD);

%% ===================================================================
function W = bootw(n, NB)
W = zeros(n, NB); for b = 1:NB, W(:, b) = accumarray(randi(n, n, 1), 1, [n 1]); end
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 6.5, 'LineWidth', 0.5, 'TickLength', [0.02 0.02]);
end
