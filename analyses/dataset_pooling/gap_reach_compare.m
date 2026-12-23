%% gap_reach_compare.m - how far does the modulation reach outside T, old unit rule vs SNR_day >= 5 (2026-12-23)
% Pooled animal sets (animals_gap.m, axis labels). Background RFs = outer side of T or between T and D, RF centre
% nearer T than D (T - D is antisymmetric: beyond the midpoint it describes D, not T). T - D in normMUA by distance of the
% RF centre from the T edge; site means -> mean over sites; 95% CI = crossed bootstrap (sites x pictures), as
% gap_paper_figure.m. Filled = 200-500 ms, dashed = 40-100 ms (should be ~0). Bins need >= 5 sites and >= 5 pictures.
% "clear" rows in the text file: RF disc touches neither animal (dT > r and dD > r).
% Output: results/dataset_pooling/gap/paper_fig/reach_old_vs_day5.png/.pdf/.txt
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\'; GAPD = fullfile(ROOT, 'results', 'dataset_pooling', 'gap');
OUTD = fullfile(GAPD, 'paper_fig'); NB = 2000; ED = [0 1 2 3 4 6]; xc = (ED(1:end-1) + ED(2:end)) / 2;
RN = {'max-SNR (N 0.7, F 0.5)', 'SNR_day >= 5', 'SNR_day >= 5, >= 5 trials'}; FN = {'ag_obs_pool_ax', 'ag_obs_pool_ax_day5', 'ag_obs_pool_ax_day5_tr5'};
COL = [0.62 0.62 0.62; 0.10 0.45 0.30]; AR = {'V1', 'V4', 'IT'}; BG = {'Grey background', 'Natural scene'}; MN = 'NF';
A = cell(1, 3); for r = 1:3, L_ = load(fullfile(GAPD, 'animals_gap', [FN{r} '.mat']), 'ALL'); A{r} = L_.ALL; end
fid = fopen(fullfile(OUTD, 'reach_old_vs_day5.txt'), 'w');
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
fig = figure('Units', 'centimeters', 'Position', [1 1 22 16], 'Color', 'w', 'Visible', 'off'); tl = tiledlayout(fig, 3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
for a = 1:3
    for m = 1:2
        for k = 1:2
            ax = nexttile(tl, 4 * (a - 1) + 2 * (m - 1) + k); hold(ax, 'on'); yline(ax, 0, '-', 'Color', [.8 .8 .8]); ns = [0 0];
            for r = 1:3
                q = A{r}{m, k}; q = q(q.area == a, :); if isempty(q), continue; end
                [~, ~, si] = unique(q.key); [~, ~, li] = unique(q.lay); rng(7);
                WS = bw(max(si), NB); WL = bw(max(li), NB);
                on = q.cls == 2; bgT = ismember(q.cls, [1 3]) & q.dT < q.dD; clr = q.dT > q.r & q.dD > q.r;
                fprintf(fid, '\n%s %s %s | %s: %d sites\n', MN(m), BG{k}, AR{a}, RN{r}, max(si));
                S = {'on T', on}; for b = 1:numel(xc), S(end + 1, :) = {sprintf('%d-%d deg', ED(b), ED(b + 1)), bgT & q.dT >= ED(b) & q.dT < ED(b + 1)}; end %#ok<SAGROW>
                n0 = size(S, 1); for b = 1:numel(xc), S(end + 1, :) = {sprintf('%d-%d clear', ED(b), ED(b + 1)), S{1 + b, 2} & clr}; end %#ok<SAGROW>
                V = nan(size(S, 1), 4);
                for i = 1:size(S, 1)
                    [v, bb, ns_, nl_] = cb(q.v, si, li, S{i, 2}, WS, WL); [e, be] = cb(q.vE, si, li, S{i, 2}, WS, WL);
                    ci = prctile(bb, [2.5 97.5]); ce = prctile(be, [2.5 97.5]); ok = ns_ >= 5 && nl_ >= 5; fl = ''; if ~ok, fl = '  (too few)'; end
                    fprintf(fid, '  %-10s late %+.3f [%+.3f %+.3f]  early %+.3f [%+.3f %+.3f]  %d sites %d pics%s\n', S{i, 1}, v, ci, e, ce, ns_, nl_, fl);
                    if ok, V(i, :) = [v ci e]; end
                end
                if r == 3, continue; end
                ns(r) = max(si); x = [-0.7 xc] + (r - 1.5) * 0.16; c = COL(r, :);
                plot(ax, [x; x], V(1:n0, 2:3)', '-', 'Color', c, 'LineWidth', 1); plot(ax, x(2:end), V(2:n0, 1), '-', 'Color', c, 'LineWidth', 1.3);
                plot(ax, x, V(1:n0, 1), 'o', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 3.5); plot(ax, x(2:end), V(2:n0, 4), '--', 'Color', c, 'LineWidth', 0.8);
            end
            xlim(ax, [-1.2 6]); set(ax, 'XTick', [-0.7 0:2:6], 'XTickLabel', {'on T', '0', '2', '4', '6'}, 'TickDir', 'out', 'Box', 'off', 'FontSize', 7);
            title(ax, sprintf('%s, %s, %s', MN(m), AR{a}, lower(BG{k})), 'FontSize', 7.5, 'FontWeight', 'normal');
            text(ax, 0.98, 0.98, {sprintf('\\color[rgb]{.5 .5 .5}old rule, %d sites', ns(1)), sprintf('\\color[rgb]{.1 .45 .3}SNR %s 5, %d sites', char(8805), ns(2))}, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 6);
            if m == 1 && k == 1, ylabel(ax, ['T ' char(8722) ' D (normMUA)'], 'FontSize', 7.5); end
            if a == 3, xlabel(ax, ['Distance from T edge (' char(176) ')'], 'FontSize', 7.5); end
        end
    end
end
title(tl, 'Modulation outside the target, RFs nearer T than D (solid 200-500 ms, 95% CI; dashed 40-100 ms)', 'FontSize', 8.5);
exportgraphics(fig, fullfile(OUTD, 'reach_old_vs_day5.png'), 'Resolution', 250); exportgraphics(fig, fullfile(OUTD, 'reach_old_vs_day5.pdf'), 'ContentType', 'vector');
fclose(fid); close(fig);

function W = bw(n, NB), W = zeros(n, NB); for b = 1:NB, W(:, b) = accumarray(randi(n, n, 1), 1, [n 1]); end, end
function [m, bb, ns, nl] = cb(v, si, li, sel, WS, WL)
ok = sel & isfinite(v); m = NaN; bb = nan(1, size(WS, 2)); ns = 0; nl = 0; if ~any(ok), return; end
Sm = sparse(si(ok), li(ok), v(ok), size(WS, 1), size(WL, 1)); Cn = sparse(si(ok), li(ok), 1, size(WS, 1), size(WL, 1));
ms = full(Sm * WL) ./ full(Cn * WL); f = isfinite(ms); ms(~f) = 0; bb = sum(WS .* ms, 1) ./ sum(WS .* f, 1);
m0 = full(sum(Sm, 2)) ./ full(sum(Cn, 2)); m = mean(m0(isfinite(m0))); ns = nnz(isfinite(m0)); nl = numel(unique(li(ok)));
end
