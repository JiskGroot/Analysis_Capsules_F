function en_balance_check(outPng)
%EN_BALANCE_CHECK Is the early "attention" near the junction in the decoder
% movies real? Near (< 3 widths) vs far (> 6 widths) time courses of
% T - D per site x quartet (10-ms bins, 20-ms running mean):
%   unbalanced (en_tdq_N, what the movies use) vs stimulus-balanced (en_tdqbal_N),
%   and the noise level (mean SE of the per-point T - D) over time. (2026-12-02)
rowsDef = {'N','V1'; 'N','V4'; 'N','IT'; 'F','V1'; 'F','V4'; 'F','IT'};
nR = size(rowsDef, 1);
fig = figure('Color', 'w', 'Visible', 'off', 'Position', [40 40 1150 210 * nR]);
for r = 1:nR
    [M, area] = rowsDef{r, :};
    Q = en_tdqbal_N(area, M);
    tt = mean(Q.binWin, 2);
    near = Q.along < 3; far = Q.along > 6;
    ok = all(isfinite(Q.td), 3) & all(isfinite(Q.tdu), 3);
    for g = 1:2
        if g == 1, sel = near & ok; nm = 'near (< 3 w)'; else, sel = far & ok; nm = 'far (> 6 w)'; end
        U = flat(Q.tdu, sel); Bv = flat(Q.td, sel); S = flat(Q.se, sel);
        mu = movmean(mean(U, 1), 2); mb = movmean(mean(Bv, 1), 2);
        semB = std(Bv, 0, 1) / sqrt(size(Bv, 1));     % across-point SEM of the mean
        ax = subplot(nR, 3, (r - 1) * 3 + g); hold(ax, 'on');
        fill(ax, [tt; flipud(tt)], [mb' + 2 * semB'; flipud(mb' - 2 * semB')], [0.2 0.4 0.8], ...
            'FaceAlpha', 0.15, 'EdgeColor', 'none');
        h1 = plot(ax, tt, mu, '-', 'Color', [0.85 0.3 0.1], 'LineWidth', 1.3);
        h2 = plot(ax, tt, mb, '-', 'Color', [0.2 0.4 0.8], 'LineWidth', 1.3);
        yline(ax, 0, '-', 'Color', [0.7 0.7 0.7]); xline(ax, 0, '-', 'Color', [0.85 0.85 0.85]);
        xlim(ax, [-100 450]); set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7);
        tOn = onset(mb, semB, tt);
        title(ax, sprintf('%s %s %s, n = %d: balanced onset %s ms', M, area, nm, size(Bv, 1), num2str(tOn)), 'FontSize', 7);
        if g == 1, ylabel(ax, 'T - D (norm.)'); end
        if r == 1 && g == 1, legend(ax, [h1 h2], {'unbalanced (movies)', 'stimulus-balanced (\pm2 SEM)'}, 'Box', 'off', 'Location', 'northwest', 'FontSize', 6); end
        % noise level over time
        ax3 = subplot(nR, 3, (r - 1) * 3 + 3); hold(ax3, 'on');
        plot(ax3, tt, mean(S, 1, 'omitnan'), '-', 'Color', [0.3 0.3 0.3] + 0.4 * (g - 1), 'LineWidth', 1.2);
        xlim(ax3, [-100 450]); set(ax3, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7);
        title(ax3, sprintf('%s %s: SE of a single point (dark near, light far)', M, area), 'FontSize', 7);
        fprintf('%s %-2s %-13s n=%5d | balanced onset %4.0f | unbalanced at 60-120 ms %.4f vs balanced %.4f | SE pre %.3f, 60-120 %.3f, late %.3f\n', ...
            M, area, nm, size(Bv, 1), tOn, mean(mean(U(:, tt > 60 & tt < 120))), mean(mean(Bv(:, tt > 60 & tt < 120))), ...
            mean(mean(S(:, tt < 0), 'omitnan')), mean(mean(S(:, tt > 60 & tt < 120), 'omitnan')), mean(mean(S(:, tt > 300), 'omitnan')));
    end
    if r == nR, xlabel(ax3, 'Time (ms)'); end
end
sgtitle(fig, 'Near vs far T - D: unbalanced (as in the decoder movies) vs stimulus-balanced, and per-point noise', 'FontSize', 9, 'FontWeight', 'bold');
print(fig, outPng, '-dpng', '-r120');
close(fig);
end

function X = flat(A, sel)
[nS, nQ, nB] = size(A);
X = reshape(A, nS * nQ, nB);
X = X(sel(:), :);
end

function t = onset(m, sem, tt)
% first time after 0 with mean > 3 SEM for 3 consecutive bins
t = NaN;
z = m(:) ./ sem(:);
for k = find(tt(:)' > 0)
    if k + 2 <= numel(z) && all(z(k:k + 2) > 3)
        t = tt(k); return;
    end
end
end
