% en_nature_main.m
% Main-text Nature figure (183 mm) of the elastic-net attention decoding, both
% monkeys, RF rule 'margin'. Uses only the elastic-net decoder (no comparison with
% other decoders); decoder output, selection and robustness stay in the Extended
% Data pages of en_nature_figure.m. Run en_nature_compute.m (both monkeys) first.
%   a, c  decoding accuracy over time per object width (held-out trials, fixed
%         300-500 ms weights, image mean +- s.e.m.), triangles = fitted onsets t0,
%         bars = attention decodable (output > 0 across images, P < 0.01, >= 30 ms)
%   b, d  onset t0 per width (shared-slope logistic on image-mean decoder output),
%         95% image-bootstrap CI, thin vs thick by image-label permutation
% Output: results_thick/elastic_net_decoder/en_nature_main_NF.pdf/.png (+ stats txt)

RULE = 'margin';
if ~exist('SUFFIX', 'var'), SUFFIX = ''; end                    % '_pieter': Pieter-normalised caches
ST.colTier  = [184 184 184; 102 102 102; 13 13 13] / 255;
ST.edgeTier = [120 120 120; 60 60 60; 0 0 0] / 255;
ST.tierName = {'Thin', 'Medium', 'Thick'};
ST.fsTick = 6;  ST.fsLab = 7;  ST.fsAnn = 6;  ST.fsLet = 8;
ST.ref = [0.6 0.6 0.6];  ST.xlimT = [-100 500];
areas = {'V1', 'V4', 'IT'};
mons = {'N', 'F'};  monName = {'Monkey N', 'Monkey F'};

W = 183;  H = 117;
fig = new_fig(W, H);
colX = [16 55 94];  colW = 33;  rowY = [9 63];  rowH = 34;
onX = 142;  onW = 37;
stats = {};
for mi = 1:2
    M = mons{mi};
    if M == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
    NAT = load(fullfile(cfg.resultsDir, 'elastic_net_decoder', sprintf('en_nature_cache_%s%s.mat', M, SUFFIX)));  NAT = NAT.NAT;
    D = NAT.(RULE);
    tierLbl = arrayfun(@(t) sprintf('%s (%.1f%s%.1f%s)', ST.tierName{t}, NAT.tierWidthDeg(t, 1), ...
        char(8211), NAT.tierWidthDeg(t, 2), char(176)), 1:3, 'UniformOutput', false);
    yTop = rowY(mi);

    % ---- accuracy per area ----
    for ai = 1:3
        A = D.(areas{ai});
        ax = mm_axes(fig, colX(ai), yTop, colW, rowH, H);
        title(ax, areas{ai}, 'FontSize', ST.fsLab, 'FontWeight', 'bold');
        if ~A.ok, axis(ax, 'off'); continue; end
        yl = [0.4 0.8];
        plot(ax, ST.xlimT, [0.5 0.5], '-', 'Color', ST.ref, 'LineWidth', 0.5);
        plot(ax, [0 0], yl, '-', 'Color', ST.ref, 'LineWidth', 0.5);
        for t = 1:3
            m = movmean(A.acc(:, t), 3);  s = movmean(A.accSem(:, t), 3);
            patch(ax, [NAT.tC; flipud(NAT.tC)], [m - s; flipud(m + s)], ST.colTier(t, :), ...
                'EdgeColor', 'none', 'FaceAlpha', 0.22);
        end
        F = A.fit.shared;
        for t = 1:3
            plot(ax, NAT.tC, movmean(A.acc(:, t), 3), '-', 'Color', ST.colTier(t, :), 'LineWidth', 1);
            t0 = F.t0(t);  if ~A.decodable(t), t0 = NaN; end
            if isfinite(t0)
                plot(ax, t0, yl(2) - 0.015, 'v', 'MarkerSize', 3.2, 'MarkerFaceColor', ST.colTier(t, :), ...
                    'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.3);
            end
            draw_runs(ax, NAT.tC, A.sig(:, t), yl(1) + 0.012 + 0.016 * (t - 1), ST.colTier(t, :), 1.2);
        end
        xlim(ax, ST.xlimT);  ylim(ax, yl);  ax.YTick = 0.4:0.1:0.8;  ax.XTick = 0:200:400;
        if ai == 1
            ylabel(ax, 'Decoding accuracy', 'FontSize', ST.fsLab);
            text(ax, -310, 0.6, monName{mi}, 'Rotation', 90, 'FontSize', ST.fsLab, 'FontWeight', 'bold', ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
            for t = 1:3
                text(ax, -90, 0.79 - 0.036 * (t - 1), tierLbl{t}, 'Color', ST.edgeTier(t, :), ...
                    'FontSize', 5, 'VerticalAlignment', 'top');
            end
        else
            ax.YTickLabel = [];
        end
        if mi == 2, xlabel(ax, 'Time from stimulus onset (ms)', 'FontSize', ST.fsLab); end
        text(ax, 495, 0.462, sprintf('%d units', A.nNonzero), 'FontSize', 5, 'Color', [0.4 0.4 0.4], ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    end

    % ---- onsets ----
    ax = mm_axes(fig, onX, yTop, onW, rowH, H);
    stats = [stats; plot_onsets(ax, D, areas, ST, NAT, M, RULE)]; %#ok<AGROW>
    if mi == 1, title(ax, 'Attention onset', 'FontSize', ST.fsLab, 'FontWeight', 'normal'); end

    letter(fig, char('a' + 2 * (mi - 1)), 2, yTop - 5, H, ST);
    letter(fig, char('b' + 2 * (mi - 1)), onX - 13, yTop - 5, H, ST);
end

% legend for the bars / triangles
axk = mm_axes(fig, colX(1), rowY(2) + rowH + 11, 150, 4, H);  axis(axk, 'off');
xlim(axk, [0 150]);  ylim(axk, [0 1]);
plot(axk, 1.5, 0.5, 'v', 'MarkerSize', 3.2, 'MarkerFaceColor', [0.4 0.4 0.4], 'MarkerEdgeColor', 'k', 'LineWidth', 0.3);
text(axk, 3.5, 0.5, 'onset t_0 (logistic fit)', 'FontSize', 5);
plot(axk, [30 35], [0.5 0.5], '-', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2);
text(axk, 36.5, 0.5, ['attention decodable (P < 0.01, ' char(8805) '30 ms)'], 'FontSize', 5);
text(axk, 84, 0.5, 'n.d., not decodable above chance; no fit, logistic fit failed', 'FontSize', 5, 'Color', [0.4 0.4 0.4]);

outBase = fullfile(config_thick().resultsDir, 'elastic_net_decoder', ['en_nature_main_NF' SUFFIX]);
export_exact(fig, outBase, W, H);
close(fig);
fid = fopen([outBase '_stats.txt'], 'w');  fprintf(fid, '%s\n', stats{:});  fclose(fid);
fprintf('%s\n', stats{:});

%% =============================================================================
function fig = new_fig(W, H)
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W/10 H/10], ...
    'Renderer', 'painters', 'InvertHardcopy', 'off', 'Visible', 'off');
set(fig, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', ...
    'DefaultAxesFontSize', 6, 'DefaultTextFontSize', 6);
end

function ax = mm_axes(fig, x, yTop, w, h, H)
ax = axes(fig, 'Units', 'centimeters', 'Position', [x, H - yTop - h, w, h] / 10);
hold(ax, 'on');
set(ax, 'FontName', 'Arial', 'FontSize', 6, 'TickDir', 'out', 'TickLength', [0.025 0.025], ...
    'LineWidth', 0.5, 'Box', 'off', 'XColor', [0.15 0.15 0.15], 'YColor', [0.15 0.15 0.15], ...
    'Layer', 'top', 'Color', 'none');
end

function letter(fig, s, x, yTop, H, ST)
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [x, H - yTop - 4, 4, 4] / 10, ...
    'String', s, 'FontName', 'Arial', 'FontSize', ST.fsLet, 'FontWeight', 'bold', ...
    'EdgeColor', 'none', 'Margin', 0, 'VerticalAlignment', 'top');
end

function draw_runs(ax, tt, mask, y, col, lw)
mask = mask(:)';  d = diff([0 mask 0]);
on = find(d == 1);  off = find(d == -1) - 1;  dt = median(diff(tt)) / 2;
for k = 1:numel(on)
    plot(ax, [tt(on(k)) - dt, tt(off(k)) + dt], [y y], '-', 'Color', col, 'LineWidth', lw);
end
end

function s = plot_onsets(ax, D, areas, ST, NAT, MONKEY, RULE)
off = [-0.22 0 0.22];  s = {};  yLim = [100 420];
for ai = 1:3
    A = D.(areas{ai});
    if ~A.ok, continue; end
    F = A.fit.shared;
    t0 = F.t0;  t0(~A.decodable) = NaN;
    ci = F.ci;  ci(:, ~isfinite(t0)) = NaN;
    plot(ax, ai + off, t0, '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.5);
    for t = 1:3
        plot(ax, (ai + off(t)) * [1 1], ci(:, t), '-', 'Color', ST.colTier(t, :), 'LineWidth', 0.8);
        plot(ax, ai + off(t), t0(t), 'o', 'MarkerSize', 3.6, 'MarkerFaceColor', ST.colTier(t, :), ...
            'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.3);
        if ~isfinite(t0(t))
            if A.decodable(t), lab = 'no fit'; else, lab = 'n.d.'; end
            text(ax, ai + off(t), yLim(1) + 0.06 * diff(yLim), lab, 'FontSize', 4.5, ...
                'HorizontalAlignment', 'left', 'Color', [0.5 0.5 0.5], 'Rotation', 90);
        end
    end
    pairs = [1 3; 1 2; 2 3];
    nd = ~all(A.decodable(pairs), 2)';
    F.diff(nd) = NaN;  F.pPerm(nd) = NaN;  F.diffCI(:, nd) = NaN;
    if isfinite(t0(1)) && isfinite(t0(3))
        yB = min(max(ci(:, [1 3]), [], 'all') + 0.04 * diff(yLim), yLim(2) - 0.07 * diff(yLim));
        plot(ax, ai + [off(1) off(1) off(3) off(3)], yB + [-0.015 0 0 -0.015] * diff(yLim), '-', ...
            'Color', [0.2 0.2 0.2], 'LineWidth', 0.5);
        text(ax, ai, yB + 0.004 * diff(yLim), p_stars(F.pPerm(1), NAT.P.NPERM), 'FontSize', ST.fsAnn, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
    s{end + 1} = sprintf(['%s %s %s: t0 thin/medium/thick %s ms (95%% CI %s / %s / %s); thin-thick %+.0f ms ' ...
        '[%.0f, %.0f], P_perm = %.4f; decodable %s; units %d of %d (alpha %.2g); images %s; trials %s'], ...
        MONKEY, areas{ai}, RULE, mat2str(round(t0)), mat2str(round(ci(:, 1)')), mat2str(round(ci(:, 2)')), ...
        mat2str(round(ci(:, 3)')), F.diff(1), F.diffCI(1, 1), F.diffCI(2, 1), F.pPerm(1), mat2str(A.decodable), ...
        A.nNonzero, A.nUnits, A.alpha, mat2str(A.nImages), mat2str(A.nTrials)); %#ok<AGROW>
end
xlim(ax, [0.5 3.5]);  ylim(ax, yLim);
ax.XTick = 1:3;  ax.XTickLabel = areas;  ax.YTick = 100:100:400;
ylabel(ax, 'Onset t_0 (ms)', 'FontSize', ST.fsLab);
end

function s = p_stars(p, nPerm)
if ~isfinite(p), s = 'n/a';
elseif p <= max(0.001, 1.1 / (nPerm + 1)), s = '***';
elseif p < 0.01, s = '**';
elseif p < 0.05, s = '*';
else, s = 'n.s.';
end
end

function export_exact(fig, base, W, H)
fig.PaperUnits = 'centimeters';  fig.PaperSize = [W H] / 10;  fig.PaperPosition = [0 0 W H] / 10;
print(fig, [base '.pdf'], '-dpdf', '-vector');
print(fig, [base '.png'], '-dpng', '-r300');
fprintf('Saved %s.pdf/.png\n', base);
end
