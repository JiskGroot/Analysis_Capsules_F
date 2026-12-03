% en_insample_figure.m
% Figure of the in-sample elastic-net read-out (en_insample.m), both monkeys (183 mm).
%   per monkey: decoder output per width (image mean +- s.e.m.) with shared-slope logistic
%   fits and onset markers (V1, V4, IT); onset t0 per width (shared slope). 95% CIs: image
%   bootstrap. Thin vs thick: width-label permutation.
%   Output: results_thick/elastic_net_decoder/en_insample_NF_Fsnr<SNR_F>.pdf/.png
ST.colTier = [184 184 184; 102 102 102; 13 13 13] / 255;  ST.edgeTier = [120 120 120; 60 60 60; 0 0 0] / 255;
areas = {'V1', 'V4', 'IT'};  mons = {'N', 'F'};  FS = 6;  FSL = 7;
W = 183;  H = 112;
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W / 10 H / 10], 'Renderer', 'painters', 'InvertHardcopy', 'off', 'Visible', 'off');
set(fig, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', FS, 'DefaultTextFontSize', FS);
colX = [19 59 99];  colW = 35;  rowY = [9 63];  rowH = 34;
for mi = 1:2
    M = mons{mi};
    if M == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
    if ~exist('SNR_F', 'var'), SNR_F = 0.3; end
    thr = 0.7;  if M == 'F', thr = SNR_F; end
    if ~exist('TUNED_F', 'var'), TUNED_F = false; end
    if ~exist('TAG', 'var'), TAG = ''; end
    if M == 'F' && TUNED_F, fn = sprintf('en_insample_F_tuned%s.mat', TAG); else, fn = sprintf('en_insample_%s_snr%g.mat', M, thr); end
    D = load(fullfile(cfg.resultsDir, 'elastic_net_decoder', fn));  O = D.OUT;  tC = O.tC;
    yTop = rowY(mi);
    v = [];  for ai = 1:3, if O.(areas{ai}).ok, v = [v; O.(areas{ai}).curve(:) + O.(areas{ai}).sem(:); O.(areas{ai}).curve(:) - O.(areas{ai}).sem(:)]; end, end %#ok<AGROW>
    ylRow = [min(-0.3, floor(min(v) * 10) / 10), ceil(max(v) * 1.15 * 10) / 10];
    annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [0.2, (H - yTop - rowH) / 10, 0.4, rowH / 10], 'String', '', 'EdgeColor', 'none');
    for ai = 1:3
        A = O.(areas{ai});
        ax = mm_axes(fig, colX(ai), yTop, colW, rowH, H);
        title(ax, areas{ai}, 'FontSize', FSL, 'FontWeight', 'bold');
        if ~A.ok, axis(ax, 'off'); text(ax, 0.5, 0.5, 'too few units', 'Units', 'normalized', 'HorizontalAlignment', 'center'); continue; end
        yl = ylRow;
        plot(ax, [-100 500], [0 0], '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);  plot(ax, [0 0], yl, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
        F = A.fit.shared;
        for t = 1:3
            m = A.curve(:, t);  s = A.sem(:, t);
            patch(ax, [tC; flipud(tC)], [m - s; flipud(m + s)], ST.colTier(t, :), 'EdgeColor', 'none', 'FaceAlpha', 0.22);
        end
        for t = 1:3
            plot(ax, tC, A.curve(:, t), '-', 'Color', ST.colTier(t, :), 'LineWidth', 0.9);
            pr = F.params(t, :);  ft = tC >= -100;
            plot(ax, tC(ft), pr(1) + pr(2) ./ (1 + exp(-(tC(ft) - pr(3)) / pr(4))), '--', 'Color', ST.edgeTier(t, :), 'LineWidth', 0.5);
            if isfinite(F.t0(t)) && A.decodable(t)
                plot(ax, F.t0(t), yl(2) - 0.06, 'v', 'MarkerSize', 3, 'MarkerFaceColor', ST.colTier(t, :), 'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.3);
            end
        end
        xlim(ax, [-100 500]);  ylim(ax, yl);  ax.XTick = 0:200:400;
        if ai == 1
            ylabel(ax, {'Decoder output', '(s.d., in-sample)'}, 'FontSize', FSL);
            text(ax, -400, mean(yl), sprintf('Monkey %s', M), 'Rotation', 90, 'FontSize', FSL, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
        else
            ax.YTickLabel = [];
        end
        if mi == 2 && ai == 2, xlabel(ax, 'Time from stimulus onset (ms)', 'FontSize', FSL); end
        text(ax, 495, yl(1) + 0.02, sprintf('%d units', A.nNonzero), 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 5, 'Color', [0.4 0.4 0.4]);
    end
    % onsets (shared slope)
    ax = mm_axes(fig, 148, yTop, 32, rowH, H);  off = [-0.22 0 0.22];
    for ai = 1:3
        A = O.(areas{ai});  if ~A.ok, continue; end
        F = A.fit.shared;  t0 = F.t0;  t0(~A.decodable) = NaN;
        plot(ax, ai + off, t0, '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.5);
        for t = 1:3
            if isfinite(t0(t)), plot(ax, (ai + off(t)) * [1 1], F.ci(:, t), '-', 'Color', ST.colTier(t, :), 'LineWidth', 0.8); end
            plot(ax, ai + off(t), t0(t), 'o', 'MarkerSize', 3.2, 'MarkerFaceColor', ST.colTier(t, :), 'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.3);
        end
        if all(isfinite(t0([1 3])))
            text(ax, ai, 445, stars(F.pPerm), 'HorizontalAlignment', 'center', 'FontSize', FS);
        end
    end
    xlim(ax, [0.5 3.5]);  ylim(ax, [100 460]);  set(ax, 'XTick', 1:3, 'XTickLabel', areas, 'YTick', 100:100:400);
    ylabel(ax, 'Onset t_0 (ms)', 'FontSize', FSL);
    if mi == 1, title(ax, 'Attention onset', 'FontSize', FSL, 'FontWeight', 'normal'); end
    letter(fig, char('a' + 2 * (mi - 1)), 2, yTop - 5, H);  letter(fig, char('b' + 2 * (mi - 1)), 138, yTop - 5, H);
end
axk = mm_axes(fig, colX(1), rowY(2) + rowH + 11, 160, 4, H);  axis(axk, 'off');  xlim(axk, [0 160]);  ylim(axk, [0 1]);
for t = 1:3
    plot(axk, 2 + (t - 1) * 22 + [0 5], [0.5 0.5], '-', 'Color', ST.colTier(t, :), 'LineWidth', 1.2);
    tn = {'Thin', 'Medium', 'Thick'};  text(axk, 8 + (t - 1) * 22, 0.5, tn{t}, 'FontSize', 5.5);
end
text(axk, 68, 0.5, ['Dashed: logistic fit; ' char(9660) ' onset t_0; bars: 95% CI; ' char(42) ' thin vs thick (permutation)'], 'FontSize', 5.5, 'Color', [0.35 0.35 0.35]);
base = fullfile(config_thick().resultsDir, 'elastic_net_decoder', sprintf('en_insample_NF_Fsnr%g', SNR_F));
if TUNED_F, base = fullfile(config_thick().resultsDir, 'elastic_net_decoder', ['en_insample_NF_Ftuned' TAG]); end
fig.PaperUnits = 'centimeters';  fig.PaperSize = [W H] / 10;  fig.PaperPosition = [0 0 W H] / 10;
print(fig, [base '.pdf'], '-dpdf', '-vector');  print(fig, [base '.png'], '-dpng', '-r300');
close(fig);
fprintf('Saved %s.pdf/.png\n', base);

function ax = mm_axes(fig, x, yTop, w, h, H)
ax = axes(fig, 'Units', 'centimeters', 'Position', [x, H - yTop - h, w, h] / 10);  hold(ax, 'on');
set(ax, 'FontName', 'Arial', 'FontSize', 6, 'TickDir', 'out', 'TickLength', [0.025 0.025], 'LineWidth', 0.5, 'Box', 'off', ...
    'XColor', [0.15 0.15 0.15], 'YColor', [0.15 0.15 0.15], 'Layer', 'top', 'Color', 'none');
end
function letter(fig, s, x, yTop, H)
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [x, H - yTop - 4, 4, 4] / 10, 'String', s, 'FontName', 'Arial', ...
    'FontSize', 8, 'FontWeight', 'bold', 'EdgeColor', 'none', 'Margin', 0, 'VerticalAlignment', 'top');
end
function s = stars(p)
if ~isfinite(p), s = ''; elseif p <= 0.001, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; else, s = 'n.s.'; end
end
