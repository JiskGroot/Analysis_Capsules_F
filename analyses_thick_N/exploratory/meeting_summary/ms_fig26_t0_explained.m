%% ms_fig26_t0_explained.m
% Teaching figure: what the onset t0 of Fig_width_main is, using monkey N V1
% (en_insample_N_snr0.7.mat).
%   a  the logistic curve and its four numbers (baseline, amplitude, t0, tau)
%   b  real decoder output per width (10-ms bins, no smoothing) with the fitted curves;
%      dashed = half-way level of each width, dropping to its t0
%   c  shared slope: the three fits redrawn from 0 to 1, same shape shifted in time
%   d  bootstrap of t0 (images resampled): spread = 95% CI; thin - thick distribution
S = ms_style();
capsRoot = 'C:/Users/groot2/Documents/belangrijk/2026/Capsules';
O = load(fullfile(capsRoot, 'results_thick', 'elastic_net_decoder', 'en_insample_N_snr0.7.mat')).OUT;
A = O.V1;  F = A.fit.shared;  tC = O.tC(:);  prm = F.params;           % [baseline amplitude t0 tau] per width
col = [184 184 184; 102 102 102; 13 13 13] / 255;  colE = [120 120 120; 60 60 60; 0 0 0] / 255;
nm = {'thin', 'medium', 'thick'};
lg = @(t, p) p(1) + p(2) ./ (1 + exp(-(t - p(3)) / p(4)));
tt = (-100:1:500)';
f = figure('Units', 'centimeters', 'Position', [2 2 30 20], 'Color', 'w', 'Visible', 'off');

% a: schematic
ax = ms_axes(f, [0.06 0.53 0.38 0.32], S);
p = [0.05 0.6 200 35];  y = lg(tt, p);
plot(ax, tt, y, '-', 'Color', S.ink, 'LineWidth', 2);
plot(ax, [-100 500], p(1) * [1 1], ':', 'Color', S.grey);  plot(ax, [-100 500], (p(1) + p(2)) * [1 1], ':', 'Color', S.grey);
plot(ax, [-100 p(3)], (p(1) + p(2) / 2) * [1 1], '--', 'Color', [0.80 0.25 0.12]);
plot(ax, [p(3) p(3)], [-0.05 p(1) + p(2) / 2], '--', 'Color', [0.80 0.25 0.12]);
plot(ax, p(3), p(1) + p(2) / 2, 'o', 'MarkerSize', 7, 'MarkerFaceColor', [0.80 0.25 0.12], 'MarkerEdgeColor', 'w');
text(ax, p(3) + 8, -0.02, 't_0', 'Color', [0.80 0.25 0.12], 'FontSize', 11, 'FontWeight', 'bold', 'VerticalAlignment', 'bottom');
annotation_arrow(ax, 420, p(1), 420, p(1) + p(2));
text(ax, 428, p(1) + p(2) / 2, {'amplitude', '(how high it rises)'}, 'FontSize', 8.5);
text(ax, -95, p(1) + 0.03, 'baseline (start level)', 'FontSize', 8.5, 'Color', S.grey, 'VerticalAlignment', 'bottom');
text(ax, -95, p(1) + p(2) + 0.03, 'plateau (end level)', 'FontSize', 8.5, 'Color', S.grey, 'VerticalAlignment', 'bottom');
t1 = p(3) - p(4) * log(3);  t2 = p(3) + p(4) * log(3);                % 25% and 75% points
plot(ax, [t1 t2], (p(1) + 0.12) * [1 1], '-', 'Color', [0.13 0.40 0.70], 'LineWidth', 2);
text(ax, t2 + 8, p(1) + 0.12, {'steepness \tau: 25% \rightarrow 75%', sprintf('takes 2.2\\tau (here %.0f ms)', t2 - t1)}, 'FontSize', 8.5, 'Color', [0.13 0.40 0.70], 'VerticalAlignment', 'middle');
xlim(ax, [-100 500]);  ylim(ax, [-0.05 0.8]);  xlabel(ax, 'Time from stimulus onset (ms)');  ylabel(ax, 'Decoder output');
title(ax, 't_0 = the moment the curve is half-way between its start and its end', 'FontSize', 9.5, 'FontWeight', 'normal');
ms_letter(f, ax, 'a', S, 0.045);

% b: real data + fits
ax = ms_axes(f, [0.55 0.53 0.40 0.32], S);
plot(ax, [-100 500], [0 0], '-', 'Color', S.light);
for w = 1:3
    plot(ax, tC, A.curve(:, w), '.', 'Color', col(w, :), 'MarkerSize', 7);
    plot(ax, tt, lg(tt, prm(w, :)), '-', 'Color', colE(w, :), 'LineWidth', 1.8);
    h = prm(w, 1) + prm(w, 2) / 2;
    plot(ax, [-100 prm(w, 3)], [h h], '--', 'Color', colE(w, :), 'LineWidth', 0.8);
    plot(ax, prm(w, 3) * [1 1], [-0.15 h], '--', 'Color', colE(w, :), 'LineWidth', 0.8);
    plot(ax, prm(w, 3), h, 'o', 'MarkerSize', 6, 'MarkerFaceColor', col(w, :), 'MarkerEdgeColor', colE(w, :));
    text(ax, prm(w, 3) + 4, -0.13 + 0.055 * (w - 1), sprintf('%s %.0f ms', nm{w}, prm(w, 3)), 'Color', colE(w, :), 'FontSize', 8, 'FontWeight', 'bold');
end
xlim(ax, [-100 500]);  ylim(ax, [-0.15 0.8]);  xlabel(ax, 'Time from stimulus onset (ms)');  ylabel(ax, 'Decoder output (s.d.)');
title(ax, {'Monkey N, V1: dots = data (10-ms bins), lines = fitted curves', 'thin is half-way later, and also ends lower'}, 'FontSize', 9.5, 'FontWeight', 'normal');
ms_letter(f, ax, 'b', S, 0.045);

% c: shared slope
ax = ms_axes(f, [0.06 0.12 0.38 0.28], S);
for w = 1:3
    yN = (lg(tt, prm(w, :)) - prm(w, 1)) / prm(w, 2);
    plot(ax, tt, yN, '-', 'Color', colE(w, :), 'LineWidth', 1.8);
    plot(ax, prm(w, 3), 0.5, 'o', 'MarkerSize', 6, 'MarkerFaceColor', col(w, :), 'MarkerEdgeColor', colE(w, :));
end
plot(ax, [-100 500], [0.5 0.5], '--', 'Color', S.grey);
xlim(ax, [-100 500]);  ylim(ax, [-0.05 1.05]);  xlabel(ax, 'Time from stimulus onset (ms)');  ylabel(ax, {'Fitted curve', '(start = 0, end = 1)'});
title(ax, sprintf('One steepness for all widths (\\tau = %.0f ms): same shape, only shifted', prm(1, 4)), 'FontSize', 9.5, 'FontWeight', 'normal');
text(ax, prm(3, 3) - 10, 0.62, sprintf('%+.0f ms', prm(1, 3) - prm(3, 3)), 'FontSize', 9, 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
plot(ax, [prm(3, 3) prm(1, 3)], [0.56 0.56], '-', 'Color', S.ink, 'LineWidth', 1.2);  plot(ax, prm(1, 3), 0.56, '>', 'MarkerSize', 5, 'MarkerFaceColor', S.ink, 'MarkerEdgeColor', S.ink);
ms_letter(f, ax, 'c', S, 0.045);

% d: bootstrap
ax = ms_axes(f, [0.55 0.12 0.18 0.28], S);
ed = 120:5:330;
for w = 1:3, histogram(ax, F.boot(:, w), ed, 'FaceColor', col(w, :), 'EdgeColor', 'none', 'FaceAlpha', 0.75); end
for w = 1:3, plot(ax, F.ci(:, w), [1 1] * (300 - 15 * w), '-', 'Color', colE(w, :), 'LineWidth', 2.5); end
xlabel(ax, 't_0 (ms)');  ylabel(ax, 'Bootstrap samples');  xlim(ax, [120 330]);  ylim(ax, [0 310]);
title(ax, {'Resample images 1,000x, refit', 'bars = 95% CI'}, 'FontSize', 9, 'FontWeight', 'normal');
ms_letter(f, ax, 'd', S, 0.05);
ax = ms_axes(f, [0.79 0.12 0.17 0.28], S);
dd = F.boot(:, 1) - F.boot(:, 3);
histogram(ax, dd, -20:5:160, 'FaceColor', [0.45 0.45 0.45], 'EdgeColor', 'none');
plot(ax, [0 0], [0 200], '-', 'Color', [0.80 0.25 0.12], 'LineWidth', 1.2);
plot(ax, F.diffCI, [185 185], '-', 'Color', S.ink, 'LineWidth', 2);
xlabel(ax, ['t_0 thin ' char(8722) ' thick (ms)']);  ylim(ax, [0 200]);
title(ax, {sprintf('thin later by %.0f ms', F.diff), sprintf('95%% CI %.0f to %.0f, never 0', F.diffCI)}, 'FontSize', 9, 'FontWeight', 'normal');

ms_header(f, S, 'What the onset t0 is', ...
    ['Fit an S-shaped curve to each width''s decoder output; t0 is where the curve is half-way up. One steepness is shared, so a later t0 means the same rise happens later. ' ...
     'Resampling images gives the uncertainty.']);
annotation(f, 'textbox', [0.02 0.0 0.96 0.035], 'String', ['Curve: output = baseline + amplitude / (1 + exp(-(t - t_0) / ' char(964) ')), fitted from -100 to 500 ms to the image-averaged decoder output. ' ...
    'Baseline, amplitude and t_0 per width, ' char(964) ' shared. Thin vs thick P (Fig. 3) comes from shuffling width labels between thin and thick images (1,000x).'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'tex');
ms_save(f, S, 'Fig26_t0_explained');  close(f);
fprintf('saved Fig26_t0_explained\n');

function annotation_arrow(ax, x0, y0, x1, y1)
quiver(ax, x0, y0, x1 - x0, y1 - y0, 0, 'Color', [0.2 0.2 0.2], 'LineWidth', 1.1, 'MaxHeadSize', 0.5);
end
