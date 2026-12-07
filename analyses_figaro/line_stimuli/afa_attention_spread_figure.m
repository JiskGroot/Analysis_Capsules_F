%% afa_attention_spread_figure.m
% Figure for afa_attention_spread_rf.m: once each unit's RF is taken into account,
% IT attentional modulation is best explained by attention confined to the target object.
%   a  model: attention on the target arm spills over to the distractor with width
%      sigma_att; the unit's gain is the RF-weighted attention over the stimulus
%   b  population cross-validated R2 relative to sigma_att = 0 (data, 95% CI), with
%      simulated units of known sigma_att (parameter recovery) and RF-size controls
%   c  RF-specificity: observed population CV R2 vs RF shuffled across units
%   d  best sigma_att per unit, by AFA class
% Input : <resultsDir>/attentional_field/pub/attention_spread/AFA_attention_spread.mat
% Output: same folder, AFA_attention_spread.pdf/.svg/.png

cfg = config();
inDir = fullfile(cfg.resultsDir, 'attentional_field', 'pub', 'attention_spread');
S = load(fullfile(inDir, 'AFA_attention_spread.mat'));
SIG = S.SIG;  nSig = numel(SIG);  xs = 1:nSig;  sigLab = {'0', '.25', '.5', '1', '2', '4', '8', '16'};
C.obj = [47 111 181] / 255;  C.fld = [200 100 30] / 255;  C.ref = [0.8 0.8 0.8];  C.grey = [0.5 0.5 0.5];
recCol = [0.15 0.15 0.15; 0.35 0.45 0.65; 0.45 0.6 0.8; 0.6 0.75 0.9];
FS = 6;  FSs = 5;  W = 18.3;  H = 6.6;
fig = figure('Units', 'centimeters', 'Position', [2 2 W H], 'Color', 'w', 'PaperUnits', 'centimeters', ...
    'PaperSize', [W H], 'PaperPosition', [0 0 W H], 'Renderer', 'painters', 'Visible', 'off', ...
    'DefaultTextInterpreter', 'none', 'DefaultAxesTickLabelInterpreter', 'none');

%% a: model schematic (example image of monkey N, typical RF)
G = S.GEO{2};  i = 1;
rf = median(vertcat(S.U(S.mk == 2).rf));  rfR = 3;      % RF drawn at the median centre, radius 3 deg (illustration)
sigShow = [0 1 4];
for k = 1:3
    ax = axes(fig, 'Units', 'centimeters', 'Position', [0.15 + (k - 1) * 1.95, 1.2, 1.85, 4.3]);  hold(ax, 'on');
    if sigShow(k) == 0, A = zeros(size(G.D21{i})); else, A = exp(-G.D21{i}.^2 / (2 * sigShow(k)^2)); end
    P2 = G.P2{i};  P1 = G.P1{i};
    for j = 1:size(P2, 1) - 1      % distractor arm, shaded by attention
        c = 1 - (0.12 + 0.75 * mean(A(j:j + 1))) * [1 1 1];  c = max(min(c, 0.88), 0);
        plot(ax, P2(j:j + 1, 1), P2(j:j + 1, 2), '-', 'Color', c, 'LineWidth', 2.2);
    end
    plot(ax, P1(:, 1), P1(:, 2), '-', 'Color', [0.1 0.1 0.1], 'LineWidth', 2.2);   % target arm
    a = linspace(0, 2 * pi, 100);
    plot(ax, rf(1) + rfR * cos(a), rf(2) + rfR * sin(a), '--', 'Color', C.fld, 'LineWidth', 0.6);
    plot(ax, 0, 0, '+', 'Color', 'k', 'MarkerSize', 3, 'LineWidth', 0.5);
    axis(ax, 'equal', 'off');
    allP = [P1; P2];  pad = 1;
    set(ax, 'XLim', [min(allP(:, 1)) - pad, max(allP(:, 1)) + pad], 'YLim', [min(allP(:, 2)) - pad, max(allP(:, 2)) + 2.6]);
    title(ax, sprintf('%s = %g°', char(963), sigShow(k)), 'FontSize', FS, 'FontWeight', 'normal');
    if k == 1
        text(ax, P1(end, 1), P1(end, 2) + 0.9, 'target', 'FontSize', FSs, 'HorizontalAlignment', 'center');
        text(ax, P2(end, 1), P2(end, 2) + 0.9, 'distractor', 'FontSize', FSs, 'HorizontalAlignment', 'center', 'Color', C.grey);
    end
    if k == 2, text(ax, mean(xlim(ax)), min(ylim(ax)) - 0.6, 'grey level = attention; dashed = RF', ...
            'FontSize', FSs, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Color', C.grey); end
end

%% b: population CV R2 relative to sigma_att = 0, with parameter recovery
ax = axes(fig, 'Units', 'centimeters', 'Position', [7.05 1.2 3.6 4.3]);  hold(ax, 'on');
plot(ax, [0.6 nSig + 0.4], [0 0], '-', 'Color', C.ref, 'LineWidth', 0.5);
for a = 1:numel(S.sigTrue)
    d = mean(S.recR2(a, :, :) - S.recR2(a, 1, :), 3);
    plot(ax, xs, 100 * d, '-', 'Color', recCol(a, :), 'LineWidth', 0.6);
    [~, kb] = max(d);  scatter(ax, kb, 100 * d(kb), 7, recCol(a, :), 'filled');
    text(ax, nSig + 0.45, 100 * d(end), sprintf('sim %g°', S.sigTrue(a)), 'FontSize', FSs - 0.5, 'Color', recCol(a, :), 'VerticalAlignment', 'middle');
end
for m = 2:3
    d = mean(S.R2(:, :, m) - S.R2(:, 1, m));
    plot(ax, xs, 100 * d, ':', 'Color', C.grey, 'LineWidth', 0.6);
end
dObs = mean(S.dR2);  ci = S.ciD;
patch(ax, [xs fliplr(xs)], 100 * [ci(1, :) fliplr(ci(2, :))], [0.85 0.85 0.85], 'EdgeColor', 'none');
plot(ax, xs, 100 * dObs, '-', 'Color', 'k', 'LineWidth', 1.2);
scatter(ax, xs, 100 * dObs, 8, 'k', 'filled');
style(ax, FS);  set(ax, 'XTick', xs, 'XTickLabel', sigLab, 'XLim', [0.6 nSig + 0.4]);
xlabel(ax, ['Attention spread ' char(963) ' (°)'], 'FontSize', FS);
ylabel(ax, ['CV R' char(178) ' change vs ' char(963) ' = 0 (% points)'], 'FontSize', FS);
text(ax, 0.8, ax.YLim(1), {'data (black, 95% CI)', 'dotted: RF size 2°, 4°'}, 'FontSize', FSs, 'VerticalAlignment', 'bottom');
uistack(findobj(ax, 'Type', 'patch'), 'bottom');

%% c: RF specificity
ax = axes(fig, 'Units', 'centimeters', 'Position', [12.4 1.2 2.3 4.3]);  hold(ax, 'on');
sh = S.R2shuf(:, 1);
histogram(ax, sh, 25, 'Orientation', 'horizontal', 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', 'none', 'Normalization', 'probability');
plot(ax, [0 0.3], S.popR2(1) * [1 1], '-', 'Color', 'k', 'LineWidth', 1.2);
plot(ax, [0.02 0.02], S.ciR2(:, 1), '-', 'Color', 'k', 'LineWidth', 0.8);
style(ax, FS);  set(ax, 'XLim', [0 0.3], 'XTick', [0 0.15 0.3], 'YLim', [0.05 0.17]);
xlabel(ax, 'Fraction of shuffles', 'FontSize', FS);  ylabel(ax, ['Population CV R' char(178) ' (' char(963) ' = 0)'], 'FontSize', FS);
text(ax, 0.29, S.popR2(1) + 0.006, 'own RF', 'FontSize', FSs, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
text(ax, 0.29, mean(sh) - 0.012, 'RF shuffled', 'FontSize', FSs, 'HorizontalAlignment', 'right', 'Color', C.grey, 'VerticalAlignment', 'top');
pShuf = mean(sh >= S.popR2(1));
text(ax, 0.29, 0.168, sprintf('P %s', ternary(pShuf == 0, sprintf('< %.3f', 1 / numel(sh)), sprintf('= %.3f', pShuf))), ...
    'FontSize', FSs, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');

%% d: best sigma_att per unit, by AFA class
ax = axes(fig, 'Units', 'centimeters', 'Position', [15.65 1.2 2.45 4.3]);  hold(ax, 'on');
cO = accumarray(S.best(S.isO), 1, [nSig 1]);  cF = accumarray(S.best(~S.isO), 1, [nSig 1]);
b = bar(ax, xs, [cO cF], 'stacked', 'EdgeColor', 'none', 'BarWidth', 0.75);
b(1).FaceColor = C.obj;  b(2).FaceColor = C.fld;
style(ax, FS);  set(ax, 'XTick', xs, 'XTickLabel', {'0', '', '', '1', '', '4', '', '16'}, 'XLim', [0.4 nSig + 0.6], 'XTickLabelRotation', 0);
xlabel(ax, ['Best ' char(963) ' per unit (°)'], 'FontSize', FS);  ylabel(ax, 'Units', 'FontSize', FS);
yl = ax.YLim;
text(ax, 4.5, yl(2), sprintf('object-oriented (%d)', nnz(S.isO)), 'FontSize', FSs, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Color', C.obj);
text(ax, 4.5, yl(2) - 0.07 * diff(yl), sprintf('attentional field (%d)', nnz(~S.isO)), 'FontSize', FSs, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Color', C.fld);

base = fullfile(inDir, 'AFA_attention_spread');
print(fig, [base '.pdf'], '-dpdf', '-painters');  print(fig, [base '.svg'], '-dsvg', '-painters');  print(fig, [base '.png'], '-dpng', '-r600');
close(fig);
fprintf('saved %s.pdf/.svg/.png\n', base);

function o = ternary(c, a, b), if c, o = a; else, o = b; end, end

function style(ax, FS)
set(ax, 'FontName', 'Arial', 'FontSize', FS, 'TickDir', 'out', 'TickLength', [0.025 0.025], 'LineWidth', 0.5, ...
    'Box', 'off', 'XColor', 'k', 'YColor', 'k', 'Layer', 'top');
end
