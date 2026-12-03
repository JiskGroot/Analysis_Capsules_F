%% ms_fig2a_afa_rf_bias.m
% Meeting summary, item 2a: the object-oriented vs attentional-field split of the AFA
% units follows RF location. Uses afa_pub_figure.m (AFA_pub_data.mat) and
% afa_rf_model_classification.m (AFA_rf_model.mat), IT, lines, F + N pooled.
S = ms_style();
pubDir = fullfile(S.root, 'results', 'attentional_field', 'pub');
A  = load(fullfile(pubDir, 'AFA_pub_data.mat'), 'OUTS');  O = A.OUTS.FN;
RM = load(fullfile(pubDir, 'rf_model', 'AFA_rf_model.mat'));
isO = RM.objObs > 0.5;  h = RM.hasRF;

f = figure('Units', 'centimeters', 'Position', [2 2 32 15], 'Color', 'w', 'Visible', 'off');

%% ---- a/b: AFA profiles ----
grp = {'obj', 'fld'};  gcol = {S.obj, S.fld};
gname = {sprintf('"Object-oriented" units (n %.0f)', O.obj.n), sprintf('"Attentional-field" units (n %.0f)', O.fld.n)};
for g = 1:2
    G = O.(grp{g});
    ax = ms_axes(f, [0.06 + (g - 1) * 0.215, 0.16, 0.17, 0.64], S);
    plot(ax, [-4 4], [0 0], '-', 'Color', S.light, 'LineWidth', 0.5);
    plot(ax, [0 0], [-0.27 0.17], '-', 'Color', S.light, 'LineWidth', 0.5);
    errbar(ax, G.xA, G.yA, G.ciA, S.grey);
    plot(ax, G.xA, G.yA, '-o', 'Color', S.grey, 'LineWidth', 1.4, 'MarkerFaceColor', 'w', 'MarkerSize', 6);
    errbar(ax, G.xP, G.yP, G.ciP, gcol{g});
    plot(ax, G.xP, G.yP, '-o', 'Color', gcol{g}, 'LineWidth', 1.8, 'MarkerFaceColor', gcol{g}, 'MarkerEdgeColor', 'w', 'MarkerSize', 7);
    xlim(ax, [-4 4]);  ylim(ax, [-0.27 0.17]);  set(ax, 'XTick', -3:1:3);
    xlabel(ax, 'Target along preferred dir. (deg)');
    if g == 1, ylabel(ax, 'IT response, 300-500 ms (z, centred)'); else, set(ax, 'YTickLabel', []); end
    title(ax, gname{g}, 'FontSize', 10, 'FontWeight', 'bold', 'Color', gcol{g});
    if g == 1
        text(ax, 0.3, 0.155, 'target faces preferred', 'Color', gcol{g}, 'FontName', S.font, 'FontSize', 8.5);
        text(ax, -3.8, -0.245, 'faces away', 'Color', S.grey, 'FontName', S.font, 'FontSize', 8.5);
        ms_letter(f, ax, 'a', S, 0.045);
    else
        text(ax, -3.8, 0.15, sprintf('step at the object boundary vs\nsmooth rise across space'), 'FontName', S.font, ...
            'FontSize', 8, 'Color', S.grey, 'VerticalAlignment', 'top');
    end
end

%% ---- c: RF centres in each unit's preferred frame ----
ax = ms_axes(f, [0.525 0.22 0.20 0.44], S);
th = linspace(0, 2 * pi, 100);
plot(ax, [-6 6], [0 0], '-', 'Color', S.light, 'LineWidth', 0.5);
plot(ax, [0 0], [-6 6], '-', 'Color', S.light, 'LineWidth', 0.5);
k = h & isO;  scatter(ax, RM.rfAlong(k), RM.rfAcross(k), 18, S.obj, 'filled', 'MarkerFaceAlpha', 0.65);
k = h & ~isO; scatter(ax, RM.rfAlong(k), RM.rfAcross(k), 18, S.fld, 'filled', 'MarkerFaceAlpha', 0.65);
mO = median(RM.rfAlong(h & isO));  mF = median(RM.rfAlong(h & ~isO));
pAl = ranksum(RM.rfAlong(h & isO), RM.rfAlong(h & ~isO));
plot(ax, [mO mO], [-4.6 -3.9], '-', 'Color', S.obj, 'LineWidth', 3);
plot(ax, [mF mF], [-4.6 -3.9], '-', 'Color', S.fld, 'LineWidth', 3);
text(ax, 4.5, -4.25, sprintf('medians\nP = %.2f', pAl), 'FontName', S.font, 'FontSize', 8, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
plot(ax, [-4.6 -2.4], [4.1 4.1], '-', 'Color', S.ink, 'LineWidth', 1);  plot(ax, -2.4, 4.1, '>', 'Color', S.ink, 'MarkerFaceColor', S.ink, 'MarkerSize', 5);
text(ax, -4.6, 4.55, 'preferred direction', 'FontName', S.font, 'FontSize', 8, 'Color', S.ink, 'VerticalAlignment', 'bottom');
xlim(ax, [-5 5]);  ylim(ax, [-5 5]);
xlabel(ax, 'RF centre along preferred direction (deg)');  ylabel(ax, 'RF centre across (deg)');
title(ax, sprintf('RF location (n = %d with RF)', nnz(h)), 'FontSize', 10, 'FontWeight', 'normal');
text(ax, 4.9, 4.9, sprintf('object  %d', nnz(h & isO)), 'Color', S.obj, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
text(ax, 4.9, 4.2, sprintf('field  %d', nnz(h & ~isO)), 'Color', S.fld, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
ms_letter(f, ax, 'b', S, 0.045);

%% ---- d: visual-drive slope tracks RF position ----
ax = ms_axes(f, [0.785 0.52 0.19 0.28], S);
k = h & isO;  scatter(ax, RM.rfAlong(k), RM.visSlope(k), 14, S.obj, 'filled', 'MarkerFaceAlpha', 0.65);
k = h & ~isO; scatter(ax, RM.rfAlong(k), RM.visSlope(k), 14, S.fld, 'filled', 'MarkerFaceAlpha', 0.65);
[rho, pr] = corr(RM.rfAlong(h), RM.visSlope(h), 'Type', 'Spearman');
plot(ax, [-6 6], [0 0], '-', 'Color', S.light, 'LineWidth', 0.5);
xlim(ax, [-5 5]);
xlabel(ax, 'RF along preferred (deg)');  ylabel(ax, {'Shared-response slope', '(z/deg)'});
text(ax, -4.8, max(ylim(ax)), sprintf('\\rho = %+.2f, P = %s', rho, pfmt(pr)), 'FontName', S.font, 'FontSize', 8.5, 'VerticalAlignment', 'top');
title(ax, 'Shared response rises toward the RF', 'FontSize', 9, 'FontWeight', 'normal');
ms_letter(f, ax, 'c', S, 0.06);

%% ---- e: labels with and without the visual part ----
ax = ms_axes(f, [0.845 0.16 0.13 0.22], S);
fr = [mean(RM.objObs > 0.5), mean(RM.objVis > 0.5), mean(RM.objAtt > 0.5)];
lab = {'observed', 'shared part only', 'attention part only'};
for i = 1:3
    patch(ax, [0 fr(i) fr(i) 0], i + [-0.3 -0.3 0.3 0.3], S.obj, 'EdgeColor', 'none');
    patch(ax, [fr(i) 1 1 fr(i)], i + [-0.3 -0.3 0.3 0.3], S.fld, 'EdgeColor', 'none');
    text(ax, 0.02, i, sprintf('%.0f%%', 100 * fr(i)), 'Color', 'w', 'FontName', S.font, 'FontSize', 8.5, 'FontWeight', 'bold');
end
set(ax, 'YDir', 'reverse', 'YTick', 1:3, 'YTickLabel', lab, 'XTick', [0 0.5 1], 'XTickLabel', {'0', '50', '100%'});
xlim(ax, [0 1]);  ylim(ax, [0.5 3.5]);
title(ax, 'Classified as object-oriented', 'FontSize', 9, 'FontWeight', 'normal');
ms_letter(f, ax, 'd', S, 0.11);

ms_header(f, S, '2a  AFA: the "object vs attentional-field" split follows RF location, not attention', ...
    sprintf(['"Field" units have RFs further along their preferred direction (median %+.1f vs %+.1f deg), so their visual (shared) response ' ...
     'already rises along that axis. Classifying on the attention part only (target swap): %.0f%% of units are object-oriented.'], mF, mO, 100 * fr(3)));
annotation(f, 'textbox', [0.02 0.0 0.96 0.05], 'String', ...
    ['IT, lines, direction-tuned units, F + N pooled (141; 100 with a THINGS RF). a: quartile means, 95% unit-bootstrap CI; labels by AIC over 100 CV splits. ' ...
     'c: shared part = mean of the two target-swapped images (late window; explained by the 40-100 ms visual response). d: same AIC rule on observed, shared-only or attention-only (target-swap) profiles.'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey);
ms_save(f, S, 'Fig2a_AFA_RF_bias');
close(f);
fprintf('Fig2a: RF along obj %.2f fld %.2f P %.3f; rho %.2f; frac object obs/vis/att %s\n', mO, mF, pAl, rho, mat2str(fr, 2));

function errbar(ax, x, y, ci, col)
for i = 1:numel(x), plot(ax, [x(i) x(i)], ci(:, i), '-', 'Color', col, 'LineWidth', 1); end
end

function s = pfmt(p)
if p < 1e-3, s = sprintf('%.0e', p); else, s = sprintf('%.3f', p); end
end
