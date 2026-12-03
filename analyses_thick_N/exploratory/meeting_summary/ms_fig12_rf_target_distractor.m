%% ms_fig12_rf_target_distractor.m
% Two simple panels (IT, lines, 100 direction-tuned units with a THINGS RF):
%   a  RF centre of each unit with an arrow in its preferred T-D direction
%   b  response vs how much of the object content inside the unit's RF belongs to one
%      object, when that object is the target and when the same object (same image) is
%      the distractor. x = W_obj / (W_obj + W_other), W = RF-weighted arm length (Gaussian
%      RF at the THINGS centre, sigma = THINGS size); 0.5 = both objects equally in the RF,
%      1 = only this object. Only the dominant arm of each image is used (the other arm is
%      the exact mirror image). y = late response (300-500 ms, z, centred per unit).
%      Absolute coverage is not used: IT RFs are large (~6 deg), so an arm with little
%      coverage usually means the OTHER object fills the RF, which then drives the response.
S = ms_style();
pubDir = fullfile(S.root, 'results', 'attentional_field', 'pub');
D = load(fullfile(pubDir, 'object_vs_field', 'object_vs_field.mat'), 'U', 'GEO', 'hasRF', 'mk');
U = D.U;  GEO = D.GEO;  h = find(D.hasRF(:));  mk = D.mk(:);  nU = numel(U);
cT = [46 184 84] / 255;  cD = [140 71 184] / 255;  mkCol = {S.mk.F, S.mk.N};
ed = 0.5:0.1:1;  xc = ed(1:end - 1) + 0.05;  nb = numel(xc);

[YT, YD, XM] = deal(nan(nU, nb));
[pref, rfx, rfy] = deal(nan(nU, 1));
for u = h'
    G = GEO{mk(u)};  rf = U(u).rf;
    b = [cosd(G.th), sind(G.th)] \ U(u).dL;  pref(u) = atan2d(b(2), b(1));
    rfx(u) = rf(1);  rfy(u) = rf(2);
    L1 = U(u).sL + U(u).dL / 2;  L2 = U(u).sL - U(u).dL / 2;          % arm 1 / arm 2 is the target
    mu = mean([L1; L2]);  L1 = L1 - mu;  L2 = L2 - mu;
    W1 = rf_len(G.P1, G.L(:, 1), rf, U(u).rfSize);  W2 = rf_len(G.P2, G.L(:, 2), rf, U(u).rfSize);
    x = [W1; W2] ./ [W1 + W2; W1 + W2];                              % share of the RF's object content (0.5 = equal)
    yT = [L1; L2];  yD = [L2; L1];                                   % that arm as target / as distractor
    keep = x >= 0.5;  x = x(keep);  yT = yT(keep);  yD = yD(keep);   % the arm that dominates the RF (the other half is the mirror image)
    bi = discretize(x, ed);
    for k = 1:nb
        s = bi == k;
        if any(s), YT(u, k) = mean(yT(s));  YD(u, k) = mean(yD(s));  XM(u, k) = mean(x(s)); end
    end
end

f = figure('Units', 'centimeters', 'Position', [2 2 28 13], 'Color', 'w', 'Visible', 'off');

% a: RF map
ax = ms_axes(f, [0.07 0.14 0.36 0.70], S);
th0 = linspace(0, 2 * pi, 100);
plot(ax, cos(th0), sin(th0), ':', 'Color', S.grey);
plot(ax, [-6 6], [0 0], '-', 'Color', S.light);  plot(ax, [0 0], [-6 6], '-', 'Color', S.light);
for u = h'
    quiver(ax, rfx(u), rfy(u), 0.9 * cosd(pref(u)), 0.9 * sind(pref(u)), 0, 'Color', mkCol{mk(u)}, ...
        'LineWidth', 0.9, 'MaxHeadSize', 0.6);
    plot(ax, rfx(u), rfy(u), 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', mkCol{mk(u)}, 'MarkerEdgeColor', 'w', 'LineWidth', 0.3);
end
plot(ax, 0, 0, '+', 'Color', S.ink, 'MarkerSize', 9, 'LineWidth', 1.3);
axis(ax, 'equal');  xlim(ax, [-5 5]);  ylim(ax, [-5 5]);
xlabel(ax, 'RF centre, horizontal (deg)');  ylabel(ax, 'RF centre, vertical (deg)');
title(ax, sprintf('RF centre and preferred direction (n = %d)', numel(h)), 'FontSize', 10.5, 'FontWeight', 'normal');
text(ax, -4.8, 4.8, sprintf('monkey N (%d)', nnz(mk(h) == 2)), 'Color', S.mk.N, 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 9);
text(ax, -4.8, 4.1, sprintf('monkey F (%d)', nnz(mk(h) == 1)), 'Color', S.mk.F, 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 9);
text(ax, 4.9, -4.9, sprintf('+ fixation, dotted circle 1 deg\narrow: preferred T-D direction'), 'Color', S.grey, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 8);
ms_letter(f, ax, 'a', S, 0.05);

% b: target vs distractor response as a function of object in RF
ax = ms_axes(f, [0.57 0.14 0.38 0.70], S);
plot(ax, [0.5 1], [0 0], '-', 'Color', S.light);
x = mean(XM(h, :), 1, 'omitnan');
[mT, ciT] = ms_bootmean(YT(h, :), mk(h));  [mD, ciD] = ms_bootmean(YD(h, :), mk(h));
patch(ax, [x fliplr(x)], [ciT(1, :) fliplr(ciT(2, :))], cT, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
patch(ax, [x fliplr(x)], [ciD(1, :) fliplr(ciD(2, :))], cD, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
hT = plot(ax, x, mT, '-o', 'Color', cT, 'LineWidth', 2.2, 'MarkerFaceColor', cT, 'MarkerEdgeColor', 'w', 'MarkerSize', 8);
hD = plot(ax, x, mD, '-o', 'Color', cD, 'LineWidth', 2.2, 'MarkerFaceColor', cD, 'MarkerEdgeColor', 'w', 'MarkerSize', 8);
xlim(ax, [0.5 1]);
xlabel(ax, 'Share of the RF taken by this object (0.5 = both objects equally, 1 = only this one)');
ylabel(ax, 'IT response, 300-500 ms (z, centred per unit)');
legend(ax, [hT hD], {'object is the target', 'same object is the distractor'}, 'Location', 'northwest', 'Box', 'off', 'FontSize', 9.5);
title(ax, 'Response to an object: attended vs not attended', 'FontSize', 10.5, 'FontWeight', 'normal');
gapLo = mean(YT(h, 1) - YD(h, 1), 'omitnan');  gapHi = mean(YT(h, end) - YD(h, end), 'omitnan');
yl = ylim(ax);
text(ax, x(1), yl(1) + 0.04 * diff(yl), sprintf('difference %.2f z', gapLo), 'FontName', S.font, 'FontSize', 8.5, 'Color', S.ink);
text(ax, x(end), yl(1) + 0.04 * diff(yl), sprintf('difference %.2f z', gapHi), 'FontName', S.font, 'FontSize', 8.5, 'Color', S.ink, 'HorizontalAlignment', 'right');
ms_letter(f, ax, 'b', S, 0.06);

annotation(f, 'textbox', [0.02 0.0 0.96 0.06], 'String', ...
    ['IT, lines, 100 direction-tuned units with a THINGS RF (F 11, N 89). b: "target" and "distractor" = the same image with the target swapped; x = RF-weighted length of the object / ' ...
     'that of both objects (Gaussian RF, THINGS centre and size), dominant object of each image. Mean over units +/- 95% unit bootstrap.'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
ms_save(f, S, 'Fig12_RF_target_distractor');
close(f);
fprintf('x %s\ntarget %s\ndistr  %s\ngap %s\n', mat2str(x, 2), mat2str(mT, 2), mat2str(mD, 2), mat2str(mT - mD, 2));
fprintf('units per bin %s\n', mat2str(sum(isfinite(YT(h, :)), 1)));

function W = rf_len(P, L, rf, sz)
W = cellfun(@(p) mean(exp(-sum((p - rf).^2, 2) / (2 * sz^2))), P) .* L;
end
