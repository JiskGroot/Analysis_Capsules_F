%% ms_fig10_simple_test.m
% Simplest version of "is IT attention just RF coverage, or does object direction
% matter?". Every comparison uses the SAME image: the two stimuli of a layout differ only
% in which arm is the target (and the depth order at the junction), so any response
% difference is attention-related.
%   Q1 images where both arms cover the unit's RF equally (|W_A - W_B| in the unit's
%      lowest third): response when the target is the arm pointing in the preferred
%      direction vs when it is the arm pointing away
%   Q2 images whose arms point sideways relative to the preferred direction (within
%      30 deg of orthogonal) and where one arm covers the RF much more (|W_A - W_B| in the
%      top third): response when the target is the arm in the RF vs the arm outside it
%   Q3 attentional field: rise of the attention-related response along the preferred
%      axis over 6 deg (integrated analysis, rampAlongORI)
% Preferred direction fitted on half of the unique layouts, comparisons on the other
% half (50 random splits). Responses: late window (300-500 ms), z, centred per unit.
S = ms_style();
pubDir = fullfile(S.root, 'results', 'attentional_field', 'pub');
D  = load(fullfile(pubDir, 'object_vs_field', 'object_vs_field.mat'), 'U', 'GEO', 'hasRF', 'mk');
IN = load(fullfile(pubDir, 'integrated', 'integrated.mat'), 'S', 'mk');
U = D.U;  GEO = D.GEO;  h = find(D.hasRF(:));  mk = D.mk(:);  nU = numel(U);
NSPLIT = 50;  rs = RandStream('mt19937ar', 'Seed', 1018);
cT = [46 184 84] / 255;  cD = [140 71 184] / 255;  cRF = [0.85 0.25 0.25];

R = nan(nU, 4);                                    % Q1: pref, away | Q2: in RF, out of RF
for u = h'
    G = GEO{mk(u)};  th = G.th;  ug = unique(G.grp);
    L1 = U(u).sL + U(u).dL / 2;  L2 = U(u).sL - U(u).dL / 2;     % arm 1 / arm 2 is the target
    mu = mean([L1; L2]);  L1 = L1 - mu;  L2 = L2 - mu;
    w = rf_len(G.P1, G.L(:, 1), U(u).rf, U(u).rfSize) - rf_len(G.P2, G.L(:, 2), U(u).rf, U(u).rfSize);
    bal = abs(w) <= prctile(abs(w), 100 / 3);  big = abs(w) >= prctile(abs(w), 200 / 3);
    acc = zeros(4, 2);
    for sp = 1:NSPLIT
        tr = ismember(G.grp, ug(randperm(rs, numel(ug), floor(numel(ug) / 2))));
        for side = 1:2
            if side == 2, tr = ~tr; end
            te = ~tr;
            b = [cosd(th(tr)), sind(th(tr))] \ U(u).dL(tr);  c = cosd(th - atan2d(b(2), b(1)));   % c > 0: arm 1 points preferred
            k1 = te & bal & c > cosd(45);  k2 = te & bal & c < -cosd(45);
            pref = [L1(k1); L2(k2)];  away = [L2(k1); L1(k2)];
            s1 = te & big & abs(c) <= cosd(60) & w > 0;  s2 = te & big & abs(c) <= cosd(60) & w < 0;
            inRF = [L1(s1); L2(s2)];  outRF = [L2(s1); L1(s2)];
            acc = acc + [sum(pref) numel(pref); sum(away) numel(away); sum(inRF) numel(inRF); sum(outRF) numel(outRF)];
        end
    end
    R(u, :) = (acc(:, 1) ./ acc(:, 2))';
end
dirE = R(:, 1) - R(:, 2);  rfE = R(:, 3) - R(:, 4);
h1 = h(isfinite(dirE(h)));  h2 = h(isfinite(rfE(h)));
field6 = 6 * IN.S.rampAlongORI;

%% ---- figure ----
f = figure('Units', 'centimeters', 'Position', [2 2 30 16], 'Color', 'w', 'Visible', 'off');
px = [0.07 0.40];  pw = 0.24;
Qt = {'Q1  Same RF coverage, different direction', 'Q2  Same direction, different RF coverage'};
xl = {{'target points', 'preferred'}, {'target points', 'away'}; {'target', 'in the RF'}, {'target', 'outside the RF'}};
for qi = 1:2
    % schematics: condition 1 / condition 2
    for cnd = 1:2
        axs = axes(f, 'Position', [px(qi) + (cnd - 1) * pw / 2 + 0.01, 0.62, pw / 2 - 0.02, 0.2]);
        hold(axs, 'on');  axis(axs, 'equal', 'off');  xlim(axs, [-1.3 1.3]);  ylim(axs, [-1.3 1.3]);
        if qi == 1
            A = [0 0; 1.1 0];  B = [0 0; -1.1 0];  rfc = [0 0];          % RF centred on the junction
        else
            A = [0 0; 0 1.1];  B = [0 0; 0 -1.1];  rfc = [0 0.65];       % sideways arms, RF over arm A
        end
        tgtIsA = cnd == 1;
        tt = linspace(0, 2 * pi, 80);
        patch(axs, rfc(1) + 0.55 * cos(tt), rfc(2) + 0.55 * sin(tt), [1 0.92 0.92], 'EdgeColor', cRF, 'LineStyle', '--', 'LineWidth', 1);
        if tgtIsA, cA = cT; cB = cD; else, cA = cD; cB = cT; end
        plot(axs, A(:, 1), A(:, 2), '-', 'Color', cA, 'LineWidth', 6);
        plot(axs, B(:, 1), B(:, 2), '-', 'Color', cB, 'LineWidth', 6);
        if tgtIsA, E = A(2, :); else, E = B(2, :); end
        plot(axs, E(1), E(2), 'o', 'MarkerSize', 6, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
        text(axs, 0, -1.3, sprintf('%s\n%s', xl{qi, cnd}{:}), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
            'FontName', S.font, 'FontSize', 8.5);
    end
    annotation(f, 'arrow', [px(qi) + 0.03, px(qi) + 0.09], [0.86 0.86], 'Color', S.ink, 'HeadLength', 6, 'HeadWidth', 6);
    annotation(f, 'textbox', [px(qi) + 0.095, 0.845, 0.15, 0.03], 'String', 'unit''s preferred direction', 'EdgeColor', 'none', ...
        'FontName', S.font, 'FontSize', 7.5, 'VerticalAlignment', 'middle');
    annotation(f, 'textbox', [px(qi) - 0.02, 0.88, pw + 0.04, 0.035], 'String', Qt{qi}, 'EdgeColor', 'none', ...
        'FontName', S.font, 'FontSize', 10.5, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');

    % data: paired lines
    hq = h1;  a = R(:, 1);  bq = R(:, 2);  e = dirE;  if qi == 2, hq = h2; a = R(:, 3); bq = R(:, 4); e = rfE; end
    ax = ms_axes(f, [px(qi) + 0.03, 0.12, pw - 0.06, 0.40], S);
    for u = hq', plot(ax, [1 2], [a(u) bq(u)], '-', 'Color', [0.55 0.65 0.8 0.35], 'LineWidth', 0.6); end
    [ma, ca] = ms_bootmean([a(hq) bq(hq)], mk(hq));
    plot(ax, [1 2], ma, '-', 'Color', S.ink, 'LineWidth', 2.2);
    for j = 1:2
        plot(ax, [j j], ca(:, j), '-', 'Color', S.ink, 'LineWidth', 1.2);
        plot(ax, j, ma(j), 'o', 'MarkerSize', 9, 'MarkerFaceColor', cT, 'MarkerEdgeColor', S.ink, 'LineWidth', 1);
    end
    xlim(ax, [0.6 2.4]);  ylim(ax, [-0.45 0.45]);  set(ax, 'XTick', [1 2], 'XTickLabel', {'', ''});
    if qi == 1, ylabel(ax, {'IT response, same image', '(z, centred per unit)'}); end
    text(ax, 1.5, 0.44, sprintf('%+.2f z, %d / %d units, P = %s', mean(e(hq)), nnz(e(hq) > 0), numel(hq), pfmt(signrank(e(hq)))), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5, 'FontWeight', 'bold');
    ms_letter(f, ax, char('a' + qi - 1), S, 0.07, 0.39);
end

% c: effect sizes
ax = ms_axes(f, [0.76 0.15 0.21 0.37], S);
V = {dirE(h1), mk(h1); rfE(h2), mk(h2); field6, mk};
nm = {'Direction (Q1)', 'RF coverage (Q2)', 'Attentional field'};
cc = {cT, cRF, [0.75 0.75 0.75]};
for i = 1:3
    [mm, ci] = ms_bootmean(V{i, 1}, V{i, 2});
    bar(ax, i, mm, 0.6, 'FaceColor', cc{i}, 'EdgeColor', 'none');
    plot(ax, [i i], ci, '-', 'Color', S.ink, 'LineWidth', 1.2);
    text(ax, i, max(ci) + 0.01, sprintf('%.2f', mm), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 9);
end
plot(ax, [0.4 3.6], [0 0], '-', 'Color', S.light);
xlim(ax, [0.4 3.6]);  ylim(ax, [-0.02 0.25]);
set(ax, 'XTick', 1:3, 'XTickLabel', {'Direction\newline(Q1)', 'RF coverage\newline(Q2)', 'Attentional\newlinefield'}, 'TickLabelInterpreter', 'tex');
ylabel(ax, 'Size of the effect (z)');
annotation(f, 'textbox', [0.74, 0.88, 0.25, 0.035], 'String', 'Q3  Is there an attentional field?', 'EdgeColor', 'none', ...
    'FontName', S.font, 'FontSize', 10.5, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
annotation(f, 'textbox', [0.76, 0.55, 0.22, 0.2], 'String', ...
    {'Field: does the response rise', 'along the preferred direction', 'for both arms alike?', '(rise over 6 deg)'}, ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 8, 'Color', [0.35 0.35 0.35], 'HorizontalAlignment', 'center');
ms_letter(f, ax, 'c', S, 0.05, 0.39);

annotation(f, 'textbox', [0.02 0.935 0.96 0.06], 'String', ...
    'IT attention depends on which way the target points AND on how much of it is in the RF', 'EdgeColor', 'none', ...
    'FontName', S.font, 'FontSize', 15, 'FontWeight', 'bold', 'Color', S.ink);
annotation(f, 'textbox', [0.02 0.0 0.96 0.05], 'String', ...
    ['Same image in both conditions: only which arm is the target (green) changes. IT, lines, 100 direction-tuned units with a THINGS RF (F 11, N 89; field: all 141), late window 300-500 ms. ' ...
     'Preferred direction fitted on half of the layouts, comparison on the other half (50 splits). Thin lines = units; thick = mean, 95% unit-bootstrap CI; P = signed-rank.'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom');
ms_save(f, S, 'Fig10_simple_test');
close(f);
fprintf('Q1 pref %.3f away %.3f, diff mean %.3f, %d/%d > 0, P %.2g\n', mean(R(h1, 1)), mean(R(h1, 2)), mean(dirE(h1)), nnz(dirE(h1) > 0), numel(h1), signrank(dirE(h1)));
fprintf('Q2 in %.3f out %.3f, diff mean %.3f, %d/%d > 0, P %.2g\n', mean(R(h2, 3)), mean(R(h2, 4)), mean(rfE(h2)), nnz(rfE(h2) > 0), numel(h2), signrank(rfE(h2)));
fprintf('field over 6 deg mean %.3f median %.3f\n', mean(field6), median(field6));

function W = rf_len(P, L, rf, sz)
W = cellfun(@(p) mean(exp(-sum((p - rf).^2, 2) / (2 * sz^2))), P) .* L;
end

function s = pfmt(p)
if p < 0.001, s = sprintf('%.0e', p); else, s = sprintf('%.3f', p); end
end
