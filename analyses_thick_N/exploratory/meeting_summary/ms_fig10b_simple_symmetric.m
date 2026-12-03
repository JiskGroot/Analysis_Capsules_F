%% ms_fig10b_simple_symmetric.m
% Symmetric version of the first simple test (IT, lines, 100 units with a THINGS RF).
% Attention effect of an image: d = response when arm A is the target minus when arm B is
% the target (same image). Which arm is called A is arbitrary, so every image is used in
% both labelings: (dW, d, direction theta) and (-dW, -d, theta + 180). All panels are
% therefore symmetric by construction; the contrasts (differences) are unchanged.
%   a  example unit: d vs RF coverage difference, coloured by the target's direction
%   b  Q1 same RF coverage (|dW| in the unit's lowest third): target points in the
%      preferred direction vs away
%   c  Q2 same direction: T-D axis perpendicular to the preferred direction (within 30 deg),
%      so the direction preference favours neither arm; large coverage difference (|dW| in
%      the top third): more target vs more distractor in the RF
%   d  effect sizes (Q1, Q2 differences; attentional field = rise over 6 deg)
% Preferred direction fitted on half of the unique layouts, contrasts on the other half
% (50 splits).
S = ms_style();
pubDir = fullfile(S.root, 'results', 'attentional_field', 'pub');
D  = load(fullfile(pubDir, 'object_vs_field', 'object_vs_field.mat'), 'U', 'GEO', 'hasRF', 'mk');
IN = load(fullfile(pubDir, 'integrated', 'integrated.mat'), 'S', 'mk');
U = D.U;  GEO = D.GEO;  h = find(D.hasRF(:));  mk = D.mk(:);  nU = numel(U);
NSPLIT = 50;  rs = RandStream('mt19937ar', 'Seed', 1018);
mkCol = {S.mk.F, S.mk.N};  mkS = 'FN';
cP = S.fld;  cA = [0.55 0.55 0.55];

[q1, q2] = deal(nan(nU, 1));             % mean effect with the preferred-pointing / in-RF arm as target
dW = cell(nU, 1);
for u = h'
    G = GEO{mk(u)};  d = U(u).dL;  th = G.th;  ug = unique(G.grp);
    w = rf_len(G.P1, G.L(:, 1), U(u).rf, U(u).rfSize) - rf_len(G.P2, G.L(:, 2), U(u).rf, U(u).rfSize);  dW{u} = w;
    bal = abs(w) <= prctile(abs(w), 100 / 3);  big = abs(w) >= prctile(abs(w), 200 / 3);
    acc = zeros(2, 2);
    for sp = 1:NSPLIT
        tr = ismember(G.grp, ug(randperm(rs, numel(ug), floor(numel(ug) / 2))));
        for side = 1:2
            if side == 2, tr = ~tr; end
            te = ~tr;
            b = [cosd(th(tr)), sind(th(tr))] \ d(tr);  c = cosd(th - atan2d(b(2), b(1)));
            % Q1: sign each image so that the preferred-pointing arm is the target
            k = te & bal & abs(c) > cosd(45);  v = d(k) .* sign(c(k));
            acc(1, :) = acc(1, :) + [sum(v) numel(v)];
            % Q2: sign each image so that the arm with more RF coverage is the target
            k = te & big & abs(c) <= cosd(60);  v = d(k) .* sign(w(k));
            acc(2, :) = acc(2, :) + [sum(v) numel(v)];
        end
    end
    q1(u) = acc(1, 1) / acc(1, 2);  q2(u) = acc(2, 1) / acc(2, 2);
end
h1 = h(isfinite(q1(h)));  h2 = h(isfinite(q2(h)));
dirE = 2 * q1;  rfE = 2 * q2;                          % preferred - away ; more target - more distractor
field6 = 6 * IN.S.rampAlongORI;

cand = intersect(h1, h2);  cand = cand(IN.S.pORI(cand) < 0.05 & IN.S.pRF(cand) < 0.05);
[~, i] = max(min(dirE(cand) / median(dirE(h1)), rfE(cand) / median(rfE(h2))));  ue = cand(i);

%% ---- figure ----
f = figure('Units', 'centimeters', 'Position', [2 2 32 14.5], 'Color', 'w', 'Visible', 'off');
y0 = 0.15;  hh = 0.56;

% a: example unit, both labelings of every image
ax = ms_axes(f, [0.06 y0 0.20 hh], S);
G = GEO{mk(ue)};  d = U(ue).dL;  w = dW{ue} / max(abs(dW{ue}));
b = [cosd(G.th), sind(G.th)] \ d;  c = cosd(G.th - atan2d(b(2), b(1)));
W2 = [w; -w];  D2 = [d; -d];  C2 = [c; -c];
plot(ax, [-1 1], [0 0], '-', 'Color', S.light);  plot(ax, [0 0], [-1.2 1.2], '-', 'Color', S.light);
k = abs(C2) <= cosd(45);  scatter(ax, W2(k), D2(k), 12, [0.8 0.8 0.8], 'MarkerEdgeColor', [0.7 0.7 0.7]);
k = C2 < -cosd(45);       scatter(ax, W2(k), D2(k), 22, cA, 'filled', 'MarkerFaceAlpha', 0.8);
k = C2 > cosd(45);        scatter(ax, W2(k), D2(k), 22, cP, 'filled', 'MarkerFaceAlpha', 0.8);
yl = max(abs(D2)) * 1.1;  xlim(ax, [-1.05 1.05]);  ylim(ax, [-yl yl]);
xlabel(ax, 'More distractor  \leftarrow  in RF  \rightarrow  more target');
ylabel(ax, 'Attention effect: target - distractor (z)');
title(ax, sprintf('Example unit (monkey %s)', mkS(mk(ue))), 'FontSize', 10, 'FontWeight', 'normal');
text(ax, -1, yl * 0.97, 'target points preferred', 'Color', cP, 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
text(ax, -1, yl * 0.85, 'target points away', 'Color', [0.45 0.45 0.45], 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
text(ax, -1, yl * 0.73, 'sideways', 'Color', [0.65 0.65 0.65], 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
text(ax, 1, -yl * 0.97, sprintf('each image twice\n(both arms as target)'), 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
    'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey);
ms_letter(f, ax, 'a', S, 0.045);

% b, c: paired comparisons (symmetric: second condition = minus the first)
Q = {q1, h1, 'Q1  Same amount of target in the RF', {'only the direction differs'}, ...
        {'target points', 'away'}, {'target points', 'preferred'}, cP, dirE; ...
     q2, h2, 'Q2  Direction neutral ("sideways")', {'T-D axis perpendicular to the preferred', 'direction (\pm30\circ): only RF coverage differs'}, ...
        {'more distractor', 'in RF'}, {'more target', 'in RF'}, S.rf, rfE};
for qi = 1:2
    ax = ms_axes(f, [0.34 + (qi - 1) * 0.21, y0, 0.15, hh], S);
    v = Q{qi, 1};  hq = Q{qi, 2};  e = Q{qi, 8};
    plot(ax, [0.5 2.5], [0 0], '-', 'Color', S.light);
    for u = hq', plot(ax, [1 2], [-v(u) v(u)], '-', 'Color', [mkCol{mk(u)} 0.25], 'LineWidth', 0.6); end
    [m, ci] = ms_bootmean(v(hq), mk(hq));
    plot(ax, [1 2], [-m m], '-', 'Color', S.ink, 'LineWidth', 2.2);
    plot(ax, [1 1], -ci, '-', 'Color', S.ink, 'LineWidth', 1.2);  plot(ax, [2 2], ci, '-', 'Color', S.ink, 'LineWidth', 1.2);
    plot(ax, 1, -m, 'o', 'MarkerSize', 9, 'MarkerFaceColor', cA, 'MarkerEdgeColor', S.ink, 'LineWidth', 1);
    plot(ax, 2, m, 'o', 'MarkerSize', 9, 'MarkerFaceColor', Q{qi, 7}, 'MarkerEdgeColor', S.ink, 'LineWidth', 1);
    xlim(ax, [0.5 2.5]);  ylim(ax, [-0.5 0.5]);
    set(ax, 'XTick', [1 2], 'XTickLabel', {sprintf('%s\\newline%s', Q{qi, 5}{:}), sprintf('%s\\newline%s', Q{qi, 6}{:})}, 'TickLabelInterpreter', 'tex');
    if qi == 1, ylabel(ax, 'Attention effect: target - distractor (z)'); end
    title(ax, [{['\bf' Q{qi, 3}]}, cellfun(@(t) ['\rm\fontsize{8}' t], Q{qi, 4}, 'UniformOutput', false)], 'FontSize', 10);
    text(ax, 2.45, -0.47, sprintf('%d / %d units go up\nP = %s', nnz(e(hq) > 0), numel(hq), pfmt(signrank(e(hq)))), ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 8.5);
    ms_letter(f, ax, char('b' + qi - 1), S, 0.065, 0.075);
end

% d: effect sizes
ax = ms_axes(f, [0.82 y0 0.15 hh], S);
V = {dirE(h1), mk(h1); rfE(h2), mk(h2); field6, mk};
nm = {'Object direction\newline{\fontsize{7}(Q1: preferred - away)}', 'RF coverage\newline{\fontsize{7}(Q2: target - distractor in RF)}', ...
      'Attentional field\newline{\fontsize{7}(rise over 6 deg)}'};
cc = {cP, S.rf, [0.75 0.75 0.75]};
plot(ax, [0 0], [0.4 3.6], '-', 'Color', S.light);
for i = 1:3
    [mm, ci] = ms_bootmean(V{i, 1}, V{i, 2});
    barh(ax, i, mm, 0.55, 'FaceColor', cc{i}, 'EdgeColor', 'none');
    plot(ax, ci, [i i], '-', 'Color', S.ink, 'LineWidth', 1.2);
    text(ax, max(ci) + 0.01, i, sprintf('%.2f z', mm), 'VerticalAlignment', 'middle', 'FontName', S.font, 'FontSize', 9);
end
set(ax, 'YDir', 'reverse', 'YTick', 1:3, 'YTickLabel', nm, 'TickLabelInterpreter', 'tex');
xlim(ax, [-0.03 0.4]);  ylim(ax, [0.4 3.6]);
xlabel(ax, 'Size of the effect (z)');
title(ax, 'Q3  Which effects are there?', 'FontSize', 10, 'FontWeight', 'bold');
ms_letter(f, ax, 'd', S, 0.11, 0.03);

ms_header(f, S, 'Two things set the attention effect in IT: which way the target points, and how much of it is in the RF', ...
    ['Q1: with the RF coverage equal, the effect still depends on the target''s direction (object-based).  ' ...
     'Q2: with the direction neutral, more target in the RF gives a bigger effect (RF gain).  Q3: no attentional field.']);
annotation(f, 'textbox', [0.02 0.0 0.96 0.045], 'String', ...
    ['IT, lines, 100 direction-tuned units with a THINGS RF (F 11, N 89; field: all 141). Attention effect = late (300-500 ms) response with one arm as target minus with the other arm as target (same image); ' ...
     'every image counted with both arms as "target", so plots are symmetric. Preferred direction fitted on half of the layouts, contrasts on the other half (50 splits). ' ...
     'Thin lines = units, thick = mean with 95% CI (unit bootstrap). P = signed-rank.'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
ms_save(f, S, 'Fig10b_simple_symmetric');
close(f);
fprintf('Q1 direction (pref - away): mean %.3f, %d/%d > 0, P %.2g | Q2 RF: mean %.3f, %d/%d > 0, P %.2g | field mean %.3f\n', ...
    mean(dirE(h1)), nnz(dirE(h1) > 0), numel(h1), signrank(dirE(h1)), mean(rfE(h2)), nnz(rfE(h2) > 0), numel(h2), signrank(rfE(h2)), mean(field6));
fprintf('example unit %d (monkey %s)\n', ue, mkS(mk(ue)));

function W = rf_len(P, L, rf, sz)
W = cellfun(@(p) mean(exp(-sum((p - rf).^2, 2) / (2 * sz^2))), P) .* L;
end

function s = pfmt(p)
if p < 0.001, s = sprintf('%.0e', p); else, s = sprintf('%.3f', p); end
end
