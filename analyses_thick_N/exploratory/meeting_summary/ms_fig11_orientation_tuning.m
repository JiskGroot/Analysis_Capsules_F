%% ms_fig11_orientation_tuning.m
% Object-orientation preference with the RF taken out of the picture.
% Response of each IT unit as a function of the T-D orientation of the attended object
% (direction from distractor to target, relative to the unit's preferred direction),
% using only images in which target and distractor cover the unit's RF equally
% (|W_A - W_B| in the unit's lowest third). Each image gives two points (arm A target at
% orientation theta, arm B target at theta + 180). Preferred direction fitted on half of
% the unique layouts, tuning measured on the other half (50 splits).
% Position invariance: an object-orientation preference should not depend on where the
% object lies relative to the RF; an artefact of a mis-estimated RF would. Tuning is
% therefore also computed separately for images whose junction lies on the preferred
% vs opposite side of the RF centre (along the preferred axis), and near vs far from it.
S = ms_style();
pubDir = fullfile(S.root, 'results', 'attentional_field', 'pub');
D = load(fullfile(pubDir, 'object_vs_field', 'object_vs_field.mat'), 'U', 'GEO', 'hasRF', 'mk');
U = D.U;  GEO = D.GEO;  h = find(D.hasRF(:));  mk = D.mk(:);  nU = numel(U);
NSPLIT = 50;  rs = RandStream('mt19937ar', 'Seed', 1019);
wrap = @(a) mod(a + 180, 360) - 180;
bc = -180:45:135;  nb = numel(bc);  binOf = @(a) mod(round(wrap(a) / 45) + 4, 8) + 1;   % 8 bins centred on bc
cT = [46 184 84] / 255;

conds = {'balanced, all positions', 'all images', 'junction on preferred side of RF', 'junction on opposite side', ...
         'junction near RF', 'junction far from RF'};
nc = numel(conds);
T = nan(nU, nb, nc);  A = nan(nU, nc);
for u = h'
    G = GEO{mk(u)};  th = G.th;  ug = unique(G.grp);  rf = U(u).rf;
    L1 = U(u).sL + U(u).dL / 2;  L2 = U(u).sL - U(u).dL / 2;
    mu = mean([L1; L2]);  L1 = L1 - mu;  L2 = L2 - mu;
    w = rf_len(G.P1, G.L(:, 1), rf, U(u).rfSize) - rf_len(G.P2, G.L(:, 2), rf, U(u).rfSize);
    bal = abs(w) <= prctile(abs(w), 100 / 3);
    vtx = cell2mat(cellfun(@(p) p(1, :), G.P1, 'UniformOutput', false));
    dist = vecnorm(vtx - rf, 2, 2);  nearM = dist <= median(dist(bal));
    sumT = zeros(nb, nc);  nT = zeros(nb, nc);  amp = zeros(1, nc);  nA = zeros(1, nc);
    for sp = 1:NSPLIT
        tr = ismember(G.grp, ug(randperm(rs, numel(ug), floor(numel(ug) / 2))));
        for side = 1:2
            if side == 2, tr = ~tr; end
            te = ~tr;
            b = [cosd(th(tr)), sind(th(tr))] \ U(u).dL(tr);  pr = atan2d(b(2), b(1));
            along = (vtx - rf) * [cosd(pr); sind(pr)];
            sel = {te & bal, te, te & bal & along > 0, te & bal & along <= 0, te & bal & nearM, te & bal & ~nearM};
            for ci = 1:nc
                k = find(sel{ci});
                a1 = wrap(th(k) - pr);  a2 = wrap(a1 + 180);
                ang = [a1; a2];  r = [L1(k); L2(k)];
                bi = binOf(ang);
                sumT(:, ci) = sumT(:, ci) + accumarray(bi, r, [nb 1]);  nT(:, ci) = nT(:, ci) + accumarray(bi, 1, [nb 1]);
                amp(ci) = amp(ci) + sum(r .* cosd(ang));  nA(ci) = nA(ci) + numel(r);
            end
        end
    end
    T(u, :, :) = reshape(sumT ./ nT, 1, nb, nc);
    A(u, :) = 2 * amp ./ nA;            % cosine amplitude of the orientation tuning (z)
end

%% ---- figure ----
f = figure('Units', 'centimeters', 'Position', [2 2 32 15], 'Color', 'w', 'Visible', 'off');
xx = [bc 180];
plotc = @(ax, Y, col, lw, fill) tune_plot(ax, xx, Y, mk(h), col, lw, fill);

% a: tuning with balanced RF coverage vs all images
ax = ms_axes(f, [0.06 0.15 0.25 0.62], S);
plot(ax, [-180 180], [0 0], '-', 'Color', S.light);
h2 = plotc(ax, T(h, :, 2), [0.6 0.6 0.6], 1.4, false);
h1 = plotc(ax, T(h, :, 1), cT, 2, true);
xlim(ax, [-180 180]);  ylim(ax, [-0.15 0.15]);  set(ax, 'XTick', -180:90:180);
xlabel(ax, 'Orientation of the object (distractor \rightarrow target) re preferred (deg)');
ylabel(ax, 'IT response re unit''s mean over orientations (z)');
legend(ax, [h1 h2], {'target and distractor cover the RF equally', 'all images'}, 'Location', 'south', 'Box', 'off', 'FontSize', 8);
title(ax, {'Orientation tuning of the attended object', sprintf('%d / %d units prefer their direction (P = %s)', nnz(A(h, 1) > 0), numel(h), pfmt(signrank(A(h, 1))))}, ...
    'FontSize', 9.5, 'FontWeight', 'normal');
ms_letter(f, ax, 'a', S, 0.045);

% b, c: position invariance
pairs = [3 4; 5 6];  pc = {[0.85 0.45 0.1], [0.2 0.4 0.75]};
ttl = {'Object on either side of the RF', 'Object near or far from the RF'};
for pi = 1:2
    ax = ms_axes(f, [0.38 + (pi - 1) * 0.22, 0.15, 0.18, 0.62], S);
    plot(ax, [-180 180], [0 0], '-', 'Color', S.light);
    hh = gobjects(2, 1);
    for j = 1:2, hh(j) = plotc(ax, T(h, :, pairs(pi, j)), pc{j}, 1.8, true); end
    xlim(ax, [-180 180]);  ylim(ax, [-0.15 0.15]);  set(ax, 'XTick', -180:90:180);
    xlabel(ax, 'Orientation re preferred (deg)');
    if pi == 1, set(ax, 'YTickLabel', get(ax, 'YTickLabel')); end
    legend(ax, hh, conds(pairs(pi, :)), 'Location', 'south', 'Box', 'off', 'FontSize', 7.5);
    title(ax, ttl{pi}, 'FontSize', 9.5, 'FontWeight', 'normal');
    ms_letter(f, ax, char('b' + pi - 1), S, 0.035);
end

% d: per-unit amplitude, preferred side vs opposite side
ax = ms_axes(f, [0.82 0.22 0.16 0.48], S);
lim = [-0.3 0.6];
plot(ax, lim, lim, '-', 'Color', S.light);  plot(ax, lim, [0 0], '-', 'Color', S.light);  plot(ax, [0 0], lim, '-', 'Color', S.light);
ok = h(all(isfinite(A(h, 3:4)), 2));
mkCol = {S.mk.F, S.mk.N};
for u = ok', scatter(ax, A(u, 3), A(u, 4), 14, mkCol{mk(u)}, 'filled', 'MarkerFaceAlpha', 0.6); end
xlim(ax, lim);  ylim(ax, lim);  axis(ax, 'square');
xlabel(ax, 'Tuning, junction on preferred side');  ylabel(ax, 'Tuning, opposite side');
r = corr(A(ok, 3), A(ok, 4), 'Type', 'Spearman');
title(ax, {'Per unit (cosine amplitude, z)', sprintf('both > 0: %d / %d; \\rho = %+.2f', nnz(all(A(ok, 3:4) > 0, 2)), numel(ok), r)}, ...
    'FontSize', 9, 'FontWeight', 'normal');
ms_letter(f, ax, 'd', S, 0.05);

ms_header(f, S, 'Yes: IT units prefer a T-D orientation of the attended object, independent of the RF', ...
    ['With target and distractor covering the RF equally, the response still follows the object''s orientation (a). The preference holds on either side of the RF (b, d) ' ...
     'and both near and far from it (c) - strongest when the junction is far from the RF, which argues against a response to the junction itself.']);
annotation(f, 'textbox', [0.02 0.0 0.96 0.045], 'String', ...
    ['IT, lines, 100 direction-tuned units with a THINGS RF (F 11, N 89); late window 300-500 ms; responses centred per unit. Orientation = direction from distractor to target. ' ...
     'Preferred direction fitted on half of the layouts, tuning on the other half (50 splits); b-d use the balanced images only, split by junction position (along the preferred axis, or by the median distance). ' ...
     'Mean +/- 95% unit bootstrap.'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
ms_save(f, S, 'Fig11_orientation_tuning');
close(f);
for ci = 1:nc
    k = h(isfinite(A(h, ci)));
    fprintf('%-34s amp median %.3f, %d/%d > 0, P %.2g | tuning %s\n', conds{ci}, median(A(k, ci)), nnz(A(k, ci) > 0), numel(k), ...
        signrank(A(k, ci)), mat2str(mean(T(k, :, ci), 1, 'omitnan'), 2));
end
fprintf('side split: both > 0 %d / %d, rho %.2f\n', nnz(all(A(ok, 3:4) > 0, 2)), numel(ok), r);

function hl = tune_plot(ax, xx, Y, mkv, col, lw, fill)
Y = Y - mean(Y, 2, 'omitnan');                  % tuning shape: each unit's curve centred on its own mean
Y = [Y Y(:, 1)];                                % repeat -180 at +180
[m, ci] = ms_bootmean(Y, mkv, 1000);
if fill
    patch(ax, [xx fliplr(xx)], [ci(1, :) fliplr(ci(2, :))], col, 'FaceAlpha', 0.18, 'EdgeColor', 'none');
end
hl = plot(ax, xx, m, '-o', 'Color', col, 'LineWidth', lw, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'w', 'MarkerSize', 5);
end

function W = rf_len(P, L, rf, sz)
W = cellfun(@(p) mean(exp(-sum((p - rf).^2, 2) / (2 * sz^2))), P) .* L;
end

function s = pfmt(p)
if p < 0.001, s = sprintf('%.0e', p); else, s = sprintf('%.3f', p); end
end
