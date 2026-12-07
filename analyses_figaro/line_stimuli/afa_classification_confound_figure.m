%% afa_classification_confound_figure.m
% Figure: the object-oriented / attentional-field split (afa_pub_figure.m) is set by
% visual drive and RF position, not by two attentional mechanisms.
%
% Every unit's late response decomposes exactly into
%   visual drive  b(k)    = mean response to the image over its two target assignments
%   attention     attn(k) = response - b(k)   (+/- half the target-swap difference)
% so the AFA profile of a unit is the sum of a visual-drive profile and an attention
% profile (same quartets, positions, groups and per-unit centring).
%   a-c  AFA profiles of the observed object-oriented and attentional-field units:
%        measured = visual drive + attention
%   d    fraction labelled object-oriented when the classifier sees the measured data,
%        visual drive only, attention only, or visual drive + a pure RF-attention model
%   e    visual-drive gradient along the preferred axis vs RF position along that axis
%
% Input : <resultsDir>/attentional_field/pub/rf_model/AFA_rf_model.mat
%         (afa_rf_model_classification.m)
% Output: <resultsDir>/attentional_field/pub/rf_model/AFA_confound.pdf/.svg/.png + stats

nBoot = 10000;  nGroups = 4;
cfg = config();
inDir = fullfile(cfg.resultsDir, 'attentional_field', 'pub', 'rf_model');
D = load(fullfile(inDir, 'AFA_rf_model.mat'));
U = D.U;  nU = numel(U);  mk = D.mk;  isO = D.objObs > 0.5;  hasRF = D.hasRF;

%% Unit profiles per dataset (position-group means)
sets = {'obs', 'vis', 'att'};
for s = 1:3
    [XP, YP, XA, YA] = deal(nan(nU, nGroups));
    for u = 1:nU
        P = U(u).(sets{s});
        for g = 1:nGroups
            XP(u, g) = mean(P.projPref(P.qGroupP == g));  YP(u, g) = mean(P.actPref_c(P.qGroupP == g));
            XA(u, g) = mean(P.projAntip(P.qGroupA == g)); YA(u, g) = mean(P.actAntip_c(P.qGroupA == g));
        end
    end
    PR.(sets{s}) = struct('XP', XP, 'YP', YP, 'XA', XA, 'YA', YA);
end
rng(1, 'twister');
for c = 1:2
    sel = ternary(c == 1, isO, ~isO);
    W = boot_w(mk(sel), nBoot);  nS = nnz(sel);
    for s = 1:3
        Q = PR.(sets{s});
        yP = Q.YP(sel, :);  yA = Q.YA(sel, :);
        bP = (W.' * yP) / nS;  bA = (W.' * yA) / nS;
        G(c, s) = struct('xP', mean(Q.XP(sel, :)), 'yP', mean(yP), 'ciP', prctile(bP, [2.5 97.5]), ...
                         'xA', mean(Q.XA(sel, :)), 'yA', mean(yA), 'ciA', prctile(bA, [2.5 97.5])); %#ok<SAGROW>
    end
end

%% Label rates and statistics
lab = {'Measured', D.objObs, true(nU, 1); 'Shared part only', D.objVis, true(nU, 1); 'Target-swap part only', D.objAtt, true(nU, 1); ...
       'Shared + RF model', D.objMdl, hasRF};
rate = nan(4, 1);  rateCI = nan(4, 2);
for k = 1:4
    sel = lab{k, 3};  v = double(lab{k, 2}(sel) > 0.5);  rate(k) = mean(v);
    W = boot_w(mk(sel), nBoot);  rateCI(k, :) = prctile((W.' * v) / nnz(sel), [2.5 97.5]);
end
[rhoE, pE] = corr(D.visSlope(hasRF), D.rfAlong(hasRF), 'Type', 'Spearman');
pSlope = ranksum(D.visSlope(isO), D.visSlope(~isO));
pAlong = ranksum(D.rfAlong(hasRF & isO), D.rfAlong(hasRF & ~isO));
[rhoM, pM] = corr(D.objObs(hasRF), D.objMdl(hasRF), 'Type', 'Spearman');
fid = fopen(fullfile(inDir, 'AFA_confound_stats.txt'), 'w');
pr = @(varargin) cellfun(@(f) fprintf(f, varargin{:}), {1, fid}, 'UniformOutput', false);
pr('AFA classification confound figure (units: %d, object %d, field %d; with RF %d)\n', nU, nnz(isO), nnz(~isO), nnz(hasRF));
for k = 1:4, pr('  labelled object-oriented, %-34s %.0f%% [%.0f, %.0f] (n = %d)\n', lab{k, 1}, 100 * rate(k), 100 * rateCI(k, :), nnz(lab{k, 3})); end
pr('  measured vs visual drive + RF-attention model objFrac: rho = %+.2f, p = %.4f\n', rhoM, pM);
pr('  visual-drive slope along preferred axis: object median %+.3f, field %+.3f z/deg, rank-sum p = %.2g (all units)\n', ...
   median(D.visSlope(isO)), median(D.visSlope(~isO)), pSlope);
pr('  RF position along preferred axis: object median %+.2f, field %+.2f deg, rank-sum p = %.3f\n', ...
   median(D.rfAlong(hasRF & isO)), median(D.rfAlong(hasRF & ~isO)), pAlong);
pr('  visual-drive slope vs RF position along preferred axis: rho = %+.2f, p = %.2g (n = %d)\n', rhoE, pE, nnz(hasRF));
for c = 1:2
    for s = 1:3
        pr('  %s %s: pref %s | anti %s\n', ternary(c == 1, 'object', 'field '), sets{s}, mat2str(G(c, s).yP, 2), mat2str(G(c, s).yA, 2));
    end
end
fclose(fid);

%% Figure (183 x 102 mm)
C.obj = [47 111 181] / 255;  C.fld = [200 100 30] / 255;  C.anti = [140 140 140] / 255;  C.ref = [0.8 0.8 0.8];
FS = 6;  FSs = 5;  W = 18.3;  H = 10.2;
fig = figure('Units', 'centimeters', 'Position', [2 2 W H], 'Color', 'w', 'PaperUnits', 'centimeters', ...
    'PaperSize', [W H], 'PaperPosition', [0 0 W H], 'Renderer', 'painters', 'Visible', 'off', ...
    'DefaultTextInterpreter', 'none', 'DefaultAxesTickLabelInterpreter', 'none');
colL = [1.75 5.0 8.25];  wAx = 2.7;  rowB = [5.6 1.05];  hAx = 3.45;
allY = [];  for c = 1:2, for s = 1:3, allY = [allY, G(c, s).ciP(:)', G(c, s).ciA(:)']; end, end %#ok<AGROW>
yl = [floor(min(allY) * 10) / 10 - 0.02, ceil(max(allY) * 10) / 10 + 0.02];
xl = [-4 4];
ttl = {'Measured', 'Shared (visual drive)', 'Target swap'};
for c = 1:2
    colP = ternary(c == 1, C.obj, C.fld);
    for s = 1:3
        ax = axes(fig, 'Units', 'centimeters', 'Position', [colL(s) rowB(c) wAx hAx]);  hold(ax, 'on');
        plot(ax, [0 0], yl, '-', 'Color', C.ref, 'LineWidth', 0.5);  plot(ax, xl, [0 0], '-', 'Color', C.ref, 'LineWidth', 0.5);
        eb(ax, G(c, s).xA, G(c, s).yA, G(c, s).ciA, C.anti, false);
        eb(ax, G(c, s).xP, G(c, s).yP, G(c, s).ciP, colP, true);
        style(ax, FS);  set(ax, 'XLim', xl, 'YLim', yl, 'XTick', -3:3:3, 'YTick', -0.2:0.1:0.2);
        if s > 1, ax.YTickLabel = {}; end
        if c == 1, title(ax, ttl{s}, 'FontSize', FS, 'FontWeight', 'bold'); ax.XTickLabel = {}; end
        if c == 2 && s == 2, xlabel(ax, 'Target-arm position along preferred axis (°)', 'FontSize', FS); end
        if s == 1
            ylabel(ax, 'Activity (z, unit-centred)', 'FontSize', FS);
            text(ax, xl(1) - 3.1, mean(yl), sprintf('%s (n = %d)', ternary(c == 1, 'Object-oriented', 'Attentional field'), ...
                ternary(c == 1, nnz(isO), nnz(~isO))), 'Rotation', 90, 'HorizontalAlignment', 'center', 'FontSize', FS, ...
                'FontWeight', 'bold', 'Color', colP, 'Clipping', 'off');
        end
        if s < 3   % "=" and "+" between columns
            text(ax, xl(2) + 0.075 * diff(xl) / wAx * 4.3, mean(yl), ternary(s == 1, '=', '+'), 'FontSize', 9, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Clipping', 'off');
        end
        if s == 1 && c == 1
            text(ax, xl(2), yl(2), 'Preferred', 'Color', colP, 'FontSize', FSs, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
            text(ax, xl(1) + 0.2, yl(1), 'Anti-preferred', 'Color', C.anti, 'FontSize', FSs, 'VerticalAlignment', 'bottom');
        end
    end
end

% d: fraction labelled object-oriented by input
ax = axes(fig, 'Units', 'centimeters', 'Position', [13.15 rowB(1) 4.9 hAx]);  hold(ax, 'on');
cols = [0.25 0.25 0.25; 0.6 0.6 0.6; 0.6 0.6 0.6; 0.45 0.45 0.45];
for k = 1:4
    barh(ax, 5 - k, 100 * rate(k), 0.6, 'FaceColor', cols(k, :), 'EdgeColor', 'none');
    plot(ax, 100 * rateCI(k, :), [5 - k 5 - k], 'k-', 'LineWidth', 0.6);
end
plot(ax, [50 50], [0.4 4.6], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5);
style(ax, FS);  set(ax, 'YTick', 1:4, 'YTickLabel', flip(lab(:, 1)), 'YLim', [0.4 4.6], 'XLim', [0 100], 'XTick', 0:25:100);
xlabel(ax, 'Units labelled object-oriented (%)', 'FontSize', FS);
ax.YAxis.FontSize = FSs;
text(ax, 100 * rateCI(4, 2) + 2, 1, sprintf('rho = %.2f', rhoM), 'FontSize', FSs, 'VerticalAlignment', 'middle');

% e: visual-drive gradient vs RF position along the preferred axis
ax = axes(fig, 'Units', 'centimeters', 'Position', [13.15 rowB(2) 4.9 hAx]);  hold(ax, 'on');
for c = 1:2
    sel = hasRF & (isO == (c == 1));
    scatter(ax, D.rfAlong(sel), D.visSlope(sel), 6, ternary(c == 1, C.obj, C.fld), 'filled');
end
pp = polyfit(D.rfAlong(hasRF), D.visSlope(hasRF), 1);  xx = [-3 4];
plot(ax, xx, polyval(pp, xx), 'k-', 'LineWidth', 0.75);
plot(ax, xx, [0 0], '-', 'Color', C.ref, 'LineWidth', 0.5);
style(ax, FS);  set(ax, 'XLim', xx);
xlabel(ax, 'RF position along preferred axis (°)', 'FontSize', FS);  ylabel(ax, 'Shared-response gradient (z/°)', 'FontSize', FS);
text(ax, xx(1) + 0.2, ax.YLim(2), {sprintf('rho = %.2f, P %s', rhoE, pstr(pE)), sprintf('n = %d units with RF', nnz(hasRF))}, ...
    'FontSize', FSs, 'VerticalAlignment', 'top');

base = fullfile(inDir, 'AFA_confound');
print(fig, [base '.pdf'], '-dpdf', '-painters');  print(fig, [base '.svg'], '-dsvg', '-painters');  print(fig, [base '.png'], '-dpng', '-r600');
close(fig);
fprintf('saved %s.pdf/.svg/.png\n', base);

%% =====================================================================================
function o = ternary(c, a, b), if c, o = a; else, o = b; end, end

function W = boot_w(mkS, B)
n = numel(mkS);  W = zeros(n, B);
for m = unique(mkS(:)).'
    k = find(mkS == m);
    for b = 1:B, W(:, b) = W(:, b) + accumarray(k(randi(numel(k), numel(k), 1)), 1, [n 1]); end
end
end

function eb(ax, x, y, ci, col, filled)
plot(ax, x, y, '-', 'Color', col, 'LineWidth', 1);
plot(ax, [x; x], ci, '-', 'Color', col, 'LineWidth', 0.6);
if filled, scatter(ax, x, y, 9, col, 'filled');
else, scatter(ax, x, y, 9, 'MarkerEdgeColor', col, 'MarkerFaceColor', 'w', 'LineWidth', 0.6);
end
end

function s = pstr(p)
if p < 1e-4, s = '< 0.0001'; elseif p < 0.001, s = '< 0.001'; else, s = sprintf('%.3f', p); end
end

function style(ax, FS)
set(ax, 'FontName', 'Arial', 'FontSize', FS, 'TickDir', 'out', 'TickLength', [0.025 0.025], 'LineWidth', 0.5, ...
    'Box', 'off', 'XColor', 'k', 'YColor', 'k', 'Layer', 'top');
end
