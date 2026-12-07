%% afa_axis_bias.m
% Do object-oriented and attentional-field IT units (afa_pub_figure.m) differ in
% the axis of their preferred / anti-preferred target direction?
%
% Input : <resultsDir>/attentional_field/pub[_x<deg>]/AFA_units.mat (afa_pub_figure.m,
%         run with AFA_UNITS_ONLY = true): per unit monkey, prefDeg (preferred target
%         direction = distractor-arm end -> target-arm end, ALLCOORDS frame), nKept,
%         objFrac (fraction of CV iterations in which separate fits win AIC).
% Units : object-oriented if objFrac > 0.5, attentional field otherwise.
% Axis  : prefDeg mod 180. Indices on the doubled angle: HV = cos(2*theta)
%         (+1 horizontal, -1 vertical), OB = sin(2*theta) (+/-1 obliques).
% Tests : rank-sum of HV and OB between groups; permutation test (stratified by
%         monkey) on the difference of the mean doubled-angle vectors; correlation of
%         objFrac with HV and circular-linear correlation of objFrac with 2*theta;
%         4-bin axis contingency (chi-square, permutation p). Same for the direction
%         itself (cos theta: right vs left, sin theta: vertical sign).
% Output: <dir>/axis_bias/AFA_axis_bias.png/.pdf/.svg and AFA_axis_bias_stats.txt

if ~exist('AFA_X_DEG', 'var'), AFA_X_DEG = 30; end
YDOWN = false;         % ALLCOORDS is Cartesian: +y = up (render_stim_with_masks2: row = H/2 - y)
nPerm = 10000;

cfg = config();
inDir = fullfile(cfg.resultsDir, 'attentional_field', 'pub');
if AFA_X_DEG ~= 30, inDir = sprintf('%s_x%d', inDir, AFA_X_DEG); end
outDir = fullfile(inDir, 'axis_bias');
if ~exist(outDir, 'dir'), mkdir(outDir); end
U = load(fullfile(inDir, 'AFA_units.mat')).Units;

th  = mod(U.prefDeg, 360);
ax  = mod(th, 180);
isO = U.objFrac > 0.5;
mk  = U.monkey;
HV  = cosd(2 * th);  OB = sind(2 * th);
LR  = cosd(th);      UD = sind(th);         % +LR = target to the right; +UD = +y
axBin = mod(round(ax / 45), 4);             % 0 horizontal, 1 45 deg, 2 vertical, 3 135 deg

fid = fopen(fullfile(outDir, 'AFA_axis_bias_stats.txt'), 'w');
pr = @(varargin) cellfun(@(f) fprintf(f, varargin{:}), {1, fid}, 'UniformOutput', false);
pr('Axis of the preferred target direction, object-oriented vs attentional-field units (window +/-%d deg)\n', AFA_X_DEG);
pr('Object-oriented = objFrac > 0.5 (separate fits win AIC in most of %d CV iterations). y axis: %s.\n', ...
   max(U.nCV), ternary(YDOWN, '+y = down on screen', '+y = up'));
pr('HV = cos(2 theta): +1 horizontal axis, -1 vertical. OB = sin(2 theta). Axis bins: H [-22.5 22.5), 45, V, 135 deg (ALLCOORDS angles).\n\n');

rng(7, 'twister');
sets = {'FN', true(height(U), 1); 'F', mk == 1; 'N', mk == 2};
for s = 1:3
    use = sets{s, 2};
    o = use & isO;  f = use & ~isO;
    pr('==== %s: n = %d (object %d, field %d) ====\n', sets{s, 1}, nnz(use), nnz(o), nnz(f));
    pr('  objFrac: median %.2f; units with 0.3 < objFrac < 0.7 (ambiguous): %d\n', median(U.objFrac(use)), nnz(use & U.objFrac > 0.3 & U.objFrac < 0.7));
    pr('  nKept quartets: object median %.0f, field median %.0f (rank-sum p = %.3f)\n', ...
       median(U.nKept(o)), median(U.nKept(f)), ranksum(U.nKept(o), U.nKept(f)));
    % axis vectors on the doubled angle
    grpNames = {'object', 'field'};  grpSel = {o, f};
    for k = 1:2
        sel = grpSel{k};  z = mean(exp(1i * deg2rad(2 * th(sel))));
        pr('  %-7s axis: mean doubled-angle vector length %.2f at %.0f deg axis; Rayleigh p = %.3f; HV mean %+.2f, OB mean %+.2f\n', ...
           grpNames{k}, abs(z), mod(rad2deg(angle(z)) / 2, 180), rayleigh_p(2 * th(sel)), mean(HV(sel)), mean(OB(sel)));
    end
    pr('  HV object vs field: rank-sum p = %.3f | OB: p = %.3f\n', ranksum(HV(o), HV(f)), ranksum(OB(o), OB(f)));
    pr('  LR (cos theta) object vs field: p = %.3f (means %+.2f / %+.2f) | UD (sin theta): p = %.3f (means %+.2f / %+.2f)\n', ...
       ranksum(LR(o), LR(f)), mean(LR(o)), mean(LR(f)), ranksum(UD(o), UD(f)), mean(UD(o)), mean(UD(f)));
    % permutation (labels shuffled within monkey) on the axis-vector and direction-vector differences
    idx = find(use);  lab = isO(idx);  mku = mk(idx);
    [dObs2, dObs1] = vec_diff(th(idx), lab);
    dP2 = zeros(nPerm, 1);  dP1 = dP2;  chiP = dP2;
    tab = crosstab_counts(axBin(idx), lab);  chiObs = chi2_stat(tab);
    for p = 1:nPerm
        lp = lab;
        for m = unique(mku).', k = find(mku == m); lp(k) = lab(k(randperm(numel(k)))); end
        [dP2(p), dP1(p)] = vec_diff(th(idx), lp);
        chiP(p) = chi2_stat(crosstab_counts(axBin(idx), lp));
    end
    pr('  Permutation (within monkey, %d): axis-vector difference p = %.3f; direction-vector difference p = %.3f\n', ...
       nPerm, mean(dP2 >= dObs2), mean(dP1 >= dObs1));
    pr('  Axis bins [H 45 V 135]  object: %s  field: %s  (chi2 = %.2f, permutation p = %.3f)\n', ...
       mat2str(tab(:, 2).'), mat2str(tab(:, 1).'), chiObs, mean(chiP >= chiObs));
    % continuous label
    [rS, pS] = corr(U.objFrac(use), HV(use), 'Type', 'Spearman');
    [rcl, pcl] = circlin_corr(deg2rad(2 * th(use)), U.objFrac(use));
    pr('  objFrac vs HV: Spearman rho = %+.2f (p = %.3f); circular-linear r(objFrac, 2 theta) = %.2f (p = %.3f)\n', rS, pS, rcl, pcl);
    % sampling: all units, regardless of label
    pr('  All units axis bins [H 45 V 135]: %s\n\n', mat2str(sum(tab, 2).'));
end
fclose(fid);

%% Figure
C.obj = [47 111 181] / 255;  C.fld = [200 100 30] / 255;  C.F = [0.35 0.35 0.35];  C.N = [0.65 0.65 0.65];
fig = figure('Units', 'centimeters', 'Position', [2 2 18.3 6.2], 'Color', 'w', 'Visible', 'off');
edges = deg2rad(-15:30:345);
for k = 1:2
    if k == 1, sel = isO; col = C.obj; ttl = sprintf('Object-oriented (n = %d)', nnz(isO));
    else,      sel = ~isO; col = C.fld; ttl = sprintf('Attentional field (n = %d)', nnz(~isO));
    end
    pax = polaraxes(fig, 'Units', 'centimeters', 'Position', [0.6 + (k - 1) * 4.6, 0.8, 3.7, 3.7]);
    polarhistogram(pax, deg2rad(th(sel)), edges, 'FaceColor', col, 'EdgeColor', 'w', 'FaceAlpha', 1, 'LineWidth', 0.5);
    hold(pax, 'on');
    z = mean(exp(1i * deg2rad(2 * th(sel))));  aDir = angle(z) / 2;  rl = max(rlim(pax)) * abs(z);
    polarplot(pax, [aDir aDir + pi; aDir aDir + pi], [rl rl; 0 0] .* [1 1], '-', 'Color', 'k', 'LineWidth', 1.5);
    set(pax, 'ThetaZeroLocation', 'right', 'ThetaDir', ternary(YDOWN, 'clockwise', 'counterclockwise'), ...
        'FontName', 'Arial', 'FontSize', 6, 'ThetaTick', 0:90:270, 'ThetaTickLabel', {'right', 'down', 'left', 'up'}, ...
        'GridColor', [0.7 0.7 0.7], 'LineWidth', 0.5);
    if ~YDOWN, pax.ThetaTickLabel = {'right', 'up', 'left', 'down'}; end
    title(pax, ttl, 'FontSize', 7, 'FontWeight', 'bold', 'Color', col);
end
% objFrac vs axis
a3 = axes(fig, 'Units', 'centimeters', 'Position', [10.4 1.2 3.4 3.6]);  hold(a3, 'on');
for m = 1:2
    sel = mk == m;
    scatter(a3, ax(sel), U.objFrac(sel), 9, C.(ternary(m == 1, 'F', 'N')), 'filled', 'MarkerFaceAlpha', 0.8);
end
plot(a3, [0 180], [0.5 0.5], '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5);
set(a3, 'XLim', [0 180], 'XTick', 0:45:180, 'XTickLabel', {'H', '45', 'V', '135', 'H'}, 'YLim', [0 1], ...
    'FontName', 'Arial', 'FontSize', 6, 'TickDir', 'out', 'Box', 'off', 'LineWidth', 0.5, 'Layer', 'top');
xlabel(a3, 'Preferred axis', 'FontSize', 7);  ylabel(a3, 'Fraction CV object-oriented', 'FontSize', 7);
text(a3, 175, 0.97, 'F', 'Color', C.F, 'FontSize', 6, 'HorizontalAlignment', 'right', 'FontName', 'Arial');
text(a3, 175, 0.89, 'N', 'Color', C.N, 'FontSize', 6, 'HorizontalAlignment', 'right', 'FontName', 'Arial');
% axis-bin proportions
a4 = axes(fig, 'Units', 'centimeters', 'Position', [15 1.2 3 3.6]);  hold(a4, 'on');
tabAll = crosstab_counts(axBin, isO);  pr4 = tabAll ./ sum(tabAll, 1);
b = bar(a4, 1:4, pr4(:, [2 1]), 'grouped', 'EdgeColor', 'none', 'BarWidth', 0.85);
b(1).FaceColor = C.obj;  b(2).FaceColor = C.fld;
set(a4, 'XTick', 1:4, 'XTickLabel', {'H', '45', 'V', '135'}, 'FontName', 'Arial', 'FontSize', 6, ...
    'TickDir', 'out', 'Box', 'off', 'LineWidth', 0.5, 'YLim', [0 0.5]);
ylabel(a4, 'Fraction of units', 'FontSize', 7);  xlabel(a4, 'Preferred axis', 'FontSize', 7);
base = fullfile(outDir, 'AFA_axis_bias');
print(fig, [base '.png'], '-dpng', '-r300');  print(fig, [base '.pdf'], '-dpdf', '-vector');
print(fig, [base '.svg'], '-dsvg');
fprintf('saved %s.png/.pdf/.svg\n', base);

%% =====================================================================================
function out = ternary(c, a, b), if c, out = a; else, out = b; end, end

function [d2, d1] = vec_diff(thDeg, lab)
z2 = @(s) mean(exp(1i * deg2rad(2 * thDeg(s))));  z1 = @(s) mean(exp(1i * deg2rad(thDeg(s))));
d2 = abs(z2(lab) - z2(~lab));  d1 = abs(z1(lab) - z1(~lab));
end

function T = crosstab_counts(bin, lab)
T = zeros(4, 2);
for b = 0:3, T(b + 1, 1) = nnz(bin == b & ~lab); T(b + 1, 2) = nnz(bin == b & lab); end
end

function c = chi2_stat(T)
E = sum(T, 2) * sum(T, 1) / sum(T(:));  ok = E > 0;
c = sum((T(ok) - E(ok)).^2 ./ E(ok));
end

function p = rayleigh_p(thDeg)
n = numel(thDeg);  R = abs(sum(exp(1i * deg2rad(thDeg))));  Z = R^2 / n;
p = exp(sqrt(1 + 4 * n + 4 * (n^2 - R^2)) - (1 + 2 * n));
p = min(max(p, 0), 1);  if ~isfinite(p), p = exp(-Z); end
end

function [r, p] = circlin_corr(alpha, x)
% Mardia/Fisher circular-linear correlation; p from chi2 with 2 df
rxs = corr(x, sin(alpha));  rxc = corr(x, cos(alpha));  rcs = corr(sin(alpha), cos(alpha));
r = sqrt((rxc^2 + rxs^2 - 2 * rxc * rxs * rcs) / (1 - rcs^2));
p = 1 - chi2cdf(numel(x) * r^2, 2);
end
