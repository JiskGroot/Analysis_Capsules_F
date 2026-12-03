%% ms_fig23_coverage_direction.m
% Does a unit's measured preferred direction (AFA fit) follow the direction in which the
% best-covered targets face? IT, lines, direction-tuned units with a THINGS RF (as Fig21).
% Per unit, ALL quartets (not only the +/-30 deg ones):
%   each quartet = one geometry shown with either arm as the target -> two displays:
%     display 1: target faces td        (targetDirDeg: distractor midpoint -> target midpoint)
%     display 2: target faces td + 180  (same image, arms swapped)
%   coverage of a display = length of its target arm inside the RF circle (THINGS centre,
%   radius RF_R x THINGS size).
% Displays are ranked by coverage; the 'coverage direction' of the unit is the circular mean
% facing direction of its top TOPF fraction of displays. Compared with the measured
% preferred direction (FitLate.prefDeg, fitted on the responses).
% Also: coverage-weighted direction (sum of cov x unit vector over all displays) and its
% strength R (0 = coverage does not depend on facing direction, 1 = only one direction covered).
S = ms_style();
if ~exist('RF_R', 'var'), RF_R = 1; end
TOPF = 0.25;  PPD = struct('F', 38.05, 'N', 44.82);
cfg0 = config();
U = struct('monkey', {}, 'chan', {}, 'rf', {}, 'r', {}, 'pref', {}, 'dir', {}, 'cov', {}, ...
    'covDir', {}, 'topDir', {}, 'R', {}, 'J', {}, 'TE', {}, 'DE', {});
for iMonkey = 1:2
    if iMonkey == 1, M = 'F';  cfg = config_figaro(); else, M = 'N';  cfg = config(); end
    ppd = PPD.(M);
    BASE = load(fullfile(cfg.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', M)), 'OUT').OUT;
    FitLate = BASE.FitLate;  RFrange = BASE.RFrange(:);
    pv = [FitLate.pValueApprox].';  prefAll = mod([FitLate.prefDeg].', 360);
    AC = load(fullfile(cfg.matDir, sprintf('Tall_IT_lines_%s.mat', M)), 'ALLCOORDS').ALLCOORDS;
    sn = fieldnames(AC);  [~, o] = sort(cellfun(@(x) sscanf(x, 'stim_%d'), sn));  sn = sn(o);  nStim = numel(sn);
    G = zeros(nStim, 6);
    for k = 1:nStim, a = AC.(sn{k});  G(k, :) = double([a.s(:)' a.t_fig(:)' a.t_back(:)']) / ppd; end
    QT = BASE.QuartetTable;  ref = double(QT.stimRef(:));  td = mod(double(QT.targetDirDeg(:)), 360);
    ok = ref + 1 <= nStim;  ref = ref(ok);  td = td(ok);
    kDisp = [ref; ref + 1];  dirDisp = [td; mod(td + 180, 360)];       % displays and their facing direction
    RF = load(fullfile(cfg0.matDir, sprintf('THINGS_RF1s_%s.mat', M)), 'all_centrex', 'all_centrey', 'all_szx');
    for i = find(isfinite(pv) & pv < 0.05)'
        ch = RFrange(i);  rf = [RF.all_centrex(ch), RF.all_centrey(ch)] / ppd;  r = RF_R * RF.all_szx(ch) / ppd;
        if ~(all(isfinite(rf)) && isfinite(r) && r > 0), continue; end
        cv = arrayfun(@(k) seg_in_circle(G(k, 1:2), G(k, 3:4), rf, r), kDisp);
        if sum(cv) == 0, continue; end
        z = sum(cv .* exp(1i * deg2rad(dirDisp)));
        [~, srt] = sort(cv, 'descend');  top = srt(1:round(TOPF * numel(cv)));
        U(end + 1) = struct('monkey', iMonkey, 'chan', ch, 'rf', rf, 'r', r, 'pref', prefAll(i), 'dir', dirDisp, 'cov', cv, ...
            'covDir', mod(rad2deg(angle(z)), 360), 'topDir', mod(rad2deg(angle(sum(exp(1i * deg2rad(dirDisp(top)))))), 360), ...
            'R', abs(z) / sum(cv), 'J', G(kDisp, 1:2), 'TE', G(kDisp, 3:4), 'DE', G(kDisp, 5:6)); %#ok<SAGROW>
    end
end
nU = numel(U);  mk = [U.monkey]';  pref = [U.pref]';  topDir = [U.topDir]';  covDir = [U.covDir]';  Rc = [U.R]';
rfAll = reshape([U.rf], 2, [])';  rfAng = mod(atan2d(rfAll(:, 2), rfAll(:, 1)), 360);  ecc = vecnorm(rfAll, 2, 2);
angd = @(a, b) mod(a - b + 180, 360) - 180;
dTop = angd(pref, topDir);  dCov = angd(pref, covDir);
% statistics: mean cos of the difference; permutation (shuffle preferred directions across units within monkey)
rs = RandStream('mt19937ar', 'Seed', 3);  nPerm = 10000;
mcTop = mean(cosd(dTop));  mcCov = mean(cosd(dCov));  nullTop = zeros(nPerm, 1);  nullCov = nullTop;
for b = 1:nPerm
    pp = pref;
    for g = 1:2, k = find(mk == g);  pp(k) = pref(k(randperm(rs, numel(k)))); end
    nullTop(b) = mean(cosd(angd(pp, topDir)));  nullCov(b) = mean(cosd(angd(pp, covDir)));
end
pTop = (1 + nnz(nullTop >= mcTop)) / (nPerm + 1);  pCov = (1 + nnz(nullCov >= mcCov)) / (nPerm + 1);
fprintf('%d units (F %d, N %d), RF radius %g x size\n', nU, nnz(mk == 1), nnz(mk == 2), RF_R);
fprintf('top-%d%% direction vs measured pref: mean cos %.2f (perm P %.4f), |diff| median %.0f deg, %d/%d within 45 deg, %d/%d beyond 135 deg\n', ...
    100 * TOPF, mcTop, pTop, median(abs(dTop)), nnz(abs(dTop) <= 45), nU, nnz(abs(dTop) >= 135), nU);
fprintf('coverage-weighted direction vs pref: mean cos %.2f (perm P %.4f)\n', mcCov, pCov);
fprintf('coverage direction vs RF polar angle: mean cos %.2f\n', mean(cosd(angd(covDir, rfAng))));
strong = Rc >= median(Rc);
fprintf('strong coverage bias (R >= %.2f): mean cos %.2f (n %d); weak: %.2f (n %d); ranksum P %.3g\n', median(Rc), ...
    mean(cosd(dCov(strong))), nnz(strong), mean(cosd(dCov(~strong))), nnz(~strong), ranksum(cosd(dCov(strong)), cosd(dCov(~strong))));
for g = 1:2, k = mk == g; fprintf('  monkey %d: mean cos (top) %.2f, (weighted) %.2f, n %d\n', g, mean(cosd(dTop(k))), mean(cosd(dCov(k))), nnz(k)); end
[rhoR, pR] = corr(Rc, cosd(dCov), 'Type', 'Spearman');
fprintf('alignment vs coverage-bias strength: rho %.2f P %.3g\n', rhoR, pR);

%% ---- figure ------------------------------------------------------------------------------
cT = [46 184 84] / 255;  cD = [140 71 184] / 255;  cRF = S.rf;  cCov = [0.80 0.25 0.12];  cMk = {S.mk.F, S.mk.N};
f = figure('Units', 'centimeters', 'Position', [2 2 34 22], 'Color', 'w', 'Visible', 'off');
% a: two example N units (peripheral RF with strong coverage bias; central RF with weak bias)
kN = find(mk == 2);
[~, i1] = max(Rc(kN) .* (ecc(kN) > 2));  ex1 = kN(i1);
[~, i2] = min(ecc(kN));  ex2 = kN(i2);
exs = [ex1 ex2];  exT = {'Example 1: RF off-centre', 'Example 2: RF near fixation'};
for e = 1:2
    u = U(exs(e));  nTop = round(TOPF * numel(u.cov));  [~, srt] = sort(u.cov, 'descend');
    % a1: sorted coverage with facing directions (arrows)
    ax = ms_axes(f, [0.04 + (e - 1) * 0.30, 0.66, 0.26, 0.17], S);
    n = numel(srt);
    bar(ax, 1:n, u.cov(srt), 1, 'FaceColor', [0.82 0.82 0.82], 'EdgeColor', 'none');
    bar(ax, 1:nTop, u.cov(srt(1:nTop)), 1, 'FaceColor', cT, 'EdgeColor', 'none');
    yl = [0 max(u.cov) * 1.1];  ylim(ax, yl);  xlim(ax, [0 n + 1]);  ax.XTick = [];
    ylabel(ax, ['Target in RF (' char(176) ')']);
    % strip of arrows under the bars: facing direction of every 8th display (equal aspect)
    axs = axes(f, 'Position', [ax.Position(1), ax.Position(2) - 0.045, ax.Position(3), 0.04]);  hold(axs, 'on');
    step = 8;  xlim(axs, [0 n + 1]);  ylim(axs, [-step step] * 0.6);  axs.DataAspectRatio = [1 1 1];  axis(axs, 'off');
    for j = 1:step:n
        th = u.dir(srt(j));  L = 0.85 * step;  col = S.ink;  if j <= nTop, col = cT * 0.8; end
        quiver(axs, j - 0.5 * L * cosd(th), -0.5 * L * sind(th), L * cosd(th), L * sind(th), 0, 'Color', col, 'LineWidth', 0.9, 'MaxHeadSize', 1.5);
    end
    text(axs, n / 2, -step * 0.6, 'displays, sorted by coverage  ', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 8, 'FontName', S.font);
    title(ax, {exT{e}, sprintf('arrows: direction the target faces; green = top %d%%', 100 * TOPF)}, 'FontSize', 8.5, 'FontWeight', 'normal');
    if e == 1, ms_letter(f, ax, 'a', S, 0.03); end
    % a2: RF with the top displays' target arms
    ax = ms_axes(f, [0.04 + (e - 1) * 0.30, 0.36, 0.12, 0.22], S);
    th = linspace(0, 2 * pi, 100);
    fill(ax, u.rf(1) + u.r * cos(th), u.rf(2) + u.r * sin(th), cRF, 'FaceAlpha', 0.08, 'EdgeColor', cRF, 'LineWidth', 1);
    for j = srt(1:nTop)'
        plot(ax, [u.J(j, 1) u.DE(j, 1)], [u.J(j, 2) u.DE(j, 2)], '-', 'Color', [cD 0.3], 'LineWidth', 0.5);
        plot(ax, [u.J(j, 1) u.TE(j, 1)], [u.J(j, 2) u.TE(j, 2)], '-', 'Color', [cT 0.7], 'LineWidth', 0.9);
    end
    plot(ax, 0, 0, 'k+', 'MarkerSize', 6, 'LineWidth', 0.9);
    axis(ax, 'equal');  xlim(ax, [-10 10]);  ylim(ax, [-10 10]);  ax.XColor = 'none';  ax.YColor = 'none';
    title(ax, sprintf('top %d%% displays', 100 * TOPF), 'FontSize', 8, 'FontWeight', 'normal');
    % a3: polar histogram of top directions + measured pref + coverage direction
    axp = polaraxes(f, 'Position', [0.165 + (e - 1) * 0.30, 0.37, 0.12, 0.19]);  hold(axp, 'on');
    polarhistogram(axp, deg2rad(u.dir(srt(1:nTop))), deg2rad(-15:30:345), 'FaceColor', cT, 'EdgeColor', 'w', 'FaceAlpha', 0.8);
    rl = axp.RLim(2);
    polarplot(axp, deg2rad(u.pref) * [1 1], [0 rl], '-', 'Color', S.ink, 'LineWidth', 2);
    polarplot(axp, deg2rad(u.topDir) * [1 1], [0 rl], '--', 'Color', cCov, 'LineWidth', 1.6);
    axp.RTickLabel = {};  axp.ThetaTick = 0:90:270;  axp.FontSize = 7;
    title(axp, sprintf('pref. %.0f%s vs top %.0f%s', u.pref, char(176), u.topDir, char(176)), 'FontSize', 8, 'FontWeight', 'normal');
end
axL = axes(f, 'Position', [0.04 0.30 0.56 0.03]);  axis(axL, 'off');  hold(axL, 'on');  xlim(axL, [0 100]);  ylim(axL, [0 1]);
plot(axL, [0 3], [0.5 0.5], '-', 'Color', cT, 'LineWidth', 2);  text(axL, 4, 0.5, 'target arm (top displays)', 'FontSize', 8, 'FontName', S.font);
plot(axL, [30 33], [0.5 0.5], '-', 'Color', [cD 0.4], 'LineWidth', 1);  text(axL, 34, 0.5, 'distractor arm', 'FontSize', 8, 'FontName', S.font);
plot(axL, 50, 0.5, 'o', 'MarkerSize', 9, 'Color', cRF, 'LineWidth', 1.2);  text(axL, 52, 0.5, 'RF', 'FontSize', 8, 'FontName', S.font);
plot(axL, [58 62], [0.5 0.5], '-', 'Color', S.ink, 'LineWidth', 2);  text(axL, 63, 0.5, 'measured preferred direction', 'FontSize', 8, 'FontName', S.font);
plot(axL, [84 88], [0.5 0.5], '--', 'Color', cCov, 'LineWidth', 1.6);  text(axL, 89, 0.5, 'top-display direction', 'FontSize', 8, 'FontName', S.font);

% b: scatter top direction vs measured preferred direction (all units)
ax = ms_axes(f, [0.66 0.50 0.25 0.34], S);
fill(ax, [-30 0 0 -30], [-30 -30 390 390], [0.97 0.97 0.97], 'EdgeColor', 'none');  fill(ax, [360 390 390 360], [-30 -30 390 390], [0.97 0.97 0.97], 'EdgeColor', 'none');
fill(ax, [-30 390 390 -30], [-30 -30 0 0], [0.97 0.97 0.97], 'EdgeColor', 'none');  fill(ax, [-30 390 390 -30], [360 360 390 390], [0.97 0.97 0.97], 'EdgeColor', 'none');
for sh = [-360 0 360], plot(ax, [-30 390], [-30 390] + sh, '-', 'Color', S.light, 'LineWidth', 4); end
for g = 1:2, k = mk == g;
    for sx = [-360 0 360], for sy = [-360 0 360]
        scatter(ax, topDir(k) + sx, pref(k) + sy, 16 + 50 * Rc(k) / max(Rc), cMk{g}, 'filled', 'MarkerFaceAlpha', 0.7 - 0.45 * (sx ~= 0 || sy ~= 0), 'MarkerEdgeColor', 'w'); end, end
end
axis(ax, 'square');  xlim(ax, [-30 390]);  ylim(ax, [-30 390]);  set(ax, 'XTick', 0:90:360, 'YTick', 0:90:360);
xlabel(ax, ['Direction of best-covered targets (' char(176) ')']);  ylabel(ax, ['Measured preferred direction (' char(176) ')']);
title(ax, sprintf('%d units; mean cos(diff) = %.2f, P = %s', nU, mcTop, pfmt(pTop)), 'FontSize', 9, 'FontWeight', 'normal');
text(ax, 1.03, 0.98, 'monkey F', 'Units', 'normalized', 'Color', cMk{1}, 'FontWeight', 'bold', 'VerticalAlignment', 'top', 'FontSize', 8.5);
text(ax, 1.03, 0.91, 'monkey N', 'Units', 'normalized', 'Color', cMk{2}, 'FontWeight', 'bold', 'VerticalAlignment', 'top', 'FontSize', 8.5);
text(ax, 1.03, 0.82, {'size =', 'coverage bias R', '', 'shaded margins:', 'wrapped copies', '(0 = 360)'}, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 7.5, 'Color', S.grey);
ms_letter(f, ax, 'b', S, 0.05);

% c: histogram of the difference
ax = ms_axes(f, [0.07 0.10 0.24 0.15], S);
ed = -180:30:180;
histogram(ax, dTop, ed, 'FaceColor', S.ink, 'EdgeColor', 'w');
xlim(ax, [-180 180]);  set(ax, 'XTick', -180:90:180);
xlabel(ax, ['Measured pref. ' char(8722) ' best-covered direction (' char(176) ')']);  ylabel(ax, 'Units');
title(ax, sprintf('%d/%d within %s45%s; %d/%d opposite (>135%s)', nnz(abs(dTop) <= 45), nU, char(177), char(176), nnz(abs(dTop) >= 135), nU, char(176)), ...
    'FontSize', 8.5, 'FontWeight', 'normal');
ms_letter(f, ax, 'c', S, 0.05);

% d: alignment vs coverage-bias strength
ax = ms_axes(f, [0.40 0.10 0.24 0.15], S);
plot(ax, [0 1], [0 0], '-', 'Color', S.light);
for g = 1:2, k = mk == g;  scatter(ax, Rc(k), cosd(dCov(k)), 16, cMk{g}, 'filled', 'MarkerFaceAlpha', 0.7); end
xlim(ax, [0 max(Rc) * 1.05]);  ylim(ax, [-1.05 1.05]);
xlabel(ax, 'Coverage bias R (0 = all directions equal)');  ylabel(ax, 'cos(pref. − coverage dir.)');
title(ax, sprintf('\\rho = %+.2f, P = %s', rhoR, pfmt(pR)), 'FontSize', 8.5, 'FontWeight', 'normal');
ms_letter(f, ax, 'd', S, 0.05);

% e: notes
annotation(f, 'textbox', [0.69 0.08 0.29 0.20], 'String', { ...
    'How to read this', '', ...
    'Each quartet is one image shown twice: once with each arm as the target. So every image gives two displays with opposite facing directions, and one of them puts more target in the RF.', '', ...
    'If coverage drove the preferred direction, the points in b would lie on the diagonal, and more so for units with a strong coverage bias (d).'}, ...
    'EdgeColor', [0.85 0.85 0.85], 'FontName', S.font, 'FontSize', 8.5, 'Color', S.ink, 'VerticalAlignment', 'top');

ms_header(f, S, 'Do units prefer the direction in which the best-covered targets face?', ...
    sprintf(['Partly. Mean cos(preferred %s best-covered direction) = %.2f (P = %s): %d/%d units within %s45%s, %d/%d opposite ' ...
    '(coverage-weighted: %.2f). Alignment vs how strongly coverage depends on direction: %s = %+.2f (P = %s, d).'], char(8722), mcTop, pfmt(pTop), nnz(abs(dTop) <= 45), nU, char(177), char(176), ...
    nnz(abs(dTop) >= 135), nU, mcCov, char(961), rhoR, pfmt(pR)));
annotation(f, 'textbox', [0.02 0.0 0.96 0.03], 'String', sprintf(['IT, lines, direction-tuned units with a THINGS RF. All AFA quartets, both target assignments. ' ...
    'Coverage = target-arm length inside a circle at the THINGS centre, radius %g x THINGS size. Best-covered direction = circular mean facing direction of the top %d%% displays. ' ...
    'Facing direction = from distractor midpoint to target midpoint (as the preferred-direction fit). P: permutation of preferred directions across units within monkey (10,000).'], ...
    RF_R, 100 * TOPF), 'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
nm = 'Fig23_coverage_direction';  if RF_R ~= 1, nm = sprintf('%s_r%g', nm, RF_R); end
ms_save(f, S, nm);  close(f);
fprintf('saved %s\n', nm);

function L = seg_in_circle(p0, p1, c, r)
d = p1 - p0;  f0 = p0 - c;  a = d * d';  b = 2 * f0 * d';  cc = f0 * f0' - r ^ 2;  disc = b ^ 2 - 4 * a * cc;
if a == 0 || disc <= 0, L = 0; return; end
t = min(max(sort([(-b - sqrt(disc)) (-b + sqrt(disc))] / (2 * a)), 0), 1);  L = max(t(2) - t(1), 0) * sqrt(a);
end

function s = pfmt(p)
if p < 1e-4, s = '< 1e-4'; elseif p < 0.001, s = sprintf('%.0e', p); else, s = sprintf('%.3f', p); end
end
