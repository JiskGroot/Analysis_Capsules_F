%% afa_axis_rf_figure.m
% Publication figure: does the axis of attentional preference differ between
% object-oriented and attentional-field IT units, and is the preferred direction
% explained by the unit's receptive field (RF)?  Lines dataset, F+N pooled,
% +/-30 deg direction window (the main AFA analysis).
%
% Inputs
%   <resultsDir>/attentional_field/pub/AFA_units.mat   afa_pub_figure.m, AFA_UNITS_ONLY = true
%       per unit: monkey, chan (array channel), prefDeg (preferred target direction,
%       Cartesian, +y = up), objFrac (fraction of 100 CV iterations in which separate
%       fits win AIC). Object-oriented = objFrac > 0.5.
%   Attention_TargetSide_Tuning_IT_directiondelta_<F|N>.mat   quartets and late deltas
%       (pair A - pair B; pair A target = t_fig arm of stimRef, theta = its direction)
%   Tall_IT_lines_<F|N>.mat   ALLCOORDS (stimulus geometry, px, Cartesian)
%   THINGS_RF1s_<F|N>.mat     RF centres and sizes (px offsets from fixation, Cartesian)
%
% Analyses
%   Axis      HV = cos(2 theta) (+1 horizontal, -1 vertical), 4 axis bins; direction
%             LR = cos(theta) (+1 target to the right). Group differences: label
%             permutation within monkey.
%   RF model  pure spatial attention: the gain on a quartet is the RF-weighted length
%             of the target arm minus that of the distractor arm (Gaussian RF at the
%             THINGS centre, sigma = THINGS size; sigma 2 and 4 deg as controls). Its
%             cosine fit over the quartet directions gives the RF-predicted preferred
%             direction; r(obs, pred) correlates the measured and predicted quartet
%             deltas. Specificity: RFs shuffled across units within monkey (keeps the
%             population RF distribution, breaks the unit-RF pairing).
%   CIs       unit bootstrap within monkey (and group), 10000 resamples.
%
% Outputs (<resultsDir>/attentional_field/pub/axis_rf/)
%   AFA_axis_rf.pdf/.svg/.png   183 mm Nature page (letters added by afa_axis_rf_layout.jsx)
%   AFA_axis_rf_stats.txt       every number behind the figure, per monkey

nPerm = 10000;  nBoot = 10000;
PPD = [22.85 25.86];  mkn = 'FN';
cfg = config();
inDir  = fullfile(cfg.resultsDir, 'attentional_field', 'pub');
outDir = fullfile(inDir, 'axis_rf');
if ~exist(outDir, 'dir'), mkdir(outDir); end
U = load(fullfile(inDir, 'AFA_units.mat')).Units;
nU = height(U);
th  = mod(U.prefDeg, 360);  mk = U.monkey;  isO = U.objFrac > 0.5;
HV = cosd(2 * th);  LR = cosd(th);
axBin = mod(round(mod(th, 180) / 45), 4) + 1;          % 1 H, 2 45 deg, 3 V, 4 135 deg

%% RF-predicted preference per unit
sigList = [NaN 2 4];                                   % NaN = THINGS size
[rfx, rfy, rfs] = deal(nan(nU, 1));
prefRF = nan(nU, 3);  rObs = nan(nU, 1);
DP = cell(nU, 1);  DO = cell(nU, 1);  THq = cell(2, 1);
for m = 1:2
    if m == 1, c = config_figaro(); else, c = config(); end
    B = load(fullfile(c.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', mkn(m))), 'OUT').OUT;
    G = load(fullfile(c.matDir, sprintf('Tall_IT_lines_%s.mat', mkn(m))), 'ALLCOORDS').ALLCOORDS;
    R = load(fullfile(cfg.matDir, sprintf('THINGS_RF1s_%s.mat', mkn(m))), 'all_centrex', 'all_centrey', 'all_szx');
    q_th = double(B.QuartetTable.targetDirDeg(:));  sr = double(B.QuartetTable.stimRef(:));  nQ = numel(q_th);
    THq{m} = q_th;
    t = linspace(0, 1, 60).';  armF = cell(nQ, 1);  armB = armF;  L = nan(nQ, 2);
    for q = 1:nQ
        g = G.(sprintf('stim_%d', sr(q)));
        s = double(g.s(:)') / PPD(m);  f = double(g.t_fig(:)') / PPD(m);  b = double(g.t_back(:)') / PPD(m);
        armF{q} = s + t .* (f - s);  armB{q} = s + t .* (b - s);  L(q, :) = [norm(f - s), norm(b - s)];
    end
    X = [ones(nQ, 1), cosd(q_th), sind(q_th)];
    for u = find(mk == m).'
        ch = U.chan(u);
        rfx(u) = R.all_centrex(ch) / PPD(m);  rfy(u) = R.all_centrey(ch) / PPD(m);  rfs(u) = R.all_szx(ch) / PPD(m);
        DO{u} = double(B.deltaQuartetLate(B.RFrange(:) == ch, :)).';
        if ~(isfinite(rfx(u)) && isfinite(rfy(u)) && isfinite(rfs(u)) && rfs(u) > 0), continue; end
        for k = 1:3
            sg = sigList(k);  if isnan(sg), sg = rfs(u); end
            dp = nan(nQ, 1);
            for q = 1:nQ
                dp(q) = mean(exp(-sum((armF{q} - [rfx(u) rfy(u)]).^2, 2) / (2 * sg^2))) * L(q, 1) ...
                      - mean(exp(-sum((armB{q} - [rfx(u) rfy(u)]).^2, 2) / (2 * sg^2))) * L(q, 2);
            end
            bb = X \ dp;  prefRF(u, k) = mod(atan2d(bb(3), bb(2)), 360);
            if k == 1
                DP{u} = dp;  ok = isfinite(DO{u});  rObs(u) = corr(DO{u}(ok), dp(ok));
            end
        end
    end
end
hasRF = isfinite(prefRF(:, 1));
dAng = mod(th - prefRF + 180, 360) - 180;              % measured minus RF-predicted (deg), 3 sigma variants
cosA = cosd(dAng);

%% Statistics
rng(11, 'twister');
permLab = zeros(nU, nPerm);                            % label permutations within monkey
for p = 1:nPerm
    lp = isO;
    for m = 1:2, k = find(mk == m); lp(k) = isO(k(randperm(numel(k)))); end
    permLab(:, p) = lp;
end
permLab = logical(permLab);
grpDiff = @(v, lab) mean(v(~lab), 'omitnan') - mean(v(lab), 'omitnan');   % field - object
pPerm = @(v) mean(abs(arrayfun(@(p) grpDiff(v, permLab(:, p)), 1:nPerm)) >= abs(grpDiff(v, isO)));
S.pHV = pPerm(HV);  S.pLR = pPerm(LR);
tab = @(lab) [accumarray(axBin(lab), 1, [4 1]), accumarray(axBin(~lab), 1, [4 1])];
chiObs = chi2_stat(tab(isO));
S.pChi = mean(arrayfun(@(p) chi2_stat(tab(permLab(:, p))), 1:nPerm) >= chiObs);
% RF shuffle within monkey among units with an RF
cosNull = nan(nPerm, 2);  rNull = nan(nPerm, 2);
for p = 1:nPerm
    cs = nan(nU, 1);  rs = nan(nU, 1);
    for m = 1:2
        k = find(mk == m & hasRF);  kp = k(randperm(numel(k)));
        cs(k) = cosd(th(k) - prefRF(kp, 1));
        for i = 1:numel(k)
            o = DO{k(i)};  d = DP{kp(i)};
            if numel(o) == numel(d), ok = isfinite(o); rs(k(i)) = corr(o(ok), d(ok)); end
        end
    end
    cosNull(p, :) = [mean(cs(hasRF & isO)), mean(cs(hasRF & ~isO))];
    rNull(p, :)   = [median(rs(hasRF & isO), 'omitnan'), median(rs(hasRF & ~isO), 'omitnan')];
end
S.cosObs = [mean(cosA(hasRF & isO, 1)), mean(cosA(hasRF & ~isO, 1))];
S.rObs   = [median(rObs(hasRF & isO)), median(rObs(hasRF & ~isO))];
S.pCosShuf = mean(cosNull >= S.cosObs, 1);
S.pRShuf   = mean(rNull >= S.rObs, 1);
S.pCosGrp  = pPerm(cosA(:, 1));
S.pRGrp    = mean(abs(arrayfun(@(p) median(rObs(hasRF & ~permLab(:, p))) - median(rObs(hasRF & permLab(:, p))), 1:nPerm)) ...
                  >= abs(S.rObs(2) - S.rObs(1)));
% bootstrap CIs (units resampled within monkey and group)
bootStat = @(v, sel, fn) boot_ci(v, sel, mk, fn, nBoot);
CI.HV = [bootStat(HV, isO, @mean); bootStat(HV, ~isO, @mean)];
CI.LR = [bootStat(LR, isO, @mean); bootStat(LR, ~isO, @mean)];
CI.cos = [bootStat(cosA(:, 1), isO & hasRF, @mean); bootStat(cosA(:, 1), ~isO & hasRF, @mean)];
CI.r   = [bootStat(rObs, isO & hasRF, @median); bootStat(rObs, ~isO & hasRF, @median)];
binFrac = nan(4, 2);  binCI = nan(4, 2, 2);
for gI = 1:2
    sel = ternary(gI == 1, isO, ~isO);
    for b = 1:4
        binFrac(b, gI) = mean(axBin(sel) == b);
        binCI(b, :, gI) = bootStat(double(axBin == b), sel, @mean);
    end
end

%% Stats file
fid = fopen(fullfile(outDir, 'AFA_axis_rf_stats.txt'), 'w');
pr = @(varargin) cellfun(@(f) fprintf(f, varargin{:}), {1, fid}, 'UniformOutput', false);
pr('Axis of attentional preference vs unit type, and RF prediction (lines, IT, +/-30 deg window)\n');
pr('Units: %d (F %d, N %d); object-oriented %d (F %d, N %d), attentional field %d (F %d, N %d)\n', nU, nnz(mk == 1), nnz(mk == 2), ...
   nnz(isO), nnz(isO & mk == 1), nnz(isO & mk == 2), nnz(~isO), nnz(~isO & mk == 1), nnz(~isO & mk == 2));
pr('Units with a THINGS RF: %d (F %d, N %d); RF size median %.1f deg; RF centre median (%.1f, %.1f) deg\n', nnz(hasRF), ...
   nnz(hasRF & mk == 1), nnz(hasRF & mk == 2), median(rfs(hasRF)), median(rfx(hasRF)), median(rfy(hasRF)));
pr('Permutations %d (labels or RFs shuffled within monkey); bootstrap %d (units within monkey and group).\n\n', nPerm, nBoot);
pr('AXIS (all %d units)\n', nU);
pr('  HV = cos(2 theta): object %+.2f [%+.2f, %+.2f], field %+.2f [%+.2f, %+.2f]; difference permutation p = %.3f\n', ...
   mean(HV(isO)), CI.HV(1, :), mean(HV(~isO)), CI.HV(2, :), S.pHV);
pr('  axis bins H/45/V/135 (fraction): object %s, field %s; chi2 = %.2f, permutation p = %.3f\n', ...
   mat2str(binFrac(:, 1)', 2), mat2str(binFrac(:, 2)', 2), chiObs, S.pChi);
pr('  LR = cos(theta): object %+.2f [%+.2f, %+.2f], field %+.2f [%+.2f, %+.2f]; difference permutation p = %.3f\n\n', ...
   mean(LR(isO)), CI.LR(1, :), mean(LR(~isO)), CI.LR(2, :), S.pLR);
pr('RF MODEL (units with an RF)\n');
gn = {'object', 'field'};
for gI = 1:2
    pr('  %-6s n = %d: cos(measured - RF-predicted) mean %+.2f [%+.2f, %+.2f] (sigma 2 deg %+.2f, 4 deg %+.2f); RF-shuffle null mean %+.2f, p = %.4f\n', ...
       gn{gI}, nnz(hasRF & (isO == (gI == 1))), S.cosObs(gI), CI.cos(gI, :), mean(cosA(hasRF & (isO == (gI == 1)), 2)), ...
       mean(cosA(hasRF & (isO == (gI == 1)), 3)), mean(cosNull(:, gI)), S.pCosShuf(gI));
    pr('         r(measured, predicted quartet deltas) median %+.2f [%+.2f, %+.2f], %.0f%% of units > 0; RF-shuffle null median %+.2f, p = %.4f\n', ...
       S.rObs(gI), CI.r(gI, :), 100 * mean(rObs(hasRF & (isO == (gI == 1))) > 0), mean(rNull(:, gI)), S.pRShuf(gI));
end
pr('  field vs object: cos difference permutation p = %.3f; r median difference permutation p = %.3f\n', S.pCosGrp, S.pRGrp);
[rho, pRho] = corr(U.objFrac(hasRF), cosA(hasRF, 1), 'Type', 'Spearman');
pr('  objFrac vs cos(measured - RF-predicted): Spearman rho = %+.2f, p = %.3f\n\n', rho, pRho);
pr('PER MONKEY\n');
for m = 1:2
    s = mk == m;
    pr('  %s: HV object %+.2f field %+.2f (rank-sum p = %.3f); LR object %+.2f field %+.2f (p = %.3f)\n', mkn(m), ...
       mean(HV(s & isO)), mean(HV(s & ~isO)), ranksum(HV(s & isO), HV(s & ~isO)), mean(LR(s & isO)), mean(LR(s & ~isO)), ranksum(LR(s & isO), LR(s & ~isO)));
    for gI = 1:2
        sel = s & hasRF & (isO == (gI == 1));
        if nnz(sel) < 3, pr('     %s: n = %d with RF\n', gn{gI}, nnz(sel)); continue; end
        pr('     %-6s n = %d with RF: cos %+.2f, r median %+.2f (%.0f%% > 0, sign test p = %.4f)\n', gn{gI}, nnz(sel), mean(cosA(sel, 1)), ...
           median(rObs(sel)), 100 * mean(rObs(sel) > 0), signtest(rObs(sel)));
    end
end
fclose(fid);

%% Figure (183 x 105 mm)
C.obj = [47 111 181] / 255;  C.fld = [200 100 30] / 255;  C.grey = [0.55 0.55 0.55];  C.ref = [0.8 0.8 0.8];
W = 18.3;  H = 10.5;
fig = figure('Units', 'centimeters', 'Position', [2 2 W H], 'Color', 'w', 'PaperUnits', 'centimeters', ...
    'PaperSize', [W H], 'PaperPosition', [0 0 W H], 'Renderer', 'painters', 'Visible', 'off', ...
    'DefaultTextInterpreter', 'none', 'DefaultAxesTickLabelInterpreter', 'none');   % plain Arial text (no TeX Symbol font in the PDF)
FS = 6;  FSs = 5;
top = 5.95;  hTop = 3.6;  bot = 0.85;  hBot = 3.6;

% a: preferred-direction roses
rmax = max([rose_counts(th(isO)) / nnz(isO); rose_counts(th(~isO)) / nnz(~isO)], [], 'all');
for gI = 1:2
    sel = ternary(gI == 1, isO, ~isO);  col = ternary(gI == 1, C.obj, C.fld);
    ax = axes(fig, 'Units', 'centimeters', 'Position', [0.25 + (gI - 1) * 3.05, top, 2.9, hTop]);
    draw_rose(ax, th(sel), col, rmax, FS, FSs);
    title(ax, sprintf('%s (n = %d)', ternary(gI == 1, 'Object-oriented', 'Attentional field'), nnz(sel)), ...
        'FontSize', FS, 'FontWeight', 'bold', 'Color', col);
end

% b: axis-bin fractions
ax = axes(fig, 'Units', 'centimeters', 'Position', [7.55 top 3.1 hTop]);  hold(ax, 'on');
for gI = 1:2
    xx = (1:4) + (gI - 1.5) * 0.3;  col = ternary(gI == 1, C.obj, C.fld);
    bar(ax, xx, binFrac(:, gI), 0.28, 'FaceColor', col, 'EdgeColor', 'none');
    plot(ax, [xx; xx], squeeze(binCI(:, :, gI))', '-', 'Color', 'k', 'LineWidth', 0.5);
end
style(ax, FS);  set(ax, 'XTick', 1:4, 'XTickLabel', {'H', '45°', 'V', '135°'}, 'XLim', [0.4 4.6], 'YLim', [0 0.6], 'YTick', 0:0.2:0.6);
ylabel(ax, 'Fraction of units', 'FontSize', FS);  xlabel(ax, 'Preferred axis', 'FontSize', FS);
text(ax, 4.6, 0.6, pfmt(S.pChi), 'FontSize', FSs, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontName', 'Arial');

% c, d: HV and LR indices per unit
idx = {HV, LR};  ttl = {'Horizontal – vertical', 'Right – left'};  yl = {['cos 2' char(952)], ['cos ' char(952)]};
pv = [S.pHV, S.pLR];  ci = {CI.HV, CI.LR};
for k = 1:2
    ax = axes(fig, 'Units', 'centimeters', 'Position', [11.75 + (k - 1) * 3.35, top, 2.35, hTop]);  hold(ax, 'on');
    strip(ax, idx{k}, isO, ci{k}, @mean, C);
    plot(ax, [0.4 2.6], [0 0], '-', 'Color', C.ref, 'LineWidth', 0.5);
    style(ax, FS);  set(ax, 'XTick', 1:2, 'XTickLabel', {'Object', 'Field'}, 'XLim', [0.4 2.6], 'YLim', [-1.1 1.35], 'YTick', -1:0.5:1);
    ylabel(ax, yl{k}, 'FontSize', FS);  title(ax, ttl{k}, 'FontSize', FS, 'FontWeight', 'normal');
    sig_bar(ax, 1, 2, 1.18, pv(k), FSs);
end

% e: RF map with preferred directions
ax = axes(fig, 'Units', 'centimeters', 'Position', [1.0 bot 4.6 hBot]);  hold(ax, 'on');
plot(ax, [-0.25 0.25], [0 0], 'k-', [0 0], [-0.25 0.25], 'k-', 'LineWidth', 0.6);
aLen = 0.7;
for gI = 1:2
    sel = find(hasRF & (isO == (gI == 1)));  col = ternary(gI == 1, C.obj, C.fld);
    for u = sel.'
        plot(ax, rfx(u) + [0 aLen * cosd(th(u))], rfy(u) + [0 aLen * sind(th(u))], '-', 'Color', col, 'LineWidth', 0.5);
    end
    scatter(ax, rfx(sel), rfy(sel), 5, col, 'filled');
end
style(ax, FS);  axis(ax, 'equal');  set(ax, 'XLim', [-2.5 5], 'YLim', [-4 2.5], 'XTick', -2:2:4, 'YTick', -4:2:2);
xlabel(ax, 'RF azimuth (°)', 'FontSize', FS);  ylabel(ax, 'RF elevation (°)', 'FontSize', FS);
text(ax, 4.9, 2.4, 'line = preferred target direction', 'FontSize', FSs, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontName', 'Arial', 'Color', C.grey);

% f: measured minus RF-predicted direction
ax = axes(fig, 'Units', 'centimeters', 'Position', [7.1 bot 5.2 hBot]);  hold(ax, 'on');
ed = -180:30:180;  ctr = ed(1:end - 1) + 15;
for gI = 1:2
    sel = hasRF & (isO == (gI == 1));  col = ternary(gI == 1, C.obj, C.fld);
    h = histcounts(dAng(sel, 1), ed) / nnz(sel);
    stairs(ax, [ed(1) ed(2:end)], [h h(end)], '-', 'Color', col, 'LineWidth', 1);
end
plot(ax, [-180 180], [1 1] / 12, ':', 'Color', C.grey, 'LineWidth', 0.6);
style(ax, FS);  set(ax, 'XLim', [-180 180], 'XTick', -180:90:180, 'YLim', [0 0.35], 'YTick', 0:0.1:0.3);
xlabel(ax, 'Preferred – RF-predicted direction (°)', 'FontSize', FS);  ylabel(ax, 'Fraction of units', 'FontSize', FS);
text(ax, 175, 0.345, {'mean cos, vs RF shuffle:', sprintf('object %+.2f, %s', S.cosObs(1), pfmt(S.pCosShuf(1))), ...
    sprintf('field %+.2f, %s', S.cosObs(2), pfmt(S.pCosShuf(2))), sprintf('field vs object %s', pfmt(S.pCosGrp))}, 'FontSize', FSs, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontName', 'Arial');
text(ax, -175, 1 / 12 + 0.012, 'uniform', 'FontSize', FSs, 'Color', C.grey, 'FontName', 'Arial', 'VerticalAlignment', 'bottom');

% g: r(measured, RF-predicted quartet deltas) vs RF-shuffle null
ax = axes(fig, 'Units', 'centimeters', 'Position', [14.1 bot 3.2 hBot]);  hold(ax, 'on');
for gI = 1:2
    nl = prctile(rNull(:, gI), [2.5 97.5]);
    patch(ax, gI + [-0.38 0.38 0.38 -0.38], nl([1 1 2 2]), [0.88 0.88 0.88], 'EdgeColor', 'none');
end
strip(ax, rObs, isO, CI.r, @median, C, hasRF);
plot(ax, [0.4 2.6], [0 0], '-', 'Color', C.ref, 'LineWidth', 0.5);
style(ax, FS);  set(ax, 'XTick', 1:2, 'XTickLabel', {'Object', 'Field'}, 'XLim', [0.4 2.6], 'YLim', [-1.4 1.25], 'YTick', -1:0.5:1);
ylabel(ax, 'r (measured, RF-predicted)', 'FontSize', FS);
sig_bar(ax, 1, 2, 1.1, S.pRGrp, FSs);
for gI = 1:2, text(ax, gI, -0.74, pfmt(S.pRShuf(gI)), 'FontSize', FSs, 'HorizontalAlignment', 'center', 'FontName', 'Arial'); end
text(ax, 1.5, -0.9, {'P vs RF shuffle', '(grey: shuffle 95% range)'}, 'FontSize', FSs, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontName', 'Arial', 'Color', C.grey);

base = fullfile(outDir, 'AFA_axis_rf');
print(fig, [base '.pdf'], '-dpdf', '-painters');
print(fig, [base '.svg'], '-dsvg', '-painters');
print(fig, [base '.png'], '-dpng', '-r600');
close(fig);
save(fullfile(outDir, 'AFA_axis_rf_data.mat'), 'U', 'prefRF', 'dAng', 'rObs', 'rfx', 'rfy', 'rfs', 'hasRF', 'S', 'CI', 'binFrac', 'binCI', 'cosNull', 'rNull');
fprintf('saved %s.pdf/.svg/.png\n', base);

%% =====================================================================================
function o = ternary(c, a, b), if c, o = a; else, o = b; end, end

function c = chi2_stat(T)
E = sum(T, 2) * sum(T, 1) / sum(T(:));  ok = E > 0;
c = sum((T(ok) - E(ok)).^2 ./ E(ok));
end

function ci = boot_ci(v, sel, mk, fn, nBoot)
st = nan(nBoot, 1);  k1 = find(sel & mk == 1 & isfinite(v));  k2 = find(sel & mk == 2 & isfinite(v));
for b = 1:nBoot
    kk = [k1(randi(numel(k1), numel(k1), 1)); k2(randi(numel(k2), numel(k2), 1))];
    st(b) = fn(v(kk));
end
ci = prctile(st, [2.5 97.5]);
end

function n = rose_counts(thDeg)
n = histcounts(mod(thDeg + 15, 360), 0:30:360);
end

function draw_rose(ax, thDeg, col, rmax, FS, FSs)
hold(ax, 'on');  axis(ax, 'equal', 'off');
n = rose_counts(thDeg) / numel(thDeg);  R = 1 / rmax;
for r = [0.1 0.2 0.3]
    if r > rmax * 1.05, continue; end
    a = linspace(0, 2 * pi, 200);  plot(ax, r * R * cos(a), r * R * sin(a), '-', 'Color', [0.85 0.85 0.85], 'LineWidth', 0.4);
end
plot(ax, [-1 1], [0 0], '-', [0 0], [-1 1], '-', 'Color', [0.85 0.85 0.85], 'LineWidth', 0.4);
for k = 1:12
    a = deg2rad((k - 1) * 30 + linspace(-15, 15, 12));  rr = n(k) * R;
    patch(ax, [0 rr * cos(a) 0], [0 rr * sin(a) 0], col, 'EdgeColor', 'w', 'LineWidth', 0.3);
end
z = mean(exp(2i * deg2rad(thDeg)));  aAx = angle(z) / 2;  len = abs(z);
plot(ax, len * [-cos(aAx) cos(aAx)], len * [-sin(aAx) sin(aAx)], 'k-', 'LineWidth', 1);
text(ax, 1.08, 0, 'R', 'FontSize', FSs, 'FontName', 'Arial', 'HorizontalAlignment', 'left');
text(ax, -1.08, 0, 'L', 'FontSize', FSs, 'FontName', 'Arial', 'HorizontalAlignment', 'right');
text(ax, 0, 1.08, 'Up', 'FontSize', FSs, 'FontName', 'Arial', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
text(ax, 0, -1.08, 'Down', 'FontSize', FSs, 'FontName', 'Arial', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
text(ax, 0.2 * R * cosd(60), 0.2 * R * sind(60), '0.2', 'FontSize', FSs - 0.5, 'FontName', 'Arial', 'Color', [0.5 0.5 0.5]);
xlim(ax, [-1.25 1.25]);  ylim(ax, [-1.35 1.35]);
set(ax, 'FontSize', FS);
end

function strip(ax, v, isO, ci, fn, C, sel0)
if nargin < 7, sel0 = true(size(v)); end
rng(3, 'twister');
for gI = 1:2
    sel = sel0 & (isO == (gI == 1)) & isfinite(v);  col = ternary(gI == 1, C.obj, C.fld);
    x = gI + (rand(nnz(sel), 1) - 0.5) * 0.5;
    scatter(ax, x, v(sel), 4, 1 - 0.55 * (1 - col), 'filled');   % solid tint (no PDF transparency)
    m = fn(v(sel));
    plot(ax, gI + [-0.3 0.3], [m m], 'k-', 'LineWidth', 1);
    plot(ax, [gI gI], ci(gI, :), 'k-', 'LineWidth', 0.75);
end
end

function sig_bar(ax, x1, x2, y, p, FSs)
plot(ax, [x1 x1 x2 x2], y - [0.04 0 0 0.04], 'k-', 'LineWidth', 0.5);
text(ax, mean([x1 x2]), y + 0.02, pfmt(p), 'FontSize', FSs, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontName', 'Arial');
end

function s = pfmt(p, short)
if nargin < 2, short = false; end
if p < 1e-4, s = 'P < 0.0001'; elseif p < 0.001, s = 'P < 0.001'; elseif p < 0.01, s = sprintf('P = %.3f', p); else, s = sprintf('P = %.2f', p); end
if short, s = strrep(s, 'P ', 'P'); end
end

function style(ax, FS)
set(ax, 'FontName', 'Arial', 'FontSize', FS, 'TickDir', 'out', 'TickLength', [0.025 0.025], 'LineWidth', 0.5, ...
    'Box', 'off', 'XColor', 'k', 'YColor', 'k', 'Layer', 'top');
end
