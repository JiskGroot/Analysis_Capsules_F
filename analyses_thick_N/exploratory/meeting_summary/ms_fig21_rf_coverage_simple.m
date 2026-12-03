%% ms_fig21_rf_coverage_simple.m
% Simple, visual version of the RF-coverage check behind the AFA (cf. ms_fig20).
% Same IT units (lines, direction-tuned, with a THINGS RF) and quartets (target direction
% within +/-30 deg of the preferred or the opposite direction) as the AFA figure.
%
%   Coverage = degrees of arm length inside the RF circle (THINGS centre, radius = RF_R x
%   THINGS size). Nothing else: no Gaussian weighting, no normalisation.
%   In a quartet the two conditions show the SAME image; only the target label (and the
%   depth order at the junction) is swapped. So the total amount of stimulus in the RF is
%   identical; the only question is whether the TARGET arm is the one in the RF.
%     cov(pref) = target-arm length in RF when the target faces the preferred direction
%     cov(away) = target-arm length in RF when the target faces away (= distractor arm of
%                 the preferred image)
%   Quartets are sorted by dCov = cov(pref) - cov(away):
%     'pref covers more'  dCov >  TOL
%     'equal'             |dCov| <= TOL   (incl. neither arm in the RF)
%     'away covers more'  dCov < -TOL
%   Response step = late response (300-500 ms, z) target-faces-preferred minus
%   target-faces-away, averaged per unit within each group.
%   If coverage explained the AFA, the step would be ~0 for 'equal' and negative for
%   'away covers more'.
S = ms_style();
if ~exist('RF_R', 'var'), RF_R = 1; end          % RF radius in THINGS sizes
TOL = 0.5;                                        % deg of arm length counted as 'equal'
x_deg = 30;  timeBin = 3;
PPD = struct('F', 38.05, 'N', 44.82);
cfg0 = config();
Q = struct('unit', {}, 'monkey', {}, 'covP', {}, 'covA', {}, 'step', {}, 'stimP', {}, 'stimA', {});
UINFO = struct('monkey', {}, 'chan', {}, 'rf', {}, 'r', {}, 'prefDeg', {});
GEO = cell(1, 2);  idCheck = [0 0];
for iMonkey = 1:2
    if iMonkey == 1, M = 'F';  cfg = config_figaro(); else, M = 'N';  cfg = config(); end
    ppd = PPD.(M);
    BASE = load(fullfile(cfg.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', M)), 'OUT').OUT;
    FitLate = BASE.FitLate;  RFrange = BASE.RFrange(:);  nSites = numel(RFrange);
    prefDeg_all = mod([FitLate.prefDeg].', 360);
    isDir = isfinite([FitLate.pValueApprox].') & [FitLate.pValueApprox].' < 0.05;
    tallFile = fullfile(cfg.matDir, sprintf('Tall_IT_lines_%s.mat', M));
    AC = load(tallFile, 'ALLCOORDS').ALLCOORDS;
    sn = fieldnames(AC);  [~, o] = sort(cellfun(@(x) sscanf(x, 'stim_%d'), sn));  sn = sn(o);  nStim = numel(sn);
    s0 = nan(nStim, 2);  tf = s0;  tb = s0;
    for k = 1:nStim
        s0(k, :) = double(AC.(sn{k}).s(:))' / ppd;  tf(k, :) = double(AC.(sn{k}).t_fig(:))' / ppd;
        tb(k, :) = double(AC.(sn{k}).t_back(:))' / ppd;
    end
    GEO{iMonkey} = struct('s0', s0, 'tf', tf, 'tb', tb);
    R3_full = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, sprintf('SNR_capsules_%s_d12.mat', M)), M, 'cfg', cfg);
    R3.meanAct = R3_full.meanAct(RFrange, :, :);  R3.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
    if isvector(R3_full.nTrials), R3.nTrials = R3_full.nTrials(:);
    elseif ismatrix(R3_full.nTrials) && size(R3_full.nTrials, 1) >= max(RFrange), R3.nTrials = R3_full.nTrials(RFrange, :);
    else, R3.nTrials = R3_full.nTrials;
    end
    SNR = compute_snr_per_color_sites(R3, load(tallFile, 'Tall_IT').Tall_IT, (1:nSites).', 'Verbose', false);
    QT = BASE.QuartetTable;  stimRef_q = double(QT.stimRef(:));  targetDir_q = double(QT.targetDirDeg(:));
    RF = load(fullfile(cfg0.matDir, sprintf('THINGS_RF1s_%s.mat', M)), 'all_centrex', 'all_centrey', 'all_szx');
    % same-image check: the target arm of stim k is the distractor arm of stim k+1
    for q = 1:height(QT)
        a = stimRef_q(q);  b = a + 1;
        if b <= nStim, idCheck = idCheck + [norm(tf(a, :) - tb(b, :)) + norm(tb(a, :) - tf(b, :)) < 0.05, 1]; end
    end
    for iS = find(isDir).'
        prefD = prefDeg_all(iS);
        muS = SNR.muSpont(iS);  sdS = SNR.sdSpont(iS);
        if ~(isfinite(muS) && isfinite(sdS) && sdS > 0), continue; end
        ch = RFrange(iS);
        rf = [RF.all_centrex(ch), RF.all_centrey(ch)] / ppd;  r = RF_R * RF.all_szx(ch) / ppd;
        if ~(all(isfinite(rf)) && isfinite(r) && r > 0), continue; end
        act = (double(squeeze(R3.meanAct(iS, :, timeBin))).' - muS) / sdS;
        covT = arrayfun(@(k) seg_in_circle(s0(k, :), tf(k, :), rf, r), (1:nStim)');
        u = numel(UINFO) + 1;  nq = 0;
        for q = 1:height(QT)
            angDiff = mod((targetDir_q(q) - prefD) + 180, 360) - 180;
            pairA = stimRef_q(q) + [0 4];  pairB = stimRef_q(q) + 1 + [0 4];
            if abs(angDiff) <= x_deg, pP = pairA; pA = pairB;
            elseif abs(angDiff) >= 180 - x_deg, pP = pairB; pA = pairA;
            else, continue
            end
            if any([pP pA] > nStim), continue; end
            yp = mean(act(pP), 'omitnan');  ya = mean(act(pA), 'omitnan');
            if ~isfinite(yp) || ~isfinite(ya), continue; end
            Q(end + 1) = struct('unit', u, 'monkey', iMonkey, 'covP', mean(covT(pP)), 'covA', mean(covT(pA)), ...
                'step', yp - ya, 'stimP', pP(1), 'stimA', pA(1)); %#ok<SAGROW>
            nq = nq + 1;
        end
        if nq >= 4
            UINFO(u) = struct('monkey', iMonkey, 'chan', ch, 'rf', rf, 'r', r, 'prefDeg', prefD);
        else
            Q([Q.unit] == u) = [];
        end
    end
end
fprintf('same-image check: %d / %d quartets have the target and distractor arms swapped\n', idCheck(1), idCheck(2));
uQ = [Q.unit]';  covP = [Q.covP]';  covA = [Q.covA]';  stp = [Q.step]';  dC = covP - covA;  mkQ = [Q.monkey]';
nU = numel(UINFO);  mkU = [UINFO.monkey]';
grpQ = 2 * ones(size(dC));  grpQ(dC > TOL) = 1;  grpQ(dC < -TOL) = 3;      % 1 pref more, 2 equal, 3 away more
gName = {'pref. covers more', 'equal', 'away covers more'};
neither = covP == 0 & covA == 0;
fprintf('%d units (F %d, N %d), %d quartets; RF radius %g x THINGS size (median %.1f deg)\n', nU, nnz(mkU == 1), nnz(mkU == 2), numel(Q), RF_R, median([UINFO.r]));
fprintf('target-arm length in RF: pref %.2f deg, away %.2f deg (quartet means)\n', mean(covP), mean(covA));
for g = 1:3, fprintf('  %-18s %4d quartets (%.0f%%)\n', gName{g}, nnz(grpQ == g), 100 * mean(grpQ == g)); end
fprintf('  of the equal ones, neither arm in RF: %d\n', nnz(neither));
% per unit
[covPu, covAu] = deal(nan(nU, 1));  STu = nan(nU, 3);  NQu = zeros(nU, 3);
for u = 1:nU
    k = uQ == u;  covPu(u) = mean(covP(k));  covAu(u) = mean(covA(k));
    for g = 1:3, kk = k & grpQ == g;  NQu(u, g) = nnz(kk);  if any(kk), STu(u, g) = mean(stp(kk)); end, end
end
pCov = signrank(covPu, covAu);
fprintf('per unit: target in RF pref %.2f vs away %.2f deg, %d/%d units higher when pref, signrank P %.3g\n', ...
    mean(covPu), mean(covAu), nnz(covPu > covAu), nU, pCov);
[mSt, ciSt] = ms_bootmean(STu, mkU, 2000);
pSt = nan(1, 3);
for g = 1:3, v = STu(isfinite(STu(:, g)), g);  pSt(g) = signrank(v);
    fprintf('  step %-18s %+.3f z [%+.3f %+.3f], %d units, %d/%d > 0, P %.3g\n', gName{g}, mSt(g), ciSt(:, g), numel(v), nnz(v > 0), numel(v), pSt(g)); end
for m_ = 1:2
    for g = 1:3, v = STu(mkU == m_ & isfinite(STu(:, g)), g);
        if numel(v) > 2, fprintf('  monkey %d %-18s %+.3f z, %d units, P %.3g\n', m_, gName{g}, mean(v), numel(v), signrank(v)); end, end
end
k3 = all(isfinite(STu(:, 2:3)), 2);
fprintf('within units with both: equal %+.3f vs away-more %+.3f z (%d units, signrank P %.3g)\n', mean(STu(k3, 2)), mean(STu(k3, 3)), nnz(k3), signrank(STu(k3, 2), STu(k3, 3)));
% binned step vs dCov (quartet level, unit-centred means per bin)
edC = [-Inf -3 -1.5 -0.5 0.5 1.5 3 Inf];  ctrC = [-4 -2.25 -1 0 1 2.25 4];
bnC = discretize(dC, edC);  STb = nan(nU, numel(ctrC));
for u = 1:nU, for b = 1:numel(ctrC), kk = uQ == u & bnC == b;  if any(kk), STb(u, b) = mean(stp(kk)); end, end, end
[mB, ciB] = ms_bootmean(STb, mkU, 2000);  nB = sum(isfinite(STb), 1);

%% ---- example unit and quartet for the cartoon -------------------------------------------
% unit with an RF of moderate size; quartet where the preferred-facing target covers the RF
% more (to show the measure), plus one 'equal' quartet of the same unit
cand = find(NQu(:, 1) > 0 & NQu(:, 2) > 0 & mkU == 2);
[~, ix] = min(abs([UINFO(cand).r] - median([UINFO.r])));  uEx = cand(ix);
qs = find(uQ == uEx);
[~, i1] = max(dC(qs));  qEx1 = qs(i1);
qe = qs(grpQ(qs) == 2 & ~neither(qs));  if isempty(qe), qe = qs(grpQ(qs) == 2); end
[~, i2] = min(abs(dC(qe)));  qEx2 = qe(i2);

%% ---- figure -----------------------------------------------------------------------------
cT = [46 184 84] / 255;  cD = [140 71 184] / 255;  cRF = S.rf;
cG = [0.85 0.33 0.10; 0.45 0.45 0.45; 0.13 0.40 0.70];          % pref more / equal / away more
f = figure('Units', 'centimeters', 'Position', [2 2 32 19], 'Color', 'w', 'Visible', 'off');
% a: cartoon, two quartets x two conditions
G = GEO{UINFO(uEx).monkey};  U0 = UINFO(uEx);
exQ = [qEx1 qEx2];  exTitle = {'Example 1', 'Example 2'};
for e = 1:2
    q = Q(exQ(e));
    for c = 1:2
        ax = ms_axes(f, [0.035 + (e - 1) * 0.235 + (c - 1) * 0.112, 0.50, 0.105, 0.30], S);
        axis(ax, 'equal');  axis(ax, 'off');
        if c == 1, k = q.stimP; lbl = 'target faces pref.'; cv = q.covP; else, k = q.stimA; lbl = 'target faces away'; cv = q.covA; end
        draw_display(ax, G, k, U0, cT, cD, cRF);
        title(ax, {lbl, sprintf('target in RF: %.1f%s', cv, char(176))}, 'FontSize', 8.5, 'FontWeight', 'normal', 'Color', S.ink);
    end
    annotation(f, 'textbox', [0.035 + (e - 1) * 0.235, 0.835, 0.22, 0.03], 'String', ...
        sprintf('%s: %s (%+.1f%s)', exTitle{e}, gName{grpQ(exQ(e))}, dC(exQ(e)), char(176)), 'EdgeColor', 'none', ...
        'FontName', S.font, 'FontSize', 9.5, 'FontWeight', 'bold', 'Color', cG(grpQ(exQ(e)), :), 'HorizontalAlignment', 'center');
end
axL = axes(f, 'Position', [0.035 0.455 0.45 0.04]);  axis(axL, 'off');  hold(axL, 'on');  xlim(axL, [0 100]);  ylim(axL, [0 1]);
plot(axL, [1 5], [0.5 0.5], '-', 'Color', cT, 'LineWidth', 3);  text(axL, 6, 0.5, 'target (attended)', 'FontSize', 8, 'FontName', S.font);
plot(axL, [27 31], [0.5 0.5], '-', 'Color', cD, 'LineWidth', 3);  text(axL, 32, 0.5, 'distractor', 'FontSize', 8, 'FontName', S.font);
plot(axL, 46, 0.5, 'o', 'MarkerSize', 9, 'Color', cRF, 'LineWidth', 1.2);  text(axL, 48, 0.5, 'RF; thick = arm part inside', 'FontSize', 8, 'FontName', S.font);
plot(axL, [75 79], [0.5 0.5], '-', 'Color', [0 0 0], 'LineWidth', 1.2);  plot(axL, 79, 0.5, '>', 'MarkerSize', 4, 'MarkerFaceColor', 'k', 'Color', 'k');
text(axL, 80.5, 0.5, {'preferred direction', '(target relative to distractor)'}, 'FontSize', 8, 'FontName', S.font);
annotation(f, 'textbox', [0.03 0.83 0.02 0.04], 'String', 'a', 'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 13, 'FontWeight', 'bold');

% b: every quartet, coverage pref vs away
ax = ms_axes(f, [0.56 0.50 0.17 0.30], S);
mx = ceil(max([covP; covA]) + 0.5);
patch(ax, [0 0 mx - TOL mx mx TOL], [0 TOL mx mx mx - TOL 0], [0.92 0.92 0.92], 'EdgeColor', 'none');   % 'equal' band
for g = [2 1 3], k = grpQ == g;
    scatter(ax, covA(k), covP(k), 8, cG(g, :), 'filled', 'MarkerFaceAlpha', 0.35); end
plot(ax, [0 mx], [0 mx], '-', 'Color', S.ink, 'LineWidth', 0.8);
plot(ax, [0 mx], [0 mx] + TOL, ':', 'Color', S.ink);  plot(ax, [0 mx], [0 mx] - TOL, ':', 'Color', S.ink);
axis(ax, 'square');  xlim(ax, [0 mx]);  ylim(ax, [0 mx]);
xlabel(ax, ['Target in RF, faces away (' char(176) ')']);  ylabel(ax, ['Target in RF, faces pref. (' char(176) ')']);
title(ax, sprintf('%d quartets of %d units', numel(Q), nU), 'FontSize', 9, 'FontWeight', 'normal');
for g = 1:3
    text(ax, 0.03 + 0.0 * g, 0.97 - 0.075 * (g - 1), sprintf('%s: %.0f%%', gName{g}, 100 * mean(grpQ == g)), 'Units', 'normalized', ...
        'Color', cG(g, :), 'FontSize', 8, 'FontName', S.font, 'VerticalAlignment', 'top', 'FontWeight', 'bold');
end
ms_letter(f, ax, 'b', S, 0.05);

% c: per unit mean coverage pref vs away
ax = ms_axes(f, [0.81 0.50 0.15 0.30], S);
for u = 1:nU, plot(ax, [1 2], [covAu(u) covPu(u)], '-', 'Color', [0.6 0.6 0.6 0.35], 'LineWidth', 0.5); end
[m, ci] = ms_bootmean([covAu covPu], mkU, 2000);
plot(ax, [1 2], m, '-', 'Color', S.ink, 'LineWidth', 2);
for j = 1:2, plot(ax, [j j], ci(:, j), '-', 'Color', S.ink, 'LineWidth', 1.2); end
plot(ax, 1, m(1), 'o', 'MarkerSize', 8, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', S.ink);
plot(ax, 2, m(2), 'o', 'MarkerSize', 8, 'MarkerFaceColor', S.ink, 'MarkerEdgeColor', S.ink);
xlim(ax, [0.6 2.4]);  set(ax, 'XTick', [1 2], 'XTickLabel', {'faces away', 'faces pref.'});
ylabel(ax, ['Target in RF, unit mean (' char(176) ')']);
title(ax, {sprintf('%.2f vs %.2f%s', m(2), m(1), char(176)), sprintf('%d / %d units higher when pref., P = %s', nnz(covPu > covAu), nU, pfmt(pCov))}, ...
    'FontSize', 8.5, 'FontWeight', 'normal');
ms_letter(f, ax, 'c', S, 0.05);

% d: response step per group
ax = ms_axes(f, [0.08 0.11 0.30 0.25], S);
plot(ax, [0.5 3.5], [0 0], '-', 'Color', S.light);
for g = 1:3
    v = STu(:, g);  ok = isfinite(v);  xj = g + 0.22 * (rand(RandStream('mt19937ar', 'Seed', g), nnz(ok), 1) - 0.5);
    scatter(ax, xj, v(ok), 12, cG(g, :), 'filled', 'MarkerFaceAlpha', 0.35);
    plot(ax, [g g], ciSt(:, g), '-', 'Color', S.ink, 'LineWidth', 1.6);
    plot(ax, g, mSt(g), 'o', 'MarkerSize', 8, 'MarkerFaceColor', cG(g, :), 'MarkerEdgeColor', S.ink);
    text(ax, g, 0.95, sprintf('%+.2f z\n%s', mSt(g), stars(pSt(g))), 'Units', 'data', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontSize', 8, 'FontName', S.font);
end
xlim(ax, [0.5 3.5]);  ylim(ax, [-0.6 1.3]);
set(ax, 'XTick', 1:3, 'XTickLabel', {'pref. covers more', 'equal', 'away covers more'});
ylabel(ax, {'Response step (z)', 'target faces pref. − away'});
title(ax, 'Is the response higher for preferred-facing targets in every group?', 'FontSize', 9, 'FontWeight', 'normal');
ms_letter(f, ax, 'd', S, 0.05);

% e: step vs coverage difference (binned)
ax = ms_axes(f, [0.48 0.11 0.30 0.25], S);
plot(ax, [-5 5], [0 0], '-', 'Color', S.light);  plot(ax, [0 0], [-0.4 0.8], '-', 'Color', S.light);
ok = nB >= 10;
for b = find(ok), plot(ax, ctrC([b b]), ciB(:, b), '-', 'Color', S.ink, 'LineWidth', 1.2); end
plot(ax, ctrC(ok), mB(ok), '-', 'Color', S.ink, 'LineWidth', 1.2);
for b = find(ok)
    g = 2;  if ctrC(b) > 0.25, g = 1; elseif ctrC(b) < -0.25, g = 3; end
    plot(ax, ctrC(b), mB(b), 'o', 'MarkerSize', 7, 'MarkerFaceColor', cG(g, :), 'MarkerEdgeColor', S.ink);
end
xlim(ax, [-5 5]);  ylim(ax, [-0.4 0.8]);
xlabel(ax, ['Coverage difference, pref. − away (' char(176) ' of target arm in RF)']);
ylabel(ax, 'Response step (z)');
title(ax, 'Response step vs coverage difference (unit means per bin)', 'FontSize', 9, 'FontWeight', 'normal');
ms_letter(f, ax, 'e', S, 0.05);

% f: text box with the logic
annotation(f, 'textbox', [0.80 0.10 0.185 0.27], 'String', { ...
    'How to read this', '', ...
    ['Both conditions show the same image: only which arm is the target changes. ' ...
     'So the stimulus in the RF is identical; the question is only whether the target arm is the one inside the RF.'], '', ...
    'If the AFA were only an RF-coverage effect, the step in d would be ~0 for "equal" and negative for "away covers more".'}, ...
    'EdgeColor', [0.85 0.85 0.85], 'FontName', S.font, 'FontSize', 8.5, 'Color', S.ink, 'VerticalAlignment', 'top');

ms_header(f, S, 'Simple RF-coverage check: is the target more in the RF when it faces the preferred direction?', ...
    sprintf(['Slightly: %.1f%s vs %.1f%s of target arm in the RF (c). At EQUAL coverage the response is still higher for preferred-facing targets (%+.2f z, d), ' ...
    'so coverage does not create the preference. When the away-facing target covers more, the step drops to %+.2f z: coverage adds to the direction effect.'], ...
    mean(covPu), char(176), mean(covAu), char(176), mSt(2), mSt(3)));
annotation(f, 'textbox', [0.02 0.0 0.96 0.035], 'String', sprintf(['IT, lines, direction-tuned units with a THINGS RF (F %d, N %d); quartets with the target ' ...
    'within %d%s of the preferred or opposite direction (as the AFA). Coverage = arm length inside a circle at the THINGS centre with radius = %g x THINGS size ' ...
    '(median %.1f%s). Equal = |difference| <= %.1f%s. Response = 300-500 ms, z per unit. Points in d: units; bars: 95%% unit bootstrap; P: signed rank across units.'], ...
    nnz(mkU == 1), nnz(mkU == 2), x_deg, char(176), RF_R, median([UINFO.r]), char(176), TOL, char(176)), ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
nm = 'Fig21_RF_coverage_simple';  if RF_R ~= 1, nm = sprintf('%s_r%g', nm, RF_R); end
ms_save(f, S, nm);
close(f);
fprintf('saved %s\n', nm);

%% ---- local functions --------------------------------------------------------------------
function L = seg_in_circle(p0, p1, c, r)
% length of the segment p0-p1 inside the circle (centre c, radius r)
d = p1 - p0;  f0 = p0 - c;
a = d * d';  b = 2 * f0 * d';  cc = f0 * f0' - r ^ 2;  disc = b ^ 2 - 4 * a * cc;
if a == 0 || disc <= 0, L = 0; return; end
t = sort([(-b - sqrt(disc)) / (2 * a), (-b + sqrt(disc)) / (2 * a)]);
t = min(max(t, 0), 1);  L = (t(2) - t(1)) * sqrt(a);
end

function draw_display(ax, G, k, U0, cT, cD, cRF)
% one display: both arms (target green, distractor purple), RF circle with the in-RF parts
% of the arms drawn thick, fixation cross, preferred-direction arrow at the RF centre
s0 = G.s0(k, :);  tf = G.tf(k, :);  tb = G.tb(k, :);  rf = U0.rf;  r = U0.r;
th = linspace(0, 2 * pi, 120);
fill(ax, rf(1) + r * cos(th), rf(2) + r * sin(th), cRF, 'FaceAlpha', 0.08, 'EdgeColor', cRF, 'LineWidth', 1);
plot(ax, [s0(1) tb(1)], [s0(2) tb(2)], '-', 'Color', cD, 'LineWidth', 1.2);
plot(ax, [s0(1) tf(1)], [s0(2) tf(2)], '-', 'Color', cT, 'LineWidth', 1.2);
seg_draw(ax, s0, tb, rf, r, cD);  seg_draw(ax, s0, tf, rf, r, cT);
plot(ax, s0(1), s0(2), 'o', 'MarkerSize', 3, 'MarkerFaceColor', [1 0.8 0], 'MarkerEdgeColor', [0.3 0.3 0.3]);
plot(ax, [-0.3 0.3], [0 0], 'k-', 'LineWidth', 0.8);  plot(ax, [0 0], [-0.3 0.3], 'k-', 'LineWidth', 0.8);
u = [cosd(U0.prefDeg), sind(U0.prefDeg)] * r * 0.6;
quiver(ax, rf(1) - u(1) / 2, rf(2) - u(2) / 2, u(1), u(2), 0, 'Color', 'k', 'LineWidth', 1, 'MaxHeadSize', 0.8);
P = [s0; tf; tb; rf + [r r]; rf - [r r]; 0 0];
pad = 0.6;  xlim(ax, [min(P(:, 1)) - pad, max(P(:, 1)) + pad]);  ylim(ax, [min(P(:, 2)) - pad, max(P(:, 2)) + pad]);
set(ax, 'YDir', 'reverse');                               % screen coordinates (y down)
end

function seg_draw(ax, p0, p1, c, r, col)
d = p1 - p0;  f0 = p0 - c;  a = d * d';  b = 2 * f0 * d';  cc = f0 * f0' - r ^ 2;  disc = b ^ 2 - 4 * a * cc;
if a == 0 || disc <= 0, return; end
t = sort([(-b - sqrt(disc)) / (2 * a), (-b + sqrt(disc)) / (2 * a)]);  t = min(max(t, 0), 1);
if t(2) <= t(1), return; end
q0 = p0 + t(1) * d;  q1 = p0 + t(2) * d;
plot(ax, [q0(1) q1(1)], [q0(2) q1(2)], '-', 'Color', col, 'LineWidth', 4);
end

function s = pfmt(p)
if p < 1e-10, s = '< 1e-10'; elseif p < 0.001, s = sprintf('%.0e', p); else, s = sprintf('%.3f', p); end
end

function s = stars(p)
if ~isfinite(p), s = ''; elseif p < 0.001, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; else, s = 'n.s.'; end
end
