%% ms_fig20_afa_rf_coverage.m
% RF coverage behind the AFA profiles (Fig8): for every quartet used in the AFA, how much of
% the target arm and of the distractor arm lies in the unit's RF, in the condition where the
% target faces the preferred direction (coloured in Fig8) and where it faces away (grey).
% Same units, quartets (+/-30 deg window) and 1-deg position bins as ms_fig8_afa_fine_bins.m;
% only units with a THINGS RF. Coverage = RF-weighted arm length (Gaussian RF at the THINGS
% centre, sigma = THINGS size), expressed relative to the unit's largest arm coverage over all
% stimuli (0..1). Note: the two conditions of a quartet are the same images with the target
% swapped, so target coverage when facing away = distractor coverage when facing preferred.
S = ms_style();
x_deg = 30;  timeBin = 3;  nGroups = 4;  MINU = 10;
PPD = struct('F', 38.05, 'N', 44.82);
ed = -6.5:1:6.5;  bc = ed(1:end - 1) + 0.5;  nb = numel(bc);
cfg0 = config();
pool = struct('xP', {}, 'xA', {}, 'yP', {}, 'yA', {}, 'cTP', {}, 'cDP', {}, 'cTA', {}, 'cDA', {}, ...
    'monkey', {}, 'chan', {}, 'rfAlong', {}, 'rfDeg', {}, 'rfSize', {});
tt = linspace(0, 1, 60).';
for iMonkey = 1:2
    if iMonkey == 1, M = 'F';  cfg = config_figaro(); else, M = 'N';  cfg = config(); end
    ppd = PPD.(M);
    BASE = load(fullfile(cfg.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', M)), 'OUT').OUT;
    FitLate = BASE.FitLate;  RFrange = BASE.RFrange(:);  nSites = numel(RFrange);
    prefDeg_all = mod([FitLate.prefDeg].', 360);
    pLate = [FitLate.pValueApprox].';  r2Late = [FitLate.r2TrainPct].';
    isDir = isfinite(pLate) & pLate < 0.05;
    TQ = sortrows(table((1:nSites).', r2Late, isDir, 'VariableNames', {'localIdx', 'r2', 'isSig'}), 'r2', 'descend');
    tunedRows = TQ(TQ.isSig, :);
    tallFile = fullfile(cfg.matDir, sprintf('Tall_IT_lines_%s.mat', M));
    AC = load(tallFile, 'ALLCOORDS').ALLCOORDS;
    sn = fieldnames(AC);  [~, o] = sort(cellfun(@(x) sscanf(x, 'stim_%d'), sn));  sn = sn(o);  nStim = numel(sn);
    t_fig = nan(nStim, 2);  armT = cell(nStim, 1);  armD = armT;  L = nan(nStim, 2);
    for k = 1:nStim
        s0 = double(AC.(sn{k}).s(:))';  f = double(AC.(sn{k}).t_fig(:))';  b = double(AC.(sn{k}).t_back(:))';
        t_fig(k, :) = 0.5 * (s0 + f);
        armT{k} = (s0 + tt .* (f - s0)) / ppd;  armD{k} = (s0 + tt .* (b - s0)) / ppd;
        L(k, :) = [norm(f - s0), norm(b - s0)] / ppd;
    end
    R3_full = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, sprintf('SNR_capsules_%s_d12.mat', M)), M, 'cfg', cfg);
    R3.meanAct = R3_full.meanAct(RFrange, :, :);  R3.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
    if isvector(R3_full.nTrials), R3.nTrials = R3_full.nTrials(:);
    elseif ismatrix(R3_full.nTrials) && size(R3_full.nTrials, 1) >= max(RFrange), R3.nTrials = R3_full.nTrials(RFrange, :);
    else, R3.nTrials = R3_full.nTrials;
    end
    SNR = compute_snr_per_color_sites(R3, load(tallFile, 'Tall_IT').Tall_IT, (1:nSites).', 'Verbose', false);
    QT = BASE.QuartetTable;  stimRef_q = double(QT.stimRef(:));  targetDir_q = double(QT.targetDirDeg(:));
    RF = load(fullfile(cfg0.matDir, sprintf('THINGS_RF1s_%s.mat', M)), 'all_centrex', 'all_centrey', 'all_szx');
    for u = 1:height(tunedRows)
        iS = tunedRows.localIdx(u);  prefD = prefDeg_all(iS);  u_pref = [cosd(prefD), sind(prefD)];
        muS = SNR.muSpont(iS);  sdS = SNR.sdSpont(iS);
        if ~(isfinite(muS) && isfinite(sdS) && sdS > 0), continue; end
        ch = RFrange(iS);
        rf = [RF.all_centrex(ch), RF.all_centrey(ch)] / ppd;  sz = RF.all_szx(ch) / ppd;
        if ~(all(isfinite(rf)) && isfinite(sz) && sz > 0), continue; end          % units with a THINGS RF only
        WT = cellfun(@(p) mean(exp(-sum((p - rf).^2, 2) / (2 * sz^2))), armT) .* L(:, 1);
        WD = cellfun(@(p) mean(exp(-sum((p - rf).^2, 2) / (2 * sz^2))), armD) .* L(:, 2);
        Wmax = max([WT; WD]);  WT = WT / Wmax;  WD = WD / Wmax;
        act = (double(squeeze(R3.meanAct(iS, :, timeBin))).' - muS) / sdS;
        projAlong = t_fig * u_pref.';
        [xP, xA, yP, yA, cTP, cDP, cTA, cDA] = deal([]);
        for q = 1:height(QT)
            angDiff = mod((targetDir_q(q) - prefD) + 180, 360) - 180;
            pairA = stimRef_q(q) + [0 4];  pairB = stimRef_q(q) + 1 + [0 4];
            if abs(angDiff) <= x_deg, prefPair = pairA; antipPair = pairB;
            elseif abs(angDiff) >= 180 - x_deg, prefPair = pairB; antipPair = pairA;
            else, continue
            end
            if any(prefPair > nStim) || any(antipPair > nStim), continue; end
            ap = mean(act(prefPair), 'omitnan');  aa = mean(act(antipPair), 'omitnan');
            if ~isfinite(ap) || ~isfinite(aa), continue; end
            xP(end + 1) = mean(projAlong(prefPair)) / ppd;  xA(end + 1) = mean(projAlong(antipPair)) / ppd; %#ok<SAGROW>
            yP(end + 1) = ap;  yA(end + 1) = aa; %#ok<SAGROW>
            cTP(end + 1) = mean(WT(prefPair));  cDP(end + 1) = mean(WD(prefPair)); %#ok<SAGROW>
            cTA(end + 1) = mean(WT(antipPair));  cDA(end + 1) = mean(WD(antipPair)); %#ok<SAGROW>
        end
        if numel(xP) < nGroups, continue; end
        gm = mean([yP yA]);
        pool(end + 1) = struct('xP', xP(:), 'xA', xA(:), 'yP', yP(:) - gm, 'yA', yA(:) - gm, 'cTP', cTP(:), 'cDP', cDP(:), ...
            'cTA', cTA(:), 'cDA', cDA(:), 'monkey', iMonkey, 'chan', ch, 'rfAlong', rf * u_pref', 'rfDeg', rf, 'rfSize', sz); %#ok<SAGROW>
    end
end
nU = numel(pool);  mk = [pool.monkey]';  ch = [pool.chan]';
UN = load(fullfile(S.root, 'results', 'attentional_field', 'pub', 'AFA_units.mat'), 'Units');  UN = UN.Units;
objFrac = nan(nU, 1);
for u = 1:nU
    k = find(UN.monkey == mk(u) & UN.chan == ch(u), 1);
    if ~isempty(k), objFrac(u) = UN.objFrac(k); end
end
isO = objFrac > 0.5;
fprintf('%d units with an RF (F %d, N %d)\n', nU, nnz(mk == 1), nnz(mk == 2));

% per-unit bin means (x = target-arm midpoint along the preferred axis, as Fig8)
[TP, DP, TA, DA] = deal(nan(nU, nb));
for u = 1:nU
    p = pool(u);  iP = discretize(p.xP, ed);  iA = discretize(p.xA, ed);
    for b = 1:nb
        if any(iP == b), TP(u, b) = mean(p.cTP(iP == b));  DP(u, b) = mean(p.cDP(iP == b)); end
        if any(iA == b), TA(u, b) = mean(p.cTA(iA == b));  DA(u, b) = mean(p.cDA(iA == b)); end
    end
end
% per-unit summaries over all quartets
covTP = arrayfun(@(p) mean(p.cTP), pool)';  covDP = arrayfun(@(p) mean(p.cDP), pool)';
covTA = arrayfun(@(p) mean(p.cTA), pool)';  covDA = arrayfun(@(p) mean(p.cDA), pool)';
imb = covTP - covTA;                         % target coverage, facing preferred minus facing away
step = arrayfun(@(p) mean(p.yP) - mean(p.yA), pool)';
rfAl = [pool.rfAlong]';

%% ---- figure ----
f = figure('Units', 'centimeters', 'Position', [2 2 32 18], 'Color', 'w', 'Visible', 'off');
cP = S.ink;  cA = [0.6 0.6 0.6];
% a, b: coverage vs position
ttl = {'Target arm in RF', 'Distractor arm in RF'};
for pnl = 1:2
    ax = ms_axes(f, [0.06 + (pnl - 1) * 0.31, 0.54, 0.26, 0.30], S);
    if pnl == 1, Yp = TP; Ya = TA; else, Yp = DP; Ya = DA; end
    for side = 1:2
        if side == 1, B = Yp; c = cP; fc = cP; else, B = Ya; c = cA; fc = 'w'; end
        ok = sum(isfinite(B), 1) >= MINU;
        [m, ci] = ms_bootmean(B, mk, 1000);
        for b = find(ok), plot(ax, [bc(b) bc(b)], ci(:, b), '-', 'Color', c, 'LineWidth', 1); end
        plot(ax, bc(ok), m(ok), '-o', 'Color', c, 'LineWidth', 1.6, 'MarkerFaceColor', fc, 'MarkerEdgeColor', c, 'MarkerSize', 5.5);
    end
    xlim(ax, [-7 7]);  ylim(ax, [0 1]);  set(ax, 'XTick', -6:2:6);
    xlabel(ax, 'Target-arm midpoint along preferred direction (deg)');
    ylabel(ax, 'RF coverage (rel. to unit max)');
    title(ax, ttl{pnl}, 'FontSize', 10, 'FontWeight', 'bold');
    if pnl == 1
        text(ax, 6.8, 0.97, 'target faces preferred', 'Color', cP, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
        text(ax, 6.8, 0.89, 'target faces away', 'Color', [0.45 0.45 0.45], 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
    end
    ms_letter(f, ax, char('a' + pnl - 1), S, 0.045);
end

% c: per-unit target coverage, preferred vs away
ax = ms_axes(f, [0.72 0.54 0.12 0.30], S);
for u = 1:nU, plot(ax, [1 2], [covTA(u) covTP(u)], '-', 'Color', [0.55 0.65 0.8 0.3], 'LineWidth', 0.5); end
[m, ci] = ms_bootmean([covTA covTP], mk, 2000);
plot(ax, [1 2], m, '-', 'Color', S.ink, 'LineWidth', 2);
for j = 1:2, plot(ax, [j j], ci(:, j), '-', 'Color', S.ink, 'LineWidth', 1.2); end
plot(ax, 1, m(1), 'o', 'MarkerSize', 8, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', S.ink);
plot(ax, 2, m(2), 'o', 'MarkerSize', 8, 'MarkerFaceColor', S.ink, 'MarkerEdgeColor', S.ink);
xlim(ax, [0.6 2.4]);  ylim(ax, [0 1]);  set(ax, 'XTick', [1 2], 'XTickLabel', {'faces away', 'faces pref.'});
ylabel(ax, 'Target arm in RF (mean, rel.)');
pI = signrank(imb);
title(ax, {'Per unit, all quartets', sprintf('%d / %d units higher when pref., P = %s', nnz(imb > 0), nU, pfmt(pI))}, 'FontSize', 8.5, 'FontWeight', 'normal');
ms_letter(f, ax, 'c', S, 0.05);

% d: imbalance vs RF position along the preferred axis
ax = ms_axes(f, [0.06 0.12 0.26 0.30], S);
plot(ax, [-6 6], [0 0], '-', 'Color', S.light);  plot(ax, [0 0], [-1 1], '-', 'Color', S.light);
scatter(ax, rfAl(isO), imb(isO), 18, S.obj, 'filled', 'MarkerFaceAlpha', 0.7);
scatter(ax, rfAl(~isO), imb(~isO), 18, S.fld, 'filled', 'MarkerFaceAlpha', 0.7);
[r1, p1] = corr(rfAl, imb, 'Type', 'Spearman');
xlim(ax, [-3 5]);  ylim(ax, [-0.25 0.25]);
xlabel(ax, 'RF centre along preferred direction (deg)');  ylabel(ax, {'Coverage imbalance', '(target in RF: pref. - away)'});
title(ax, sprintf('\\rho = %+.2f, P = %s', r1, pfmt(p1)), 'FontSize', 9, 'FontWeight', 'normal');
text(ax, -2.9, 0.24, 'object-oriented', 'Color', S.obj, 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
text(ax, -2.9, 0.205, 'attentional field', 'Color', S.fld, 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
ms_letter(f, ax, 'd', S, 0.05);

% e: response step vs coverage imbalance
ax = ms_axes(f, [0.40 0.12 0.24 0.30], S);
plot(ax, [-1 1], [0 0], '-', 'Color', S.light);  plot(ax, [0 0], [-1 1], '-', 'Color', S.light);
scatter(ax, imb(isO), step(isO), 18, S.obj, 'filled', 'MarkerFaceAlpha', 0.7);
scatter(ax, imb(~isO), step(~isO), 18, S.fld, 'filled', 'MarkerFaceAlpha', 0.7);
[r2, p2] = corr(imb, step, 'Type', 'Spearman');
pf = polyfit(imb, step, 1);
plot(ax, [-0.25 0.25], polyval(pf, [-0.25 0.25]), '-', 'Color', S.ink, 'LineWidth', 1);
xlim(ax, [-0.25 0.25]);  ylim(ax, [-0.1 0.6]);
xlabel(ax, 'Coverage imbalance (target in RF: pref. - away)');  ylabel(ax, {'Response step (z)', '(pref. - away)'});
title(ax, sprintf('\\rho = %+.2f, P = %s; intercept %+.3f z', r2, pfmt(p2), pf(2)), 'FontSize', 9, 'FontWeight', 'normal');
ms_letter(f, ax, 'e', S, 0.05);

% f: imbalance object vs field
ax = ms_axes(f, [0.72 0.12 0.12 0.30], S);
grp = {imb(isO), imb(~isO)};  cc = {S.obj, S.fld};
for g = 1:2
    v = grp{g};  xj = g + 0.18 * (rand(RandStream('mt19937ar', 'Seed', g), numel(v), 1) - 0.5);
    scatter(ax, xj, v, 14, cc{g}, 'filled', 'MarkerFaceAlpha', 0.6);
    plot(ax, g + [-0.25 0.25], median(v) * [1 1], '-', 'Color', S.ink, 'LineWidth', 2);
end
plot(ax, [0.5 2.5], [0 0], '-', 'Color', S.light);
pOF = ranksum(grp{1}, grp{2});
xlim(ax, [0.5 2.5]);  ylim(ax, [-0.25 0.25]);  set(ax, 'XTick', [1 2], 'XTickLabel', {'object', 'field'});
ylabel(ax, 'Coverage imbalance');
title(ax, sprintf('medians %+.2f / %+.2f, P = %s', median(grp{1}), median(grp{2}), pfmt(pOF)), 'FontSize', 8.5, 'FontWeight', 'normal');
ms_letter(f, ax, 'f', S, 0.05);

ms_header(f, S, 'RF coverage behind the AFA: is the target better covered when it faces the preferred direction?', ...
    sprintf(['There is an imbalance and it follows RF position (d), but it is small: the target covers %.2f vs %.2f of the unit maximum (pref. vs away; %d / %d units). ' ...
     'IT RFs are large, so both arms are mostly covered. The response step is present at zero imbalance (e, intercept %+.2f z).'], mean(covTP), mean(covTA), nnz(imb > 0), nU, pf(2)));
annotation(f, 'textbox', [0.02 0.0 0.96 0.04], 'String', ...
    ['IT, lines, direction-tuned units with a THINGS RF; same quartets (+/-30 deg) and position bins as the AFA figure. Coverage = RF-weighted arm length (Gaussian, THINGS centre and size), ' ...
     'relative to the unit''s largest arm coverage. Imbalance = mean target coverage facing preferred minus facing away (equivalently target minus distractor coverage when facing preferred). ' ...
     'Bars: 95% unit bootstrap; P: signed-rank (c), Spearman (d, e), rank-sum (f).'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
ms_save(f, S, 'Fig20_AFA_RF_coverage');
close(f);
fprintf('target coverage pref %.3f away %.3f; distractor pref %.3f away %.3f; imbalance mean %.3f median %.3f, %d/%d > 0, P %.2g\n', ...
    mean(covTP), mean(covTA), mean(covDP), mean(covDA), mean(imb), median(imb), nnz(imb > 0), nU, pI);
fprintf('per bin target pref %s\n               away %s\n', mat2str(mean(TP, 1, 'omitnan'), 2), mat2str(mean(TA, 1, 'omitnan'), 2));
fprintf('imbalance vs RF along: rho %.2f P %.2g | step vs imbalance: rho %.2f P %.2g, intercept %.3f slope %.3f\n', r1, p1, r2, p2, pf(2), pf(1));
fprintf('object vs field imbalance: %.3f vs %.3f P %.3g (n %d / %d)\n', median(grp{1}), median(grp{2}), pOF, numel(grp{1}), numel(grp{2}));
for m_ = 1:2, k = mk == m_; fprintf('monkey %d: imbalance mean %.3f, %d/%d > 0\n', m_, mean(imb(k)), nnz(imb(k) > 0), nnz(k)); end

function s = pfmt(p)
if p < 1e-10, s = '< 1e-10'; elseif p < 0.001, s = sprintf('%.0e', p); else, s = sprintf('%.3f', p); end
end
function o = ternary(c, a, b), if c, o = a; else, o = b; end, end
