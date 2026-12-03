%% ms_fig8_afa_fine_bins.m
% AFA profiles without averaging the extremes into quartile groups. Same units,
% quartets (+/-30 deg direction window), late window and per-unit centring as
% afa_pub_figure.m; instead of 4 position-ranked groups per unit, every quartet is
% placed in a fixed 1-deg bin of x (target-arm midpoint along the preferred axis).
% Per unit the bin mean is taken, then units are averaged (each unit counts once per
% bin); 95% CI = unit bootstrap within monkey. Bins with < MINU units are not drawn.
% Object / field labels: AFA_units.mat of the main analysis (objFrac > 0.5).
S = ms_style();
x_deg = 30;  timeBin = 3;  nGroups = 4;  MINU = 10;
PPD = struct('F', 38.05, 'N', 44.82);
ed = -6.5:1:6.5;  bc = ed(1:end - 1) + 0.5;  nb = numel(bc);
pool = struct('xP', {}, 'yP', {}, 'xA', {}, 'yA', {}, 'monkey', {}, 'chan', {});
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
    t_fig = nan(nStim, 2);
    for k = 1:nStim, t_fig(k, :) = 0.5 * (double(AC.(sn{k}).s(:))' + double(AC.(sn{k}).t_fig(:))'); end
    R3_full = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, sprintf('SNR_capsules_%s_d12.mat', M)), M, 'cfg', cfg);
    R3.meanAct = R3_full.meanAct(RFrange, :, :);  R3.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
    if isvector(R3_full.nTrials), R3.nTrials = R3_full.nTrials(:);
    elseif ismatrix(R3_full.nTrials) && size(R3_full.nTrials, 1) >= max(RFrange), R3.nTrials = R3_full.nTrials(RFrange, :);
    else, R3.nTrials = R3_full.nTrials;
    end
    SNR = compute_snr_per_color_sites(R3, load(tallFile, 'Tall_IT').Tall_IT, (1:nSites).', 'Verbose', false);
    QT = BASE.QuartetTable;  stimRef_q = double(QT.stimRef(:));  targetDir_q = double(QT.targetDirDeg(:));
    for u = 1:height(tunedRows)
        iS = tunedRows.localIdx(u);  prefD = prefDeg_all(iS);  u_pref = [cosd(prefD), sind(prefD)];
        muS = SNR.muSpont(iS);  sdS = SNR.sdSpont(iS);
        if ~(isfinite(muS) && isfinite(sdS) && sdS > 0), continue; end
        act = (double(squeeze(R3.meanAct(iS, :, timeBin))).' - muS) / sdS;
        projAlong = t_fig * u_pref.';
        [xP, xA, yP, yA] = deal([]);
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
        end
        if numel(xP) < nGroups, continue; end
        gm = mean([yP yA]);
        pool(end + 1) = struct('xP', xP(:), 'yP', yP(:) - gm, 'xA', xA(:), 'yA', yA(:) - gm, ...
            'monkey', iMonkey, 'chan', RFrange(iS)); %#ok<SAGROW>
    end
end
nU = numel(pool);  mk = [pool.monkey]';  ch = [pool.chan]';
UN = load(fullfile(S.root, 'results', 'attentional_field', 'pub', 'AFA_units.mat'), 'Units');  UN = UN.Units;
objFrac = nan(nU, 1);
for u = 1:nU
    k = find(UN.monkey == mk(u) & UN.chan == ch(u), 1);
    if ~isempty(k), objFrac(u) = UN.objFrac(k); end
end
fprintf('%d units (F %d, N %d); labels matched %d\n', nU, nnz(mk == 1), nnz(mk == 2), nnz(isfinite(objFrac)));

% per-unit bin means
[BP, BA] = deal(nan(nU, nb));
for u = 1:nU
    p = pool(u);
    iP = discretize(p.xP, ed);  iA = discretize(p.xA, ed);
    for b = 1:nb
        if any(iP == b), BP(u, b) = mean(p.yP(iP == b)); end
        if any(iA == b), BA(u, b) = mean(p.yA(iA == b)); end
    end
end
allX = [vertcat(pool.xP); vertcat(pool.xA)];


%% ---- figure ----
f = figure('Units', 'centimeters', 'Position', [2 2 32 15], 'Color', 'w', 'Visible', 'off');
sets = {true(nU, 1), objFrac > 0.5, objFrac <= 0.5};
names = {'All units', '"Object-oriented" units', '"Attentional-field" units'};
cols = {S.ink, S.obj, S.fld};
stats = cell(3, 1);
for s = 1:3
    k = find(sets{s});
    ax = ms_axes(f, [0.06 + (s - 1) * 0.31, 0.30, 0.26, 0.48], S);
    plot(ax, [-7 7], [0 0], '-', 'Color', S.light);  plot(ax, [0 0], [-0.4 0.3], '-', 'Color', S.light);
    for side = 1:2
        if side == 1, B = BP(k, :); c = cols{s}; fc = cols{s}; else, B = BA(k, :); c = S.grey; fc = 'w'; end
        nUb = sum(isfinite(B), 1);
        [m, ci] = ms_bootmean(B, mk(k), 1000);
        ok = nUb >= MINU;
        for b = find(ok), plot(ax, [bc(b) bc(b)], ci(:, b), '-', 'Color', c, 'LineWidth', 1); end
        plot(ax, bc(ok), m(ok), '-o', 'Color', c, 'LineWidth', 1.6, 'MarkerFaceColor', fc, 'MarkerEdgeColor', c, 'MarkerSize', 5.5);
        few = ~ok & nUb > 0;
        plot(ax, bc(few), m(few), 'o', 'Color', c, 'MarkerSize', 4, 'MarkerFaceColor', 'none', 'LineStyle', 'none');
        if side == 1, nUP = nUb; else, nUA = nUb; end
    end
    xlim(ax, [-7 7]);  ylim(ax, [-0.4 0.3]);  set(ax, 'XTick', -6:2:6);
    title(ax, sprintf('%s (n = %d)', names{s}, numel(k)), 'FontSize', 10, 'FontWeight', 'bold', 'Color', cols{s});
    xlabel(ax, 'Target-arm midpoint along preferred direction (deg)');
    if s == 1
        ylabel(ax, 'IT response, 300-500 ms (z, centred)');
        text(ax, 6.8, 0.29, 'target faces preferred', 'Color', S.ink, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
        text(ax, -6.8, -0.39, 'target faces away', 'Color', S.grey, 'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 8.5);
    end
    ms_letter(f, ax, char('a' + s - 1), S, 0.045);
    % units per bin
    axn = ms_axes(f, [0.06 + (s - 1) * 0.31, 0.09, 0.26, 0.09], S);
    bar(axn, bc - 0.18, nUP, 0.35, 'FaceColor', cols{s}, 'EdgeColor', 'none');
    bar(axn, bc + 0.18, nUA, 0.35, 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', 'none');
    plot(axn, [-7 7], [MINU MINU], ':', 'Color', S.grey);
    xlim(axn, [-7 7]);  set(axn, 'XTick', -6:2:6, 'XTickLabel', []);
    if s == 1, ylabel(axn, 'units / bin'); end
    stats{s} = sprintf('%s: x bins %s | pref %s | away %s | units pref %s', names{s}, mat2str(bc), ...
        mat2str(mean(BP(k, :), 1, 'omitnan'), 2), mat2str(mean(BA(k, :), 1, 'omitnan'), 2), mat2str(nUP));
end
axk = ms_axes(f, [0.06 0.845 0.8 0.02], S);  axis(axk, 'off');  xlim(axk, [0 1]);  ylim(axk, [0 1]);
plot(axk, [0 0.025], [0.5 0.5], '-o', 'Color', S.ink, 'MarkerFaceColor', S.ink, 'MarkerSize', 5);
text(axk, 0.033, 0.5, '1-deg bins, all quartets (open: < 10 units)', 'FontName', S.font, 'FontSize', 8);
text(axk, 0.40, 0.5, sprintf('quartet positions span %.1f to %+.1f deg', min(allX), max(allX)), 'FontName', S.font, 'FontSize', 8, 'Color', S.grey);

ms_header(f, S, 'AFA without averaging the extremes: every quartet in fixed 1-deg bins', ...
    ['Wherever both exist, preferred-facing targets give more response than facing-away ones (the step). ' ...
     'The extremes extend the trends; the outer bins rest on fewer units (bars below).']);
annotation(f, 'textbox', [0.02 0.0 0.96 0.04], 'String', ...
    ['Same units, quartets (T-D direction within +/-30 deg of preferred / anti-preferred), late window and per-unit centring as the AFA figure. ' ...
     'Each unit contributes its mean per bin; points = mean over units, bars = 95% unit bootstrap (within monkey). Object / field labels from the main AFA classification.'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom');
ms_save(f, S, 'Fig8_AFA_fine_bins');
close(f);
fprintf('%s\n', stats{:});
