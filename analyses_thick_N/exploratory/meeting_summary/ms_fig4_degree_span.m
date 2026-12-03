%% ms_fig4_degree_span.m
% Meeting summary, item 4: visual-degree span of the AFA x axis. Repeats the data
% preparation of afa_pub_figure.m (same units, quartets, +/-30 deg window) and keeps
% every quartet's target-arm-midpoint projection on the unit's preferred axis.
S = ms_style();
x_deg = 30;  timeBin = 3;  nGroups = 4;
PPD = struct('F', 38.05, 'N', 44.82);
pool = struct('pP', {}, 'pA', {}, 'monkey', {});
mid = cell(1, 2);  junc = cell(1, 2);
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
    Stall = load(tallFile, 'ALLCOORDS');  AC = Stall.ALLCOORDS;
    sn = fieldnames(AC);  [~, o] = sort(cellfun(@(x) sscanf(x, 'stim_%d'), sn));  sn = sn(o);  nStim = numel(sn);
    t_fig = nan(nStim, 2);  sj = nan(nStim, 2);
    for k = 1:nStim
        sv = double(AC.(sn{k}).s(:))';
        t_fig(k, :) = 0.5 * (sv + double(AC.(sn{k}).t_fig(:))');  sj(k, :) = sv;
    end
    mid{iMonkey} = t_fig / ppd;  junc{iMonkey} = sj / ppd;
    R3_full = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, sprintf('SNR_capsules_%s_d12.mat', M)), M, 'cfg', cfg);
    R3.meanAct = R3_full.meanAct(RFrange, :, :);  R3.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
    if isvector(R3_full.nTrials), R3.nTrials = R3_full.nTrials(:);
    elseif ismatrix(R3_full.nTrials) && size(R3_full.nTrials, 1) >= max(RFrange), R3.nTrials = R3_full.nTrials(RFrange, :);
    else, R3.nTrials = R3_full.nTrials;
    end
    Tall_IT = load(tallFile, 'Tall_IT').Tall_IT;
    SNR = compute_snr_per_color_sites(R3, Tall_IT, (1:nSites).', 'Verbose', false);
    QT = BASE.QuartetTable;  stimRef_q = double(QT.stimRef(:));  targetDir_q = double(QT.targetDirDeg(:));
    for u = 1:height(tunedRows)
        iS = tunedRows.localIdx(u);  prefD = prefDeg_all(iS);  u_pref = [cosd(prefD), sind(prefD)];
        muS = SNR.muSpont(iS);  sdS = SNR.sdSpont(iS);
        if ~(isfinite(muS) && isfinite(sdS) && sdS > 0), continue; end
        act = (double(squeeze(R3.meanAct(iS, :, timeBin))).' - muS) / sdS;
        projAlong = t_fig * u_pref.';
        [bPP, bPA] = deal([]);
        for q = 1:height(QT)
            angDiff = mod((targetDir_q(q) - prefD) + 180, 360) - 180;
            pairA = stimRef_q(q) + [0 4];  pairB = stimRef_q(q) + 1 + [0 4];
            if abs(angDiff) <= x_deg, prefPair = pairA; antipPair = pairB;
            elseif abs(angDiff) >= 180 - x_deg, prefPair = pairB; antipPair = pairA;
            else, continue
            end
            if any(prefPair > nStim) || any(antipPair > nStim), continue; end
            if ~isfinite(mean(act(prefPair), 'omitnan')) || ~isfinite(mean(act(antipPair), 'omitnan')), continue; end
            bPP(end + 1) = mean(projAlong(prefPair)) / ppd; %#ok<SAGROW>
            bPA(end + 1) = mean(projAlong(antipPair)) / ppd; %#ok<SAGROW>
        end
        if numel(bPP) < nGroups, continue; end
        pool(end + 1) = struct('pP', bPP(:), 'pA', bPA(:), 'monkey', iMonkey); %#ok<SAGROW>
    end
end
A = load(fullfile(S.root, 'results', 'attentional_field', 'pub', 'AFA_pub_data.mat'), 'OUTS');
nU = numel(pool);  mkU = [pool.monkey]';
fprintf('%d units (F %d, N %d)\n', nU, nnz(mkU == 1), nnz(mkU == 2));

%% ---- figure ----
f = figure('Units', 'centimeters', 'Position', [2 2 32 14], 'Color', 'w', 'Visible', 'off');
mkName = {'F', 'N'};  mkCol = {S.mk.F, S.mk.N};

% a: screen map of target-arm midpoints
ax = ms_axes(f, [0.05 0.16 0.24 0.64], S);
th = linspace(0, 2 * pi, 200);
patch(ax, 3 * cos(th), 3 * sin(th), [0.95 0.95 0.95], 'EdgeColor', [0.7 0.7 0.7], 'LineStyle', '--');
for m = [2 1]
    scatter(ax, mid{m}(:, 1), mid{m}(:, 2), 10, mkCol{m}, 'filled', 'MarkerFaceAlpha', 0.45);
end
plot(ax, 0, 0, '+', 'Color', S.ink, 'MarkerSize', 10, 'LineWidth', 1.5);
text(ax, 2.2, -2.75, '3 deg', 'FontName', S.font, 'FontSize', 8, 'Color', [0.45 0.45 0.45]);
axis(ax, 'equal');  xlim(ax, [-8 8]);  ylim(ax, [-6.5 6.5]);
xlabel(ax, 'Horizontal (deg)');  ylabel(ax, 'Vertical (deg)');
title(ax, 'Target-arm midpoints on the screen', 'FontSize', 10, 'FontWeight', 'normal');
text(ax, -7.7, 6.2, 'monkey N', 'Color', S.mk.N, 'FontName', S.font, 'FontSize', 8.5, 'VerticalAlignment', 'top');
text(ax, -7.7, 5.3, 'monkey F', 'Color', S.mk.F, 'FontName', S.font, 'FontSize', 8.5, 'VerticalAlignment', 'top');
ms_letter(f, ax, 'a', S, 0.04);

% b: distribution of x (projection on the preferred axis), both arms
ax = ms_axes(f, [0.37 0.16 0.27 0.64], S);
ed = -6:0.25:6;
allP = vertcat(pool.pP);  allA = vertcat(pool.pA);
for m = 1:2
    k = mkU == m;
    v = [vertcat(pool(k).pP); vertcat(pool(k).pA)];
    c = histcounts(v, ed, 'Normalization', 'probability');
    stairs(ax, ed, [c c(end)], '-', 'Color', mkCol{m}, 'LineWidth', 1.6);
end
yl = [0 0.08];
for x = [-3 3], plot(ax, [x x], yl, '--', 'Color', S.grey, 'LineWidth', 0.8); end
q = A.OUTS.FN.all;
plot(ax, q.xP, 0.075 * ones(1, 4), 'v', 'MarkerFaceColor', S.fld, 'MarkerEdgeColor', 'none', 'MarkerSize', 7);
plot(ax, q.xA, 0.075 * ones(1, 4), 'v', 'MarkerFaceColor', S.grey, 'MarkerEdgeColor', 'none', 'MarkerSize', 7);
text(ax, 5.9, 0.0715, sprintf('quartile means\n(AFA x positions)'), 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
    'FontName', S.font, 'FontSize', 8, 'Color', S.grey);
xlim(ax, [-6 6]);  ylim(ax, yl);
xlabel(ax, 'x = target-arm midpoint along preferred axis (deg)');  ylabel(ax, 'Fraction of quartets');
pr = prctile([allP; allA], [5 95]);
title(ax, sprintf('All kept quartets: 5-95%% range %.1f to %+.1f deg', pr), 'FontSize', 10, 'FontWeight', 'normal');
ms_letter(f, ax, 'b', S, 0.045);

% c: per-unit span
ax = ms_axes(f, [0.72 0.16 0.25 0.64], S);
lo = arrayfun(@(p) min([p.pP; p.pA]), pool)';  hi = arrayfun(@(p) max([p.pP; p.pA]), pool)';
[~, o] = sort(hi - lo);
for i = 1:nU
    u = o(i);
    plot(ax, [lo(u) hi(u)], [i i], '-', 'Color', [mkCol{mkU(u)} 0.6], 'LineWidth', 1);
end
for x = [-3 3], plot(ax, [x x], [0 nU + 1], '--', 'Color', S.grey, 'LineWidth', 0.8); end
plot(ax, [0 0], [0 nU + 1], '-', 'Color', S.light);
xlim(ax, [-7 7]);  ylim(ax, [0 nU + 1]);
xlabel(ax, 'Span of x per unit (deg)');  ylabel(ax, 'Units (sorted by span)');
both3 = mean(lo <= -3 & hi >= 3);
title(ax, sprintf('%.0f%% of units reach both -3 and +3 deg', 100 * both3), 'FontSize', 10, 'FontWeight', 'normal');
ms_letter(f, ax, 'c', S, 0.045);

ms_header(f, S, '4  AFA x axis covers +/-3 visual degrees on both sides', ...
    sprintf(['x = target-arm midpoint projected on the unit''s preferred axis (pixels / ppd: F 38.05, N 44.82). ' ...
     'Arms are ~12 deg long, but midpoints projected on the axis span %.1f to %+.1f deg (5-95%%); outer quartiles sit at about +/-3.3 deg.'], pr));
annotation(f, 'textbox', [0.02 0.0 0.96 0.04], 'String', ...
    sprintf('%d direction-tuned IT units (F %d, N %d), quartets with target direction within +/-30 deg of the preferred (or anti-preferred) direction; same selection as the AFA figure.', ...
    nU, nnz(mkU == 1), nnz(mkU == 2)), 'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey);
ms_save(f, S, 'Fig4_AFA_degree_span');
close(f);
fprintf('Fig4: range 5-95 %s; per-unit median span %.1f; both +/-3: %.2f\n', mat2str(pr, 3), median(hi - lo), both3);
