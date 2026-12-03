% GC_TipOverlap_TDswap_N.m
% Nilsson: tests whether G1 (first GC group, closest to GC tip/crossing)
% shows an early response difference when the same color is at the RF but
% target/distractor assignment swaps (= which line is rendered on top changes).
%
% Figure 1 per area (2 rows):
%   Row 1: 4-condition time courses for G1 | G4 | G8
%   Row 2: Per-site delta (T-D) time courses with per-bin significance markers
%
% Figure 2 per area: Spatial RF map
%   Left/right panels: G1 RF positions colored by early yellow/purple delta
%   Bottom: G1 overlap vs non-overlap distribution comparison
%
% Areas: V1, V4, IT (Nilsson)

repoRoot = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
addpath(repoRoot);
addpath(genpath(fullfile(repoRoot, 'analyses_figaro')));
addpath(genpath(fullfile(repoRoot, 'core')));
addpath(genpath(fullfile(repoRoot, 'utils')));

cfg          = config();
monkeySuffix = "N";
earlyWinMs   = [50  75];
plotWinMs    = [-20 250];
smoothWins   = 3;
nGroups      = 8;
sigAlpha     = 0.001;
minConsecBins = 5;

cYellow  = [0.90 0.70 0.00];
cPurple  = [0.55 0.10 0.75];
lwTarget = 2.4;   lwDistr = 2.4;
lsTarget = '-';   lsDistr = '--';
semAlpha = 0.13;

% Diverging colormap (blue-white-red)
nCmap = 256; half = floor(nCmap/2);
cmap_bwr = [linspace(0,1,half)', linspace(0,1,half)', ones(half,1); ...
            ones(nCmap-half,1), linspace(1,0,nCmap-half)', linspace(1,0,nCmap-half)'];

areaLabels  = {'V1', 'V4', 'IT'};
ggroupFiles = { ...
    fullfile(cfg.resultsDir, 'grouped_alonggc_polygons_stim38_N8_d20_allvis_snr0p70_wdprime.mat'), ...
    fullfile(cfg.resultsDir, 'grouped_alonggc_polygons_V4_N_stim038_N8_d12_allvis_snr0p70_wdprime.mat'), ...
    fullfile(cfg.resultsDir, 'grouped_alonggc_polygons_IT_N_stim038_N8_d12_allvis_snr0p70_wdprime.mat')};
tallFiles   = { ...
    fullfile(cfg.matDir, 'Tall_V1_lines_N.mat'), ...
    fullfile(cfg.matDir, 'Tall_V4_lines_N.mat'), ...
    fullfile(cfg.matDir, 'Tall_IT_lines_N.mat')};
tallVarNames = {'Tall_V1', 'Tall_V4', 'Tall_IT'};

fprintf('Loading response and SNR capsules files...\n');
R_full  = load_capsules_struct_exclusion_aware( ...
    fullfile(cfg.matDir, 'Resp_capsules_N_d12.mat'), monkeySuffix, 'cfg', cfg);
R3_full = load_capsules_struct_exclusion_aware( ...
    fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'),  monkeySuffix, 'cfg', cfg);

% =========================================================================
for aIdx = 1:numel(areaLabels)
    area = areaLabels{aIdx};
    fprintf('\n===== %s Nilsson: GC-tip overlap T/D-swap analysis =====\n', area);

    Sg    = load(ggroupFiles{aIdx});  GGROUP = Sg.G;  CT = GGROUP.comboTable;
    St    = load(tallFiles{aIdx});    Tall = St.(tallVarNames{aIdx});
    nStim = numel(Tall);

    if strcmp(area, 'V1')
        R_resp = R_full;  R3 = R3_full;
        nSitesArea = 512;  siteRows = (1:512).';
    else
        RFrange    = St.RFrange(:);
        nSitesArea = numel(RFrange);
        siteRows   = (1:nSitesArea).';
        R_resp = R_full;
        R_resp.meanAct   = R_full.meanAct(RFrange,:,:);
        R_resp.meanSqAct = R_full.meanSqAct(RFrange,:,:);
        if ismatrix(R_full.nTrials) && size(R_full.nTrials,1) >= max(RFrange)
            R_resp.nTrials = R_full.nTrials(RFrange,:);
        else
            R_resp.nTrials = R_full.nTrials;
        end
        R3 = R3_full;
        R3.meanAct   = R3_full.meanAct(RFrange,:,:);
        R3.meanSqAct = R3_full.meanSqAct(RFrange,:,:);
        if ismatrix(R3_full.nTrials) && size(R3_full.nTrials,1) >= max(RFrange)
            R3.nTrials = R3_full.nTrials(RFrange,:);
        else
            R3.nTrials = R3_full.nTrials;
        end
    end

    nBins    = size(R_resp.meanAct, 3);
    tCenters = mean(double(R_resp.timeWindows), 2);

    SNRnorm = compute_snr_per_color_sites(R3, Tall, siteRows, 'Verbose', false);
    bVec  = double(SNRnorm.muSpont(siteRows));
    muYE  = double(SNRnorm.muYellowEarly(siteRows));
    muYL  = double(SNRnorm.muYellowLate(siteRows));
    muPE  = double(SNRnorm.muPurpleEarly(siteRows));
    muPL  = double(SNRnorm.muPurpleLate(siteRows));
    scVec = max([muYE muYL muPE muPL], [], 2) - bVec(:);
    scVec(~isfinite(scVec) | scVec <= 0) = NaN;
    prefIsYellow = muYE > muPE;

    % Assignment / color masks  [nSitesArea x nStim]
    fprintf('  Building assignment/color masks for %d stimuli...\n', nStim);
    stimNums = arrayfun(@(x) x.stimNum, Tall(:));
    [~, ordS] = sort(stimNums(:));  TallSorted = Tall(ordS);

    isTarget = false(nSitesArea, nStim);
    isDistr  = false(nSitesArea, nStim);
    isY      = false(nSitesArea, nStim);
    isP      = false(nSitesArea, nStim);
    for s = 1:nStim
        Ts  = TallSorted(s).T;
        asg = string(Ts.assignment(siteRows));
        col = string(Ts.center_color(siteRows));
        isTarget(:,s) = (asg == "target");
        isDistr(:,s)  = (asg == "distractor");
        isY(:,s)      = contains(lower(col), 'yellow');
        isP(:,s)      = contains(lower(col), 'purple');
    end

    nBlocks = floor(nStim / 8);  nQuartets = nBlocks * 2;
    qMbr = zeros(nQuartets, 4);
    for b = 0:(nBlocks-1)
        base = b*8;
        qMbr(2*b+1,:) = [base+1 base+2 base+5 base+6];
        qMbr(2*b+2,:) = [base+3 base+4 base+7 base+8];
    end

    earlyMask = (tCenters >= earlyWinMs(1)) & (tCenters <= earlyWinMs(2));

    % -----------------------------------------------------------------
    % Precompute per-site, per-stimulus overlap matrix [nSitesArea x nStim]
    % Used later to compute group-specific overlap fractions.
    % -----------------------------------------------------------------
    overlapMat = false(nSitesArea, nStim);
    for st = 1:nStim
        ov = logical(TallSorted(st).T.overlap(siteRows));
        overlapMat(:, st) = ov(:);
    end

    % RF pixel positions from first stimulus, converted to visual-centered coords
    T0 = TallSorted(1).T;
    allXpx = double(T0.x_px(siteRows));
    allYpx = double(T0.y_px(siteRows));
    ctrX   = median(allXpx(isfinite(allXpx)));
    ctrY   = median(allYpx(isfinite(allYpx)));
    allXvis = allXpx - ctrX;    % rightward positive
    allYvis = ctrY  - allYpx;   % upward positive

    % -----------------------------------------------------------------
    %% Per-group computation
    % -----------------------------------------------------------------
    GS(nGroups) = struct();

    for g = 1:nGroups
        CT_g = CT(double(CT.groupIdx) == g, :);
        nC   = height(CT_g);

        matYT = nan(nC, nBins);  matYD = nan(nC, nBins);
        matPT = nan(nC, nBins);  matPD = nan(nC, nBins);
        matDeltaY    = nan(nC, nBins);
        matDeltaP    = nan(nC, nBins);
        matDeltaPref = nan(nC, nBins);

        for ci = 1:nC
            s = double(CT_g.siteIdx(ci));
            q = double(CT_g.quartetIdx(ci));
            if s<1||s>nSitesArea||q<1||q>nQuartets, continue; end

            b = bVec(s);  sc = scVec(s);
            if ~isfinite(b)||~isfinite(sc)||sc<=0, continue; end

            stimsQ = qMbr(q,:);
            resp   = squeeze(double(R_resp.meanAct(s, stimsQ, :)));
            if size(resp,2)~=nBins, resp=resp.'; end
            rn = (resp - b) ./ sc;

            mYT = isY(s,stimsQ) & isTarget(s,stimsQ);
            mYD = isY(s,stimsQ) & isDistr(s,stimsQ);
            mPT = isP(s,stimsQ) & isTarget(s,stimsQ);
            mPD = isP(s,stimsQ) & isDistr(s,stimsQ);

            if any(mYT), matYT(ci,:) = smoothdata(mean(rn(mYT,:),1), 'movmean', smoothWins); end
            if any(mYD), matYD(ci,:) = smoothdata(mean(rn(mYD,:),1), 'movmean', smoothWins); end
            if any(mPT), matPT(ci,:) = smoothdata(mean(rn(mPT,:),1), 'movmean', smoothWins); end
            if any(mPD), matPD(ci,:) = smoothdata(mean(rn(mPD,:),1), 'movmean', smoothWins); end

            if any(mYT) && any(mYD)
                matDeltaY(ci,:) = smoothdata(mean(rn(mYT,:),1)-mean(rn(mYD,:),1), 'movmean', smoothWins);
            end
            if any(mPT) && any(mPD)
                matDeltaP(ci,:) = smoothdata(mean(rn(mPT,:),1)-mean(rn(mPD,:),1), 'movmean', smoothWins);
            end
            if prefIsYellow(s) && any(mYT) && any(mYD)
                matDeltaPref(ci,:) = matDeltaY(ci,:);
            elseif ~prefIsYellow(s) && any(mPT) && any(mPD)
                matDeltaPref(ci,:) = matDeltaP(ci,:);
            end
        end

        % Group-level TCs (for time-course figure)
        GS(g).meanYT = mean(matYT,1,'omitnan'); GS(g).semYT = std(matYT,0,1,'omitnan')./sqrt(sum(isfinite(matYT)));
        GS(g).meanYD = mean(matYD,1,'omitnan'); GS(g).semYD = std(matYD,0,1,'omitnan')./sqrt(sum(isfinite(matYD)));
        GS(g).meanPT = mean(matPT,1,'omitnan'); GS(g).semPT = std(matPT,0,1,'omitnan')./sqrt(sum(isfinite(matPT)));
        GS(g).meanPD = mean(matPD,1,'omitnan'); GS(g).semPD = std(matPD,0,1,'omitnan')./sqrt(sum(isfinite(matPD)));

        if ismember('along_GC', CT_g.Properties.VariableNames)
            GS(g).alongMid = mean(double(CT_g.along_GC),'omitnan');
        else
            GS(g).alongMid = g;
        end

        % ----- Per-site aggregation -----
        % Overlap fraction: fraction of this group's actual stimuli where site overlaps crossing
        allSitesG = unique(double(CT_g.siteIdx));
        groupStims = unique(reshape(qMbr(unique(double(CT_g.quartetIdx)),:), [], 1));
        groupStims = groupStims(groupStims >= 1 & groupStims <= nStim);

        nSv = numel(allSitesG);
        svDeltaY  = nan(nSv, 1);
        svDeltaP  = nan(nSv, 1);
        svOvlpFrc = zeros(nSv, 1);  % fraction of group stims with overlap
        svXvis    = nan(nSv, 1);
        svYvis    = nan(nSv, 1);

        for si = 1:nSv
            s = allSitesG(si);
            ciMask = (double(CT_g.siteIdx) == s);
            tmp = matDeltaY(ciMask, earlyMask); svDeltaY(si) = mean(tmp(:), 'omitnan');
            tmp = matDeltaP(ciMask, earlyMask); svDeltaP(si) = mean(tmp(:), 'omitnan');
            if s >= 1 && s <= nSitesArea
                svOvlpFrc(si) = mean(overlapMat(s, groupStims));
                svXvis(si)    = allXvis(s);
                svYvis(si)    = allYvis(s);
            end
        end

        svOvlp = svOvlpFrc > 0.5;   % binary: overlaps crossing in majority of group stimuli

        % Per-site early response for each condition (for violin plot)
        svEarlyYT = nan(nSv,1);  svEarlyYD = nan(nSv,1);
        svEarlyPT = nan(nSv,1);  svEarlyPD = nan(nSv,1);
        for si = 1:nSv
            s = allSitesG(si);
            ciMask = (double(CT_g.siteIdx) == s);
            tmp = matYT(ciMask, earlyMask); svEarlyYT(si) = mean(tmp(:), 'omitnan');
            tmp = matYD(ciMask, earlyMask); svEarlyYD(si) = mean(tmp(:), 'omitnan');
            tmp = matPT(ciMask, earlyMask); svEarlyPT(si) = mean(tmp(:), 'omitnan');
            tmp = matPD(ciMask, earlyMask); svEarlyPD(si) = mean(tmp(:), 'omitnan');
        end

        % Per-site full time-course delta (for Row 2 delta plots)
        svDeltaY_tc = nan(nSv, nBins);
        svDeltaP_tc = nan(nSv, nBins);
        for si = 1:nSv
            s = allSitesG(si);
            ciMask = (double(CT_g.siteIdx) == s);
            svDeltaY_tc(si,:) = mean(matDeltaY(ciMask,:), 1, 'omitnan');
            svDeltaP_tc(si,:) = mean(matDeltaP(ciMask,:), 1, 'omitnan');
        end
        pYbin = nan(nBins,1);  pPbin = nan(nBins,1);
        for bt = 1:nBins
            y = svDeltaY_tc(:,bt); y = y(isfinite(y));
            p = svDeltaP_tc(:,bt); p = p(isfinite(p));
            if numel(y) >= 5, pYbin(bt) = signrank_or_ttest(y); end
            if numel(p) >= 5, pPbin(bt) = signrank_or_ttest(p); end
        end

        GS(g).nC           = nC;
        GS(g).nSites       = nSv;
        GS(g).nOvlp        = sum(svOvlp);
        GS(g).earlyDeltaY  = svDeltaY;
        GS(g).earlyDeltaP  = svDeltaP;
        GS(g).earlyYT      = svEarlyYT;
        GS(g).earlyYD      = svEarlyYD;
        GS(g).earlyPT      = svEarlyPT;
        GS(g).earlyPD      = svEarlyPD;
        GS(g).siteOverlap  = svOvlp;
        GS(g).siteOvlpFrac = svOvlpFrc;
        GS(g).siteXvis     = svXvis;
        GS(g).siteYvis     = svYvis;
        GS(g).deltaY_tc    = svDeltaY_tc;
        GS(g).deltaP_tc    = svDeltaP_tc;
        GS(g).pYbin        = pYbin;
        GS(g).pPbin        = pPbin;

        GS(g).meanEarlyDeltaY = mean(svDeltaY,'omitnan');
        GS(g).semEarlyDeltaY  = std(svDeltaY,0,'omitnan') / sqrt(max(1,sum(isfinite(svDeltaY))));
        GS(g).pY = signrank_or_ttest(svDeltaY(isfinite(svDeltaY)));

        GS(g).meanEarlyDeltaP = mean(svDeltaP,'omitnan');
        GS(g).semEarlyDeltaP  = std(svDeltaP,0,'omitnan') / sqrt(max(1,sum(isfinite(svDeltaP))));
        GS(g).pP = signrank_or_ttest(svDeltaP(isfinite(svDeltaP)));

        fprintf('  G%d (along=%.2f): n=%d sites (%d overlap) | earlyY=%+.4f p=%.4g | earlyP=%+.4f p=%.4g\n', ...
            g, GS(g).alongMid, nSv, GS(g).nOvlp, ...
            GS(g).meanEarlyDeltaY, GS(g).pY, GS(g).meanEarlyDeltaP, GS(g).pP);
    end

    % =================================================================
    %% Figure 1: Time courses (Row 1) + Per-site delta summary (Row 2)
    % =================================================================
    showGroups  = [1 4 8];
    groupTitles = {'G1  (closest to GC tip)', 'G4  (mid-GC)', 'G8  (distal GC)'};

    fig1 = figure('Color','w', 'Position',[30 30 1280 680], ...
        'Name', sprintf('%s-N: GC-tip T/D swap', area));

    % ---- Row 1: 4-condition time courses ----
    axTC = gobjects(3,1);
    yLimTC = [Inf -Inf];

    for col = 1:3
        g = showGroups(col);
        axTC(col) = subplot(2, 3, col);
        hold(axTC(col), 'on');
        t  = tCenters(:)';
        tw = (t >= plotWinMs(1)) & (t <= plotWinMs(2));
        patch(axTC(col), [earlyWinMs(1) earlyWinMs(2) earlyWinMs(2) earlyWinMs(1)], ...
            [-5 -5 5 5], [0.85 0.85 0.85], 'FaceAlpha',0.35,'EdgeColor','none');
        xline(axTC(col), 0, 'k-', 'LineWidth', 0.8);
        yline(axTC(col), 0, 'Color',[0.6 0.6 0.6], 'LineWidth', 0.8);
        plotTrace(axTC(col), t(tw), GS(g).meanYT(tw), GS(g).semYT(tw), cYellow, lsTarget, lwTarget, semAlpha);
        plotTrace(axTC(col), t(tw), GS(g).meanYD(tw), GS(g).semYD(tw), cYellow, lsDistr,  lwDistr,  semAlpha);
        plotTrace(axTC(col), t(tw), GS(g).meanPT(tw), GS(g).semPT(tw), cPurple, lsTarget, lwTarget, semAlpha);
        plotTrace(axTC(col), t(tw), GS(g).meanPD(tw), GS(g).semPD(tw), cPurple, lsDistr,  lwDistr,  semAlpha);
        allV = [GS(g).meanYT(tw)-GS(g).semYT(tw), GS(g).meanYD(tw)+GS(g).semYD(tw), ...
                GS(g).meanPT(tw)-GS(g).semPT(tw), GS(g).meanPD(tw)+GS(g).semPD(tw)];
        allV = allV(isfinite(allV));
        if ~isempty(allV)
            yLimTC(1) = min(yLimTC(1), min(allV));
            yLimTC(2) = max(yLimTC(2), max(allV));
        end
        title(axTC(col), sprintf('%s | %s\nalong-GC \x2248 %.2f\xb0  (n=%d sites)', ...
            area, groupTitles{col}, GS(g).alongMid, GS(g).nSites), 'FontSize', 9);
        xlabel(axTC(col), 'Time from stimulus onset (ms)', 'FontSize', 8);
        if col == 1, ylabel(axTC(col), 'Normalized response  (a.u.)', 'FontSize', 8); end
        xlim(axTC(col), plotWinMs);
        grid(axTC(col), 'on');  box(axTC(col), 'off');
    end

    yPad = (yLimTC(2)-yLimTC(1)) * 0.12;
    yLimShared = [yLimTC(1)-yPad, yLimTC(2)+yPad];
    for col = 1:3, ylim(axTC(col), yLimShared); end

    lh(1) = plot(axTC(1), NaN, NaN, '-',  'Color', cYellow, 'LineWidth', lwTarget);
    lh(2) = plot(axTC(1), NaN, NaN, '--', 'Color', cYellow, 'LineWidth', lwDistr);
    lh(3) = plot(axTC(1), NaN, NaN, '-',  'Color', cPurple, 'LineWidth', lwTarget);
    lh(4) = plot(axTC(1), NaN, NaN, '--', 'Color', cPurple, 'LineWidth', lwDistr);
    legend(axTC(1), lh, {'Yellow — Target','Yellow — Distractor','Purple — Target','Purple — Distractor'}, ...
        'Location','southeast','FontSize',7.5,'Box','off');

    % ---- Row 2: Delta (T-D) time courses with per-bin significance ----
    axD   = gobjects(3,1);
    yLimD = [Inf -Inf];

    for col = 1:3
        g  = showGroups(col);
        t  = tCenters(:)';
        tw = (t >= plotWinMs(1)) & (t <= plotWinMs(2));

        dY  = mean(GS(g).deltaY_tc, 1, 'omitnan');
        seY = std(GS(g).deltaY_tc,  0, 1, 'omitnan') ./ sqrt(max(1, sum(isfinite(GS(g).deltaY_tc))));
        dP  = mean(GS(g).deltaP_tc, 1, 'omitnan');
        seP = std(GS(g).deltaP_tc,  0, 1, 'omitnan') ./ sqrt(max(1, sum(isfinite(GS(g).deltaP_tc))));

        axD(col) = subplot(2, 3, 3+col);
        hold(axD(col), 'on');
        patch(axD(col), [earlyWinMs(1) earlyWinMs(2) earlyWinMs(2) earlyWinMs(1)], ...
            [-5 -5 5 5], [0.85 0.85 0.85], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
        xline(axD(col), 0, 'k-', 'LineWidth', 0.8);
        yline(axD(col), 0, 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2);
        plotTrace(axD(col), t(tw), dY(tw), seY(tw), cYellow, '-', 2.2, 0.20);
        plotTrace(axD(col), t(tw), dP(tw), seP(tw), cPurple, '-', 2.2, 0.20);

        vals = [dY(tw)-seY(tw), dP(tw)-seP(tw), dY(tw)+seY(tw), dP(tw)+seP(tw)];
        vals = vals(isfinite(vals));
        if ~isempty(vals)
            yLimD(1) = min(yLimD(1), min(vals));
            yLimD(2) = max(yLimD(2), max(vals));
        end

        xlabel(axD(col), 'Time from stimulus onset (ms)', 'FontSize', 8);
        if col == 1
            ylabel(axD(col), 'T - D  (norm. response)', 'FontSize', 8);
        end
        title(axD(col), sprintf('%s | %s\nalong-GC \x2248%.2f\xb0  (n=%d sites)', ...
            area, groupTitles{col}, GS(g).alongMid, GS(g).nSites), 'FontSize', 9);
        xlim(axD(col), plotWinMs);
        grid(axD(col), 'on');  box(axD(col), 'off');
    end

    % Shared y-limits with extra padding below for significance markers
    if all(isfinite(yLimD))
        yPadD = max(diff(yLimD) * 0.12, 0.01);
        yLimD = [yLimD(1) - yPadD*2.8,  yLimD(2) + yPadD];
        for col = 1:3, ylim(axD(col), yLimD); end
    end

    % Significance markers and early-window p-value text (after y-limits are fixed)
    yMarkY = yLimD(1) + diff(yLimD) * 0.05;
    yMarkP = yLimD(1) + diff(yLimD) * 0.13;
    for col = 1:3
        g  = showGroups(col);
        t  = tCenters(:)';
        tw = (t >= plotWinMs(1)) & (t <= plotWinMs(2));
        sigY = tw & (GS(g).pYbin(:)' < sigAlpha);
        sigP = tw & (GS(g).pPbin(:)' < sigAlpha);
        sigY = keep_consecutive_runs(sigY, minConsecBins);
        sigP = keep_consecutive_runs(sigP, minConsecBins);
        if any(sigY)
            plot(axD(col), t(sigY), yMarkY * ones(1, sum(sigY)), 'v', ...
                'Color', cYellow*0.75, 'MarkerFaceColor', cYellow, 'MarkerSize', 5, 'LineWidth', 0.5);
        end
        if any(sigP)
            plot(axD(col), t(sigP), yMarkP * ones(1, sum(sigP)), 'v', ...
                'Color', cPurple*0.75, 'MarkerFaceColor', cPurple, 'MarkerSize', 5, 'LineWidth', 0.5);
        end
        % Early-window p-value annotation (top-right of each panel)
        xAnn = earlyWinMs(2) + (plotWinMs(2) - earlyWinMs(2)) * 0.04;
        yTop = yLimD(2) - diff(yLimD) * 0.05;
        text(axD(col), xAnn, yTop, ...
            sprintf('Y: %s', pStr(GS(g).pY)), ...
            'FontSize', 8, 'Color', cYellow*0.70, 'FontWeight', 'bold', 'HorizontalAlignment', 'left');
        text(axD(col), xAnn, yTop - diff(yLimD)*0.12, ...
            sprintf('P: %s', pStr(GS(g).pP)), ...
            'FontSize', 8, 'Color', cPurple, 'FontWeight', 'bold', 'HorizontalAlignment', 'left');
    end

    % Legend for delta row (first panel only)
    ld(1) = plot(axD(1), NaN, NaN, '-',  'Color', cYellow, 'LineWidth', 2.2);
    ld(2) = plot(axD(1), NaN, NaN, '-',  'Color', cPurple, 'LineWidth', 2.2);
    ld(3) = plot(axD(1), NaN, NaN, 'v',  'Color', [0.5 0.5 0.5], ...
        'MarkerFaceColor', [0.7 0.7 0.7], 'MarkerSize', 5);
    legend(axD(1), ld, {'Yellow  T-D', 'Purple  T-D', sprintf('\\downarrow T vs D  p<%g, \\geq%d consec. bins', sigAlpha, minConsecBins)}, ...
        'Location', 'southeast', 'FontSize', 7.5, 'Box', 'off');

    sgtitle(fig1, sprintf('%s Nilson  \x2014  RF overlap with GC crossing?  Same color, target vs distractor', area), ...
        'FontSize',12,'FontWeight','bold');

    % =================================================================
    %% Figure 2: Spatial RF map + overlap distribution
    % =================================================================
    fig2 = figure('Color','w','Position',[80 80 1200 750], ...
        'Name', sprintf('%s-N: RF spatial map — G1 T/D delta', area));

    % --- Collect G1 per-site data ---
    g1Xvis = GS(1).siteXvis;
    g1Yvis = GS(1).siteYvis;
    g1OvlpF= GS(1).siteOverlap;
    g1DeltY = GS(1).earlyDeltaY;
    g1DeltP = GS(1).earlyDeltaP;

    % Overlap fraction for G1 sites (group-specific stimuli only)
    g1OvlpFrac = GS(1).siteOvlpFrac;

    % Symmetric colormap limits
    cmaxY = max(abs(g1DeltY(isfinite(g1DeltY))));
    cmaxP = max(abs(g1DeltP(isfinite(g1DeltP))));
    if isnan(cmaxY)||cmaxY==0, cmaxY=0.1; end
    if isnan(cmaxP)||cmaxP==0, cmaxP=0.1; end

    % Dot size scales with overlap fraction (15=none, 80=full crossing overlap)
    dotSz = 15 + 65 * g1OvlpFrac;

    % Top-left: Yellow delta spatial map
    ax21 = subplot(2,3,[1 2]);
    hold(ax21,'on');
    % All sites as gray background
    scatter(ax21, allXvis, allYvis, 5, [0.85 0.85 0.85], 'filled', ...
        'MarkerFaceAlpha',0.5,'MarkerEdgeColor','none');
    % G1 sites: color = yellow delta, size = crossing overlap fraction
    validY = isfinite(g1DeltY) & isfinite(g1Xvis);
    scatter(ax21, g1Xvis(validY), g1Yvis(validY), dotSz(validY), g1DeltY(validY), 'filled', ...
        'MarkerEdgeColor','none');
    % Ring sites with >50% crossing overlap
    ringY = g1OvlpF & validY;
    if any(ringY)
        scatter(ax21, g1Xvis(ringY), g1Yvis(ringY), dotSz(ringY)*2.5, ...
            'k','Marker','o','LineWidth',1.5,'MarkerEdgeColor','k','MarkerFaceColor','none');
    end
    plot(ax21,0,0,'k+','MarkerSize',16,'LineWidth',2.5);  % crossing zone
    colormap(ax21, cmap_bwr);  clim(ax21,[-cmaxY cmaxY]);
    cb1 = colorbar(ax21);  ylabel(cb1,'Early delta  T-D (norm.)','FontSize',8);
    axis(ax21,'equal');  grid(ax21,'on');  box(ax21,'off');
    xlabel(ax21,'RF x (px from center)','FontSize',8);
    ylabel(ax21,'RF y (px from center)','FontSize',8);
    title(ax21,sprintf('%s-N G1 | Yellow T-D\n(dot size = crossing overlap fraction; + = crossing zone)', area),'FontSize',9);

    % Top-right: Purple delta spatial map
    ax22 = subplot(2,3,[2 3]);
    hold(ax22,'on');
    scatter(ax22, allXvis, allYvis, 5, [0.85 0.85 0.85], 'filled', ...
        'MarkerFaceAlpha',0.5,'MarkerEdgeColor','none');
    validP = isfinite(g1DeltP) & isfinite(g1Xvis);
    scatter(ax22, g1Xvis(validP), g1Yvis(validP), dotSz(validP), g1DeltP(validP), 'filled', ...
        'MarkerEdgeColor','none');
    ringP = g1OvlpF & validP;
    if any(ringP)
        scatter(ax22, g1Xvis(ringP), g1Yvis(ringP), dotSz(ringP)*2.5, ...
            'k','Marker','o','LineWidth',1.5,'MarkerEdgeColor','k','MarkerFaceColor','none');
    end
    plot(ax22,0,0,'k+','MarkerSize',16,'LineWidth',2.5);
    colormap(ax22, cmap_bwr);  clim(ax22,[-cmaxP cmaxP]);
    cb2 = colorbar(ax22);  ylabel(cb2,'Early delta  T-D (norm.)','FontSize',8);
    axis(ax22,'equal');  grid(ax22,'on');  box(ax22,'off');
    xlabel(ax22,'RF x (px from center)','FontSize',8);
    title(ax22,sprintf('%s-N G1 | Purple T-D\n(dot size = crossing overlap fraction; + = crossing zone)', area),'FontSize',9);

    % Bottom: G1 overlap vs non-overlap distributions for Yellow and Purple
    ax23 = subplot(2,3,[4 5 6]);
    hold(ax23,'on');
    yline(ax23,0,'k--','LineWidth',1.0);

    % Four distributions: Y-noOv, Y-Ov, P-noOv, P-Ov
    noOvY = g1DeltY(~g1OvlpF & isfinite(g1DeltY));
    ovY   = g1DeltY( g1OvlpF & isfinite(g1DeltY));
    noOvP = g1DeltP(~g1OvlpF & isfinite(g1DeltP));
    ovP   = g1DeltP( g1OvlpF & isfinite(g1DeltP));

    xPos = [1 2 3 4];
    labels = {sprintf('Yellow\nnon-overlap\n(n=%d)',numel(noOvY)), ...
              sprintf('Yellow\noverlap\n(n=%d)',numel(ovY)), ...
              sprintf('Purple\nnon-overlap\n(n=%d)',numel(noOvP)), ...
              sprintf('Purple\noverlap\n(n=%d)',numel(ovP))};
    cols   = {cYellow, cYellow, cPurple, cPurple};
    groups = {noOvY, ovY, noOvP, ovP};
    isOvlpGroup = [false true false true];

    for k = 1:4
        dat = groups{k};
        col = cols{k};
        jj  = (rand(numel(dat),1)-0.5)*0.28;
        sz  = 14; fa = 0.20;
        ec  = 'none';
        if isOvlpGroup(k)
            sz = 22; fa = 0.60;
            ec = [0.2 0.2 0.2];
        end
        scatter(ax23, xPos(k)+jj, dat, sz, col, 'filled', ...
            'MarkerFaceAlpha',fa,'MarkerEdgeColor',ec,'LineWidth',0.7);

        m  = mean(dat,'omitnan');
        se = std(dat,0,'omitnan') / sqrt(max(1,numel(dat)));
        errorbar(ax23, xPos(k), m, se, 'o', ...
            'Color',col*0.75,'MarkerFaceColor',col,'MarkerEdgeColor',col*0.6, ...
            'MarkerSize',9,'LineWidth',2.0,'CapSize',7);

        % Test vs 0
        p = signrank_or_ttest(dat);
        if isfinite(p) && p < sigAlpha
            topY = max(dat(isfinite(dat))) + 0.015;
            text(ax23, xPos(k), topY, getSigStr(p), ...
                'FontSize',12,'FontWeight','bold','HorizontalAlignment','center', ...
                'Color', col*0.7);
        end
    end

    % Connect means with lines (Yellow noOv→Ov, Purple noOv→Ov)
    mVals = cellfun(@(d) mean(d,'omitnan'), groups);
    plot(ax23, [1 2], mVals(1:2), '-', 'Color',[cYellow 0.6], 'LineWidth',1.5);
    plot(ax23, [3 4], mVals(3:4), '-', 'Color',[cPurple 0.6], 'LineWidth',1.5);

    set(ax23,'XTick',1:4,'XTickLabel',labels,'FontSize',8,'TickLabelInterpreter','none');
    ylabel(ax23,sprintf('Early delta  T-D  [%d\x2013%d ms, norm.]',earlyWinMs(1),earlyWinMs(2)),'FontSize',9);
    title(ax23,sprintf('%s-N  G1 only  \x2014  does crossing overlap explain the effect?',area),'FontSize',9);
    grid(ax23,'on');  box(ax23,'off');

    % Mark the separation between Yellow and Purple groups
    yL = ylim(ax23);
    patch(ax23,[2.5 2.5 4.5 4.5],[yL(1) yL(2) yL(2) yL(1)],[0.93 0.90 0.95], ...
        'FaceAlpha',0.25,'EdgeColor','none');

    sgtitle(fig2, sprintf('%s Nilson  \x2014  G1 RF spatial map: which RFs overlap the GC crossing?', area), ...
        'FontSize',12,'FontWeight','bold');

    clear GS isTarget isDistr isY isP GGROUP Tall overlapAnySite allXvis allYvis
end

% -------------------------------------------------------------------------
%% Save
% -------------------------------------------------------------------------
figDir = fullfile(cfg.resultsDir, 'fig_nilsson', 'GC_TipOverlap_TDswap');
if ~exist(figDir, 'dir'), mkdir(figDir); end
save_open_figs(figDir);
fprintf('\nAll figures saved to: %s\n', figDir);

% =========================================================================
%% Local helpers
% =========================================================================
function plotTrace(ax, t, m, s, col, ls, lw, fa)
t = t(:)'; m = m(:)'; s = s(:)';
ok = isfinite(m) & isfinite(s);
if nnz(ok) < 2, return; end
patch(ax, [t(ok) fliplr(t(ok))], [m(ok)-s(ok) fliplr(m(ok)+s(ok))], col, ...
    'FaceAlpha',fa,'EdgeColor','none');
plot(ax, t(ok), m(ok), ls, 'Color',col,'LineWidth',lw);
end

function p = signrank_or_ttest(x)
x = x(isfinite(x));
if numel(x) < 5, p = NaN; return; end
if exist('signrank','file') == 2
    p = signrank(x, 0);
else
    [~, p] = ttest(x, 0);
end
end

function s = getSigStr(p)
if     p < 0.001, s = '***';
elseif p < 0.01,  s = '**';
else,              s = '*';
end
end

function s = pStr(p)
if ~isfinite(p) || p >= 0.05, s = 'n.s.';
elseif p < 0.001, s = '***';
elseif p < 0.01,  s = '**';
else,              s = '*';
end
end

function mask_out = keep_consecutive_runs(mask_in, minRun)
% Return a logical vector with only runs of >= minRun consecutive true values.
mask_out = false(size(mask_in));
n = numel(mask_in);
i = 1;
while i <= n
    if mask_in(i)
        j = i;
        while j <= n && mask_in(j)
            j = j + 1;
        end
        if (j - i) >= minRun
            mask_out(i:j-1) = true;
        end
        i = j;
    else
        i = i + 1;
    end
end
end
