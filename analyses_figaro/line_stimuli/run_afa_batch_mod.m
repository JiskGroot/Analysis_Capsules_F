%% run_afa_batch_mod.m
% Same as run_afa_batch but with per-unit grand-mean centering before pooling.
% Each unit's grand mean (mean across ALL preferred + anti-preferred data points)
% is subtracted before accumulation. This removes between-unit firing rate
% differences while preserving the preferred/anti-preferred gap and any
% position-dependent modulation.
%
% Output files: AFA_<monkey>_population_<deg>deg_mod.png  and  AFA_FN_population_<deg>deg_mod.png

x_deg        = 30;
timeBin      = 3;
maxBarFrac   = 0.18;
barHalfWFrac = 0.010;
jitterFrac   = 0.040;
nUnits       = inf;
plotAll =0; 
poolProjPref = []; poolActPref = [];
poolProjAntip = []; poolActAntip = [];
poolNTuned = 0;

for iMonkey = 1:2
    if iMonkey == 1
        monkeySuffix = 'F';
        cfg = config_figaro();
    else
        monkeySuffix = 'N';
        cfg = config();
    end

    outDir = fullfile(cfg.resultsDir, 'attentional_field');
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    fprintf('\n====  Monkey %s  ====\n', monkeySuffix);
    fprintf('Output: %s\n\n', outDir);

    %% Load data (once per monkey)
    dirFile  = fullfile(cfg.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', monkeySuffix));
    tallFile = fullfile(cfg.matDir, sprintf('Tall_IT_lines_%s.mat', monkeySuffix));
    assert(exist(dirFile,  'file') == 2, 'Missing %s', dirFile);
    assert(exist(tallFile, 'file') == 2, 'Missing %s', tallFile);

    BASE    = load(dirFile, 'OUT').OUT;
    FitLate = BASE.FitLate;
    RFrange = BASE.RFrange(:);
    nSites  = numel(RFrange);

    prefDeg_all = mod([FitLate.prefDeg].', 360);
    pLate       = [FitLate.pValueApprox].';
    r2Late      = [FitLate.r2TrainPct].';
    effLate     = [FitLate.effectRangeObs].';
    isDirLate   = isfinite(pLate) & (pLate < 0.05);

    tuningQuality = sortrows( ...
        table((1:nSites).', RFrange, prefDeg_all, r2Late, effLate, pLate, isDirLate, ...
              'VariableNames', {'localIdx','globalIdx','prefDeg_deg','r2_pct','tuningDepth_z','pValue','isSigTuned'}), ...
        'r2_pct', 'descend');

    tunedRows = tuningQuality(tuningQuality.isSigTuned, :);
    nAvail    = min(nUnits, height(tunedRows));
    fprintf('Direction-tuned (p<0.05): %d/%d sites — using top %d by r².\n', ...
        height(tunedRows), nSites, nAvail);

    Stall     = load(tallFile, 'ALLCOORDS', 'ALLTAB');
    ALLCOORDS = Stall.ALLCOORDS;
    ALLTAB    = Stall.ALLTAB;

    stimNames = fieldnames(ALLCOORDS);
    [~, ordS] = sort(cellfun(@(f) sscanf(f, 'stim_%d'), stimNames));
    stimNames  = stimNames(ordS);
    nStim      = numel(stimNames);
    t_fig      = nan(nStim, 2);
    for k = 1:nStim
        sv         = double(ALLCOORDS.(stimNames{k}).s(:))';
        t_fig(k,:) = 0.5*(sv + double(ALLCOORDS.(stimNames{k}).t_fig(:))');
    end

    resp3binPath = fullfile(cfg.matDir, sprintf('SNR_capsules_%s_d12.mat', monkeySuffix));
    assert(exist(resp3binPath, 'file') == 2, 'Missing %s', resp3binPath);
    R3_full = load_capsules_struct_exclusion_aware(resp3binPath, monkeySuffix, 'cfg', cfg);
    R3.meanAct   = R3_full.meanAct(RFrange, :, :);
    R3.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
    if isvector(R3_full.nTrials)
        R3.nTrials = R3_full.nTrials(:);
    elseif ismatrix(R3_full.nTrials) && size(R3_full.nTrials,1) >= max(RFrange)
        R3.nTrials = R3_full.nTrials(RFrange, :);
    else
        R3.nTrials = R3_full.nTrials;
    end

    Tall_IT = load(tallFile, 'Tall_IT').Tall_IT;
    SNR     = compute_snr_per_color_sites(R3, Tall_IT, (1:nSites).', 'Verbose', false);

    QuartetTable = BASE.QuartetTable;
    nQuartets    = height(QuartetTable);
    stimRef_q    = double(QuartetTable.stimRef(:));
    targetDir_q  = double(QuartetTable.targetDirDeg(:));

    %% Loop over all direction-tuned units
    nTuned = height(tunedRows);
    allProjPref = []; allActPref = [];
    allProjAntip = []; allActAntip = [];

    for u = 1:nTuned
        iSite_local = tunedRows.localIdx(u);
        prefD  = prefDeg_all(iSite_local);
        u_pref = [cosd(prefD),  sind(prefD)];
        v_perp = [-sind(prefD), cosd(prefD)];

        muSpont = SNR.muSpont(iSite_local);
        sdSpont = SNR.sdSpont(iSite_local);
        if ~(isfinite(muSpont) && isfinite(sdSpont) && sdSpont > 0)
            fprintf('  [%d/%d] site %d — skipped (invalid spont stats)\n', u, nTuned, iSite_local);
            continue
        end

        act       = (double(squeeze(R3.meanAct(iSite_local, :, timeBin))).' - muSpont) / sdSpont;
        projAlong = t_fig * u_pref.';

        nKept = 0;
        [bProj_pref, bProj_antip, bAct_pref, bAct_antip, bStimRef, bAntiRef] = deal(nan(nQuartets, 1));

        for q = 1:nQuartets
            angDiff = mod((targetDir_q(q) - prefD) + 180, 360) - 180;
            pairA   = stimRef_q(q)   + [0 4];
            pairB   = stimRef_q(q)+1 + [0 4];

            if     abs(angDiff) <= x_deg,       prefPair = pairA;  antipPair = pairB;
            elseif abs(angDiff) >= 180 - x_deg, prefPair = pairB;  antipPair = pairA;
            else,  continue
            end
            if any(prefPair > nStim) || any(antipPair > nStim), continue; end

            ap = mean(act(prefPair),  'omitnan');
            aa = mean(act(antipPair), 'omitnan');
            if ~isfinite(ap) || ~isfinite(aa), continue; end

            nKept = nKept + 1;
            bProj_pref(nKept)  = mean(projAlong(prefPair));
            bProj_antip(nKept) = mean(projAlong(antipPair));
            bAct_pref(nKept)   = ap;
            bAct_antip(nKept)  = aa;
            bStimRef(nKept)    = prefPair(1);
            bAntiRef(nKept)    = antipPair(1);
        end

        if nKept == 0
            fprintf('  [%d/%d] site %d — skipped (no quartets after ±%d° filter)\n', u, nTuned, iSite_local, x_deg);
            continue
        end

        bProj_pref  = bProj_pref(1:nKept);   bProj_antip = bProj_antip(1:nKept);
        bAct_pref   = bAct_pref(1:nKept);    bAct_antip  = bAct_antip(1:nKept);
        bStimRef    = bStimRef(1:nKept);      bAntiRef    = bAntiRef(1:nKept);

        % Per-unit grand-mean centering of activity: removes between-unit
        % firing rate differences while preserving preferred/anti-preferred gap.
        grandMean    = mean([bAct_pref; bAct_antip], 'omitnan');
        bAct_pref_c  = bAct_pref  - grandMean;
        bAct_antip_c = bAct_antip - grandMean;

        % Accumulate for population plot.
        % x = projection of arm midpoint onto this unit's preferred direction
        % vector (pixels). Units with different preferred directions are
        % comparable because both use their own u_pref as the reference axis.
        allProjPref  = [allProjPref;  bProj_pref];    %#ok<AGROW>
        allActPref   = [allActPref;   bAct_pref_c];   %#ok<AGROW>
        allProjAntip = [allProjAntip; bProj_antip];   %#ok<AGROW>
        allActAntip  = [allActAntip;  bAct_antip_c];  %#ok<AGROW>

        if u > nUnits, continue; end
        if plotAll == 1
        %% Figure 1: Attentional field (stimulus background + bars)
        axisHalfLen = max(abs([bProj_pref; bProj_antip])) * 1.45;
        if ~isfinite(axisHalfLen) || axisHalfLen < 1, axisHalfLen = 5; end

        maxBarDeg = maxBarFrac   * axisHalfLen;
        barHalfW  = barHalfWFrac * axisHalfLen;
        jitterAmt = jitterFrac   * axisHalfLen;
        actMax    = max([bAct_pref; bAct_antip]);
        if isempty(actMax) || ~isfinite(actMax) || actMax <= 0, actMax = 1; end
        barScale  = maxBarDeg / actMax;

        [~, bgIdx] = max(bAct_pref);  bgStimNum = bStimRef(bgIdx);

        colBlue = [0.35 0.65 0.95];
        colGray = [0.72 0.72 0.72];
        axisCol = [0.92 0.92 0.92];

        fig = figure('Color', [0.5 0.5 0.5], 'NumberTitle', 'off', ...
            'Name', sprintf('AFA %s rank%02d site%d', monkeySuffix, u, iSite_local), ...
            'Position', [80 80 1024 768]);
        ax = axes(fig, 'Position', [0 0 1 1]);
        hold(ax, 'on');  axis(ax, 'off');

        img_bg = render_stim_from_ALLCOORDS(ALLCOORDS, ALLTAB, bgStimNum);
        [H_img, W_img] = size(img_bg, [1 2]);
        image(ax, 'XData', [-W_img/2 W_img/2], 'YData', [H_img/2 -H_img/2], 'CData', img_bg);

        plot(ax, [-12 12], [0 0], 'w-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
        plot(ax, [0 0], [-12 12], 'w-', 'LineWidth', 1.5, 'HandleVisibility', 'off');

        axStart = -axisHalfLen * u_pref;
        axEnd   =  axisHalfLen * u_pref;
        plot(ax, [axStart(1) axEnd(1)], [axStart(2) axEnd(2)], '-', ...
            'Color', axisCol, 'LineWidth', 1.2, 'HandleVisibility', 'off');
        headLen = axisHalfLen * 0.04;
        v_arr   = [-u_pref(2), u_pref(1)];
        arr_p1  = axEnd - headLen*u_pref + 0.38*headLen*v_arr;
        arr_p2  = axEnd - headLen*u_pref - 0.38*headLen*v_arr;
        patch(ax, [axEnd(1) arr_p1(1) arr_p2(1)], [axEnd(2) arr_p1(2) arr_p2(2)], ...
            axisCol, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        text(ax, axEnd(1)+0.38*headLen*u_pref(1), axEnd(2)+0.38*headLen*u_pref(2), ...
            sprintf('Pref. dir.  %.0f°', prefD), ...
            'HorizontalAlignment', 'center', 'FontSize', 9, 'Color', axisCol);

        rng(42);
        jitter = (rand(nKept, 1) - 0.5) * jitterAmt;

        for b = 1:nKept
            anchor_p = (bProj_pref(b)  + jitter(b)) * u_pref;
            anchor_a = (bProj_antip(b) + jitter(b)) * u_pref;
            tMid_p   = t_fig(bStimRef(b), :);
            tMid_a   = t_fig(bAntiRef(b), :);

            plot(ax, [tMid_p(1) anchor_p(1)], [tMid_p(2) anchor_p(2)], '--', ...
                'Color', colBlue, 'LineWidth', 0.7, 'HandleVisibility', 'off');
            afa_draw_bar(ax, anchor_p, u_pref,  v_perp, max(0, bAct_pref(b)) *barScale, barHalfW, colBlue, 0.85);

            plot(ax, [tMid_a(1) anchor_a(1)], [tMid_a(2) anchor_a(2)], '--', ...
                'Color', colGray, 'LineWidth', 0.7, 'HandleVisibility', 'off');
            afa_draw_bar(ax, anchor_a, u_pref,  v_perp, max(0, bAct_antip(b))*barScale, barHalfW, colGray, 0.85);
        end

        h_blue = patch(ax, 'XData', nan, 'YData', nan, 'FaceColor', colBlue, 'EdgeColor', 'none');
        h_gray = patch(ax, 'XData', nan, 'YData', nan, 'FaceColor', colGray, 'EdgeColor', 'none');
        lg = legend(ax, [h_blue h_gray], {'Preferred', 'Anti-preferred'}, ...
            'Location', 'southeast', 'Box', 'off', 'FontSize', 9);
        lg.Color = 'none';  lg.TextColor = axisCol;

        title(ax, sprintf('Monkey %s  |  rank %d  |  site %d (global %d)  |  pref = %.0f°  |  ±%d° filter  |  late window', ...
            monkeySuffix, u, iSite_local, RFrange(iSite_local), prefD, x_deg), ...
            'FontSize', 10, 'FontWeight', 'bold', 'Color', axisCol);
        text(ax, 0.02, 0.96, sprintf('n = %d data points', 2*nKept), ...
            'Units', 'normalized', 'FontSize', 10, 'FontWeight', 'bold', ...
            'Color', axisCol, 'VerticalAlignment', 'top', 'HandleVisibility', 'off');
        xlim(ax, [-W_img/2 W_img/2]);  ylim(ax, [-H_img/2 H_img/2]);
        axis(ax, 'off');  hold(ax, 'off');

        %% Figure 2: Activity vs position along preferred axis
        fig2 = figure('Color', 'w', 'NumberTitle', 'off', ...
            'Name', sprintf('Activity %s rank%02d site%d', monkeySuffix, u, iSite_local), ...
            'Position', [1120 80 560 480]);

        ax2a = axes('Parent', fig2);
        hold(ax2a, 'on');
        allX = [bProj_pref; bProj_antip];
        xPad = (max(allX) - min(allX)) * 0.12;
        rng(43);
        xjit = (rand(nKept, 1) - 0.5) * (max(allX) - min(allX)) * 0.03;
        plot(ax2a, [min(allX)-xPad max(allX)+xPad], [0 0], ':', ...
            'Color', [0.75 0.75 0.75], 'LineWidth', 0.8, 'HandleVisibility', 'off');
        plot_regr(ax2a, bProj_antip, bAct_antip, colGray, 1.8);
        plot_regr(ax2a, bProj_pref,  bAct_pref,  colBlue, 1.8);
        scatter(ax2a, bProj_antip + xjit, bAct_antip, 38, colGray, 'filled', ...
            'MarkerFaceAlpha', 0.70, 'DisplayName', 'Anti-preferred');
        scatter(ax2a, bProj_pref  + xjit, bAct_pref,  38, colBlue, 'filled', ...
            'MarkerFaceAlpha', 0.70, 'DisplayName', 'Preferred');
        [rP, pP] = corr_rp(bProj_pref, bAct_pref);
        [rA, pA] = corr_rp(bProj_antip, bAct_antip);
        text(ax2a, 0.04, 0.97, sprintf('Pref:  r = %.2f, p = %.3f', rP, pP), ...
            'Units', 'normalized', 'FontSize', 8, 'Color', colBlue, 'VerticalAlignment', 'top');
        text(ax2a, 0.04, 0.89, sprintf('Anti:  r = %.2f, p = %.3f', rA, pA), ...
            'Units', 'normalized', 'FontSize', 8, 'Color', colGray*0.7, 'VerticalAlignment', 'top');
        xlim(ax2a, [-300, 300]);
        ylim(ax2a, [-.5, 2]);
        xlabel(ax2a, 'Target midpoint position along preferred axis (px)');
        ylabel(ax2a, 'Activity (z-score)');
        title(ax2a, sprintf('Monkey %s  |  rank %d  |  site %d (global %d)  |  pref = %.0f°  |  ±%d° filter  |  late window', ...
            monkeySuffix, u, iSite_local, RFrange(iSite_local), prefD, x_deg), ...
            'FontSize', 8, 'FontWeight', 'bold');
        legend(ax2a, 'Location', 'best', 'Box', 'off', 'FontSize', 9);
        box(ax2a, 'off');  hold(ax2a, 'off');

        %% Save and close
        fnBase = sprintf('AFA_%s_rank%02d_site%03d_%ddeg', monkeySuffix, u, iSite_local, x_deg);
        drawnow;
        print(fig,  fullfile(outDir, [fnBase '_field.png']),    '-dpng', '-r150');
        print(fig2, fullfile(outDir, [fnBase '_activity.png']), '-dpng', '-r150');
        close(fig);  close(fig2);
        fprintf('  [%d/%d] site %d (global %d, pref %.0f°, r²=%.1f%%) — saved %s\n', ...
            u, nTuned, iSite_local, RFrange(iSite_local), prefD, ...
            tunedRows.r2_pct(u), fnBase);
        end
    end

    %% Population plot: mean ± SEM vs position (grand-mean centred per unit)
    colBlue = [0.35 0.65 0.95];
    colGray = [0.72 0.72 0.72];

    binW   = 20;
    allPos = [allProjPref; allProjAntip];
    lo     = floor(min(allPos) / binW) * binW;
    hi     = ceil( max(allPos) / binW) * binW;
    edges  = lo : binW : hi;
    nBins  = numel(edges) - 1;
    ctrs   = (0.5 * (edges(1:end-1) + edges(2:end))).';
    minPts = 5;

    [mP, sP, mA, sA] = deal(nan(nBins, 1));
    for b = 1:nBins
        inP = allProjPref  >= edges(b) & allProjPref  < edges(b+1);
        inA = allProjAntip >= edges(b) & allProjAntip < edges(b+1);
        if sum(inP) >= minPts
            mP(b) = mean(allActPref(inP));
            sP(b) = std(allActPref(inP)) / sqrt(sum(inP));   % SEM
        end
        if sum(inA) >= minPts
            mA(b) = mean(allActAntip(inA));
            sA(b) = std(allActAntip(inA)) / sqrt(sum(inA));  % SEM
        end
    end

    vpP = isfinite(mP);  vpA = isfinite(mA);

    fig_pop = figure('Color', 'w', 'NumberTitle', 'off', ...
        'Name', sprintf('Population AFA (centred) — %s', monkeySuffix), ...
        'Position', [100 100 640 480]);
    ax_pop = axes(fig_pop);
    hold(ax_pop, 'on');

    plot(ax_pop, [min(allPos) max(allPos)], [0 0], ':', ...
        'Color', [0.75 0.75 0.75], 'LineWidth', 0.8, 'HandleVisibility', 'off');

    if any(vpA)
        xA = [ctrs(vpA); flipud(ctrs(vpA))];
        yA = [mA(vpA)+sA(vpA); flipud(mA(vpA)-sA(vpA))];
        fill(ax_pop, xA, yA, colGray, 'FaceAlpha', 0.30, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    if any(vpP)
        xP = [ctrs(vpP); flipud(ctrs(vpP))];
        yP = [mP(vpP)+sP(vpP); flipud(mP(vpP)-sP(vpP))];
        fill(ax_pop, xP, yP, colBlue, 'FaceAlpha', 0.30, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end

    plot(ax_pop, ctrs(vpA), mA(vpA), 'o-', 'Color', colGray, 'LineWidth', 2, ...
        'MarkerSize', 2, 'MarkerFaceColor', colGray, 'DisplayName', 'Anti-preferred');
    plot(ax_pop, ctrs(vpP), mP(vpP), 'o-', 'Color', colBlue, 'LineWidth', 2, ...
        'MarkerSize', 2, 'MarkerFaceColor', colBlue, 'DisplayName', 'Preferred');

    xlabel(ax_pop, 'Target midpoint position along preferred axis (px)');
    ylabel(ax_pop, 'Activity (z-score, unit-grand mean removed)  mean ± SEM');
    title(ax_pop, sprintf('Population  |  Monkey %s  |  %d direction-tuned units  |  ±%d° filter  |  late window', ...
        monkeySuffix, nTuned, x_deg), 'FontSize', 10, 'FontWeight', 'bold');
    legend(ax_pop, 'Location', 'best', 'Box', 'off', 'FontSize', 9);
    box(ax_pop, 'off');  hold(ax_pop, 'off');

    fnPop = sprintf('AFA_%s_population_%ddeg_mod.png', monkeySuffix, x_deg);
    drawnow;
    print(fig_pop, fullfile(outDir, fnPop), '-dpng', '-r150');
    fprintf('  Population plot saved: %s\n', fnPop);

    fprintf('\nMonkey %s done — %d tuned units in population plot.\n  Output: %s\n', ...
        monkeySuffix, nTuned, outDir);

    poolProjPref  = [poolProjPref;  allProjPref];    %#ok<AGROW>
    poolActPref   = [poolActPref;   allActPref];     %#ok<AGROW>
    poolProjAntip = [poolProjAntip; allProjAntip];   %#ok<AGROW>
    poolActAntip  = [poolActAntip;  allActAntip];    %#ok<AGROW>
    poolNTuned    = poolNTuned + nTuned;
end

%% Combined population plot (F + N pooled)
colBlue = [0.35 0.65 0.95];
colGray = [0.72 0.72 0.72];

binW   = 10;
allPos = [poolProjPref; poolProjAntip];
lo     = floor(min(allPos) / binW) * binW;
hi     = ceil( max(allPos) / binW) * binW;
edges  = lo : binW : hi;
nBins  = numel(edges) - 1;
ctrs   = (0.5 * (edges(1:end-1) + edges(2:end))).';
minPts = 5;

[mP, sP, mA, sA] = deal(nan(nBins, 1));
for b = 1:nBins
    inP = poolProjPref  >= edges(b) & poolProjPref  < edges(b+1);
    inA = poolProjAntip >= edges(b) & poolProjAntip < edges(b+1);
    if sum(inP) >= minPts
        mP(b) = mean(poolActPref(inP));
        sP(b) = std(poolActPref(inP)) / sqrt(sum(inP));   % SEM
    end
    if sum(inA) >= minPts
        mA(b) = mean(poolActAntip(inA));
        sA(b) = std(poolActAntip(inA)) / sqrt(sum(inA));  % SEM
    end
end

vpP = isfinite(mP);  vpA = isfinite(mA);

fig_both = figure('Color', 'w', 'NumberTitle', 'off', ...
    'Name', 'Population AFA (centred) — F+N pooled', ...
    'Position', [100 100 640 480]);
ax_both = axes(fig_both);
hold(ax_both, 'on');

plot(ax_both, [min(allPos) max(allPos)], [0 0], ':', ...
    'Color', [0.75 0.75 0.75], 'LineWidth', 0.8, 'HandleVisibility', 'off');

if any(vpA)
    xA = [ctrs(vpA); flipud(ctrs(vpA))];
    yA = [mA(vpA)+sA(vpA); flipud(mA(vpA)-sA(vpA))];
    fill(ax_both, xA, yA, colGray, 'FaceAlpha', 0.30, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
if any(vpP)
    xP = [ctrs(vpP); flipud(ctrs(vpP))];
    yP = [mP(vpP)+sP(vpP); flipud(mP(vpP)-sP(vpP))];
    fill(ax_both, xP, yP, colBlue, 'FaceAlpha', 0.30, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

plot(ax_both, ctrs(vpA), mA(vpA), 'o-', 'Color', colGray, 'LineWidth', 2, ...
    'MarkerSize', 2, 'MarkerFaceColor', colGray, 'DisplayName', 'Anti-preferred');
plot(ax_both, ctrs(vpP), mP(vpP), 'o-', 'Color', colBlue, 'LineWidth', 2, ...
    'MarkerSize', 2, 'MarkerFaceColor', colBlue, 'DisplayName', 'Preferred');

xlabel(ax_both, 'Target midpoint position along preferred axis (px)');
ylabel(ax_both, 'Activity (z-score, unit grand-mean removed)  mean ± SEM');
title(ax_both, sprintf('Population F+N pooled  |  %d direction-tuned units  |  ±%d° filter  |  late window', ...
    poolNTuned, x_deg), 'FontSize', 10, 'FontWeight', 'bold');
legend(ax_both, 'Location', 'best', 'Box', 'off', 'FontSize', 9);
box(ax_both, 'off');  hold(ax_both, 'off');

fnBoth = sprintf('AFA_FN_population_%ddeg_mod.png', x_deg);
drawnow;
print(fig_both, fullfile(outDir, fnBoth), '-dpng', '-r150');
fprintf('  Combined population plot saved: %s\n', fnBoth);

fprintf('\nAll done.\n');

%% Local helper functions

function afa_draw_bar(ax, anchor, u_axis, v_dir, barLen, halfW, faceCol, alpha)
if barLen <= 0, return; end
c1 = anchor - halfW*u_axis;  c2 = anchor + halfW*u_axis;
c3 = c2 + barLen*v_dir;      c4 = c1 + barLen*v_dir;
patch(ax, [c1(1) c2(1) c3(1) c4(1)], [c1(2) c2(2) c3(2) c4(2)], faceCol, ...
    'EdgeColor', 'none', 'FaceAlpha', alpha, 'HandleVisibility', 'off');
end

function plot_regr(ax, x, y, col, lw)
n = numel(x);
if n < 3, return; end
p_   = polyfit(x, y, 1);
xRng = max(x) - min(x);
xf   = linspace(min(x)-xRng*0.05, max(x)+xRng*0.05, 120)';
yf   = polyval(p_, xf);
rmse = sqrt(sum((y - polyval(p_,x)).^2) / (n-2));
se   = rmse * sqrt(1/n + (xf - mean(x)).^2 / sum((x - mean(x)).^2));
try; tcrit = tinv(0.975, n-2); catch; tcrit = 1.96; end
patch(ax, [xf; flipud(xf)], [yf+tcrit*se; flipud(yf-tcrit*se)], col, ...
    'FaceAlpha', 0.13, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(ax, xf, yf, '-', 'Color', col, 'LineWidth', lw, 'HandleVisibility', 'off');
end

function [rv, pv] = corr_rp(x, y)
xc = x - mean(x);  yc = y - mean(y);
rv = sum(xc.*yc) / sqrt(sum(xc.^2)*sum(yc.^2));
tv = rv * sqrt((numel(x)-2) / max(1-rv^2, 1e-12));
try; pv = 2*(1 - tcdf(abs(tv), numel(x)-2)); catch; pv = 2*(1-normcdf(abs(tv))); end
end
