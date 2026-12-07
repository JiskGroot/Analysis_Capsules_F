%% run_afa_batch_quantile.m
% Population AFA plot: per-unit position quartiles + cross-validated
% subgroup analysis (AIC-labelled "step" vs "global-field" units).
%
% Binning:
%   For each unit, pref and anti-pref arm quartets are ranked independently
%   by their pixel position along the unit's preferred axis and split into
%   nGroups equal-count groups. Per-unit per-group means (position and
%   activity) are then averaged across units. This gives 2*nGroups points
%   plotted at their actual mean pixel positions, with SEM across units as
%   error bars. A reference line at x=0 marks screen centre.
%
% CV subgroup analysis:
%   For n_cv iterations each unit's quartets are split cv_train/(1-cv_train).
%   Train portion → AIC label (separateBetter=1: "step", 0: "global-field").
%   Test portion → per-unit per-group means, accumulated by label.
%   Profiles averaged across iterations; error bars = SE across iterations.

%% Parameters
nGroups  = 4;      % position-ranked groups per arm type per unit (try 6)
n_cv     = 100;    % CV repetitions (set to 0 to skip)
cv_train = 0.75;   % fraction of quartets for AIC labelling

x_deg    = 30;
timeBin  = 3;
nUnits   = inf;

% Cross-monkey pool
poolUnitData = struct('projPref',{},'projAntip',{},'actPref_c',{},'actAntip_c',{},...
                      'qGroupP',{},'qGroupA',{},'nKept',{});
poolUnitMeanProjP  = [];  poolUnitMeanActP  = [];
poolUnitMeanProjA  = [];  poolUnitMeanActA  = [];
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

    %% Load data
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
    fprintf('Direction-tuned (p<0.05): %d/%d — using top %d by r².\n', ...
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

    %% Loop over direction-tuned units
    nTuned = height(tunedRows);

    % Per-unit per-group means: [nTuned x nGroups], trimmed to nValid after loop
    uMeanProjP = nan(nTuned, nGroups);   uMeanActP = nan(nTuned, nGroups);
    uMeanProjA = nan(nTuned, nGroups);   uMeanActA = nan(nTuned, nGroups);

    unitData = struct('projPref',{},'projAntip',{},'actPref_c',{},'actAntip_c',{},...
                      'qGroupP',{},'qGroupA',{},'nKept',{});
    nValid   = 0;

    for u = 1:nTuned
        iSite_local = tunedRows.localIdx(u);
        prefD  = prefDeg_all(iSite_local);
        u_pref = [cosd(prefD), sind(prefD)];

        muSpont = SNR.muSpont(iSite_local);
        sdSpont = SNR.sdSpont(iSite_local);
        if ~(isfinite(muSpont) && isfinite(sdSpont) && sdSpont > 0), continue; end

        act       = (double(squeeze(R3.meanAct(iSite_local, :, timeBin))).' - muSpont) / sdSpont;
        projAlong = t_fig * u_pref.';

        nKept = 0;
        [bProj_pref, bProj_antip, bAct_pref, bAct_antip] = deal(nan(nQuartets, 1));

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
        end

        if nKept < nGroups, continue; end   % need at least one per group

        bProj_pref  = bProj_pref(1:nKept);
        bProj_antip = bProj_antip(1:nKept);
        bAct_pref   = bAct_pref(1:nKept);
        bAct_antip  = bAct_antip(1:nKept);

        grandMean    = mean([bAct_pref; bAct_antip], 'omitnan');
        bAct_pref_c  = bAct_pref  - grandMean;
        bAct_antip_c = bAct_antip - grandMean;

        % Per-unit position-ranked quartile groups, independently for each arm type
        [qGrpP, qGrpA] = assign_pos_groups(nKept, nGroups);
        [~, sortP] = sort(bProj_pref);
        [~, sortA] = sort(bProj_antip);
        qGroupP = zeros(nKept, 1);   % group label for each pref quartet
        qGroupA = zeros(nKept, 1);   % group label for each anti-pref quartet
        for g = 1:nGroups
            qGroupP(sortP(qGrpP{g})) = g;
            qGroupA(sortA(qGrpA{g})) = g;
        end

        nValid = nValid + 1;
        for g = 1:nGroups
            idxP = qGroupP == g;
            idxA = qGroupA == g;
            uMeanProjP(nValid, g) = mean(bProj_pref(idxP));
            uMeanActP(nValid, g)  = mean(bAct_pref_c(idxP));
            uMeanProjA(nValid, g) = mean(bProj_antip(idxA));
            uMeanActA(nValid, g)  = mean(bAct_antip_c(idxA));
        end

        unitData(nValid).projPref   = bProj_pref;
        unitData(nValid).projAntip  = bProj_antip;
        unitData(nValid).actPref_c  = bAct_pref_c;
        unitData(nValid).actAntip_c = bAct_antip_c;
        unitData(nValid).qGroupP    = qGroupP;
        unitData(nValid).qGroupA    = qGroupA;
        unitData(nValid).nKept      = nKept;
    end

    % Trim to valid units
    uMeanProjP = uMeanProjP(1:nValid, :);  uMeanActP = uMeanActP(1:nValid, :);
    uMeanProjA = uMeanProjA(1:nValid, :);  uMeanActA = uMeanActA(1:nValid, :);

    % Population means and SEM across units
    xP = mean(uMeanProjP, 1, 'omitnan');
    yP = mean(uMeanActP,  1, 'omitnan');
    sP = std(uMeanActP, 0, 1, 'omitnan') ./ sqrt(sum(isfinite(uMeanActP), 1));
    xA = mean(uMeanProjA, 1, 'omitnan');
    yA = mean(uMeanActA,  1, 'omitnan');
    sA = std(uMeanActA, 0, 1, 'omitnan') ./ sqrt(sum(isfinite(uMeanActA), 1));

    colGray = [0.72 0.72 0.72];

    %% CV subgroup analysis (per monkey)
    if n_cv > 0 && nValid >= 4
        fprintf('  Running %d-iteration CV (%d%% train)...\n', n_cv, round(100*cv_train));

        % Per-iteration per-group means: [nGroups x n_cv]
        cv_yP_step = nan(nGroups, n_cv);  cv_yA_step = nan(nGroups, n_cv);
        cv_yP_glob = nan(nGroups, n_cv);  cv_yA_glob = nan(nGroups, n_cv);
        cv_nStep   = nan(1, n_cv);        cv_nGlob   = nan(1, n_cv);

        for iCV = 1:n_cv
            rng(iCV, 'twister');

            % Per-unit per-group test means for step and global (NaN if not that label)
            uActP_step = nan(nValid, nGroups);  uActA_step = nan(nValid, nGroups);
            uActP_glob = nan(nValid, nGroups);  uActA_glob = nan(nValid, nGroups);
            nStep = 0;  nGlob = 0;

            for u = 1:nValid
                nK  = unitData(u).nKept;
                nTr = round(cv_train * nK);
                nTe = nK - nTr;
                if nTr < 4 || nTe < 1, continue; end

                idx   = randperm(nK);
                trIdx = idx(1:nTr);
                teIdx = idx(nTr+1:end);

                label = aic_separate_better( ...
                    unitData(u).projPref(trIdx),  unitData(u).actPref_c(trIdx), ...
                    unitData(u).projAntip(trIdx), unitData(u).actAntip_c(trIdx));

                if label, nStep = nStep+1; else, nGlob = nGlob+1; end

                for g = 1:nGroups
                    teP = teIdx(unitData(u).qGroupP(teIdx) == g);
                    teA = teIdx(unitData(u).qGroupA(teIdx) == g);
                    if ~isempty(teP)
                        actPg = mean(unitData(u).actPref_c(teP));
                        if label, uActP_step(u,g) = actPg; else, uActP_glob(u,g) = actPg; end
                    end
                    if ~isempty(teA)
                        actAg = mean(unitData(u).actAntip_c(teA));
                        if label, uActA_step(u,g) = actAg; else, uActA_glob(u,g) = actAg; end
                    end
                end
            end

            cv_nStep(iCV) = nStep;
            cv_nGlob(iCV) = nGlob;
            cv_yP_step(:,iCV) = mean(uActP_step, 1, 'omitnan').';
            cv_yA_step(:,iCV) = mean(uActA_step, 1, 'omitnan').';
            cv_yP_glob(:,iCV) = mean(uActP_glob, 1, 'omitnan').';
            cv_yA_glob(:,iCV) = mean(uActA_glob, 1, 'omitnan').';
        end

        [mn_yP_step, se_yP_step] = cv_mean_se(cv_yP_step);
        [mn_yA_step, se_yA_step] = cv_mean_se(cv_yA_step);
        [mn_yP_glob, se_yP_glob] = cv_mean_se(cv_yP_glob);
        [mn_yA_glob, se_yA_glob] = cv_mean_se(cv_yA_glob);

        meanNStep = mean(cv_nStep, 'omitnan');
        meanNGlob = mean(cv_nGlob, 'omitnan');
        fprintf('  CV done — mean units/iter: step %.1f, global %.1f\n', meanNStep, meanNGlob);

        colStep = [0.20 0.55 0.85];
        colGlob = [0.75 0.45 0.10];

        fig_cv = figure('Color', 'w', 'NumberTitle', 'off', ...
            'Name', sprintf('CV subgroup AFA — %s', monkeySuffix), ...
            'Position', [120 120 1100 460]);

        ax_cv1 = subplot(1, 2, 1, 'Parent', fig_cv);
        hold(ax_cv1, 'on');
        xline(ax_cv1, 0, '--', 'Color', [0.80 0.80 0.80], 'LineWidth', 0.8, 'HandleVisibility', 'off');
        yline(ax_cv1, 0, ':',  'Color', [0.80 0.80 0.80], 'LineWidth', 0.8, 'HandleVisibility', 'off');
        draw_profile_eb(ax_cv1, xA, mn_yA_step, se_yA_step, colGray, 'Anti-preferred');
        draw_profile_eb(ax_cv1, xP, mn_yP_step, se_yP_step, colStep, 'Preferred');
        title(ax_cv1, sprintf('Step profile (sep. AIC)  n \\approx %.0f/iter', meanNStep), ...
            'FontSize', 9, 'FontWeight', 'bold');
        decorate_cv_ax(ax_cv1, x_deg, n_cv, nGroups);
        hold(ax_cv1, 'off');

        ax_cv2 = subplot(1, 2, 2, 'Parent', fig_cv);
        hold(ax_cv2, 'on');
        xline(ax_cv2, 0, '--', 'Color', [0.80 0.80 0.80], 'LineWidth', 0.8, 'HandleVisibility', 'off');
        yline(ax_cv2, 0, ':',  'Color', [0.80 0.80 0.80], 'LineWidth', 0.8, 'HandleVisibility', 'off');
        draw_profile_eb(ax_cv2, xA, mn_yA_glob, se_yA_glob, colGray, 'Anti-preferred');
        draw_profile_eb(ax_cv2, xP, mn_yP_glob, se_yP_glob, colGlob, 'Preferred');
        title(ax_cv2, sprintf('Global-field (comb. AIC)  n \\approx %.0f/iter', meanNGlob), ...
            'FontSize', 9, 'FontWeight', 'bold');
        decorate_cv_ax(ax_cv2, x_deg, n_cv, nGroups);
        hold(ax_cv2, 'off');

        sgtitle(fig_cv, sprintf('Monkey %s  |  %d CV iterations (%d%% train)  |  ±%d° filter  |  %d groups', ...
            monkeySuffix, n_cv, round(100*cv_train), x_deg, nGroups), ...
            'FontSize', 10, 'FontWeight', 'bold');

        fnCV = sprintf('AFA_%s_cv_subgroups_%dgroups_%diter.png', monkeySuffix, nGroups, n_cv);
        drawnow;
        print(fig_cv, fullfile(outDir, fnCV), '-dpng', '-r150');
        close(fig_cv);
        fprintf('  CV subgroup plot saved: %s\n', fnCV);
    end

    fprintf('\nMonkey %s done — %d valid units.\n', monkeySuffix, nValid);

    % Accumulate cross-monkey pool
    poolUnitMeanProjP = [poolUnitMeanProjP; uMeanProjP];  %#ok<AGROW>
    poolUnitMeanActP  = [poolUnitMeanActP;  uMeanActP];   %#ok<AGROW>
    poolUnitMeanProjA = [poolUnitMeanProjA; uMeanProjA];  %#ok<AGROW>
    poolUnitMeanActA  = [poolUnitMeanActA;  uMeanActA];   %#ok<AGROW>
    for u = 1:nValid
        poolUnitData(end+1) = unitData(u); %#ok<AGROW>
    end
    poolNTuned = poolNTuned + nValid;
end

%% Combined F+N CV subgroup plot
colGray = [0.72 0.72 0.72];

xP_FN = mean(poolUnitMeanProjP, 1, 'omitnan');
yP_FN = mean(poolUnitMeanActP,  1, 'omitnan');
sP_FN = std(poolUnitMeanActP, 0, 1, 'omitnan') ./ sqrt(sum(isfinite(poolUnitMeanActP), 1));
xA_FN = mean(poolUnitMeanProjA, 1, 'omitnan');
yA_FN = mean(poolUnitMeanActA,  1, 'omitnan');
sA_FN = std(poolUnitMeanActA, 0, 1, 'omitnan') ./ sqrt(sum(isfinite(poolUnitMeanActA), 1));
if n_cv > 0 && numel(poolUnitData) >= 4
    fprintf('\nRunning combined F+N CV (%d iterations)...\n', n_cv);

    colStep = [0.20 0.55 0.85];
    colGlob = [0.75 0.45 0.10];
    nPoolValid = numel(poolUnitData);

    cv_yP_step_FN = nan(nGroups, n_cv);  cv_yA_step_FN = nan(nGroups, n_cv);
    cv_yP_glob_FN = nan(nGroups, n_cv);  cv_yA_glob_FN = nan(nGroups, n_cv);
    cv_nStep_FN   = nan(1, n_cv);        cv_nGlob_FN   = nan(1, n_cv);

    for iCV = 1:n_cv
        rng(iCV + 10000, 'twister');

        uActP_step = nan(nPoolValid, nGroups);  uActA_step = nan(nPoolValid, nGroups);
        uActP_glob = nan(nPoolValid, nGroups);  uActA_glob = nan(nPoolValid, nGroups);
        nStep = 0;  nGlob = 0;

        for u = 1:nPoolValid
            nK  = poolUnitData(u).nKept;
            nTr = round(cv_train * nK);
            nTe = nK - nTr;
            if nTr < 4 || nTe < 1, continue; end

            idx   = randperm(nK);
            trIdx = idx(1:nTr);
            teIdx = idx(nTr+1:end);

            label = aic_separate_better( ...
                poolUnitData(u).projPref(trIdx),  poolUnitData(u).actPref_c(trIdx), ...
                poolUnitData(u).projAntip(trIdx), poolUnitData(u).actAntip_c(trIdx));

            if label, nStep = nStep+1; else, nGlob = nGlob+1; end

            for g = 1:nGroups
                teP = teIdx(poolUnitData(u).qGroupP(teIdx) == g);
                teA = teIdx(poolUnitData(u).qGroupA(teIdx) == g);
                if ~isempty(teP)
                    actPg = mean(poolUnitData(u).actPref_c(teP));
                    if label, uActP_step(u,g) = actPg; else, uActP_glob(u,g) = actPg; end
                end
                if ~isempty(teA)
                    actAg = mean(poolUnitData(u).actAntip_c(teA));
                    if label, uActA_step(u,g) = actAg; else, uActA_glob(u,g) = actAg; end
                end
            end
        end

        cv_nStep_FN(iCV) = nStep;
        cv_nGlob_FN(iCV) = nGlob;
        cv_yP_step_FN(:,iCV) = mean(uActP_step, 1, 'omitnan').';
        cv_yA_step_FN(:,iCV) = mean(uActA_step, 1, 'omitnan').';
        cv_yP_glob_FN(:,iCV) = mean(uActP_glob, 1, 'omitnan').';
        cv_yA_glob_FN(:,iCV) = mean(uActA_glob, 1, 'omitnan').';
    end

    [mn_yP_step_FN, se_yP_step_FN] = cv_mean_se(cv_yP_step_FN);
    [mn_yA_step_FN, se_yA_step_FN] = cv_mean_se(cv_yA_step_FN);
    [mn_yP_glob_FN, se_yP_glob_FN] = cv_mean_se(cv_yP_glob_FN);
    [mn_yA_glob_FN, se_yA_glob_FN] = cv_mean_se(cv_yA_glob_FN);

    meanNStep_FN = mean(cv_nStep_FN, 'omitnan');
    meanNGlob_FN = mean(cv_nGlob_FN, 'omitnan');

    fig_cv_FN = figure('Color', 'w', 'NumberTitle', 'off', ...
        'Name', 'CV subgroup AFA — F+N pooled', ...
        'Position', [120 120 1100 460]);

    ax_cvFN1 = subplot(1, 2, 1, 'Parent', fig_cv_FN);
    hold(ax_cvFN1, 'on');
    xline(ax_cvFN1, 0, '--', 'Color', [0.80 0.80 0.80], 'LineWidth', 0.8, 'HandleVisibility', 'off');
    yline(ax_cvFN1, 0, ':',  'Color', [0.80 0.80 0.80], 'LineWidth', 0.8, 'HandleVisibility', 'off');
    draw_profile_eb(ax_cvFN1, xA_FN, mn_yA_step_FN, se_yA_step_FN, colGray, 'Anti-preferred');
    draw_profile_eb(ax_cvFN1, xP_FN, mn_yP_step_FN, se_yP_step_FN, colStep, 'Preferred');
    title(ax_cvFN1, sprintf('Step (sep. AIC)  n \\approx %.0f/iter', meanNStep_FN), ...
        'FontSize', 9, 'FontWeight', 'bold');
    decorate_cv_ax(ax_cvFN1, x_deg, n_cv, nGroups);
    hold(ax_cvFN1, 'off');

    ax_cvFN2 = subplot(1, 2, 2, 'Parent', fig_cv_FN);
    hold(ax_cvFN2, 'on');
    xline(ax_cvFN2, 0, '--', 'Color', [0.80 0.80 0.80], 'LineWidth', 0.8, 'HandleVisibility', 'off');
    yline(ax_cvFN2, 0, ':',  'Color', [0.80 0.80 0.80], 'LineWidth', 0.8, 'HandleVisibility', 'off');
    draw_profile_eb(ax_cvFN2, xA_FN, mn_yA_glob_FN, se_yA_glob_FN, colGray, 'Anti-preferred');
    draw_profile_eb(ax_cvFN2, xP_FN, mn_yP_glob_FN, se_yP_glob_FN, colGlob, 'Preferred');
    title(ax_cvFN2, sprintf('Global field (comb. AIC)  n \\approx %.0f/iter', meanNGlob_FN), ...
        'FontSize', 9, 'FontWeight', 'bold');
    decorate_cv_ax(ax_cvFN2, x_deg, n_cv, nGroups);
    hold(ax_cvFN2, 'off');

    sgtitle(fig_cv_FN, sprintf('F+N pooled  |  %d CV iterations (%d%% train)  |  ±%d° filter  |  %d groups', ...
        n_cv, round(100*cv_train), x_deg, nGroups), 'FontSize', 10, 'FontWeight', 'bold');

    fnCVboth = sprintf('AFA_FN_cv_subgroups_%dgroups_%diter.png', nGroups, n_cv);
    drawnow;
    print(fig_cv_FN, fullfile(outDir, fnCVboth), '-dpng', '-r150');
    close(fig_cv_FN);
    fprintf('  Combined CV plot saved: %s\n', fnCVboth);
end

fprintf('\nAll done.\n');

%% -----------------------------------------------------------------------
%  Local helper functions
%% -----------------------------------------------------------------------

function [grpP, grpA] = assign_pos_groups(nKept, nGroups)
% Returns cell arrays of sorted-order indices for each group.
% Groups are as equal as possible; extras go to the last groups.
base = floor(nKept / nGroups);
rem  = mod(nKept, nGroups);
grpP = cell(nGroups, 1);
grpA = cell(nGroups, 1);
s = 1;
for g = 1:nGroups
    sz = base + (g > nGroups - rem);
    grpP{g} = (s : s+sz-1).';
    grpA{g} = (s : s+sz-1).';
    s = s + sz;
end
end

function [mn, se] = cv_mean_se(mat)
mn = mean(mat, 2, 'omitnan');
se = std(mat, 0, 2, 'omitnan') ./ sqrt(max(sum(isfinite(mat), 2), 1));
end

function draw_profile_eb(ax, x, y, s, col, dispName)
% Plot mean ± SEM as errorbar with connecting line.
x = x(:);  y = y(:);  s = s(:);
vp = isfinite(y) & isfinite(x);
if ~any(vp), return; end
errorbar(ax, x(vp), y(vp), s(vp), 'o-', ...
    'Color', col, 'LineWidth', 2, 'MarkerSize', 6, 'MarkerFaceColor', col, ...
    'CapSize', 5, 'DisplayName', dispName);
end


function decorate_cv_ax(ax, x_deg, n_cv, nGroups) %#ok<INUSL>
xlabel(ax, 'Mean arm position along preferred axis (px)');
ylabel(ax, 'Activity (z-score, centred)  mean \pm SE_{CV}');
legend(ax, 'Location', 'best', 'Box', 'off', 'FontSize', 9);
text(ax, 0.97, 0.04, sprintf('n_{CV}=%d', n_cv), 'Units', 'normalized', ...
    'HorizontalAlignment', 'right', 'FontSize', 7, 'Color', [0.5 0.5 0.5]);
box(ax, 'off');
end

function label = aic_separate_better(xT, yT, xA, yA)
% True if two separate regressions fit better by AIC than one combined.
if numel(xT) < 2 || numel(xA) < 2
    label = false; return;
end
pT = polyfit(xT, yT, 1);
pA = polyfit(xA, yA, 1);
pC = polyfit([xT; xA], [yT; yA], 1);
RSS_sep = sum((yT - polyval(pT, xT)).^2) + sum((yA - polyval(pA, xA)).^2);
RSS_c   = sum(([yT; yA] - polyval(pC, [xT; xA])).^2);
if RSS_sep <= 0 || RSS_c <= 0, label = false; return; end
n        = numel(xT) + numel(xA);
AIC_sep  = n * log(RSS_sep / n) + 8;   % k=4 → 2k=8
AIC_comb = n * log(RSS_c   / n) + 4;   % k=2 → 2k=4
label    = AIC_sep < AIC_comb;
end
