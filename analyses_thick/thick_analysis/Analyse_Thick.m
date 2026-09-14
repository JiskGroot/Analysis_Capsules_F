% Analyse_Thick.m
% Thickness-stratified neural analysis for the thick2 dataset (Nilson).
% Self-contained: loads everything from config_thick() paths.
%
% Outputs (all to cfg.resultsDir):
%   Tall_thick.mat, SNRnorm_thick.mat, R_hires_thick.mat
%   OUT_attention_thick.mat
%   thick_preprocessing_RFs.pdf, thick_preprocessing_SNR.pdf
%   activity_timecourse_thick.pdf
%   attention_cone_thickness_thick.pdf, attention_timecourse_thick.pdf
%   activity_movie_thick_{V1,V4,IT}.mp4
%   attention_movie_thick_{V1,V4,IT}_{pooled,thin,medium,thick}.mp4

%% ── Run switches ─────────────────────────────────────────────────────────
RUN_PREPROCESSING        = true;
RUN_BUILD_TALL           = true;
RUN_SNR_NORM             = true;
RUN_ACTIVITY_MOVIE       = true;
RUN_ACTIVITY_TIMECOURSE  = true;
RUN_ATTENTION_STATIC     = true;
RUN_ATTENTION_TIMECOURSE = true;
RUN_ATTENTION_MOVIE      = true;

%% ── Parameters ───────────────────────────────────────────────────────────
P = struct();
P.snrThr      = 0.70;
P.areaNames   = {'V1','V4','IT'};
P.areaRanges  = {1:512, 513:768, 769:1024};
P.groupNames  = {'pooled','thin','medium','thick'};
P.groupColors = {[0 0 0], [0.2 0.5 0.9], [0.5 0.8 0.3], [0.9 0.3 0.2]};
P.exampleStim = 1;           % stimulus used for image background in movies
P.attWin3     = [-150 0; 50 150; 300 500];  % spont / early / late (ms)
P.smoothW     = 3;           % moving-average bins for time-course display
P.nBinsHires  = 70;          % time bins for high-res response / movies

%% ── Setup: load data ─────────────────────────────────────────────────────
cfg    = config_thick();
LogDir = cfg.logsDir;
saveFig = @(fpath) exportgraphics(gcf, [fpath '.png'], 'Resolution', 150);

Sgeo      = load(fullfile(LogDir, cfg.tabFile));
ALLCOORDS = Sgeo.ALLCOORDS;

m1 = matfile(fullfile(cfg.monkeyDir, cfg.normMUAFile));
m2 = matfile(fullfile(cfg.monkeyDir, cfg.trialsFile));

ALLMAT = m2.ALLMAT;
tb     = double(m2.tb);  tb = tb(:)';

% Build ALLTAB (cols 7 and 8 from ALLMAT, identical to Line_Stimuli_thick)
[~, firstOcc] = unique(ALLMAT(:,1));
nStim  = max(ALLMAT(:,1));            % 216
ALLTAB = zeros(nStim, 8);
ALLTAB(ALLMAT(firstOcc,1), 7) = ALLMAT(firstOcc, 7);
ALLTAB(ALLMAT(firstOcc,1), 8) = ALLMAT(firstOcc, 8);

% RF coordinates for all 1024 channels (load directly to avoid RFs.m's config() call)
% config_thick overrides matDir to data_mat_thick; the RF file lives in the base data_mat.
rfCandidates = { fullfile(cfg.matDir, 'THINGS_RF1s_N.mat'), ...
                 fullfile(cfg.matRoot, 'data', 'data_mat', 'THINGS_RF1s_N.mat'), ...
                 fullfile(cfg.dataRoot, 'Mr Nilson', 'THINGS_RF1s_N.mat') };
rfFile = '';
for k = 1:numel(rfCandidates)
    if exist(rfCandidates{k}, 'file') == 2, rfFile = rfCandidates{k}; break; end
end
assert(~isempty(rfFile), 'Cannot find THINGS_RF1s_N.mat — checked:\n  %s', ...
    strjoin(rfCandidates, '\n  '));
rfData   = load(rfFile, 'all_centrex', 'all_centrey', 'all_szx', 'all_szy');
x_rf_all = rfData.all_centrex(:);   % [1024 x 1]
y_rf_all = rfData.all_centrey(:);
all_szx  = abs(rfData.all_szx(:));  % RF size is always positive
all_szy  = abs(rfData.all_szy(:));

% Cone level per stimulus (constant within a stimulus; use max-accumulate)
conePerStim = accumarray(ALLMAT(:,1), ALLMAT(:,3), [nStim,1], @max, 0);
coneLevels  = unique(conePerStim(conePerStim > 0));  % [1;2;3]

% Thickness groups: 27 unique widthPx values → 9 per group
widthPerStim = ALLTAB(1:nStim, 7);
uWidths = sort(unique(widthPerStim(widthPerStim > 0)));
assert(numel(uWidths) == 27, 'Expected 27 unique widthPx values, got %d.', numel(uWidths));

groupMasks = { ...
    true(nStim,1), ...                          % pooled
    ismember(widthPerStim, uWidths(1:9)), ...    % thin
    ismember(widthPerStim, uWidths(10:18)), ...  % medium
    ismember(widthPerStim, uWidths(19:27)) };    % thick

% File paths
tallFile   = fullfile(cfg.resultsDir, 'Tall_thick.mat');
snrFile    = fullfile(cfg.resultsDir, 'SNRnorm_thick.mat');
hiresFile  = fullfile(cfg.resultsDir, 'R_hires_thick.mat');
attOutFile = fullfile(cfg.resultsDir, 'OUT_attention_thick.mat');

%% Build Tall file for 216 stimuli 
if RUN_BUILD_TALL || ~exist(tallFile, 'file')
    fprintf('Building Tall for %d stimuli...\n', nStim);
    Tall = build_all_stim_tables(ALLCOORDS, ALLTAB, x_rf_all, y_rf_all);
    save(tallFile, 'Tall', '-v7.3');
    fprintf('Tall saved: %s\n', tallFile);
else
    fprintf('Loading Tall...\n');
    S = load(tallFile, 'Tall');  Tall = S.Tall;
end

%% 3-bin response averages + SNR normalization
if RUN_SNR_NORM || ~exist(snrFile, 'file')
    [meanAct3, meanSqAct3, nTrials3] = avg_byStim(m1, m2, P.attWin3, ...
        'expectedMaxStim', nStim, 'dayCol', 11, 'verbose', true);
    R3 = struct('meanAct', meanAct3, 'meanSqAct', meanSqAct3, ...
                'nTrials', nTrials3, 'timeWindows', P.attWin3);
    SNRnorm = compute_snr_per_color_sites(R3, Tall, (1:1024)');
    save(snrFile, 'R3', 'SNRnorm', '-v7.3');
    fprintf('SNRnorm saved: %s\n', snrFile);
else
    S = load(snrFile, 'R3', 'SNRnorm');  R3 = S.R3;  SNRnorm = S.SNRnorm;
    fprintf('SNRnorm loaded: %s\n', snrFile);
end

% Best SNR per site and selection mask (used everywhere below)
SNRmat       = [SNRnorm.yellowEarly(:), SNRnorm.yellowLate(:), ...
                SNRnorm.purpleEarly(:), SNRnorm.purpleLate(:)];
bestSNR_norm = max(SNRmat, [], 2, 'omitnan');
snrMask      = isfinite(bestSNR_norm) & (bestSNR_norm > P.snrThr);

% Per-site normalization scale (reused by all activity/TD calculations)
muSpont  = double(SNRnorm.muSpont(:));
muTop    = max([double(SNRnorm.muYellowEarly(:)), double(SNRnorm.muYellowLate(:)), ...
               double(SNRnorm.muPurpleEarly(:)), double(SNRnorm.muPurpleLate(:))], [], 2);
scaleAll = muTop - muSpont;
scaleAll(~isfinite(scaleAll) | scaleAll <= 0) = NaN;

%% Preprocessing
if RUN_PREPROCESSING

    % Fig 1: RF locations by area (V1/V4/IT rectangles)
    k   = 0.2;
    cV1 = [0.20 0.45 0.90];  cV4 = [0.90 0.45 0.20];  cIT = [0.60 0.60 0.60];
    figure('Color','w');  hold on;  axis equal;
    set(gca,'Box','off','TickDir','out','XGrid','off','YGrid','off');
    draw_rf_rects(769:1024, x_rf_all, y_rf_all, k*all_szx, k*all_szy, cIT, 0.12, 0.01, 0.4);
    draw_rf_rects(513:768,  x_rf_all, y_rf_all, k*all_szx, k*all_szy, cV4, 0.25, 0.025, 0.7);
    draw_rf_rects(1:512,    x_rf_all, y_rf_all, k*all_szx, k*all_szy, cV1, 0.30, 0.03, 0.7);
    scatter(x_rf_all(1:512),   y_rf_all(1:512),   14, cV1, 'filled', 'MarkerFaceAlpha', 0.25);
    scatter(x_rf_all(513:768), y_rf_all(513:768), 18, cV4, 'filled', 'MarkerFaceAlpha', 0.30);
    plot([-2 2],[0 0],'k-','LineWidth',1,'HandleVisibility','off');
    plot([0 0],[-2 2],'k-','LineWidth',1,'HandleVisibility','off');
    xlabel('x (deg)');  ylabel('y (deg)');
    title('RF locations by area – Nilson (thick pipeline)');
    hIT = plot(nan,nan,'-','Color',cIT,'LineWidth',2);
    hV4 = plot(nan,nan,'-','Color',cV4,'LineWidth',2);
    hV1 = plot(nan,nan,'-','Color',cV1,'LineWidth',2);
    legend([hIT hV4 hV1],{'IT','V4','V1'},'Location','southeast');
    saveFig(fullfile(cfg.resultsDir,'thick_preprocessing_RFs'));

    % Fig 2: SNR histograms per area with 0.7 threshold
    aColors = {cV1, cV4, cIT};
    figure('Color','w');
    for ai = 1:3
        subplot(1,3,ai);  hold on;
        aRange  = P.areaRanges{ai};
        snr_ai  = bestSNR_norm(aRange);
        histogram(snr_ai(isfinite(snr_ai)), 30, ...
            'FaceColor', aColors{ai}, 'EdgeColor','none', 'Normalization','count');
        xline(P.snrThr, 'k--', 'LineWidth', 1.5);
        nKept = sum(snrMask(aRange));
        title(sprintf('%s  SNR>%.2f: %d / %d', P.areaNames{ai}, P.snrThr, nKept, numel(aRange)));
        xlabel('Best SNR');  ylabel('Sites');
        set(gca,'Box','off','TickDir','out');
    end
    sgtitle('SNR per area — Nilson thick pipeline');
    saveFig(fullfile(cfg.resultsDir,'thick_preprocessing_SNR'));

end

%% High-res response (70 bins) 
needHires = RUN_ACTIVITY_MOVIE || RUN_ACTIVITY_TIMECOURSE || ...
            RUN_ATTENTION_TIMECOURSE || RUN_ATTENTION_MOVIE;

if needHires
    if ~exist(hiresFile,'file')
        tEdges       = linspace(tb(1), tb(end), P.nBinsHires + 1);
        timeWinHires = [tEdges(1:end-1)', tEdges(2:end)'];
        [meanActH, ~, nTrialsH] = avg_byStim(m1, m2, timeWinHires, ...
            'expectedMaxStim', nStim, 'dayCol', 11, 'verbose', false);
        R_hires = struct('meanAct', single(meanActH), 'nTrials', nTrialsH, ...
                         'timeWindows', timeWinHires);
        save(hiresFile, 'R_hires', '-v7.3');
        fprintf('R_hires saved: %s\n', hiresFile);
    else
        S = load(hiresFile, 'R_hires');  R_hires = S.R_hires;
        fprintf('R_hires loaded: %s\n', hiresFile);
    end
    tMid = mean(R_hires.timeWindows, 2)';  % [1 x nBins]
end

%% Activity movies (1 per area, all stimuli pooled, all units at RF positions)
if RUN_ACTIVITY_MOVIE
    allStimMask = true(nStim, 1);
    for ai = 1:3
        outVid = fullfile(cfg.resultsDir, ...
            sprintf('activity_movie_thick_%s.mp4', P.areaNames{ai}));
        make_activity_movie_thick(Tall, ALLCOORDS, ALLTAB, P.exampleStim, ...
            R_hires, SNRnorm, P.areaRanges{ai}, allStimMask, outVid);
    end
end

%% ── 6. Activity time courses (per area × 4 thickness groups) ─────────────
if RUN_ACTIVITY_TIMECOURSE
    figure('Color','w');
    for ai = 1:3
        subplot(3,1,ai);  hold on;
        aRange   = P.areaRanges{ai};
        snrSites = aRange(snrMask(aRange));
        sc_ai    = scaleAll(snrSites);
        muSp_ai  = muSpont(snrSites);

        for gi = 1:4
            stimIdx = find(groupMasks{gi});
            act  = squeeze(mean(double(R_hires.meanAct(snrSites, stimIdx, :)), 2, 'omitnan'));
            % act: [nSnrSites x nBins]; normalize per site then average
            actNorm = (act - muSp_ai) ./ sc_ai;  % [nSnrSites x nBins]
            tc = movmean(mean(actNorm, 1, 'omitnan'), P.smoothW);
            plot(tMid, tc, 'Color', P.groupColors{gi}, 'LineWidth', 1.5, ...
                'DisplayName', P.groupNames{gi});
        end
        xline(0,'k--','HandleVisibility','off');
        ylabel('Norm. activity');
        title(P.areaNames{ai});
        if ai == 1, legend('Location','northeast'); end
    end
    xlabel('Time (ms)');
    sgtitle('Activity time course by thickness group — Nilson thick pipeline');
    saveFig(fullfile(cfg.resultsDir,'activity_timecourse_thick'));
end

%% ── 7. Precompute isTarget / isDistractor assignment matrices ────────────
if RUN_ATTENTION_TIMECOURSE || RUN_ATTENTION_MOVIE || RUN_ATTENTION_STATIC
    fprintf('Precomputing target/distractor assignment from Tall...\n');
    isTargetMat     = false(1024, nStim);
    isDistractorMat = false(1024, nStim);
    for s = 1:nStim
        if isempty(Tall(s).T), continue; end
        asg = string(Tall(s).T.assignment);
        isTargetMat(:,s)     = asg == "target";
        isDistractorMat(:,s) = asg == "distractor";
    end
end

%% ── 8. Attention modulation static: dprime per area × group ─────────────
if RUN_ATTENTION_STATIC
    OUT_att = struct();

    % Run attention_modulation_V1_3bin for each area × 4 groups
    for ai = 1:3
        aRange = P.areaRanges{ai};
        opts   = struct('v1Sites', aRange, 'timeIdx', 3, ...
                        'excludeOverlap', true, 'verbose', false);
        for gi = 1:4
            opts.stimMask = groupMasks{gi}';   % [1 x nStim] logical
            result = attention_modulation_V1_3bin(R3, Tall, SNRnorm, opts);
            OUT_att.(P.areaNames{ai}).(P.groupNames{gi}) = result;
            fprintf('Attention: %s | %s | valid=%d\n', P.areaNames{ai}, P.groupNames{gi}, ...
                nnz(result.validSite));
        end
    end
    save(attOutFile, 'OUT_att');

    % ── Bar chart: mean dprime per cone × thickness group (3 groups), per area
    tGroupIdx   = [2 3 4];         % thin, medium, thick
    tGroupNames = {'thin','medium','thick'};
    tGroupCol   = P.groupColors(2:4);
    figure('Color','w');
    for ai = 1:3
        subplot(1,3,ai);  hold on;
        aRange          = P.areaRanges{ai};
        snrInArea       = snrMask(aRange);  % logical [numel(aRange) x 1]

        data_mat = nan(numel(coneLevels), 3);

        for ci = 1:numel(coneLevels)
            coneMask = (conePerStim == coneLevels(ci));
            for gi2 = 1:3
                combMask = groupMasks{tGroupIdx(gi2)} & coneMask;
                if sum(combMask) < 2, continue; end
                opts2 = struct('v1Sites', aRange, 'timeIdx', 3, ...
                               'excludeOverlap', true, 'verbose', false, ...
                               'stimMask', combMask');
                OUTcg = attention_modulation_V1_3bin(R3, Tall, SNRnorm, opts2);
                dp    = OUTcg.dprime;
                dp_sel = dp(snrInArea & isfinite(dp));
                data_mat(ci, gi2) = mean(dp_sel, 'omitnan');
            end
        end

        b = bar(data_mat, 'grouped');
        for gi2 = 1:3, b(gi2).FaceColor = tGroupCol{gi2}; end
        set(gca,'XTick',1:numel(coneLevels), ...
            'XTickLabel', arrayfun(@(c) sprintf('cone %d',c), coneLevels, 'UniformOutput', false));
        legend(tGroupNames,'Location','northeast');
        ylabel("Mean d'");  yline(0,'k--');
        title(P.areaNames{ai});
        set(gca,'Box','off','TickDir','out');
    end
    sgtitle('Attention modulation (d'') by cone × thickness — Nilson thick pipeline');
    saveFig(fullfile(cfg.resultsDir,'attention_cone_thickness_thick'));
end

%% ── 9. Attention time course: T-D per bin, 4 groups × 3 areas ───────────
if RUN_ATTENTION_TIMECOURSE
    figure('Color','w','Position',[100 100 480 720]);   % tall figure for 3 stacked panels
    halfMaxT = nan(3, 4);   % [area x group] latency in ms

    for ai = 1:3
        subplot(3,1,ai);  hold on;
        aRange   = P.areaRanges{ai};
        snrSites = aRange(snrMask(aRange));
        sc_ai    = scaleAll(snrSites);

        for gi = 1:4
            td = td_timecourse_thick( ...
                double(R_hires.meanAct(snrSites,:,:)), ...
                isTargetMat(snrSites,:), isDistractorMat(snrSites,:), ...
                sc_ai, groupMasks{gi});
            tc = movmean(mean(td, 1, 'omitnan'), P.smoothW);

            % Half-max (t-50) crossing: first post-stim bin where tc >= 50% of peak
            postIdx = tMid >= 0;
            if any(postIdx) && any(isfinite(tc(postIdx)))
                halfLevel = 0.5 * max(tc(postIdx), [], 'omitnan');
                crossIdx  = find(postIdx & tc >= halfLevel, 1, 'first');
                if ~isempty(crossIdx)
                    halfMaxT(ai, gi) = tMid(crossIdx);
                end
            end

            plot(tMid, tc, 'Color', P.groupColors{gi}, 'LineWidth', 1.5, ...
                'DisplayName', P.groupNames{gi});
        end

        % Vertical lines at t-50 on the x-axis (one per group)
        yLims = ylim;
        for gi = 1:4
            if isfinite(halfMaxT(ai, gi))
                xline(halfMaxT(ai, gi), '--', 'Color', P.groupColors{gi}, ...
                    'LineWidth', 1.0, 'Alpha', 0.7, 'HandleVisibility', 'off');
            end
        end
        ylim(yLims);   % restore after xline may expand limits

        xline(0, 'k--', 'HandleVisibility', 'off');
        yline(0, 'k:',  'HandleVisibility', 'off');
        ylabel('T-D (norm.)');
        title(P.areaNames{ai});
        if ai == 1, legend('Location', 'northeast'); end
        if ai == 3, xlabel('Time (ms)'); end   % only bottom panel gets x-label
        set(gca, 'Box', 'off', 'TickDir', 'out');
    end
    sgtitle('Attention T-D time course by thickness group — Nilson thick pipeline');
    saveFig(fullfile(cfg.resultsDir,'attention_timecourse_thick'));
end

%% ── 10. Attention movies (3 thickness groups × 3 areas = 9 videos) ──────────
if RUN_ATTENTION_MOVIE
    movGroupIdx   = [2 3 4];
    movGroupNames = {'thin','medium','thick'};

    exStimPerGroup = zeros(1, 3);
    for gi = 1:3
        stims_in_group = find(groupMasks{movGroupIdx(gi)});
        exStimPerGroup(gi) = stims_in_group(1);
    end

    for ai = 1:3
        aRange   = P.areaRanges{ai};
        snrSites = aRange(snrMask(aRange));

        for gi = 1:3
            exS    = exStimPerGroup(gi);
            outVid = fullfile(cfg.resultsDir, ...
                sprintf('attention_movie_thick_%s_%s.mp4', P.areaNames{ai}, movGroupNames{gi}));
            make_attention_movie_thick(Tall, ALLCOORDS, ALLTAB, exS, R_hires, SNRnorm, ...
                snrSites, groupMasks{movGroupIdx(gi)}, outVid);
        end
    end
end
