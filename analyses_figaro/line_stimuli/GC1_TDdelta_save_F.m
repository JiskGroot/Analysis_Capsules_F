% GC1_TDdelta_save_F.m
% Figaro: compute per-GC1-site absolute early-window T-D delta (yellow and
% purple) and save to GC1_TDdelta_F.mat.
%
% This file is used by run_figaro_grouped_analysis.m when GCcorr = true.
% The comboDelta field (mean of absDeltaY and absDeltaP) is ranked to
% exclude the most extreme GC1 units from the regression analysis.
%
% Output struct (one sub-struct per area):
%   GC1delta.V1 / .V4 / .IT
%     .siteIdxLocal  [nG1 x 1]  local site index (1:nSitesArea)
%     .siteIdxOrig   [nG1 x 1]  original full-array site index
%     .absDeltaY     [nG1 x 1]  |mean(YT-YD)| in early window (normalised)
%     .absDeltaP     [nG1 x 1]  |mean(PT-PD)| in early window (normalised)
%     .comboDelta    [nG1 x 1]  mean(absDeltaY, absDeltaP)
%     .earlyWinMs    [1 x 2]    window used

repoRoot = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
addpath(repoRoot);
addpath(genpath(fullfile(repoRoot, 'analyses_figaro')));
addpath(genpath(fullfile(repoRoot, 'core')));
addpath(genpath(fullfile(repoRoot, 'utils')));

cfg          = config_figaro();
monkeySuffix = "F";
earlyWinMs   = [50 75];
smoothWins   = 3;

areaLabels   = {'V1', 'V4', 'IT'};
ggroupFiles  = { ...
    fullfile(cfg.resultsDir, 'grouped_alonggc_polygons_stim38_N8_d12_allvis_snr0p70_wdprime_F.mat'), ...
    fullfile(cfg.resultsDir, 'grouped_alonggc_polygons_V4_F_stim038_N8_d12_allvis_snr0p70_wdprime.mat'), ...
    fullfile(cfg.resultsDir, 'grouped_alonggc_polygons_IT_F_stim038_N8_d12_allvis_snr0p70_wdprime.mat')};
tallFiles    = { ...
    fullfile(cfg.matDir, 'Tall_V1_lines_F.mat'), ...
    fullfile(cfg.matDir, 'Tall_V4_lines_F.mat'), ...
    fullfile(cfg.matDir, 'Tall_IT_lines_F.mat')};
tallVarNames = {'Tall_V1', 'Tall_V4', 'Tall_IT'};

fprintf('Loading response data (d12)...\n');
R_full  = load_capsules_struct_exclusion_aware( ...
    fullfile(cfg.matDir, 'Resp_capsules_F_d12.mat'), monkeySuffix, 'cfg', cfg);
R3_full = load_capsules_struct_exclusion_aware( ...
    fullfile(cfg.matDir, 'SNR_capsules_F_d12.mat'),  monkeySuffix, 'cfg', cfg);

GC1delta = struct();

for aIdx = 1:numel(areaLabels)
    area = areaLabels{aIdx};
    fprintf('\n=== %s : computing GC1 T-D delta ===\n', area);

    Sg    = load(ggroupFiles{aIdx});  GGROUP = Sg.G;  CT = GGROUP.comboTable;
    St    = load(tallFiles{aIdx});    Tall = St.(tallVarNames{aIdx});
    nStim = numel(Tall);

    if strcmp(area, 'V1')
        nSitesArea = 512;
        siteRows   = (1:512).';
        RFrange    = [];
        R_resp     = R_full;
        R3         = R3_full;
    else
        RFrange    = St.RFrange(:);
        nSitesArea = numel(RFrange);
        siteRows   = (1:nSitesArea).';
        R_resp          = R_full;
        R_resp.meanAct  = R_full.meanAct(RFrange,:,:);
        R_resp.meanSqAct= R_full.meanSqAct(RFrange,:,:);
        if ismatrix(R_full.nTrials) && size(R_full.nTrials,1) >= max(RFrange)
            R_resp.nTrials = R_full.nTrials(RFrange,:);
        else
            R_resp.nTrials = R_full.nTrials;
        end
        R3          = R3_full;
        R3.meanAct  = R3_full.meanAct(RFrange,:,:);
        R3.meanSqAct= R3_full.meanSqAct(RFrange,:,:);
        if ismatrix(R3_full.nTrials) && size(R3_full.nTrials,1) >= max(RFrange)
            R3.nTrials = R3_full.nTrials(RFrange,:);
        else
            R3.nTrials = R3_full.nTrials;
        end
    end

    nBins    = size(R_resp.meanAct, 3);
    tCenters = mean(double(R_resp.timeWindows), 2);
    earlyMask = (tCenters >= earlyWinMs(1)) & (tCenters <= earlyWinMs(2));
    assert(any(earlyMask), 'No time bins in early window [%d %d] ms.', earlyWinMs(1), earlyWinMs(2));

    SNRnorm = compute_snr_per_color_sites(R3, Tall, siteRows, 'Verbose', false);
    bVec  = double(SNRnorm.muSpont(siteRows));
    muYE  = double(SNRnorm.muYellowEarly(siteRows));
    muYL  = double(SNRnorm.muYellowLate(siteRows));
    muPE  = double(SNRnorm.muPurpleEarly(siteRows));
    muPL  = double(SNRnorm.muPurpleLate(siteRows));
    scVec = max([muYE muYL muPE muPL], [], 2) - bVec(:);
    scVec(~isfinite(scVec) | scVec <= 0) = NaN;

    % Stimulus assignment masks  [nSitesArea x nStim]
    stimNums        = arrayfun(@(x) x.stimNum, Tall(:));
    [~, ordS]       = sort(stimNums(:));
    TallSorted      = Tall(ordS);
    isTarget = false(nSitesArea, nStim);
    isDistr  = false(nSitesArea, nStim);
    isY      = false(nSitesArea, nStim);
    isP      = false(nSitesArea, nStim);
    for st = 1:nStim
        Ts  = TallSorted(st).T;
        asg = string(Ts.assignment(siteRows));
        col = string(Ts.center_color(siteRows));
        isTarget(:,st) = (asg == "target");
        isDistr(:,st)  = (asg == "distractor");
        isY(:,st)      = contains(lower(col), 'yellow');
        isP(:,st)      = contains(lower(col), 'purple');
    end

    nBlocks   = floor(nStim / 8);
    nQuartets = nBlocks * 2;
    qMbr      = zeros(nQuartets, 4);
    for b = 0:(nBlocks-1)
        base = b*8;
        qMbr(2*b+1,:) = [base+1 base+2 base+5 base+6];
        qMbr(2*b+2,:) = [base+3 base+4 base+7 base+8];
    end

    % G1 combos only
    CT_g1 = CT(double(CT.groupIdx) == 1, :);
    nC    = height(CT_g1);
    matDeltaY = nan(nC, nBins);
    matDeltaP = nan(nC, nBins);

    for ci = 1:nC
        s = double(CT_g1.siteIdx(ci));
        q = double(CT_g1.quartetIdx(ci));
        if s < 1 || s > nSitesArea || q < 1 || q > nQuartets, continue; end
        b_ = bVec(s);  sc_ = scVec(s);
        if ~isfinite(b_) || ~isfinite(sc_) || sc_ <= 0, continue; end

        stimsQ = qMbr(q,:);
        resp   = squeeze(double(R_resp.meanAct(s, stimsQ, :)));
        if size(resp,2) ~= nBins, resp = resp.'; end
        rn = (resp - b_) ./ sc_;

        mYT = isY(s,stimsQ) & isTarget(s,stimsQ);
        mYD = isY(s,stimsQ) & isDistr(s,stimsQ);
        mPT = isP(s,stimsQ) & isTarget(s,stimsQ);
        mPD = isP(s,stimsQ) & isDistr(s,stimsQ);

        if any(mYT) && any(mYD)
            matDeltaY(ci,:) = smoothdata( ...
                mean(rn(mYT,:),1) - mean(rn(mYD,:),1), 'movmean', smoothWins);
        end
        if any(mPT) && any(mPD)
            matDeltaP(ci,:) = smoothdata( ...
                mean(rn(mPT,:),1) - mean(rn(mPD,:),1), 'movmean', smoothWins);
        end
    end

    % Per-site aggregation (absolute values in early window)
    allSitesG1 = sort(unique(double(CT_g1.siteIdx)));
    nSv        = numel(allSitesG1);
    svAbsDeltaY = nan(nSv, 1);
    svAbsDeltaP = nan(nSv, 1);

    for si = 1:nSv
        s      = allSitesG1(si);
        ciMask = (double(CT_g1.siteIdx) == s);
        tmp = matDeltaY(ciMask, earlyMask);
        svAbsDeltaY(si) = abs(mean(tmp(:), 'omitnan'));
        tmp = matDeltaP(ciMask, earlyMask);
        svAbsDeltaP(si) = abs(mean(tmp(:), 'omitnan'));
    end

    if isempty(RFrange)
        siteIdxOrig = allSitesG1;
    else
        siteIdxOrig = RFrange(allSitesG1);
    end

    GC1delta.(area).siteIdxLocal = allSitesG1;
    GC1delta.(area).siteIdxOrig  = siteIdxOrig;
    GC1delta.(area).absDeltaY    = svAbsDeltaY;
    GC1delta.(area).absDeltaP    = svAbsDeltaP;
    GC1delta.(area).comboDelta   = mean([svAbsDeltaY, svAbsDeltaP], 2, 'omitnan');
    GC1delta.(area).earlyWinMs   = earlyWinMs;

    fprintf('  %d G1 sites | mean comboDelta = %.4f\n', nSv, ...
        mean(GC1delta.(area).comboDelta, 'omitnan'));
end

saveFile = fullfile(cfg.resultsDir, 'GC1_TDdelta_F.mat');
save(saveFile, 'GC1delta');
fprintf('\nSaved: %s\n', saveFile);
