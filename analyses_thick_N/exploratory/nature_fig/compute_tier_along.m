function D = compute_tier_along(AREA, P)
% COMPUTE_TIER_ALONG  Back end for make_nature_figure.m.
%
% For one area, computes per object-width tier (thin / medium / thick):
%   * Attended vs distractor population responses (per-site means, SEM across
%     sites, paired t-test per time bin with Benjamini-Hochberg FDR).
%   * Attended - distractor modulation per distance-from-junction bin, the
%     sigmoid fit and its midpoint latency (same selection and fit as
%     plot_propagation_latency_along.m), plus a site-level bootstrap of the
%     latencies and of the latency-vs-distance slope.
%
% P fields: N_GC, MIN_ALONG_PX, SNR_THR, EXCLUDE_OVERLAP, FIT_TRANGE,
%           MIN_PAIRS, MIN_R2, pThresh, N_BOOT, SEED

if ~isfield(P, 'MONKEY'), P.MONKEY = 'N'; end
mk = upper(P.MONKEY);
switch mk
    case 'N', cfg = config_thick();
    case 'F', cfg = config_thick_F();
    otherwise, error('MONKEY must be ''N'' or ''F''.');
end
ppd = cfg.pixPerDeg;

if ~ismember(upper(AREA), {'V1', 'V4', 'IT'})
    error('AREA must be ''V1'', ''V4'', or ''IT''.');
end
Sgeo = load(fullfile(cfg.matDir, sprintf('Tall_%s_thick_%s.mat', upper(AREA), mk)));
Tall = Sgeo.(['Tall_' upper(AREA)]);
if strcmpi(AREA, 'V1')
    loadRows = cfg.chanV1(:);
else
    loadRows = Sgeo.RFrange(:);
end
ALLTAB   = Sgeo.ALLTAB;
siteRows = (1:numel(loadRows)).';
nSites   = numel(siteRows);
nStim    = numel(Tall);
fprintf('[%s %s] %d sites | %d stimuli\n', mk, AREA, nSites, nStim);

% Stimulus geometry for the schematic: median arm length and angle between arms
armLen = nan(nStim, 1);  armAng = nan(nStim, 1);
for k = 1:nStim
    g  = Sgeo.ALLCOORDS.(sprintf('stim_%d', k));
    s0 = double(g.s(:))';  tf = double(g.t_fig(:))';  tb = double(g.t_back(:))';
    armLen(k) = hypot(tf(1) - s0(1), tf(2) - s0(2));
    v1 = tf - s0;  v2 = tb - s0;
    armAng(k) = acosd(dot(v1, v2) / (norm(v1) * norm(v2)));
end

%% ---- Responses and SNR -----------------------------------------------------
R3 = subset_rows(load(fullfile(cfg.matDir, sprintf('SNR_capsules_%s_thick.mat', mk)), 'R'), loadRows);
SNR = compute_snr_per_color_sites(R3, Tall, siteRows, 'Verbose', false);

% P.RESP_SUFFIX = '_daybal' uses the day-balanced responses (make_daybal_resp.m)
if ~isfield(P, 'RESP_SUFFIX'), P.RESP_SUFFIX = ''; end
R_resp   = subset_rows(load(fullfile(cfg.matDir, sprintf('Resp_capsules_%s_thick%s.mat', mk, P.RESP_SUFFIX)), 'R'), loadRows);
nBins    = size(R_resp.meanAct, 3);
tC       = mean(R_resp.timeWindows, 2);

muSpont = double(SNR.muSpont(siteRows));
muTop   = max([double(SNR.muYellowEarly(siteRows)), double(SNR.muYellowLate(siteRows)), ...
               double(SNR.muPurpleEarly(siteRows)), double(SNR.muPurpleLate(siteRows))], [], 2);
sc      = muTop - muSpont;
% Optional P.NORM: 'peak' (default, above), 'z' (divide by the site's trial-to-trial
% SD, pooled over stimuli and -200..500 ms bins, so every site has unit noise), or
% 'raw' (normMUA - spontaneous, no per-site rescaling)
if ~isfield(P, 'NORM'), P.NORM = 'peak'; end
switch P.NORM
    case 'z'
        v  = double(R_resp.meanSqAct) - double(R_resp.meanAct).^2;
        v(v < 0) = NaN;
        inW = tC >= -200 & tC <= 500;
        sc = sqrt(mean(reshape(v(:, :, inW), size(v, 1), []), 2, 'omitnan'));
    case 'raw'
        sc = ones(size(muSpont));
end
sc(~isfinite(sc) | sc <= 0) = 1e-9;
R_norm  = (double(R_resp.meanAct) - muSpont) ./ sc;          % [site x stim x bin]
% Optional P.STIM_BASE: subtract each site x stimulus pre-stimulus mean (-100..0 ms)
if isfield(P, 'STIM_BASE') && P.STIM_BASE
    R_norm = R_norm - mean(R_norm(:, :, tC >= -100 & tC <= 0), 3, 'omitnan');
end

snrMat   = max([double(SNR.yellowEarly(siteRows)), double(SNR.yellowLate(siteRows)), ...
                double(SNR.purpleEarly(siteRows)), double(SNR.purpleLate(siteRows))], [], 2, 'omitnan');
siteMask = isfinite(snrMat) & (snrMat >= P.SNR_THR);

%% ---- Width tiers -----------------------------------------------------------
allWidths    = ALLTAB(1:nStim, 7);
uniqueWidths = sort(unique(allWidths(allWidths > 0)));
nWidths      = numel(uniqueWidths);
assert(mod(nWidths, 3) == 0, 'Expected widths divisible by 3, got %d.', nWidths);
nPerTier = nWidths / 3;
tierVec  = zeros(nStim, 1);
for wi = 1:nWidths
    tierVec(allWidths == uniqueWidths(wi)) = ceil(wi / nPerTier);
end
tierWidthPx = zeros(3, 2);
for t = 1:3
    w = uniqueWidths((t-1)*nPerTier + (1:nPerTier));
    tierWidthPx(t, :) = [w(1) w(end)];
end

%% ---- Distance from junction and assignment ----------------------------------
along_mat  = nan(nSites, nStim);
assign_mat = zeros(nSites, nStim, 'uint8');
for stim = 1:nStim
    T   = Tall(stim).T;
    asg = string(T.assignment(siteRows));
    isT = (asg == "target")     & siteMask;
    isD = (asg == "distractor") & siteMask;
    if P.EXCLUDE_OVERLAP && ismember('overlap', T.Properties.VariableNames)
        ov  = T.overlap(siteRows) ~= 0;
        isT = isT & ~ov;
        isD = isD & ~ov;
    end
    an = double(T.along(siteRows));
    an(~isfinite(an) | an < P.MIN_ALONG_PX) = NaN;
    along_mat(isT, stim) = an(isT);
    along_mat(isD, stim) = an(isD);
    assign_mat(isT, stim) = 1;
    assign_mat(isD, stim) = 2;
end

% Optional (P.RF_MARGIN_DEG > 0): RF-overlap inclusion. A site is on an arm when
% its RF centre lies within width/2 + margin of the arm's axis segment (thin
% capsules are narrower than V1 RFs, so a centre-inside rule misses RFs that
% clearly cover them). It must still be >= MIN_GAP_PX from the other arm's edge.
% Assignment and along are recomputed from geometry; TallUse carries them to the
% site test.
TallUse = Tall;
useMargin = isfield(P, 'RF_MARGIN_DEG') && P.RF_MARGIN_DEG > 0;
if useMargin
    mPx = P.RF_MARGIN_DEG * ppd;  gapPx = 0;
    if isfield(P, 'MIN_GAP_PX'), gapPx = P.MIN_GAP_PX; end
    along_mat(:) = NaN;  assign_mat(:) = 0;
    for stim = 1:nStim
        T = Tall(stim).T;  xy = [double(T.x_px(siteRows)), double(T.y_px(siteRows))];
        g = Sgeo.ALLCOORDS.(sprintf('stim_%d', stim));
        s0 = [g.s(1) + 512, 384 - g.s(2)];  tf = [g.t_fig(1) + 512, 384 - g.t_fig(2)];  tb = [g.t_back(1) + 512, 384 - g.t_back(2)];
        w = double(allWidths(stim));
        [dF, aF] = seg_dist_xy(xy, s0, tf);  [dB, aB] = seg_dist_xy(xy, s0, tb);
        okSite = siteMask & all(isfinite(xy), 2);
        isT = okSite & dF <= w/2 + mPx & (dB - w/2) >= gapPx & aF >= P.MIN_ALONG_PX;
        isD = okSite & dB <= w/2 + mPx & (dF - w/2) >= gapPx & aB >= P.MIN_ALONG_PX;
        along_mat(isT, stim) = aF(isT);  along_mat(isD, stim) = aB(isD);
        assign_mat(isT, stim) = 1;  assign_mat(isD, stim) = 2;
        asg = repmat("background", height(T), 1);
        asg(siteRows(isT)) = "target";  asg(siteRows(isD)) = "distractor";
        TallUse(stim).T.assignment = asg;
        TallUse(stim).T.overlap = false(height(T), 1);
    end
    fprintf('[%s] RF-overlap inclusion (margin %.2f deg, gap %.0f px): %d pairs\n', AREA, ...
        P.RF_MARGIN_DEG, gapPx, nnz(assign_mat > 0));
end

% Optional: drop pairs whose RF centre lies within MIN_GAP_PX of the other arm
% (RF would sample both objects). Distance from the rendered arm masks.
if ~useMargin && isfield(P, 'MIN_GAP_PX') && P.MIN_GAP_PX > 0
    gap = arm_gap_px(AREA, mk, Tall, siteRows, Sgeo.ALLCOORDS, ALLTAB, cfg.resultsDir);
    tooClose = assign_mat > 0 & ~(gap >= P.MIN_GAP_PX);
    along_mat(tooClose)  = NaN;
    assign_mat(tooClose) = 0;
    fprintf('[%s] gap >= %.0f px: dropped %d of %d pairs\n', AREA, P.MIN_GAP_PX, ...
        nnz(tooClose), nnz(tooClose) + nnz(assign_mat > 0));
end

% Optional (P.ARRAY_ONLY): a site contributes only on the stimuli of the family
% built for its own array (V1: the ALLMAT col-2 label; V4 / IT: the labelled
% array if it belongs to that area, otherwise the array of that area whose
% median RF lies nearest the family midpoint, within 1 deg). Arrays are pooled.
famArr = nan(1, nStim);  siteArr = ceil(loadRows(siteRows) / 64);
if isfield(P, 'ARRAY_ONLY') && P.ARRAY_ONLY
    famArr = family_arrays(AREA, cfg, Sgeo.ALLCOORDS, nStim, ppd);
    keepPair = siteArr(:) == famArr(:)';
    drop = assign_mat > 0 & ~keepPair;
    along_mat(drop)  = NaN;
    assign_mat(drop) = 0;
    fprintf('[%s] array-only: kept %d of %d pairs (%d arrays)\n', AREA, nnz(assign_mat > 0), ...
        nnz(assign_mat > 0) + nnz(drop), numel(unique(famArr(isfinite(famArr)))));
end

% Optional: keep only RFs within one distance window [lo hi] (deg) from the
% junction, so widths are compared at the same RF location (Picture1 style)
if isfield(P, 'ALONG_WIN_DEG') && ~isempty(P.ALONG_WIN_DEG)
    win = P.ALONG_WIN_DEG * ppd;
    outWin = assign_mat > 0 & ~(along_mat >= win(1) & along_mat <= win(2));
    along_mat(outWin)  = NaN;
    assign_mat(outWin) = 0;
    fprintf('[%s] distance window %.1f-%.1f deg: kept %d pairs\n', AREA, ...
        P.ALONG_WIN_DEG(1), P.ALONG_WIN_DEG(2), nnz(assign_mat > 0));
end

validAlong   = along_mat(isfinite(along_mat));
if isempty(validAlong), validAlong = [0; 1]; end        % no pairs left (e.g. array-only with no RF on the arms)
gcEdges      = quantile(validAlong, linspace(0, 1, P.N_GC + 1));
gcEdges(end) = gcEdges(end) * 1.001;
binOf        = discretize(along_mat, gcEdges);

opts3 = struct('v1Sites', siteRows, 'timeIdx', 3, 'excludeOverlap', P.EXCLUDE_OVERLAP, ...
               'verbose', false, 'epsDen', 1e-6);
% Site selection for the latency analysis (300-500 ms Welch test of T vs D,
% colour-balanced, pooled over widths). Array-only: each array's sites are
% tested on that array's stimuli only.
% Optional (P.SEL_BASE): the site test runs on the 300-500 ms window corrected per site x
% stimulus for the pre-stimulus mean (-100..0 ms), so a pre-stimulus A > D offset cannot
% make a site pass. E[(X-b)^2] = E[X^2] - 2bE[X] + b^2 keeps the trial-level variance.
if isfield(P, 'SEL_BASE') && P.SEL_BASE
    bPre = mean(double(R_resp.meanAct(:, :, tC >= -100 & tC <= 0)), 3);
    m3 = double(R3.meanAct(:, :, 3));  q3 = double(R3.meanSqAct(:, :, 3));
    R3.meanAct = double(R3.meanAct);  R3.meanSqAct = double(R3.meanSqAct);
    R3.meanSqAct(:, :, 3) = q3 - 2 * bPre .* m3 + bPre.^2;
    R3.meanAct(:, :, 3)   = m3 - bPre;
end
if any(isfinite(famArr))
    pTD = ones(nSites, 1);  tTD = zeros(nSites, 1);
    for a = unique(famArr(isfinite(famArr)))
        o3 = opts3;  o3.stimMask = reshape(famArr == a, 1, []);
        O = attention_modulation_V1_3bin(R3, TallUse, SNR, o3);
        ss = siteArr(:) == a;
        pTD(ss) = O.pValueTD(ss);  tTD(ss) = O.tStatTD(ss);
    end
else
    OUT3 = attention_modulation_V1_3bin(R3, TallUse, SNR, opts3);
    pTD = OUT3.pValueTD(:);  tTD = OUT3.tStatTD(:);
end
switch P.SITE_SEL
    case 'all'                                   % every SNR-passing site
        sigSite = true(nSites, 1);
    case 'sig'
        if P.ONE_SIDED                           % attended > distractor only
            p1 = pTD / 2;
            p1(~(tTD > 0)) = 1;
            sigSite = p1 < P.pThresh;
        else
            sigSite = pTD < P.pThresh;
        end
    otherwise
        error('Unknown SITE_SEL %s', P.SITE_SEL);
end
sigSite = sigSite & siteMask;
% Optional (P.WITHIN_SITE): latency analysis only on sites that contribute
% attended and distractor pairs at all three widths, so width differences are
% within-site (the site bootstrap keeps widths paired).
inAll = true(nSites, 1);
if isfield(P, 'WITHIN_SITE') && P.WITHIN_SITE
    for t = 1:3
        inT = false(nSites, nStim);  inT(:, tierVec == t) = true;
        inAll = inAll & any(inT & assign_mat == 1, 2) & any(inT & assign_mat == 2, 2);
    end
    fprintf('[%s] within-site: %d of %d modulated sites contribute at all three widths\n', ...
        AREA, nnz(sigSite & inAll), nnz(sigSite));
    sigSite = sigSite & inAll;
end
% Optional (P.FALLBACK_ALL): an area with fewer than MIN_SITES individually
% modulated sites uses all visually responsive sites instead (as the response
% panels do); flagged in D.fallbackAll and marked in the figure.
fallbackAll = false;
if isfield(P, 'FALLBACK_ALL') && P.FALLBACK_ALL && nnz(sigSite) < P.MIN_SITES
    sigSite = siteMask & inAll;
    fallbackAll = true;
    fprintf('[%s] fewer than %d modulated sites: using all %d responsive sites\n', AREA, P.MIN_SITES, nnz(sigSite));
end

%% ---- (1) Responses pooled over distance: per-site means, all SNR sites -------
% Significance bars: one-sided (attended > distractor) cluster-based sign-flip
% permutation test across sites on the per-site difference, 0-500 ms.
resp = struct();
if P.DO_RESP
    rng(P.SEED + 7);
    for t = 1:3
        inTier = false(nSites, nStim);
        inTier(:, tierVec == t) = true;
        base = inTier & isfinite(along_mat);
        % Optional (P.RESP_SEL = 'sig'): response panels use the attention-modulated
        % sites (selection pooled over widths) instead of all responsive sites
        if isfield(P, 'RESP_SEL') && strcmp(P.RESP_SEL, 'sig'), base = base & sigSite; end
        siteT = site_means(R_norm, base & assign_mat == 1);
        siteD = site_means(R_norm, base & assign_mat == 2);
        paired = all(isfinite(siteT), 2) & all(isfinite(siteD), 2);
        dT = siteT(paired, :);  dD = siteD(paired, :);
        n  = nnz(paired);
        resp(t).muT   = mean(dT, 1)';
        resp(t).muD   = mean(dD, 1)';
        resp(t).semT  = std(dT, 0, 1)' / sqrt(n);
        resp(t).semD  = std(dD, 0, 1)' / sqrt(n);
        resp(t).nSite = n;
        resp(t).siteTD = dT - dD;                    % per-site A - D traces [site x bin]
        resp(t).siteIdx = find(paired);              % site rows behind siteTD
        resp(t).nPair = nnz(base & assign_mat > 0 & paired);
        postMask = tC > 0;
        [sigPost, clus] = cluster_perm_onesided(dT(:, postMask) - dD(:, postMask), P);
        sig = false(nBins, 1);
        sig(postMask) = sigPost;
        resp(t).sigBin   = sig;
        tPost = tC(postMask);
        resp(t).clusters = [tPost(clus(:,1)), tPost(clus(:,2)), clus(:,3)];  % [start end (ms, bin centres) P]
        fprintf('[%s] tier %d: n = %d sites, significant A > D from %s ms\n', AREA, t, n, ...
            mat2str(tC(find(sig, 1))));
    end
end

%% ---- (2) Modulation per distance bin (sites with significant T-D) ----------
siteSum = cell(3, P.N_GC, 2);
siteCnt = cell(3, P.N_GC, 2);
alongMeanPx = nan(3, P.N_GC);
nPairs  = zeros(3, P.N_GC, 2);
nSitesG = zeros(3, P.N_GC);
for t = 1:3
    inTier = false(nSites, nStim);
    inTier(:, tierVec == t) = true;
    for g = 1:P.N_GC
        inBin = inTier & binOf == g & sigSite;
        for a = 1:2
            m = inBin & assign_mat == a;
            [siteSum{t,g,a}, siteCnt{t,g,a}] = site_sums(R_norm, m);
            nPairs(t,g,a) = sum(siteCnt{t,g,a});
        end
        mAll = inBin & assign_mat > 0;
        alongMeanPx(t,g) = mean(along_mat(mAll), 'omitnan');
        nSitesG(t,g)     = nnz(any(mAll, 2));
    end
end

% Pooled over distance bins (one latency per tier)
siteSumP = cell(3, 1, 2);  siteCntP = cell(3, 1, 2);  nPairsP = zeros(3, 1, 2);
for t = 1:3
    for a = 1:2
        siteSumP{t,1,a} = 0;  siteCntP{t,1,a} = 0;
        for g = 1:P.N_GC
            siteSumP{t,1,a} = siteSumP{t,1,a} + siteSum{t,g,a};
            siteCntP{t,1,a} = siteCntP{t,1,a} + siteCnt{t,g,a};
        end
        nPairsP(t,1,a) = sum(siteCntP{t,1,a});
    end
end

fitOpts = optimset('Display','off', 'TolFun',1e-10, 'TolX',1e-10, 'MaxFunEvals',4000);
w1 = ones(1, nSites);
[lat,  r2,  prm,  delta]  = fit_all(w1, siteSum,  siteCnt,  nPairs,  tC, P, fitOpts);
[latP, r2P, prmP, deltaP] = fit_all(w1, siteSumP, siteCntP, nPairsP, tC, P, fitOpts);
xDeg  = alongMeanPx / ppd;
slope = line_slopes(xDeg, lat);

% ---- Bootstrap over sites (same resample for all tiers and bins) -------------
rng(P.SEED);
latB   = nan(P.N_BOOT, 3, P.N_GC);
latPB  = nan(P.N_BOOT, 3);
slopeB = nan(P.N_BOOT, 3);
for b = 1:P.N_BOOT
    wb = accumarray(randi(nSites, nSites, 1), 1, [nSites 1])';
    lb = fit_all(wb, siteSum, siteCnt, nPairs, tC, P, fitOpts);
    latB(b, :, :) = lb;
    slopeB(b, :)  = line_slopes(xDeg, lb);
    latPB(b, :)   = fit_all(wb, siteSumP, siteCntP, nPairsP, tC, P, fitOpts)';
end
% Too few modulated sites for a site bootstrap: report no latencies at all
if ~isfield(P, 'MIN_SITES'), P.MIN_SITES = 0; end
tooFewSites = nnz(sigSite) < P.MIN_SITES;
if tooFewSites
    latB(:) = NaN;  latPB(:) = NaN;
end

% A bin is reliable when >= MIN_BOOT_OK of the bootstrap fits succeed;
% unreliable bins get no latency and are left out of the slope fits.
okBoot   = squeeze(mean(isfinite(latB), 1));            % [tier x bin]
if ~isfield(P, 'MIN_BOOT_OK'), P.MIN_BOOT_OK = 0; end
reliable = okBoot >= P.MIN_BOOT_OK;
lat(~reliable) = NaN;
[tU, gU] = find(~reliable);
for k = 1:numel(tU), prm(tU(k), gU(k), :) = NaN; end
for b = 1:P.N_BOOT
    lb = reshape(latB(b, :, :), size(lat));   % keep [tier x bin] even for 1 bin
    lb(~reliable) = NaN;
    latB(b, :, :) = lb;
    slopeB(b, :)  = line_slopes(xDeg, lb);
end
slope = line_slopes(xDeg, lat);
% Same reliability rule for the latencies pooled over distance
reliableP = mean(isfinite(latPB), 1)' >= P.MIN_BOOT_OK;
latP(~reliableP) = NaN;
latPB(:, ~reliableP) = NaN;
prmP(~reliableP, :, :) = NaN;
% Latencies on the upper fit bound (modulation not reached within the window)
% are censored: reported as > FIT_TRANGE(2), not as estimates.
latCensored = isfinite(latP) & latP >= P.FIT_TRANGE(2) - 5;
latP(latCensored) = NaN;
latPB(:, latCensored) = NaN;
latCI   = prctile(latB,   [2.5 97.5], 1);     % [2 x tier x bin]
latPCI  = prctile(latPB,  [2.5 97.5], 1);     % [2 x tier]
slopeCI = prctile(slopeB, [2.5 97.5], 1);     % [2 x tier]
pSlopeThinThick = boot_p(slopeB(:,1) - slopeB(:,3));
% paired latency differences (same site resample for all widths)
latDiff = struct();
dd = {latPB(:,1) - latPB(:,3), latPB(:,1) - latPB(:,2), latPB(:,2) - latPB(:,3)};
nmD = {'thinThick', 'thinMedium', 'mediumThick'};
ptD = [latP(1) - latP(3), latP(1) - latP(2), latP(2) - latP(3)];
for k = 1:3
    v = dd{k};  v = v(isfinite(v));
    if isempty(v), ci = [NaN NaN]; else, ci = prctile(v, [2.5 97.5]); end
    latDiff.(nmD{k}) = [ptD(k), ci];
end
pLat = struct('thinThick',  boot_p(latPB(:,1) - latPB(:,3)), ...
              'thinMedium', boot_p(latPB(:,1) - latPB(:,2)), ...
              'mediumThick',boot_p(latPB(:,2) - latPB(:,3)));

fprintf('[%s] latency per bin (ms):\n', AREA);
disp(round(lat));
fprintf('[%s] pooled latency: %s  CI lo %s hi %s | P thin-thick %.4f thin-med %.4f med-thick %.4f\n', AREA, ...
    mat2str(round(latP')), mat2str(round(latPCI(1,:))), mat2str(round(latPCI(2,:))), ...
    pLat.thinThick, pLat.thinMedium, pLat.mediumThick);
fprintf('[%s] slope ms/deg: %s  CI lo %s hi %s | P(thin vs thick)=%.3f\n', AREA, ...
    mat2str(slope', 3), mat2str(slopeCI(1,:), 3), mat2str(slopeCI(2,:), 3), pSlopeThinThick);

%% ---- Pack -------------------------------------------------------------------
D = struct();
D.area        = AREA;
D.monkey      = mk;
D.armLenDeg   = median(armLen) / ppd;
D.armAngleDeg = median(armAng);
D.tierWidthPxMid = mean(tierWidthPx, 2);
D.tC          = tC;
D.ppd         = ppd;
D.tierWidthPx = tierWidthPx;
D.tierWidthDeg = tierWidthPx / ppd;
D.gcEdgesPx   = gcEdges;
D.gcEdgesDeg  = gcEdges / ppd;
D.resp        = resp;
D.nSitesSNR   = nnz(siteMask);
D.nSitesSig   = nnz(sigSite & siteMask);
D.nSitesTotal = nSites;
D.delta       = delta;          % [tier x bin x time], baseline-subtracted T-D
D.lat         = lat;            % sigmoid midpoint (ms), NaN if fit rejected
D.r2          = r2;
D.prm         = prm;            % [tier x bin x 3] = [A t0 tau]
D.latCI       = latCI;
D.latB        = latB;
D.xDeg        = xDeg;           % mean distance from junction of pairs in bin
D.slope       = slope;          % ms per deg
D.slopeB      = slopeB;
D.slopeCI     = slopeCI;
D.pSlopeThinThick = pSlopeThinThick;
D.pSlopeZero  = [boot_p(slopeB(:,1)); boot_p(slopeB(:,2)); boot_p(slopeB(:,3))];
D.failFrac    = 1 - okBoot;                      % [tier x bin] bootstrap fits rejected
D.reliable    = reliable;
D.tooFewSites = tooFewSites;
% distance distribution of the latency pairs per width (deg): median and IQR
D.alongTierDeg = nan(3, 3);
for t = 1:3
    inTier = false(nSites, nStim);
    inTier(:, tierVec == t) = true;
    v = along_mat(inTier & sigSite & assign_mat > 0) / ppd;
    if ~isempty(v), D.alongTierDeg(t, :) = prctile(v, [25 50 75]); end
end
% Distance from the cue per pair in three units: degrees, object widths
% (along / stimulus width, i.e. growth-cone units) and fraction of arm length.
% 'lat' = pairs behind the latencies (modulated sites); 'resp' = pairs behind
% the response panels (all responsive sites).
Wmat = repmat(double(allWidths(:))', nSites, 1);
Lmat = repmat(armLen(:)', nSites, 1);
D.alongTierGC   = nan(3, 3);
D.alongTierFrac = nan(3, 3);
D.pairs = struct('lat', struct('deg', {cell(3,1)}, 'gc', {cell(3,1)}, 'frac', {cell(3,1)}), ...
                 'resp', struct('deg', {cell(3,1)}, 'gc', {cell(3,1)}, 'frac', {cell(3,1)}));
for t = 1:3
    inTier = false(nSites, nStim);
    inTier(:, tierVec == t) = true;
    sets = {inTier & sigSite & assign_mat > 0, inTier & isfinite(along_mat) & assign_mat > 0};
    nm   = {'lat', 'resp'};
    for k = 1:2
        m = sets{k};
        D.pairs.(nm{k}).deg{t}  = along_mat(m) / ppd;
        D.pairs.(nm{k}).gc{t}   = along_mat(m) ./ Wmat(m);
        D.pairs.(nm{k}).frac{t} = along_mat(m) ./ Lmat(m);
    end
    if ~isempty(D.pairs.lat.gc{t})
        D.alongTierGC(t, :)   = prctile(D.pairs.lat.gc{t},   [25 50 75]);
        D.alongTierFrac(t, :) = prctile(D.pairs.lat.frac{t}, [25 50 75]);
    end
end
D.stimWidthPx = double(allWidths(:));
D.armLenPx    = armLen(:);
D.tierVec     = tierVec;
D.failFracP   = mean(isnan(latPB), 1)';          % [tier x 1]
D.siteSel     = sigSite;
pOneS = pTD / 2;  pOneS(~(tTD > 0)) = 1;  pOneS(~siteMask) = NaN;
D.pOne        = pOneS;                    % one-sided (A > D) site P, pooled widths
D.inAll       = inAll;
D.latP        = latP;           % [tier x 1] pooled over distance bins
D.r2P         = r2P;
D.prmP        = prmP;
D.deltaP      = deltaP;         % [tier x 1 x time]
D.latPB       = latPB;
D.latPCI      = latPCI;
D.pLat        = pLat;
D.latDiff     = latDiff;
D.latCensored = latCensored;
D.fallbackAll = fallbackAll;  % [tier x 1] latency at the fit bound (> window)      % [estimate lo hi] ms: thinThick, thinMedium, mediumThick
D.nPairsP     = nPairsP;
D.nPairs      = nPairs;
D.nSitesBin   = nSitesG;
D.P           = P;
end

% =============================================================================
function R = subset_rows(S, rows)
R = S.R;
R.meanAct   = R.meanAct(rows, :, :);
R.meanSqAct = R.meanSqAct(rows, :, :);
if ismatrix(R.nTrials) && size(R.nTrials, 1) >= max(rows)
    R.nTrials = R.nTrials(rows, :);
end
end

function M = site_means(Rn, mask)
% Per-site mean trace over the stimuli in mask; NaN rows for sites without any.
[nS, ~, nB] = size(Rn);
M = nan(nS, nB);
for s = find(any(mask, 2))'
    M(s, :) = mean(reshape(Rn(s, mask(s, :), :), nnz(mask(s, :)), nB), 1, 'omitnan');
end
end

function [S, C] = site_sums(Rn, mask)
% Per-site summed trace and pair count (pair-weighted means recombine exactly).
[nS, ~, nB] = size(Rn);
S = zeros(nS, nB);
C = sum(mask, 2);
for s = find(C > 0)'
    S(s, :) = reshape(sum(Rn(s, mask(s, :), :), 2, 'omitnan'), 1, nB);
end
end

function [lat, r2, prm, delta] = fit_all(w, siteSum, siteCnt, nPairs, tC, P, fitOpts)
% Pair-weighted mean T and D traces (sites weighted by w), sigmoid fit of T-D.
nT = size(siteSum, 1); nG = size(siteSum, 2); nB = numel(tC);
lat = nan(nT, nG); r2 = nan(nT, nG); prm = nan(nT, nG, 3); delta = nan(nT, nG, nB);
sigmoidFun = @(p, t) p(1) ./ (1 + exp(-(t - p(2)) / p(3)));
baseMask = tC >= -200 & tC <= 0;
fitMask  = tC >= P.FIT_TRANGE(1) & tC <= P.FIT_TRANGE(2);
tFit     = tC(fitMask);
lb = [0, P.FIT_TRANGE(1),   5];
ub = [3, P.FIT_TRANGE(2), 200];
for t = 1:nT
    for g = 1:nG
        if nPairs(t,g,1) + nPairs(t,g,2) < P.MIN_PAIRS, continue; end
        cT = w * siteCnt{t,g,1};  cD = w * siteCnt{t,g,2};
        if cT == 0 || cD == 0, continue; end
        trD = ((w * siteSum{t,g,1}) / cT - (w * siteSum{t,g,2}) / cD)';
        bl  = mean(trD(baseMask), 'omitnan');
        if isfinite(bl), trD = trD - bl; end
        if isfield(P, 'FIT_SMOOTH') && P.FIT_SMOOTH > 1
            trD = movmean(trD, P.FIT_SMOOTH, 'omitnan');   % for noisy data
        end
        delta(t,g,:) = trD;
        yFit = trD(fitMask);
        if sum(isfinite(yFit)) < 6, continue; end
        ampEst = max(max(yFit, [], 'omitnan'), 0.01);
        k = find(yFit > 0.5 * ampEst, 1, 'first');
        if isempty(k), t0Est = mean(P.FIT_TRANGE); else, t0Est = tFit(k); end
        try
            [pFit, ssRes] = lsqcurvefit(sigmoidFun, [ampEst, t0Est, 30], tFit, yFit, lb, ub, fitOpts);
            ssTot = sum((yFit - mean(yFit, 'omitnan')).^2, 'omitnan');
            rr = 1 - ssRes / max(ssTot, 1e-12);
            if rr >= P.MIN_R2 && pFit(1) > 0
                lat(t,g) = pFit(2);  r2(t,g) = rr;  prm(t,g,:) = pFit;
            end
        catch
        end
    end
end
end

function s = line_slopes(x, lat)
% Least-squares slope of latency on distance per tier (needs >= 2 bins).
s = nan(size(lat, 1), 1);
for t = 1:size(lat, 1)
    ok = isfinite(lat(t,:)) & isfinite(x(t,:));
    if nnz(ok) >= 2
        p = polyfit(x(t,ok), lat(t,ok), 1);
        s(t) = p(1);
    end
end
end

function gap = arm_gap_px(AREA, mk, Tall, siteRows, ALLCOORDS, ALLTAB, cacheDir)
% gap(s, stim): distance (px) from the RF centre to the nearest pixel of the
% OTHER arm (distractor arm for target RFs and vice versa); NaN otherwise.
cacheFile = fullfile(cacheDir, sprintf('arm_gap_%s_thick_%s.mat', AREA, mk));
nS = numel(siteRows); nStim = numel(Tall);
if exist(cacheFile, 'file')
    C = load(cacheFile, 'gap');
    if isequal(size(C.gap), [nS nStim]), gap = C.gap; return; end
end
gap = nan(nS, nStim);
for stim = 1:nStim
    [~, masks, meta] = render_stim_with_masks2(ALLCOORDS, ALLTAB, stim);
    W = meta.imageSize(1); H = meta.imageSize(2);
    dToFig  = bwdist(masks.figArm);
    dToBack = bwdist(masks.backArm);
    T   = Tall(stim).T;
    x   = round(T.x_px(siteRows));  y = round(T.y_px(siteRows));
    ok  = x >= 1 & x <= W & y >= 1 & y <= H;
    asg = string(T.assignment(siteRows));
    idx = nan(nS, 1);
    idx(ok) = sub2ind([H W], y(ok), x(ok));
    isT = ok & asg == "target";  isD = ok & asg == "distractor";
    gap(isT, stim) = dToBack(idx(isT));
    gap(isD, stim) = dToFig(idx(isD));
end
save(cacheFile, 'gap');
end

function [d, a] = seg_dist_xy(xy, p1, p2)
% Distance of points to the segment p1-p2 and their projection along it (px from p1).
u = (p2 - p1) / norm(p2 - p1);  L = norm(p2 - p1);
v = xy - p1;  a = v * u';  pp = abs(v(:,1) * u(2) - v(:,2) * u(1));
d = pp;  b = a < 0;  e = a > L;
d(b) = hypot(a(b), pp(b));  d(e) = hypot(a(e) - L, pp(e));
end

function famArr = family_arrays(AREA, cfg, ALLCOORDS, nStim, ppd)
% Array (64-channel block) each stimulus's family was built for, in this area.
m2 = matfile(fullfile(cfg.monkeyDir, cfg.trialsFile));  A = m2.ALLMAT;
rf = load(cfg.rfFile, 'all_centrex', 'all_centrey');
x = rf.all_centrex(:);  y = rf.all_centrey(:);  arrOf = ceil((1:numel(x))' / 64);
switch upper(AREA)
    case 'V1', ch = cfg.chanV1;
    case 'V4', ch = cfg.chanV4;
    otherwise, ch = cfg.chanIT;
end
arrs = unique(arrOf(ch))';
lab = nan(1, nStim);  mid = nan(nStim, 2);
for k = 1:nStim
    r = find(A(:, 1) == k, 1);
    if isempty(r), continue; end
    lab(k) = A(r, 2);
    g = ALLCOORDS.(sprintf('stim_%d', k));
    % shared capsule = the back arm when col 4 == 1, the target (fig) arm when col 4 == 2
    if A(r, 4) == 1, other = double(g.t_back(:)'); else, other = double(g.t_fig(:)'); end
    mid(k, :) = (double(g.s(:)') + other) / 2;                    % shared-capsule midpoint
end
famArr = nan(1, nStim);
for f = unique(lab(isfinite(lab)))
    ks = find(lab == f);  m = mean(mid(ks, :), 1);
    if any(arrs == f)
        a = f;
    elseif ~strcmpi(AREA, 'V1')
        dm = arrayfun(@(q) hypot(median(x(arrOf == q), 'omitnan') - m(1), median(y(arrOf == q), 'omitnan') - m(2)) / ppd, arrs);
        [dmin, kk] = min(dm);
        if dmin > 1, continue; end
        a = arrs(kk);
    else
        continue;
    end
    famArr(ks) = a;
end
end

function p = boot_p(d)
% Two-sided bootstrap P that the difference d is zero.
d = d(isfinite(d));
if isempty(d), p = NaN; return; end
p = min(1, 2 * min(mean(d <= 0), mean(d >= 0)));
p = max(p, 1 / numel(d));      % resolution limit of the bootstrap
end

function [sig, clusOut] = cluster_perm_onesided(d, P)
% d: [nSites x nBins] attended - distractor per site (consecutive time bins).
% Cluster-forming threshold: one-sided t > tinv(1 - P.CLUSTER_P, n-1).
% Cluster statistic: summed t (mass). Null: random sign flips per site,
% maximum cluster mass per permutation. A cluster is kept when its
% permutation P < P.CLUSTER_ALPHA, it lasts >= P.MIN_CLUSTER_BINS bins and its
% peak mean difference is >= P.MIN_EFFECT (normalized response units).
[n, nB] = size(d);
tcrit = tinv(1 - P.CLUSTER_P, n - 1);
tObs  = tstat(d);
[cl, mass] = clusters_of(tObs, tcrit);
maxNull = zeros(P.N_PERM, 1);
for k = 1:P.N_PERM
    s = sign(rand(n, 1) - 0.5);
    [~, mNull] = clusters_of(tstat(d .* s), tcrit);
    if ~isempty(mNull), maxNull(k) = max(mNull); end
end
sig = false(1, nB);
mu  = mean(d, 1);
clusOut = zeros(0, 3);
for c = 1:size(cl, 1)
    idx = cl(c, 1):cl(c, 2);
    pc  = (1 + sum(maxNull >= mass(c))) / (1 + P.N_PERM);
    clusOut(end+1, :) = [cl(c, 1), cl(c, 2), pc]; %#ok<AGROW>
    if pc < P.CLUSTER_ALPHA && numel(idx) >= P.MIN_CLUSTER_BINS && max(mu(idx)) >= P.MIN_EFFECT
        sig(idx) = true;
    end
end
end

function t = tstat(d)
n = size(d, 1);
t = mean(d, 1) ./ (std(d, 0, 1) / sqrt(n));
end

function [cl, mass] = clusters_of(t, tcrit)
above = [false, t > tcrit, false];
dd = diff(above);
st = find(dd == 1);  en = find(dd == -1) - 1;
cl = [st(:), en(:)];
mass = zeros(numel(st), 1);
for k = 1:numel(st), mass(k) = sum(t(st(k):en(k))); end
end

function h = fdr_bh(p, q)
% Benjamini-Hochberg: logical vector of discoveries at FDR q.
p = p(:);
[ps, ord] = sort(p);
m = numel(p);
k = find(ps <= (1:m)' / m * q, 1, 'last');
h = false(m, 1);
if ~isempty(k), h(ord(1:k)) = true; end
end
