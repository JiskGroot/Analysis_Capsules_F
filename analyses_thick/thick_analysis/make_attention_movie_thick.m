function make_attention_movie_thick(Tall, ALLCOORDS, ALLTAB, exStim, R, SNRnorm, siteRange, stimMask, outFile, varargin)
%MAKE_ATTENTION_MOVIE_THICK  Attention-effect (T-D) movie for one thickness group.
%
%  Follows the same pipeline as the standard V4/IT attention movies:
%   1. Stream-aware GC projection: each site appears at the TARGET arm
%      position (stream 1) AND at the DISTRACTOR arm position (stream 2),
%      both carrying the same T-D value.
%   2. KNN smoothing within each stream (smooth_post_affine_bin_knn).
%   3. Hot colour scale (gray→red→yellow→white) with hard alpha cutoff.
%   4. Pre-stim calibrated threshold: threshold = preStimPercentile of
%      |T-D| values in pre-stimulus bins.
%
%  Tall         struct [nStim x 1] from build_all_stim_tables
%  ALLCOORDS    stimulus geometry struct
%  ALLTAB       [nStim x 8] — col 7 widthPx
%  exStim       example stimulus (demo frame + background image)
%  R            struct: meanAct [1024 x nStim x nBins], timeWindows [nBins x 2]
%  SNRnorm      struct: muSpont, muYellowEarly/Late, muPurpleEarly/Late
%  siteRange    SNR-selected channels to include (e.g. snrSites for one area)
%  stimMask     [nStim x 1] logical — stimuli belonging to this thickness group
%  outFile      output .mp4 path
%
%  Optional name/value:
%   'K'                  (100)   KNN neighbours for smoothing
%   'alpha'              (0.30)  constant opacity for dots above threshold
%   'markerSize'         (8)
%   'bgColor'            ([0.5 0.5 0.5])
%   'cLow'               ([0.5 0.5 0.5])   colour at/below threshold
%   'cHigh'              ([0.85 0.05 0.05]) colour at threshold (red)
%   'hotScale'           (true)  gray→red→yellow→white above threshold
%   'colorHotMaxFactor'  (8.0)   how many times threshold = full white
%   'hardAlphaCutoff'    (true)  binary alpha: 0 below thr, alpha above
%   'preStimPercentile'  (95)    percentile of KNN-smoothed pre-stim |delta| for threshold
%   'frameRate'          (10)

p = inputParser;
p.addParameter('K',                 100);
p.addParameter('alpha',             0.30);
p.addParameter('markerSize',        8);
p.addParameter('bgColor',          [0.5 0.5 0.5]);
p.addParameter('cLow',             [0.5 0.5 0.5]);
p.addParameter('cHigh',            [0.85 0.05 0.05]);
p.addParameter('hotScale',          true);
p.addParameter('colorHotMaxFactor', 8.0);
p.addParameter('hardAlphaCutoff',   true);
p.addParameter('preStimPercentile', 95);
p.addParameter('frameRate',         10);
p.parse(varargin{:});
opt = p.Results;

W = 1024; H = 768;
toPx = @(q) [q(1) + W/2, H/2 - q(2)];

sites   = siteRange(:);
nSites  = numel(sites);
stimIdx = find(stimMask(:));
nStimM  = numel(stimIdx);
nBins   = size(R.meanAct, 3);

% ── Demo frame geometry ───────────────────────────────────────────────────
fld  = sprintf('stim_%d', exStim);
s_px = toPx(double(ALLCOORDS.(fld).s(:))');
tT   = toPx(double(ALLCOORDS.(fld).t_fig(:))');
tD   = toPx(double(ALLCOORDS.(fld).t_back(:))');

uT = (tT - s_px) / norm(tT - s_px);
uD = (tD - s_px) / norm(tD - s_px);
nT = perpToward(s_px, tT, tD);
nD = perpToward(s_px, tD, tT);
widthEx = double(ALLTAB(exStim, 7));

% ── Stream-aware positions from exStim geometry ───────────────────────────
% Valid = non-background, finite GC coords in exStim.
T_ex   = Tall(exStim).T(sites, :);
asgEx  = string(T_ex.assignment);
valid  = ~(asgEx == "background") & isfinite(T_ex.along_GC) & isfinite(T_ex.perp_signed_GC);
nValid = sum(valid);

fprintf('[%s] %d / %d sites with valid GC geometry\n', outFile, nValid, nSites);
if nValid == 0
    warning('No valid sites for %s — skipping.', outFile);
    return;
end

along_v = T_ex.along_GC(valid) * widthEx;
perp_v  = T_ex.perp_signed_GC(valid) * widthEx;

% Target stream positions (along uT / nT)
xT = s_px(1) + along_v .* uT(1) + perp_v .* nT(1);
yT = s_px(2) + along_v .* uT(2) + perp_v .* nT(2);

% Distractor stream positions (along uD / nD)
xD = s_px(1) + along_v .* uD(1) + perp_v .* nD(1);
yD = s_px(2) + along_v .* uD(2) + perp_v .* nD(2);

% Combined stream arrays (target stream 1, distractor stream 2)
x_all   = single([xT; xD]);
y_all   = single([yT; yD]);
str_all = uint8([ones(nValid,1); 2*ones(nValid,1)]);
validSites = uint16(sites(valid));
siteAll = [validSites; validSites];

% ── Per-site normalization ────────────────────────────────────────────────
muSp_all = double(SNRnorm.muSpont(:));
muTp_all = max([double(SNRnorm.muYellowEarly(:)), double(SNRnorm.muYellowLate(:)), ...
                double(SNRnorm.muPurpleEarly(:)), double(SNRnorm.muPurpleLate(:))], [], 2);
sc_all   = muTp_all - muSp_all;
sc_all(~isfinite(sc_all) | sc_all <= 0) = NaN;

muSp_s = muSp_all(sites);  % [nSites x 1]
sc_s   = sc_all(sites);    % [nSites x 1]

% ── Precompute T/D assignment matrices ───────────────────────────────────
isT_mat = false(nSites, nStimM);
isD_mat = false(nSites, nStimM);
for ki = 1:nStimM
    sn   = stimIdx(ki);
    asgn = string(Tall(sn).T(sites, :).assignment);
    isT_mat(:, ki) = (asgn == "target");
    isD_mat(:, ki) = (asgn == "distractor");
end
nT_s = sum(isT_mat, 2);   % how many stimuli each site is T
nD_s = sum(isD_mat, 2);   % how many stimuli each site is D
hasBoth = (nT_s > 0) & (nD_s > 0);

% ── Compute T-D for every bin ─────────────────────────────────────────────
fprintf('[%s] Computing T-D for %d bins...\n', outFile, nBins);
deltaByBin = nan(nSites, nBins, 'single');

for tbi = 1:nBins
    actMat  = squeeze(double(R.meanAct(sites, stimIdx, tbi)));  % [nSites x nStimM]
    actNorm = (actMat - muSp_s) ./ sc_s;

    muT = sum(actNorm .* isT_mat, 2) ./ max(nT_s, 1);
    muD = sum(actNorm .* isD_mat, 2) ./ max(nD_s, 1);
    d   = muT - muD;
    d(~hasBoth) = NaN;
    deltaByBin(:, tbi) = single(d);
end

% ── Pre-stim threshold calibration on KNN-smoothed values ───────────────
% The threshold must be calibrated on smoothed values, not raw per-site
% deltas — after KNN averaging the magnitudes are ~sqrt(K) times smaller.
K_actual = round(opt.K);
preFrames = find(R.timeWindows(:,2) <= 0);
preVals   = [];
for tbi = preFrames'
    dv_pre  = double(deltaByBin(valid, tbi));
    dvT_pre = max(dv_pre,  0);
    dvD_pre = max(-dv_pre, 0);
    binPre  = struct('x_px', x_all, 'y_px', y_all, ...
                     'delta', single([dvT_pre; dvD_pre]), ...
                     'stream', str_all, 'siteIdx', siteAll);
    try
        [~, ~, vSm, ~] = smooth_post_affine_bin_knn(binPre, K_actual, false, []);
        preVals = [preVals; abs(double(vSm(isfinite(vSm))))]; %#ok<AGROW>
    catch
        preVals = [preVals; abs(dvT_pre(isfinite(dvT_pre))); ...
                            abs(dvD_pre(isfinite(dvD_pre)))]; %#ok<AGROW>
    end
end
if isempty(preVals)
    alphaFullAt = 0.05;
    fprintf('[%s] No pre-stim bins — using default threshold %.4g\n', outFile, alphaFullAt);
else
    alphaFullAt = prctile(preVals, opt.preStimPercentile);
    if ~isfinite(alphaFullAt) || alphaFullAt <= 0, alphaFullAt = 0.05; end
    fprintf('[%s] Pre-stim threshold (p%.1f of KNN-smoothed): %.6g\n', outFile, opt.preStimPercentile, alphaFullAt);
end

% ── Images ───────────────────────────────────────────────────────────────
img_stim = render_stim_from_ALLCOORDS(ALLCOORDS, ALLTAB, exStim);
bg_uint8 = uint8(round(255 * opt.bgColor));
img_grey = repmat(reshape(bg_uint8, 1, 1, 3), H, W);

% ── Video loop ────────────────────────────────────────────────────────────
vw = VideoWriter(outFile, 'MPEG-4');
vw.FrameRate = opt.frameRate;
vw.Quality   = 95;
open(vw);

tStart = tic;

for tbi = 1:nBins
    tWin = R.timeWindows(tbi, :);

    % Split T-D by sign: target arm shows T>D, distractor arm shows D>T.
    % Each arm receives a non-negative magnitude so the hot scale is identical
    % on both, but only the arm that "wins" lights up.
    dv   = double(deltaByBin(valid, tbi));
    dvT  = max(dv,  0);   % positive part  → stream 1 (target arm)
    dvD  = max(-dv, 0);   % negative part  → stream 2 (distractor arm)

    binD = struct( ...
        'x_px',    x_all, ...
        'y_px',    y_all, ...
        'delta',   single([dvT; dvD]), ...
        'stream',  str_all, ...
        'siteIdx', siteAll);

    % KNN smoothing within each stream (enforceK=false: degrade gracefully)
    try
        [x_sm, y_sm, vSigned, ~] = smooth_post_affine_bin_knn(binD, K_actual, false, []);
    catch ME
        warning('KNN failed bin %d: %s — using raw values.', tbi, ME.message);
        x_sm   = double(x_all);
        y_sm   = double(y_all);
        vSigned = [dvT; dvD];
    end

    V = abs(vSigned);

    % ── Hot colour scale (gray→red→yellow→white) ─────────────────────────
    redAt  = alphaFullAt;
    r      = max(0, V ./ redAt);
    hotCap = max(1.01, opt.colorHotMaxFactor);
    if opt.hotScale
        tColor = min(r, hotCap);
        if hotCap <= 2
            tk = [0.00  1.00  hotCap];
            ck = [opt.cLow; [0.85 0.05 0.05]; [1.00 1.00 1.00]];
        else
            tk = [0.00  1.00  min(2.0,hotCap)  hotCap];
            ck = [opt.cLow; [0.85 0.05 0.05]; [1.00 0.90 0.20]; [1.00 1.00 1.00]];
        end
        C = zeros(numel(tColor), 3);
        for j = 1:3
            C(:,j) = interp1(tk, ck(:,j), tColor, 'linear', 'extrap');
        end
    else
        tr = min(max(r, 0), 1);
        C  = (1 - tr) .* opt.cLow + tr .* opt.cHigh;
    end

    % ── Hard alpha cutoff ─────────────────────────────────────────────────
    if opt.hardAlphaCutoff
        aScale = double(V >= alphaFullAt);
    else
        aScale = min(max(V ./ alphaFullAt, 0), 1);
    end
    alphaPoint = min(1, max(0, opt.alpha * aScale));

    % ── Render frame ──────────────────────────────────────────────────────
    img = img_grey;
    if tWin(1) >= 0, img = img_stim; end   % reveal stimulus at t = 0

    fig = figure('Color', opt.bgColor, 'Visible', 'off');
    ax  = axes('Position', [0 0 1 1]);  hold(ax, 'on');
    imshow(img, 'Parent', ax, 'InitialMagnification', 'fit');
    set(ax, 'Position', [0 0 1 1], 'Color', opt.bgColor);
    axis(ax, 'ij');

    if ~isempty(x_sm)
        hSc = scatter(ax, x_sm, y_sm, opt.markerSize, C, 'filled');
        hSc.MarkerEdgeColor = 'none';
        try
            hSc.MarkerFaceAlpha  = 'flat';
            hSc.AlphaData        = alphaPoint;
            hSc.AlphaDataMapping = 'none';
        catch
            hSc.MarkerFaceAlpha = max(0.01, mean(alphaPoint));
        end
    end

    text(ax, 0.02, 0.02, sprintf('t = %.0f ms', mean(tWin)), ...
        'Units','normalized','HorizontalAlignment','left', ...
        'VerticalAlignment','bottom','FontSize',14,'FontWeight','bold', ...
        'Color','w','BackgroundColor',[0 0 0 0.4],'Margin',4);

    set(fig, 'Visible', 'on');
    drawnow;
    writeVideo(vw, getframe(fig));
    close(fig);

    if mod(tbi, 10) == 0 || tbi == 1 || tbi == nBins
        fprintf('  frame %2d/%2d | %4d-%4d ms | %.1fs\n', ...
            tbi, nBins, round(tWin(1)), round(tWin(2)), toc(tStart));
    end
end

close(vw);
fprintf('Attention movie saved: %s\n', outFile);
end


% ── Local helper ─────────────────────────────────────────────────────────

function n = perpToward(a, b, c)
uAB = (b - a) / norm(b - a);
n   = [-uAB(2), uAB(1)];
if dot(n, c - a) < 0, n = -n; end
end
