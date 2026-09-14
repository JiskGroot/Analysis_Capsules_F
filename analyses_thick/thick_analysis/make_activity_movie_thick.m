function make_activity_movie_thick(Tall, ALLCOORDS, ALLTAB, exStim, R, SNRnorm, siteRange, stimMask, outFile)
%MAKE_ACTIVITY_MOVIE_THICK  Activity overlay movie using GC projection.
%
%  Follows the same projection logic as plot_projected_activity_on_example_stim:
%   - Target sites   : along_GC * widthEx along uT, perp_signed_GC * widthEx along nT
%   - Distractor sites: same but uD / nD
%   - Background sites: arc-based radial projection (r_s_GC, arc_frac_edge)
%
%  There are no complementary pairs in the thick dataset, so each stimulus is
%  treated independently.  Each (site, stimulus) pair becomes a unique dot;
%  total dots = nSites × nStimMask (e.g. 512 × 216 for V1).
%  Activity per dot: R.meanAct(site, stimNum, tbin) — no cross-stimulus averaging.

W = 1024; H = 768;
toPx = @(q) [q(1) + W/2, H/2 - q(2)];

sites     = siteRange(:);
stimIdx   = find(stimMask(:));
nStimMask = numel(stimIdx);

% ---- Demo frame geometry (example stimulus defines the canonical frame) ----
fld  = sprintf('stim_%d', exStim);
s_px = toPx(double(ALLCOORDS.(fld).s(:))');
tT   = toPx(double(ALLCOORDS.(fld).t_fig(:))');
tD   = toPx(double(ALLCOORDS.(fld).t_back(:))');

uT = (tT - s_px) / norm(tT - s_px);
uD = (tD - s_px) / norm(tD - s_px);
nT = perpTowardOther(s_px, tT, tD);
nD = perpTowardOther(s_px, tD, tT);
widthEx = double(ALLTAB(exStim, 7));
radEx   = widthEx / 2;

% Signed angle from uD to uT (used for background arc projection)
alphaEx     = signedAngle(uD, uT);
sgn         = sign(alphaEx); if sgn == 0, sgn = 1; end
alphaLongEx = alphaEx - sgn * 2 * pi;

% ---- Precompute: one (X,Y) dot per (site, stimulus) ----
X      = [];
Y      = [];
siteID = [];   % actual channel number (1–1024)
stimID = [];   % actual stimulus number (1–nStim)

fprintf('Precomputing projections: %d stimuli × %d sites...\n', nStimMask, numel(sites));

for k = 1:nStimMask
    stimNum = stimIdx(k);
    T       = Tall(stimNum).T(sites, :);
    assign  = string(T.assignment);
    nS      = numel(sites);

    x = nan(nS, 1);
    y = nan(nS, 1);

    % Target sites
    idxT = (assign == "target") & ~isnan(T.along_GC);
    if any(idxT)
        along = T.along_GC(idxT) * widthEx;
        perp  = T.perp_signed_GC(idxT) * widthEx;
        pT = s_px + along .* uT + perp .* nT;
        x(idxT) = pT(:,1);  y(idxT) = pT(:,2);
    end

    % Distractor sites
    idxD = (assign == "distractor") & ~isnan(T.along_GC);
    if any(idxD)
        along = T.along_GC(idxD) * widthEx;
        perp  = T.perp_signed_GC(idxD) * widthEx;
        pD = s_px + along .* uD + perp .* nD;
        x(idxD) = pD(:,1);  y(idxD) = pD(:,2);
    end

    % Background sites (arc-based radial projection)
    idxB = (assign == "background") & ~isnan(T.r_s_GC);
    if any(idxB)
        r_px = T.r_s_GC(idxB) * widthEx;
        frac = T.arc_frac_edge(idxB);
        isIn = logical(T.arc_isInner_edge(idxB));

        r_eff = max(r_px, radEx + 1e-6);
        Delta = asin(min(1, radEx ./ r_eff));

        alphaFree     = alphaEx     - sgn * (Delta + Delta);
        alphaLongFree = alphaLongEx + sgn * (Delta + Delta);

        beta = zeros(size(frac));
        beta(isIn)  =  sgn * Delta(isIn)  + frac(isIn)  .* alphaFree(isIn);
        beta(~isIn) = -sgn * Delta(~isIn) + frac(~isIn) .* alphaLongFree(~isIn);

        cb = cos(beta);  sb = sin(beta);
        vx = cb * uD(1) - sb * uD(2);
        vy = sb * uD(1) + cb * uD(2);

        pB = s_px + [r_px .* vx, r_px .* vy];
        x(idxB) = pB(:,1);  y(idxB) = pB(:,2);
    end

    % Keep all sites with a valid projected position
    keep = ~isnan(x) & ~isnan(y);
    if ~any(keep), continue; end

    X      = [X;      x(keep)];
    Y      = [Y;      y(keep)];
    siteID = [siteID; sites(keep)];
    stimID = [stimID; repmat(int32(stimNum), sum(keep), 1)];
end

nDots = numel(X);
fprintf('Projection done: %d total dots\n', nDots);

% ---- Per-dot normalization (indexed by siteID) ----
muSp_all = double(SNRnorm.muSpont(:));
muTp_all = max([double(SNRnorm.muYellowEarly(:)), double(SNRnorm.muYellowLate(:)), ...
                double(SNRnorm.muPurpleEarly(:)), double(SNRnorm.muPurpleLate(:))], [], 2);
sc_all   = muTp_all - muSp_all;
sc_all(~isfinite(sc_all) | sc_all <= 0) = 1e-9;

muSp_dots = muSp_all(siteID);
sc_dots   = sc_all(siteID);

clipRange = [-1.0 2.0];

% ---- Precompute linear indices into R.meanAct [1024 x nStim x nBins] ----
nSite1024  = int64(size(R.meanAct, 1));
nStimTotal = int64(size(R.meanAct, 2));
linBase    = int64(siteID) + (int64(stimID) - 1) .* nSite1024;

% ---- Images ----
img_stim = render_stim_from_ALLCOORDS(ALLCOORDS, ALLTAB, exStim);
img_grey = uint8(repmat(uint8(128), size(img_stim)));

% ---- Figure ----
figure('Color', [0.5 0.5 0.5]);
ax   = axes('Position', [0 0 1 1]);  hold(ax, 'on');
hImg = imshow(img_grey, 'Parent', ax, 'InitialMagnification', 'fit');
set(ax, 'Position', [0 0 1 1]);
axis(ax, 'ij');

hSc = scatter(ax, X, Y, 6, zeros(nDots, 3), 'filled');
hSc.MarkerEdgeAlpha  = 0;
hSc.MarkerFaceAlpha  = 'flat';
hSc.AlphaData        = zeros(nDots, 1);
hSc.AlphaDataMapping = 'none';
axis(ax, 'equal');
drawnow;

% ---- Video loop ----
v = VideoWriter(outFile, 'MPEG-4');  v.FrameRate = 10;  open(v);
nBins     = size(R.meanAct, 3);
stimShown = false;
tStart    = tic;

for tbi = 1:nBins
    tWin = R.timeWindows(tbi, :);

    % Reveal stimulus at t = 0
    if ~stimShown && tWin(2) > 0
        hImg.CData = img_stim;
        stimShown  = true;
    end

    % Activity: one value per (site, stimulus) dot, no cross-stimulus averaging
    linIdx = linBase + (int64(tbi) - 1) .* nSite1024 .* nStimTotal;
    act = double(R.meanAct(linIdx));
    z   = (act - muSp_dots) ./ sc_dots;
    z   = min(max(z, clipRange(1)), clipRange(2));

    [rgb, alpha] = valueToColorAlpha(z, 0.85, 0.10, clipRange);
    hSc.CData     = rgb;
    hSc.AlphaData = alpha;

    text(ax, 0.02, 0.02, sprintf('t = %.0f ms', mean(tWin)), ...
        'Units', 'normalized', 'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'bottom', 'FontSize', 14, 'FontWeight', 'bold', ...
        'Color', 'w', 'BackgroundColor', [0 0 0 0.4], 'Margin', 4);

    drawnow;
    writeVideo(v, getframe(gcf));

    fprintf('Frame %2d/%2d | %4d–%4d ms | %.1fs elapsed\n', ...
        tbi, nBins, round(tWin(1)), round(tWin(2)), toc(tStart));
end
close(v);  close(gcf);
fprintf('Activity movie saved: %s\n', outFile);
end


% ════════════════════════════════════════════════════════════════════════════
%  Local helpers  (mirrors plot_projected_activity_on_example_stim)
% ════════════════════════════════════════════════════════════════════════════

function n = perpTowardOther(s_px, t_arm, t_other)
v = t_arm - s_px;
u = v / norm(v);
w = t_other - s_px;
w_perp = w - dot(w, u) * u;
n = w_perp / norm(w_perp);
end

function ang = signedAngle(a, b)
ang = atan2(a(1)*b(2) - a(2)*b(1), dot(a, b));
end

function [rgb, alpha] = valueToColorAlpha(z, alphaMax, alphaThresh, clipRange)
zmin = clipRange(1);  zmax = clipRange(2);
mag    = abs(z);
magMax = max(abs([zmin zmax]));
t      = (mag - alphaThresh) ./ max(1e-9, magMax - alphaThresh);
t      = min(max(t, 0), 1);
alpha  = 0.08 + (alphaMax - 0.08) .* t;
alpha(mag <= 0) = 0;

rgb = zeros(numel(z), 3);
pos = z > 0;  neg = z < 0;

if any(pos)
    tp   = min(max(z(pos) / zmax, 0), 1);
    cR   = [1.00 0.10 0.10];  cO = [1.00 0.60 0.05];  cY = [1.00 1.00 0.15];
    t1   = min(tp / 0.6, 1);
    rgbP = (1-t1) .* cR + t1 .* cO;
    hi   = tp > 0.6;
    if any(hi)
        t2 = (tp(hi) - 0.6) / 0.4;
        rgbP(hi,:) = (1-t2) .* cO + t2 .* cY;
    end
    rgb(pos,:) = rgbP;
end
if any(neg)
    tn = min(max(z(neg) / zmin, 0), 1);
    rgb(neg,:) = (1-tn) .* [0.88 0.93 1.00] + tn .* [0.00 0.70 1.00];
end
rgb(~pos & ~neg, :) = repmat([1 1 1], sum(~pos & ~neg), 1);
end
