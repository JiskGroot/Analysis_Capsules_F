function make_activity_movie_allunits(outFile, Tall, ALLCOORDS, ALLTAB, exampleStimNum, R, SNR, varargin)
% MAKE_ACTIVITY_MOVIE_ALLUNITS
% Renders an activity movie that projects ALL recorded units – target-arm,
% distractor-arm, AND background-assigned sites – onto a single example
% stimulus frame.  Based on make_activity_movie, extended with the
% background arc-projection from plot_projected_activity_on_example_stim.
%
% Geometry is pre-computed once; only colour/alpha is updated per time bin,
% so rendering is fast even for large site counts.
%
% Inputs:
%   outFile        – output .mp4 path
%   Tall           – struct array (Tall(s).T) with along_GC, perp_signed_GC,
%                    r_s_GC, arc_frac_edge, arc_isInner_edge columns
%   ALLCOORDS      – stimulus geometry struct
%   ALLTAB        – stimulus metadata (col 7 = capsule diameter px)
%   exampleStimNum – stimulus that defines the canonical projection frame
%   R              – 70-bin response struct (Resp_capsules_*, NOT SNR_capsules_*)
%   SNR            – struct from compute_snr_per_color_sites (for normalisation)
%
% Optional name–value:
%   'SiteIdx'    – row indices into R.meanAct to include (default: all rows)
%   'MarkerSize' – scatter dot size in pt                (default: 5)
%   'ClipRange'  – [zmin zmax] for z-score colour scale  (default: [-1 2])

p = inputParser;
p.addParameter('SiteIdx',    [],          @(x) isempty(x) || (isnumeric(x) && isvector(x)));
p.addParameter('MarkerSize', 5,           @(x) isnumeric(x) && isscalar(x));
p.addParameter('ClipRange',  [-1.0 2.0],  @(x) isnumeric(x) && numel(x)==2);
p.parse(varargin{:});
opt = p.Results;

if ~isstruct(R) || ~isfield(R,'timeWindows') || ~isfield(R,'meanAct')
    error('make_activity_movie_allunits:badR', ...
        'R must be a struct with timeWindows and meanAct (use Resp_capsules_*, not SNR_capsules_*).');
end

nFrames = size(R.timeWindows,1);
if nFrames == 3
    error('make_activity_movie_allunits:wrongStruct', ...
        'R has 3 time bins – this looks like the SNR struct. Pass the 70-bin Resp_capsules_* struct.');
end
if size(R.meanAct,3) ~= nFrames
    error('make_activity_movie_allunits:dimMismatch', ...
        'size(R.meanAct,3)=%d but size(R.timeWindows,1)=%d.', size(R.meanAct,3), nFrames);
end

nSitesTotal = size(R.meanAct,1);
if isempty(opt.SiteIdx)
    sites = (1:nSitesTotal).';
else
    sites = opt.SiteIdx(:);
    assert(all(sites >= 1 & sites <= nSitesTotal), ...
        'SiteIdx contains out-of-range indices (max allowed: %d).', nSitesTotal);
end

W = 1024; H = 768;
toPx = @(q) [q(1)+W/2, H/2-q(2)];

% ---- Example-stimulus geometry ----
fld  = sprintf('stim_%d', exampleStimNum);
assert(isfield(ALLCOORDS, fld), 'ALLCOORDS missing field %s', fld);

s_deg = double(ALLCOORDS.(fld).s(:))';
tFig  = double(ALLCOORDS.(fld).t_fig(:))';
tBck  = double(ALLCOORDS.(fld).t_back(:))';

s_px = toPx(s_deg);
tT   = toPx(tFig);
tD   = toPx(tBck);

uT = (tT-s_px)/norm(tT-s_px);
uD = (tD-s_px)/norm(tD-s_px);
nT = perpTowardOther(s_px, tT, tD);
nD = perpTowardOther(s_px, tD, tT);

widthEx = double(ALLTAB(exampleStimNum,7));
radEx   = widthEx/2;

alphaEx     = signedAngle(uD, uT);
sgn         = sign(alphaEx); if sgn==0, sgn=1; end
alphaLongEx = alphaEx - sgn*2*pi;

% ---- Pre-compute positions for all site types across all stimulus pairs ----
nStim    = numel(Tall);
X        = [];
Y        = [];
siteID   = [];
seenPair = false(nStim,1);

fprintf('Pre-computing geometry (%d sites across %d stimuli)...\n', numel(sites), nStim);

for stimNum = 1:nStim
    comp    = complementaryStim(stimNum, nStim);
    pairKey = min(stimNum, comp);
    if seenPair(pairKey), continue; end
    seenPair(pairKey) = true;

    T      = Tall(stimNum).T;
    T      = T(sites,:);
    assign = string(T.assignment);

    x = nan(height(T),1);
    y = nan(height(T),1);

    % Target arm
    idxT = (assign=="target") & ~isnan(T.along_GC);
    if any(idxT)
        al = T.along_GC(idxT)*widthEx;
        pe = T.perp_signed_GC(idxT)*widthEx;
        p  = s_px + al.*uT + pe.*nT;
        x(idxT) = p(:,1);  y(idxT) = p(:,2);
    end

    % Distractor arm
    idxD = (assign=="distractor") & ~isnan(T.along_GC);
    if any(idxD)
        al = T.along_GC(idxD)*widthEx;
        pe = T.perp_signed_GC(idxD)*widthEx;
        p  = s_px + al.*uD + pe.*nD;
        x(idxD) = p(:,1);  y(idxD) = p(:,2);
    end

    % Background – arc projection (same formula as plot_projected_activity_on_example_stim)
    idxB = (assign=="background") & ~isnan(T.r_s_GC);
    if any(idxB)
        r_px  = T.r_s_GC(idxB)*widthEx;
        frac  = T.arc_frac_edge(idxB);
        isIn  = T.arc_isInner_edge(idxB);

        r_eff = max(r_px, radEx+1e-6);
        Delta = asin(min(1, radEx./r_eff));

        aFree  = alphaEx     - sgn*(Delta+Delta);
        aLong  = alphaLongEx + sgn*(Delta+Delta);

        beta = zeros(size(frac));
        beta(isIn)  =  sgn*Delta(isIn)  + frac(isIn) .*aFree(isIn);
        beta(~isIn) = -sgn*Delta(~isIn) + frac(~isIn).*aLong(~isIn);

        cb = cos(beta);  sb = sin(beta);
        vx = cb*uD(1) - sb*uD(2);
        vy = sb*uD(1) + cb*uD(2);

        pB = s_px + [r_px.*vx, r_px.*vy];
        x(idxB) = pB(:,1);  y(idxB) = pB(:,2);
    end

    keep = ~isnan(x) & ~isnan(y);
    if ~any(keep), continue; end

    X      = [X;      x(keep)];           %#ok<AGROW>
    Y      = [Y;      y(keep)];           %#ok<AGROW>
    siteID = [siteID; sites(keep)];       %#ok<AGROW>
end

assert(~isempty(X), 'No valid RF positions found – check Tall tables and SiteIdx.');
fprintf('Geometry done: %d scatter points\n', numel(X));

% ---- Normalisation (muTop – muSpont scale, same as make_activity_movie) ----
muSpont = double(SNR.muSpont(:));
muTop   = max([double(SNR.muYellowEarly(:)), double(SNR.muYellowLate(:)), ...
               double(SNR.muPurpleEarly(:)), double(SNR.muPurpleLate(:))], [], 2);
scale   = muTop - muSpont;
scale(scale <= 1e-9) = 1e-9;

% ---- Build figure (reused across all frames) ----
origImg = render_stim_from_ALLCOORDS(ALLCOORDS, ALLTAB, exampleStimNum);
greyImg = repmat(0.5, [H, W, 3]);   % mid-grey, same type (double [0,1]) as origImg

fig = figure('Color', [0.4 0.4 0.4]);
ax  = axes('Position', [0 0 1 1]);  hold(ax,'on');
hImg = imshow(origImg, 'Parent', ax, 'InitialMagnification', 'fit');
set(ax, 'YDir','reverse');
axis(ax,'equal');

hSc = scatter(ax, X, Y, opt.MarkerSize, zeros(numel(X),3), 'filled');
hSc.MarkerEdgeAlpha  = 0;
hSc.MarkerFaceAlpha  = 'flat';
hSc.AlphaData        = zeros(numel(X),1);
hSc.AlphaDataMapping = 'none';

hTxt = text(ax, 0.02, 0.98, '', ...
    'Units','normalized', 'HorizontalAlignment','left', 'VerticalAlignment','top', ...
    'FontSize',16, 'FontWeight','bold', 'Color','w', ...
    'BackgroundColor',[0 0 0 0.35], 'Margin',4);

drawnow;

% ---- Video writer ----
v = VideoWriter(outFile,'MPEG-4');
v.FrameRate = 10;
open(v);

fprintf('\n============================================\n');
fprintf('Rendering %d frames\nOutput: %s\n', nFrames, outFile);
fprintf('============================================\n');

tStart    = tic;
clipRange = opt.ClipRange;

for tb = 1:nFrames
    fprintf('Frame %2d/%2d  |  %4d–%4d ms  |  %.1f s elapsed\n', ...
        tb, nFrames, R.timeWindows(tb,1), R.timeWindows(tb,2), toc(tStart));

    % Activity averaged over all complementary pairs (same logic as make_activity_movie)
    act     = double(R.meanAct(siteID, :, tb));
    act     = reshape(act, numel(siteID), nStim);   % guard against squeeze collapsing dim
    actMean = zeros(numel(siteID), 1);
    cnt     = 0;
    seenPair(:) = false;

    for stimNum = 1:nStim
        comp    = complementaryStim(stimNum, nStim);
        pairKey = min(stimNum, comp);
        if seenPair(pairKey), continue; end
        seenPair(pairKey) = true;
        cnt     = cnt + 1;
        actMean = actMean + 0.5*(act(:,stimNum) + act(:,comp));
    end
    actMean = actMean / cnt;

    z = (actMean - muSpont(siteID)) ./ scale(siteID);
    z = min(max(z, clipRange(1)), clipRange(2));

    [rgb, alpha] = valueToColorAlpha(z, 0.85, 0.10, clipRange);

    hSc.CData     = rgb;
    hSc.AlphaData = alpha;

    % Pre-stimulus: replace stimulus image with flat grey
    if R.timeWindows(tb,2) <= 0
        hImg.CData = greyImg;
    else
        hImg.CData = origImg;
    end

    hTxt.String = sprintf('t = %.0f ms', mean(R.timeWindows(tb,:)));

    drawnow;
    frame = getframe(fig);
    writeVideo(v, frame);
    drawnow;
end

close(v);
close(fig);

fprintf('============================================\n');
fprintf('Done in %.1f s\nSaved to: %s\n', toc(tStart), outFile);
fprintf('============================================\n\n');
end


% ============================================================
% Local helpers (mirrors of make_activity_movie / plot_projected_activity_on_example_stim)
% ============================================================

function comp = complementaryStim(i, nStim)
block = floor((i-1)/8);
pos   = mod(i-1,8)+1;
if pos <= 4
    comp = block*8 + (pos+4);
else
    comp = block*8 + (pos-4);
end
comp = min(comp, nStim);
end

function n = perpTowardOther(s_px, t_arm, t_other)
v = t_arm - s_px;
u = v / norm(v);
w = t_other - s_px;
w_perp = w - dot(w,u)*u;
n = w_perp / norm(w_perp);
end

function ang = signedAngle(a, b)
ang = atan2(a(1)*b(2)-a(2)*b(1), dot(a,b));
end

function [rgb, alpha] = valueToColorAlpha(z, alphaMax, alphaThresh, clipRange)
zmin = clipRange(1);  zmax = clipRange(2);
mag    = abs(z);
magMax = max(abs([zmin zmax]));

t     = (mag - alphaThresh) ./ max(1e-9, (magMax - alphaThresh));
t     = min(max(t, 0), 1);
alpha = 0.08 + (alphaMax - 0.08) .* t;
alpha(mag <= 0) = 0;

rgb = zeros(numel(z),3);
neg = z < 0;  pos = z > 0;  zer = ~neg & ~pos;

c0n = [0.88 0.93 1.00];  c1n = [0.00 0.70 1.00];
cR  = [1.00 0.10 0.10];  cO  = [1.00 0.60 0.05];  cY = [1.00 1.00 0.15];

if any(neg)
    tN = min(max(z(neg)/zmin, 0), 1);
    rgb(neg,:) = (1-tN).*c0n + tN.*c1n;
end
if any(pos)
    tP  = min(max(z(pos)/zmax, 0), 1);
    rgbP = (1-min(tP/0.6,1)).*cR + min(tP/0.6,1).*cO;
    hi = tP > 0.6;
    if any(hi)
        t2 = (tP(hi)-0.6)/0.4;
        rgbP(hi,:) = (1-t2).*cO + t2.*cY;
    end
    rgb(pos,:) = rgbP;
end
rgb(zer,:) = repmat([1 1 1], sum(zer), 1);
end
