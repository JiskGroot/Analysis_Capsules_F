function make_activity_movie(Tall, ALLCOORDS, RTAB384, exampleStimNum, R, SNR, outFile)

% ---- Settings ----
useOnlyV1 = true;
clipRange = [-1 2];
alphaMax  = 0.85;
alphaThresh = 0.10;
markerSize = 18;

W = 1024; H = 768;
toPx = @(q) [q(1) + W/2, H/2 - q(2)];

fprintf('Precomputing geometry...\n');

% ----------------------------------------------------------
% 1) Compute projected RF coordinates ONCE (example frame)
% ----------------------------------------------------------

fieldName = sprintf('stim_%d', exampleStimNum);
s     = double(ALLCOORDS.(fieldName).s(:))';
tFig  = double(ALLCOORDS.(fieldName).t_fig(:))';
tBack = double(ALLCOORDS.(fieldName).t_back(:))';

s_px = toPx(s);
tT   = toPx(tFig);
tD   = toPx(tBack);

uT = (tT - s_px) / norm(tT - s_px);
uD = (tD - s_px) / norm(tD - s_px);

nT = perpTowardOther(s_px, tT, tD);
nD = perpTowardOther(s_px, tD, tT);

widthEx = double(RTAB384(exampleStimNum,7));

if useOnlyV1
    sites = 1:512;
else
    sites = 1:size(R.meanAct,1);
end

X = [];
Y = [];
siteID = [];

nStim = numel(Tall);
seenPair = false(nStim,1);

for stimNum = 1:nStim
    comp = complementaryStim(stimNum, nStim);
    pairKey = min(stimNum, comp);
    if seenPair(pairKey), continue; end
    seenPair(pairKey) = true;

    T = Tall(stimNum).T;
    T = T(sites,:);
    assign = string(T.assignment);

    idx = (assign=="target") | (assign=="distractor");
    if ~any(idx), continue; end

    along = T.along_GC(idx) * widthEx;
    perp  = T.perp_signed_GC(idx) * widthEx;

    isTarget = assign(idx)=="target";
    baseDir  = zeros(sum(idx),2);
    basePerp = zeros(sum(idx),2);

    baseDir(isTarget,:)  = repmat(uT,sum(isTarget),1);
    baseDir(~isTarget,:) = repmat(uD,sum(~isTarget),1);

    basePerp(isTarget,:)  = repmat(nT,sum(isTarget),1);
    basePerp(~isTarget,:) = repmat(nD,sum(~isTarget),1);

    p = s_px + along.*baseDir + perp.*basePerp;

    X = [X; p(:,1)];
    Y = [Y; p(:,2)];
    siteID = [siteID; sites(idx)'];
end

fprintf('Geometry done: %d plotted RF points\n', numel(X));

% ----------------------------------------------------------
% 2) Setup figure + scatter once
% ----------------------------------------------------------

figure('Color',[0.4 0.4 0.4]);
ax = axes('Position',[0 0 1 1]); hold(ax,'on');

img = render_stim_from_ALLCOORDS(ALLCOORDS, RTAB384, exampleStimNum);
imshow(img,'Parent',ax,'InitialMagnification','fit');
set(ax,'YDir','reverse');
axis(ax,'equal');

hSc = scatter(ax, X, Y, markerSize, zeros(numel(X),3), 'filled');
hSc.MarkerEdgeAlpha = 0;
hSc.MarkerFaceAlpha = 'flat';
hSc.AlphaData = zeros(numel(X),1);
hSc.AlphaDataMapping = 'none';

drawnow;

% ----------------------------------------------------------
% 3) Setup normalization
% ----------------------------------------------------------

muSpont = double(SNR.muSpont(:));
muTop   = max([SNR.muYellowEarly(:), SNR.muYellowLate(:), ...
               SNR.muPurpleEarly(:), SNR.muPurpleLate(:)],[],2);

scale = muTop - muSpont;
scale(scale<=1e-9)=1e-9;

% ----------------------------------------------------------
% 4) Setup video writer
% ----------------------------------------------------------

v = VideoWriter(outFile,'MPEG-4');
v.FrameRate = 10;
open(v);

fprintf('Rendering movie...\n');

% ----------------------------------------------------------
% 5) Loop time bins
% ----------------------------------------------------------

nFrames = size(R.timeWindows, 1);

for tb = 1:nFrames

    fprintf('Time bin %d / %d\n', tb, nFrames);

    act = squeeze(double(R.meanAct(siteID, :, tb)));

    % Average complementary pairs
    actPair = zeros(numel(siteID),1);
    count = 0;
    seenPair(:) = false;

    for stimNum = 1:nStim
        comp = complementaryStim(stimNum, nStim);
        pairKey = min(stimNum, comp);
        if seenPair(pairKey), continue; end
        seenPair(pairKey) = true;
        count = count + 1;
        actPair = actPair + 0.5*(act(:,stimNum)+act(:,comp));
    end

    actPair = actPair / count;

    z = (actPair - muSpont(siteID)) ./ scale(siteID);
    z = min(max(z,clipRange(1)),clipRange(2));

    [rgb, alpha] = valueToColorAlpha(z, alphaMax, alphaThresh, clipRange);

    hSc.CData = rgb;
    hSc.AlphaData = alpha;

    tMid = mean(R.timeWindows(tb,:));
    title(sprintf('t = %.0f ms', tMid), 'Color','w','FontSize',16);
    text(0.02, 0.98, sprintf('t = %.0f ms', tMid), ...
        'Units','normalized','HorizontalAlignment','left','VerticalAlignment','top', ...
        'FontSize',14,'FontWeight','bold','Color','w', ...
        'BackgroundColor',[0 0 0 0.35],'Margin',4,'Parent',ax);

    drawnow;

    frame = getframe(gcf);
    writeVideo(v,frame);
end

close(v);

fprintf('Movie saved to %s\n', outFile);
end

% ---- Helper: perpendicular toward other arm ----
function n = perpTowardOther(s_px, t_arm, t_other)
v = t_arm - s_px;
u = v / norm(v);
w = t_other - s_px;
w_perp = w - dot(w,u)*u;
n = w_perp / norm(w_perp);
end

% ---- Helper: complementary stimulus pairing (blocks of 8) ----
function comp = complementaryStim(i, nStim)
block = floor((i-1)/8);
pos   = mod(i-1,8) + 1;
if pos <= 4
    comp = block*8 + (pos+4);
else
    comp = block*8 + (pos-4);
end
comp = min(comp, nStim);
end

% ---- Helper: color + alpha mapping ----
function [rgb, alpha] = valueToColorAlpha(z, alphaMax, alphaThresh, clipRange)
zmin = clipRange(1);
zmax = clipRange(2);

mag = abs(z);
magMax = max(abs([zmin zmax]));
alphaGamma = 1.0;
alphaMinNonZero = 0.08;

t = (mag - alphaThresh) ./ max(1e-9, (magMax - alphaThresh));
t = min(max(t, 0), 1);
t = t .^ alphaGamma;

alpha = alphaMinNonZero + (alphaMax - alphaMinNonZero) .* t;
alpha(mag <= 0) = 0;

rgb = zeros(numel(z),3);
neg = z < 0;
pos = z > 0;
zer = ~neg & ~pos;

c0_neg = [0.88 0.93 1.00];
c1_neg = [0.00 0.70 1.00];
cR = [1.00 0.10 0.10];
cO = [1.00 0.60 0.05];
cY = [1.00 1.00 0.15];

if any(neg)
    tN = min(max(z(neg) / zmin, 0), 1);
    rgb(neg,:) = (1-tN).*c0_neg + tN.*c1_neg;
end
if any(pos)
    tP = min(max(z(pos) / zmax, 0), 1);
    rgbPos = (1-min(tP/0.6,1)).*cR + min(tP/0.6,1).*cO;
    hi = tP > 0.6;
    if any(hi)
        t2 = (tP(hi)-0.6)/0.4;
        rgbPos(hi,:) = (1-t2).*cO + t2.*cY;
    end
    rgb(pos,:) = rgbPos;
end
rgb(zer,:) = repmat([1 1 1], sum(zer), 1);
end
