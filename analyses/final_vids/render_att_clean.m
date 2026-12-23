function M = render_att_clean(cacheFile, ALLCOORDS, ALLTAB, stimID, outFile, varargin)
% RENDER_ATT_CLEAN  "Clean" visual version of the post-affine attention movie
% (2026-12-03). Meant for display, not for statistics.
%
% Starts from the same post-affine T-D points as the standard movies
% (OUT.bins in cacheFile), then:
%   1. site weights: |t| of each site's late T-D across quartets (proxy for
%      the d' weights used in the standard movies; unsigned, so no sign bias)
%   2. temporal smoothing: Gaussian over bins (sigma TimeSigmaMs)
%   3. along-arm profile: Gaussian kernel regression of T-D on the distance
%      from the junction (sigma AlongSigmaW x curve width), shrunk towards the
%      weighted mean of all points in that bin (prior strength PriorW points
%      or PriorFrac x median kernel weight, whichever is larger). Parts
%      of the arm without RFs therefore get the arm mean ("synthesised").
%   4. Style 'dots' (default, still looks like RF data): every real point is drawn
%      as a dot at its own position, value = Blend x profile at its along
%      position + (1-Blend) x its own smoothed trace. Stretches of the arm with
%      fewer points than the median get synthetic dots: random position inside
%      the arm, value = profile + (1-Blend) x the residual trace of one of the
%      KNN-nearest real points (so they flicker like data). A faint smooth
%      underlay (UnderlayAlpha) ties the dots together.
%      Style 'field': the profile painted over the whole arm width (no dots).
%      Target arm shows max(0, T-D), distractor arm max(0, D-T), as in the
%      standard movie.
%   5. threshold = Margin x ThrPrct percentile of |profile| before stimulus onset,
%      colour max = CMaxPrct percentile of the post-stimulus profile. Dots are only
%      shown where the profile at their position passes the threshold; their own
%      value sets the colour.
%
% 2026-12-04 (time resolution kept): no smoothing over time any more
% (TimeSigmaMs = 0; the 15-ms Gaussian of 12-03 shifted onsets earlier and leaked
% post-stimulus data into the last pre-stimulus bins). Instead:
%   - running median over TimeMedian bins (default 5 = 50 ms) of the pooled
%     profile and of the dots' residuals. A running median leaves any monotonic
%     stretch (a rising or falling flank) exactly as it is, so onsets do not move;
%     it removes blips shorter than (TimeMedian+1)/2 bins. On the six caches
%     the arm-mean frame-to-frame jitter drops ~2-3x (close to the old Gaussian)
%     and the 20%/50% crossing times stay within one bin of the raw data.
%   - the along-arm profile of each 10-ms bin is projected onto the dominant
%     spatial patterns of all bins (lowrank_frames.m). The amplitude in a frame
%     comes only from that frame, so timing is exact; the noise is reduced
%     because a frame can only show patterns that exist in the data.
%   - dots = Gain x low-rank profile + Gamma x the dot's own deviation from the
%     pooled profile in the same bin. Gain is a fixed per-dot factor from its own
%     late T-D (static texture, does not change over time).
%   - only frames within Window (default -50..500 ms) are written; thresholds still
%     use all pre-stimulus bins (-200..0).

p = inputParser;
p.addParameter('TimeSigmaMs', 0);
p.addParameter('TimeMedian', 5);      % running median over this many 10-ms bins (1 = off)
p.addParameter('LowRank', true);
p.addParameter('RankFac', 1.5);
p.addParameter('KMin', 4);
p.addParameter('KMax', 8);
p.addParameter('Rank', []);
p.addParameter('Gamma', 0.3);
p.addParameter('GainAmp', 0.35);
p.addParameter('Window', [-50 500]);
p.addParameter('AlongSigmaW', 1.0);
p.addParameter('PriorW', 3);          % prior counts as at least this many full-weight points
p.addParameter('PriorFrac', 0.15);    % ... or this fraction of the median kernel weight along the arm
p.addParameter('ThrPrct', 99.5);
p.addParameter('Margin', 1.10);
p.addParameter('CMaxPrct', 98);
p.addParameter('LateMs', [200 450]);
p.addParameter('StimOnsetMs', 0);
p.addParameter('FrameRate', 10);
p.addParameter('Title', '');
p.addParameter('GlowPx', 4);
p.addParameter('UseWeights', true);
p.addParameter('ProfileOnly', false);
p.addParameter('Style', 'dots');
p.addParameter('Blend', 0.6);
p.addParameter('UnderlayAlpha', 0.35);
p.addParameter('MinPerBin', 4);
p.addParameter('Seed', 1);
p.addParameter('Export', false);   % return frame data for style_gallery.m, no movie
p.addParameter('SegW', 0);          % with Export: >0 = average per arm segment of SegW curve widths (2026-12-07)
p.addParameter('SegMinN', 3);       % segments with fewer real points are left empty
p.addParameter('SegThrSD', 2.5);    % segment threshold = SegThrSD x median pre-stimulus SD over segments
p.parse(varargin{:});
o = p.Results;

S = load(cacheFile); OUT = S.OUT; bins = OUT.bins;
nT = numel(bins);
tw = reshape([bins.timeWindow], 2, [])';
tC = mean(tw, 2);

% ---- points (stream 1 = target-arm projection; stream 2 carries the same delta)
b1 = bins(1);
i1 = find(b1.stream == 1);
key1 = double(b1.siteIdx(i1)) * 1000 + double(b1.quartetIdx(i1));
X = double(b1.x_px(i1)); Y = double(b1.y_px(i1));
nP = numel(i1);
D = nan(nP, nT);
for t = 1:nT
    b = bins(t); ii = find(b.stream == 1);
    k = double(b.siteIdx(ii)) * 1000 + double(b.quartetIdx(ii));
    [tf, loc] = ismember(key1, k);
    D(tf, t) = double(b.delta(ii(loc(tf))));
end
site = double(b1.siteIdx(i1));
i2 = find(b1.stream == 2);
key2 = double(b1.siteIdx(i2)) * 1000 + double(b1.quartetIdx(i2));
[tf2, loc2] = ismember(key1, key2);
X2 = nan(nP, 1); Y2 = nan(nP, 1);
X2(tf2) = double(b1.x_px(i2(loc2(tf2)))); Y2(tf2) = double(b1.y_px(i2(loc2(tf2))));

% ---- geometry
W = 1024; H = 768;
toPx = @(q) [q(1) + W/2, H/2 - q(2)];
fName = sprintf('stim_%d', stimID);
if ~isfield(ALLCOORDS, fName), fName = sprintf('stim_%03d', stimID); end
C = ALLCOORDS.(fName);
s = toPx(double(C.s(:))');
tT = toPx(double(C.t_fig(:))'); tD = toPx(double(C.t_back(:))');
if istable(ALLTAB), wid = double(ALLTAB{stimID, 7}); else, wid = double(ALLTAB(stimID, 7)); end
LT = norm(tT - s); LD = norm(tD - s);
uT = (tT - s) / LT; uD = (tD - s) / LD;
a = ([X Y] - s) * uT';                 % along target arm (px)

% ---- site weights
late = tC >= o.LateMs(1) & tC <= o.LateMs(2);
dl = mean(D(:, late), 2, 'omitnan');
wS = ones(nP, 1);
if o.UseWeights
    us = unique(site);
    for k = 1:numel(us)
        m = site == us(k); v = dl(m); v = v(isfinite(v));
        if numel(v) >= 2, tt = abs(mean(v)) / (std(v) / sqrt(numel(v)) + eps); else, tt = 0; end
        wS(m) = tt;
    end
    wS = min(wS, prctile(wS, 95)); wS = wS / max(wS) + 0.05;
end

% ---- temporal smoothing
dt = median(diff(tC));
sg = o.TimeSigmaMs / dt;
if sg > 0
    kx = -ceil(3*sg):ceil(3*sg); g = exp(-kx.^2 / (2*sg^2)); g = g / sum(g);
    Ds = D;
    for i = 1:nP
        v = D(i, :); ok = isfinite(v); v(~ok) = 0;
        num = conv(v, g, 'same'); den = conv(double(ok), g, 'same');
        Ds(i, :) = num ./ max(den, eps);
    end
else
    Ds = D;
end
Ds(~isfinite(Ds)) = NaN;

% ---- along-arm profile with shrinkage to bin mean
Lmax = max(LT, LD);
ag = (0:2:ceil(Lmax))';
sA = o.AlongSigmaW * wid;
Kmat = exp(-(ag - a').^2 / (2*sA^2)) .* wS';      % nG x nP
F = nan(numel(ag), nT);
for t = 1:nT
    v = Ds(:, t); ok = isfinite(v);
    if ~any(ok), F(:, t) = 0; continue; end
    m0 = sum(wS(ok) .* v(ok)) / sum(wS(ok));
    ks = sum(Kmat(:, ok), 2);
    pw = max(o.PriorW, o.PriorFrac * median(ks));
    num = Kmat(:, ok) * v(ok) + pw * m0;
    den = ks + pw;
    F(:, t) = num ./ den;
end
Fraw = F;                                          % per-bin pooled profile
pre = tC < o.StimOnsetMs; post = ~pre;
if o.TimeMedian > 1, F = movmedian(F, o.TimeMedian, 2); end
lr = struct('k', 0, 'varExpl', 1);
if o.LowRank
    [F, lr] = lowrank_frames(F, tw(:, 2) <= o.StimOnsetMs, 'RankFac', o.RankFac, ...
        'KMin', o.KMin, 'KMax', o.KMax, 'Rank', o.Rank);
end

% ---- dots: real points + synthetic fill (KNN residual donors)
rng(o.Seed);
prof = @(aq, t) interp1(ag, F(:, t), min(max(aq, 0), ag(end)), 'linear');
profRaw = @(aq, t) interp1(ag, Fraw(:, t), min(max(aq, 0), ag(end)), 'linear');
FiR = zeros(nP, nT); FiRaw = zeros(nP, nT);
for t = 1:nT, FiR(:, t) = prof(a, t); FiRaw(:, t) = profRaw(a, t); end
Dsf = Ds; Dsf(~isfinite(Dsf)) = FiRaw(~isfinite(Dsf));
res = Dsf - FiRaw;                                  % own deviation from the pooled profile, same bin
if o.TimeMedian > 1, res = movmedian(res, o.TimeMedian, 2); end
if o.LowRank
    % static per-dot gain from the dot's own late T-D relative to the profile there
    dev = mean(Dsf(:, late), 2) - mean(FiRaw(:, late), 2);
    gn = 1 + o.GainAmp * dev / (prctile(abs(dev), 90) + eps);
    gn = min(1 + o.GainAmp, max(1 - o.GainAmp, gn));
    VR = gn .* FiR + o.Gamma * res;                 % real dots, signed
    gam = o.Gamma;
else
    gn = ones(nP, 1);
    VR = o.Blend * FiR + (1 - o.Blend) * Dsf;
    gam = 1 - o.Blend;
end
r = wid / 2;
binW = wid / 2;
syn = struct('x', {}, 'y', {}, 'v', {}, 'arm', {}, 'a', {});
arms = {uT, LT, 1; uD, LD, 2};
for ar = 1:2
    u = arms{ar, 1}; L = arms{ar, 2}; nrm = [-u(2) u(1)];
    edges = 0:binW:L; if edges(end) < L, edges(end+1) = L; end %#ok<AGROW>
    cnt = histcounts(min(a, L), edges);
    target = max(median(cnt), o.MinPerBin);
    as = []; 
    for b = 1:numel(cnt)
        nAdd = round(target - cnt(b));
        if nAdd > 0, as = [as; edges(b) + rand(nAdd, 1) * (edges(b+1) - edges(b))]; end %#ok<AGROW>
    end
    if isempty(as), continue; end
    pp = (2 * rand(numel(as), 1) - 1) * 0.8 * r;
    [~, ord] = sort(abs(a - as'), 1);                 % nP x nSyn
    kk = min(10, nP);
    donor = ord(sub2ind(size(ord), randi(kk, numel(as), 1), (1:numel(as))'));
    v = zeros(numel(as), nT);
    for t = 1:nT, v(:, t) = gn(donor) .* prof(as, t) + gam * res(donor, t); end
    syn(end+1) = struct('x', s(1) + as * u(1) + pp * nrm(1), 'y', s(2) + as * u(2) + pp * nrm(2), ...
        'v', v, 'arm', ar, 'a', as); %#ok<AGROW>
end
% displayed (non-negative) values per arm
xT = X; yT = Y; vT = max(0, VR); aTd = a;
okD = isfinite(X2); xD = X2(okD); yD = Y2(okD); vD = max(0, -VR(okD, :)); aDd = a(okD);
for k = 1:numel(syn)
    if syn(k).arm == 1
        xT = [xT; syn(k).x]; yT = [yT; syn(k).y]; vT = [vT; max(0, syn(k).v)]; aTd = [aTd; syn(k).a]; %#ok<AGROW>
    else
        xD = [xD; syn(k).x]; yD = [yD; syn(k).y]; vD = [vD; max(0, -syn(k).v)]; aDd = [aDd; syn(k).a]; %#ok<AGROW>
    end
end
nSyn = numel(xT) + numel(xD) - nP - nnz(okD);

% ---- threshold / colour scale
% (from the smooth profile; dots are gated by the profile at their position)
Fp = abs([F(ag <= LT, pre); F(ag <= LD, pre)]);
thr = o.Margin * prctile(Fp(:), o.ThrPrct);
Vpost = [max(0, F(ag <= LT, post)); max(0, -F(ag <= LD, post))];
cMax = prctile(Vpost(:), o.CMaxPrct);
if ~(cMax > thr), cMax = 2 * thr; end

if o.ProfileOnly
    M = struct('thr', thr, 'cMax', cMax, 'tC', tC, 'tw', tw, 'F', F, 'Fraw', Fraw, 'ag', ag, 'LT', LT, 'LD', LD, ...
        'width', wid, 'a', a, 'wS', wS, 'D', D, 'site', site, 'nSyn', nSyn, 'lr', lr);
    return;
end

% ---- pixel maps for both arms (underlay / field style)
[PX, PY] = meshgrid(1:W, 1:H);
P = [PX(:) PY(:)];
[aT, dT] = seg_coords(P, s, uT, LT);
[aD, dD] = seg_coords(P, s, uD, LD);
feather = 2;
mT = min(1, max(0, (r + feather - dT) / feather));
mD = min(1, max(0, (r + feather - dD) / feather));
ownT = dT <= dD;
mT(~ownT) = 0; mD(ownT) = 0;
iT = min(numel(ag), max(1, round(aT / 2) + 1));
iD = min(numel(ag), max(1, round(aD / 2) + 1));
if o.Export
    nTd = numel(xT); nDd = numel(xD);
    G = zeros(nTd + nDd, nT);
    for t = 1:nT, G(:, t) = [max(0, prof(aTd, t)); max(0, -prof(aDd, t))]; end
    isS = [false(nP, 1); true(nTd - nP, 1); false(nnz(okD), 1); true(nDd - nnz(okD), 1)];
    M = struct('kind', 'att', 'W', W, 'H', H, 'img', im2double(render_stim_from_ALLCOORDS(ALLCOORDS, ALLTAB, stimID)), ...
        'tw', tw, 'tC', tC, 'frames', find(tw(:, 1) >= o.Window(1) & tw(:, 2) <= o.Window(2))', ...
        'thr', thr, 'top', cMax, 'xs', [xT; xD], 'ys', [yT; yD], 'V', [vT; vD], 'G', G, ...
        'arm', [ones(nTd, 1); 2 * ones(nDd, 1)], 'isSyn', isS, ...
        'field', @(t) reshape(max(0, F(iT, t)) .* mT + max(0, -F(iD, t)) .* mD, H, W), ...
        'sup', reshape(max(mT, mD), H, W), 'armMap', reshape((mT > 0) + 2 * (mD > 0), H, W), ...
        'dotPx', min(14, max(4, 1.1 * sqrt(wid * LT / size(xT, 1)))), 'width', wid, 'title', o.Title);
    % raw per-point T - D and geometry, for region averages (growth-cone circles)
    M.raw = struct('X', X, 'Y', Y, 'D', D, 'site', site, 's', s, 'uT', uT, 'uD', uD, 'LT', LT, 'LD', LD);
    if o.SegW > 0
        M = segmentize(M, D, a, X2, Y2, okD, s, uT, uD, LT, LD, wid, aT, aD, mT, mD, tC, o);
    end
    return;
end

% colour map: dark red -> red -> orange -> yellow
ck = [0.55 0.00 0.00; 0.90 0.10 0.05; 1.00 0.55 0.05; 1.00 0.95 0.30];
tk = [0 0.35 0.7 1];
cmapf = @(z) [interp1(tk, ck(:, 1), z), interp1(tk, ck(:, 2), z), interp1(tk, ck(:, 3), z)];
isDots = strcmpi(o.Style, 'dots');
if isDots
    dpx = min(14, max(4, 1.1 * sqrt(wid * LT / size(xT, 1))));
    msz = (dpx * 0.75)^2;
    underA = o.UnderlayAlpha;
else
    underA = 0.92;
end

img = render_stim_from_ALLCOORDS(ALLCOORDS, ALLTAB, stimID);
img = im2double(img);
bg = 0.5 * ones(H, W, 3);
if o.GlowPx > 0, gk = fspecial('gaussian', 6*o.GlowPx + 1, o.GlowPx); end

vw = VideoWriter(outFile, 'MPEG-4');
vw.FrameRate = o.FrameRate; vw.Quality = 95; open(vw);
fig = figure('Visible', 'off', 'Units', 'pixels', 'Position', [50 50 W H], 'Color', [0.5 0.5 0.5]);
ax = axes(fig, 'Units', 'normalized', 'Position', [0 0 1 1]);
fracOn = nan(nT, 1);
frames = find(tw(:, 1) >= o.Window(1) & tw(:, 2) <= o.Window(2))';
for t = frames
    if tw(t, 1) >= o.StimOnsetMs, base = img; else, base = bg; end
    V = max(0, F(iT, t)) .* mT + max(0, -F(iD, t)) .* mD;
    A = min(1, max(0, (V - thr) / (0.6 * (cMax - thr) + eps)));
    A = underA * A .* max(mT, mD);
    z = min(1, max(0, (V - thr) / (cMax - thr + eps)));
    A2 = reshape(A, H, W); col = reshape(cmapf(z), H, W, 3);
    if o.GlowPx > 0
        A2g = imfilter(A2, gk, 'replicate');
        col = imfilter(col .* A2, gk, 'replicate') ./ max(A2g, eps);
        A2 = max(A2, 0.6 * A2g);
    end
    fr = base .* (1 - A2) + col .* A2;
    cla(ax); image(ax, fr); axis(ax, 'off'); axis(ax, 'image'); hold(ax, 'on');
    if isDots
        xs = [xT; xD]; ys = [yT; yD]; vs = [vT(:, t); vD(:, t)];
        gate = [max(0, prof(aTd, t)); max(0, -prof(aDd, t))];
        gA = min(1, max(0, (gate - thr) / (0.3 * (cMax - thr) + eps)));
        on = gA > 0 & vs > 0;
        fracOn(t) = mean(gate(1:numel(xT)) > thr);
        if any(on)
            zz = min(1, max(0, (vs(on) - thr) / (cMax - thr + eps)));
            aa = gA(on) .* min(1, vs(on) / (thr + eps));
            [~, so] = sort(zz);                              % brightest on top
            xo = xs(on); yo = ys(on);
            hs = scatter(ax, xo(so), yo(so), msz, cmapf(zz(so)), 'filled', 'MarkerEdgeColor', 'none');
            hs.MarkerFaceAlpha = 'flat'; hs.AlphaDataMapping = 'none'; hs.AlphaData = 0.9 * aa(so);
        end
    else
        fracOn(t) = mean(A(mT > 0) > 0);
    end
    hold(ax, 'off');
    xlim(ax, [0.5 W + 0.5]); ylim(ax, [0.5 H + 0.5]);
    text(ax, 14, 14, sprintf('%d ms', round(tC(t))), 'Color', [1 1 1], 'FontSize', 16, ...
        'FontWeight', 'bold', 'VerticalAlignment', 'top');
    if ~isempty(o.Title)
        text(ax, W - 14, 14, o.Title, 'Color', [1 1 1], 'FontSize', 14, ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
    end
    drawnow;
    f = getframe(ax);
    fi = imresize(f.cdata, [H W]);
    writeVideo(vw, fi);
end
close(vw); close(fig);

M = struct('thr', thr, 'cMax', cMax, 'fracOn', fracOn, 'tC', tC, 'tw', tw, 'F', F, 'Fraw', Fraw, 'ag', ag, ...
    'LT', LT, 'LD', LD, 'width', wid, 'nPts', nP, 'nSites', numel(unique(site)), ...
    'aRange', [min(a) max(a)], 'nSyn', nSyn, 'lr', lr, 'frames', frames, 'opts', o);
fprintf('clean att (%s, %d synthetic dots): %s | pts %d sites %d | width %.0f | along %.0f..%.0f of %.0f px | thr %.3g cMax %.3g | late on %.0f%%\n', ...
    o.Style, nSyn, outFile, nP, M.nSites, wid, min(a), max(a), LT, thr, cMax, 100 * mean(fracOn(late), 'omitnan'));
fprintf('  time: %d frames %d..%d ms (10-ms bins, label = bin centre), Gaussian sigma %g ms, running median %d bins, low rank k = %d (%.0f%% of variance)\n', ...
    numel(frames), tw(frames(1), 1), tw(frames(end), 2), o.TimeSigmaMs, o.TimeMedian, lr.k, 100 * lr.varExpl);
end

function [aa, dd] = seg_coords(P, s, u, L)
v = P - s;
aa = v * u';
ac = min(max(aa, 0), L);
q = s + ac .* u;
dd = sqrt(sum((P - q).^2, 2));
aa = ac;
end

function M = segmentize(M, D, a, X2, Y2, okD, s, uT, uD, LT, LD, wid, aTp, aDp, mT, mD, tC, o)
% SEGMENTIZE  Per-segment version of the exported frame data (2026-12-07).
% Each arm is cut into segments of SegW x curve width, counted from the junction
% (a last piece shorter than half a segment is merged into the one before it).
% Value of a segment in a bin = plain mean T - D of the real points (site x
% quartet projections) whose RF lies in that segment, in that 10-ms bin, minus that
% segment's pre-stimulus mean; then a running median over TimeMedian bins (as the
% clean movies, keeps onsets). Threshold = SegThrSD x median pre-stimulus SD.
% No low-rank step, no synthetic points, no site weights. Target arm shows
% max(0, T - D), distractor arm max(0, D - T). Threshold / colour max as the
% clean movies but on the segment values. Fields replaced: thr, top, field, sup
% (arm mask with 2-px gaps between segments; segments without data left empty),
% V and G (every dot gets the value of its segment). M.seg holds the numbers.
H = M.H; W = M.W; nT = numel(tC);
segL = o.SegW * wid;
eT = segEdges(LT, segL); eD = segEdges(LD, segL);
kT = discretize(min(max(a, 0), LT), eT);
aP2 = ([X2 Y2] - s) * uD';
kD = discretize(min(max(aP2, 0), LD), eD); kD(~okD) = NaN;
[VTr, nTp] = segMean(D, kT, numel(eT) - 1);
[VDr, nDp] = segMean(D, kD, numel(eD) - 1);
okT = median(nTp, 2) >= o.SegMinN; okDs = median(nDp, 2) >= o.SegMinN;
VTr(~okT, :) = NaN; VDr(~okDs, :) = NaN;
pre = tC < o.StimOnsetMs; post = ~pre;
% each segment's own pre-stimulus mean is taken as its zero (T - D should be 0 before onset)
VTr = VTr - mean(VTr(:, pre), 2); VDr = VDr - mean(VDr(:, pre), 2);
VT = VTr; VD = VDr;
if o.TimeMedian > 1, VT = movmedian(VT, o.TimeMedian, 2); VD = movmedian(VD, o.TimeMedian, 2); end
dT = max(0, VT); dD = max(0, -VD);
% threshold from the typical pre-stimulus noise of a segment (after the median), not
% from the most extreme value: the few segments with only 3-6 points would set it
sdPre = std([VT(:, pre); VD(:, pre)], 0, 2); sdPre = sdPre(isfinite(sdPre));
thr = o.SegThrSD * median(sdPre);
qv = [dT(:, post); dD(:, post)]; qv = qv(isfinite(qv));
top = prctile(qv, o.CMaxPrct); if ~(top > thr), top = 2 * thr; end
% pixels
pkT = discretize(aTp, eT); pkD = discretize(aDp, eD);
inT = mT > 0 & ~isnan(pkT); inD = mD > 0 & ~isnan(pkD);
inT(inT) = okT(pkT(inT)); inD(inD) = okDs(pkD(inD));
gapT = min(abs(aTp - eT(2:end-1)), [], 2) < 1.0; gapD = min(abs(aDp - eD(2:end-1)), [], 2) < 1.0;
if numel(eT) <= 2, gapT = false(size(aTp)); end
if numel(eD) <= 2, gapD = false(size(aDp)); end
sup = zeros(H * W, 1); sup(inT) = mT(inT); sup(inD) = mD(inD);
sup((gapT & mT > 0) | (gapD & mD > 0)) = 0;
dT0 = dT; dT0(~isfinite(dT0)) = 0; dD0 = dD; dD0(~isfinite(dD0)) = 0;
pT = pkT(inT); pD = pkD(inD);
    function f = fieldAt(t)
        f = zeros(H * W, 1); f(inT) = dT0(pT, t); f(inD) = dD0(pD, t); f = reshape(f, H, W);
    end
M.field = @fieldAt;
M.sup = reshape(sup, H, W);
% dots: value of their own segment
isT = M.arm == 1; V = zeros(numel(M.xs), nT);
ad = ([M.xs(isT) M.ys(isT)] - s) * uT'; k = discretize(min(max(ad, 0), LT), eT); ok = ~isnan(k);
tmp = zeros(nnz(isT), nT); tmp(ok, :) = dT0(k(ok), :); V(isT, :) = tmp;
ad = ([M.xs(~isT) M.ys(~isT)] - s) * uD'; k = discretize(min(max(ad, 0), LD), eD); ok = ~isnan(k);
tmp = zeros(nnz(~isT), nT); tmp(ok, :) = dD0(k(ok), :); V(~isT, :) = tmp;
M.V = V; M.G = V; M.thr = thr; M.top = top;
M.seg = struct('lenPx', segL, 'edgesT', eT, 'edgesD', eD, 'VT', VT, 'VD', VD, 'VTraw', VTr, 'VDraw', VDr, ...
    'nPtsT', median(nTp, 2), 'nPtsD', median(nDp, 2), 'okT', okT, 'okD', okDs);
fprintf('segments of %.1f widths (%.0f px): target %d (%d with >= %d points), distractor %d (%d) | thr %.3g top %.3g\n', ...
    o.SegW, segL, numel(eT) - 1, nnz(okT), o.SegMinN, numel(eD) - 1, nnz(okDs), thr, top);
end

function e = segEdges(L, segL)
e = 0:segL:L;
if L - e(end) > 0.5 * segL, e(end+1) = L; else, e(end) = L; end
if numel(e) < 2, e = [0 L]; end
end

function [V, n] = segMean(D, k, nS)
nT = size(D, 2); V = nan(nS, nT); n = zeros(nS, nT);
for t = 1:nT
    ok = ~isnan(k) & isfinite(D(:, t));
    if ~any(ok), continue; end
    n(:, t) = accumarray(k(ok), 1, [nS 1]);
    sm = accumarray(k(ok), D(ok, t), [nS 1]);
    v = sm ./ n(:, t); v(n(:, t) == 0) = NaN; V(:, t) = v;
end
end
