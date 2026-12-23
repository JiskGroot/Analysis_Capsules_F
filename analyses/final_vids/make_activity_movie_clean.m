function M = make_activity_movie_clean(outFile, plotFcn, copt, Tall, ALLCOORDS, ALLTAB, exampleStimNum, R, SNR, varargin)
% MAKE_ACTIVITY_MOVIE_CLEAN  "Clean" visual version of the activity movies
% (2026-12-03). Display only, not for statistics.
%
% The projected RF points and normalised activity come from the same plotting
% function as the standard movie (plotFcn = @plot_projected_activity_on_example_stim
% for Nilson, @plot_projected_activity_lines_v2 for Figaro; varargin is passed on
% unchanged, so site and stimulus selection are identical). Then:
%   1. temporal Gaussian smoothing per point (copt.TimeSigmaMs)
%   2. spatial Nadaraya-Watson field: Gaussian-weighted mean of nearby points
%      (copt.SigmaPx), faded out where there are no RFs
%   3. Style 'dots' (default, still looks like RF data): each RF point is drawn
%      as a dot, value = Blend x neighbour field at its position + (1-Blend) x
%      its own smoothed value, over a faint field underlay (UnderlayAlpha).
%      Style 'field': only the smooth field.
%   3b. copt.SynthOnObject (used for Figaro): extra KNN-synthesised dots on
%      both arms where real RFs are sparse (see the block below)
%   4. only activity above spontaneous is shown (hot colours); threshold =
%      copt.Margin x 99.5th percentile of the pre-stimulus field, colour max =
%      copt.TopPrct percentile of the post-stimulus field; dots only where the
%      field at their position passes the threshold, own value sets the colour
%
% 2026-12-04 (time resolution kept): no smoothing over time (TimeSigmaMs = 0; the
% 15-ms Gaussian of 12-03 made responses start ~10-20 ms early). Instead the
% spatial field of each 10-ms bin is projected onto the dominant spatial patterns
% of all bins (lowrank_frames.m): a frame's amplitude comes from that frame only.
% Dots = Gain x low-rank field at the dot + Gamma x the dot's own deviation from
% the field in the same bin; Gain is a fixed per-dot factor (static texture).
% Only frames inside copt.Window (default -50..500 ms) are written.
% copt.CacheFile: projected points/values are saved there on the first run and
% reused (the per-bin projection is the slow part).

d = struct('TimeSigmaMs', 0, 'SigmaPx', 22, 'Margin', 1.1, 'TopPrct', 99, ...
    'SupportFrac', 0.04, 'FrameRate', 10, 'Title', '', 'MinThr', 0.08, ...
    'Style', 'dots', 'Blend', 0.6, 'UnderlayAlpha', 0.3, 'DotPx', [], ...
    'SynthOnObject', false, 'SynthK', 8, 'SynthPrct', 85, 'SynthMin', 6, ...
    'TimeMedian', 3, 'CacheOnly', false, ...
    'LowRank', true, 'RankFac', 1.5, 'KMin', 4, 'KMax', 8, 'Rank', [], ...
    'Gamma', 0.3, 'GainAmp', 0.35, 'GainMs', [50 300], 'Window', [-50 500], ...
    'CacheFile', '', 'NoRender', false, 'Export', false);
fn = fieldnames(d);
for i = 1:numel(fn), if ~isfield(copt, fn{i}), copt.(fn{i}) = d.(fn{i}); end, end

nT = size(R.timeWindows, 1);
tw = double(R.timeWindows); tC = mean(tw, 2);

% ---- collect projected points and values per bin
if ~isempty(copt.CacheFile) && exist(copt.CacheFile, 'file') == 2
    Sc = load(copt.CacheFile, 'X', 'Y', 'Vm', 'tw');
    assert(isequal(Sc.tw, tw), 'cache %s has other time bins', copt.CacheFile);
    X = Sc.X; Y = Sc.Y; Vm = Sc.Vm;
    fprintf('Loaded projected points from %s\n', copt.CacheFile);
else
    X = []; Y = []; Vm = [];
    for tb = 1:nT
        h = plotFcn(Tall, ALLCOORDS, ALLTAB, exampleStimNum, R, SNR, 'TimeBin', tb, varargin{:});
        close(h.fig);
        if tb == 1
            X = double(h.X); Y = double(h.Y); Vm = nan(numel(X), nT);
        else
            assert(numel(h.X) == numel(X) && max(abs(double(h.X) - X)) < 1e-6, 'points changed between bins');
        end
        Vm(:, tb) = double(h.V);
    end
    if ~isempty(copt.CacheFile), save(copt.CacheFile, 'X', 'Y', 'Vm', 'tw'); end
end
if copt.CacheOnly, M = struct('nPts', numel(X)); fprintf('Cache only: %d points\n', numel(X)); return; end
nP = numel(X);

% ---- temporal smoothing
dt = median(diff(tC)); sg = copt.TimeSigmaMs / dt;
if sg > 0
    kx = -ceil(3*sg):ceil(3*sg); g = exp(-kx.^2 / (2*sg^2)); g = g / sum(g);
    for i = 1:nP
        v = Vm(i, :); ok = isfinite(v); v(~ok) = 0;
        Vm(i, :) = conv(v, g, 'same') ./ max(conv(double(ok), g, 'same'), eps);
    end
end

% ---- optional: extra dots on the object, synthesised by KNN
% Both arms are cut into cells (half a curve width along x full width). Cells
% with fewer real dots than the SynthPrct percentile of all cells (at least
% SynthMin) are topped up with dots at random positions inside the arm. Each
% synthetic dot = Blend x inverse-distance mean of its SynthK nearest real dots
% + (1-Blend) x the trace of one of those neighbours (keeps the texture).
nSyn = 0;
if copt.SynthOnObject
    toPx = @(q) [q(1) + 512, 384 - q(2)];
    Cg = ALLCOORDS.(sprintf('stim_%d', exampleStimNum));
    s0 = toPx(double(Cg.s(:))'); armEnd = {toPx(double(Cg.t_fig(:))'), toPx(double(Cg.t_back(:))')};
    if istable(ALLTAB), wid = double(ALLTAB{exampleStimNum, 7}); else, wid = double(ALLTAB(exampleStimNum, 7)); end
    rr = wid / 2; binW = wid / 2;
    rng(1);
    cells = {};   % {arm u, L, along edges, counts}
    allCnt = [];
    for ar = 1:2
        L = norm(armEnd{ar} - s0); u = (armEnd{ar} - s0) / L;
        aa = ([X Y] - s0) * u'; pp = ([X Y] - s0) * [-u(2); u(1)];
        inArm = aa >= 0 & aa <= L & abs(pp) <= rr;
        e = 0:binW:L; if e(end) < L, e(end+1) = L; end %#ok<AGROW>
        c = histcounts(aa(inArm), e);
        cells(end+1, :) = {u, L, e, c}; %#ok<AGROW>
        allCnt = [allCnt, c]; %#ok<AGROW>
    end
    target = max(copt.SynthMin, prctile(allCnt, copt.SynthPrct));
    xs = []; ys = [];
    for ar = 1:2
        [u, ~, e, c] = cells{ar, :}; nrm = [-u(2) u(1)];
        for b = 1:numel(c)
            nAdd = round(target - c(b));
            if nAdd <= 0, continue; end
            aq = e(b) + rand(nAdd, 1) * (e(b+1) - e(b));
            pq = (2 * rand(nAdd, 1) - 1) * 0.9 * rr;
            xs = [xs; s0(1) + aq * u(1) + pq * nrm(1)]; %#ok<AGROW>
            ys = [ys; s0(2) + aq * u(2) + pq * nrm(2)]; %#ok<AGROW>
        end
    end
    nSyn = numel(xs);
    if nSyn > 0
        [ux, ia] = unique(round([X Y]), 'rows');                 % distinct real positions
        Vu = Vm(ia, :);
        d2 = (xs - ux(:, 1)').^2 + (ys - ux(:, 2)').^2;           % nSyn x nUnique
        [ds, ord] = sort(d2, 2);
        K = min(copt.SynthK, size(ux, 1));
        nb = ord(:, 1:K); w = 1 ./ (sqrt(ds(:, 1:K)) + 5); w = w ./ sum(w, 2);
        donor = nb(sub2ind(size(nb), (1:nSyn)', randi(K, nSyn, 1)));
        Vs = zeros(nSyn, nT);
        for t = 1:nT
            v = Vu(:, t);
            Vs(:, t) = copt.Blend * sum(w .* v(nb), 2) + (1 - copt.Blend) * v(donor);
        end
        X = [X; xs]; Y = [Y; ys]; Vm = [Vm; Vs];
        nP = numel(X);
    end
    fprintf('Synthetic on-object dots: %d (target %.1f per cell of %.0f px, real median %.1f)\n', ...
        nSyn, target, binW, median(allCnt));
end

% ---- spatial weights (fixed positions)
W = 1024; H = 768;
xi = round(X); yi = round(Y);
in = xi >= 1 & xi <= W & yi >= 1 & yi <= H;
lin = sub2ind([H W], yi(in), xi(in));
r = ceil(3 * copt.SigmaPx); k = -r:r; gk = exp(-0.5 * (k / copt.SigmaPx).^2); gk = gk / sum(gk);
blur = @(A) conv2(conv2(A, gk, 'same'), gk', 'same');
cnt = blur(reshape(accumarray(lin, 1, [H*W 1]), H, W));
sup = min(1, max(0, (cnt / max(cnt(:)) - copt.SupportFrac) / (3 * copt.SupportFrac)));

fieldOf = @(v) blur(reshape(accumarray(lin, v(in), [H*W 1]), H, W)) ./ max(cnt, eps);

% ---- pooled field at every dot, per bin (no mixing across bins)
Pf = Vm;
for t = 1:nT
    f = fieldOf(Vm(:, t)); Pf(in, t) = f(lin);
end
isDots = strcmpi(copt.Style, 'dots');
Rs = Vm - Pf;                                    % own deviation from the field, same bin
if copt.TimeMedian > 1
    Pf = movmedian(Pf, copt.TimeMedian, 2); Rs = movmedian(Rs, copt.TimeMedian, 2);
end
lr = struct('k', 0, 'varExpl', 1);
if copt.LowRank
    Pin = Pf(in, :);
    [Lin, lr] = lowrank_frames(Pin, tw(:, 2) <= 0, 'RankFac', copt.RankFac, ...
        'KMin', copt.KMin, 'KMax', copt.KMax, 'Rank', copt.Rank);
    Lf = Pf; Lf(in, :) = Lin;
    gWin = tC >= copt.GainMs(1) & tC <= copt.GainMs(2);
    dev = mean(Vm(:, gWin), 2) - mean(Pf(:, gWin), 2);
    gn = 1 + copt.GainAmp * dev / (prctile(abs(dev(in)), 90) + eps);
    gn = min(1 + copt.GainAmp, max(1 - copt.GainAmp, gn));
    VD = gn .* Lf + copt.Gamma * Rs;
    fieldAt = @(t) fieldOf(Lf(:, t));
else
    Lf = Pf;
    VD = copt.Blend * Pf + (1 - copt.Blend) * Vm;
    fieldAt = @(t) fieldOf(Vm(:, t));
end
VD(~in, :) = NaN;

% ---- threshold and colour max
pre = find(tw(:, 2) <= 0); post = find(tC > 0);
samp = sup(:) > 0.5;
% (from the smooth field; dots are gated by the field at their position)
pv = [];
for t = pre(:)', f = fieldAt(t); pv = [pv; f(samp)]; end %#ok<AGROW>
thr = max(copt.MinThr, copt.Margin * prctile(pv, 99.5));
qv = [];
for t = post(1:3:end)', f = fieldAt(t); qv = [qv; f(samp)]; end %#ok<AGROW>
top = prctile(qv, copt.TopPrct);
if ~(top > thr), top = thr + 0.5; end
frames = find(tw(:, 1) >= copt.Window(1) & tw(:, 2) <= copt.Window(2))';
if copt.Export   % frame data for style_gallery.m, no movie
    G = zeros(nP, nT); Gs = G;
    for t = 1:nT, f = fieldAt(t); Gs(in, t) = f(lin); end
    G(in, :) = max(0, Gs(in, :));
    % suppression (2026-12-10): signed values and gate kept as Vs / Gs, with a mirrored
    % threshold (pre-stimulus 0.5th percentile) and colour minimum (post-stimulus
    % 100-TopPrct percentile), so styles can draw activity below spontaneous
    thrNeg = max(copt.MinThr, copt.Margin * abs(min(0, prctile(pv, 0.5))));
    bot = prctile(qv, 100 - copt.TopPrct);
    if ~(bot < -thrNeg), bot = -thrNeg - 0.5 * (top - thr); end
    [ux] = unique(lin);
    isS = false(nP, 1); isS(end - nSyn + 1:end) = true;
    M = struct('kind', 'act', 'W', W, 'H', H, 'img', im2double(render_stim_from_ALLCOORDS(ALLCOORDS, ALLTAB, exampleStimNum)), ...
        'tw', tw, 'tC', tC, 'frames', frames, 'thr', thr, 'top', top, 'xs', X(in), 'ys', Y(in), ...
        'V', max(0, VD(in, :)), 'G', G(in, :), 'arm', zeros(nnz(in), 1), 'isSyn', isS(in), ...
        'field', @(t) max(0, fieldAt(t)), 'sup', sup, 'armMap', [], ...
        'dotPx', min(12, max(4, 1.0 * sqrt(nnz(samp) / numel(ux)))), 'width', NaN, 'title', copt.Title, ...
        'Vs', VD(in, :), 'Gs', Gs(in, :), 'thrNeg', thrNeg, 'bot', bot);
    return;
end
if copt.NoRender
    M = struct('thr', thr, 'top', top, 'nPts', nP, 'nSyn', nSyn, 'tC', tC, 'tw', tw, 'X', X, 'Y', Y, ...
        'Vm', Vm, 'Pf', Pf, 'Lf', Lf, 'VD', VD, 'in', in, 'lr', lr, 'frames', frames, 'copt', copt);
    return;
end

ck = [0.55 0.00 0.00; 0.90 0.10 0.05; 1.00 0.55 0.05; 1.00 0.95 0.30];
tk = [0 0.35 0.7 1];
cmapf = @(z) [interp1(tk, ck(:, 1), z), interp1(tk, ck(:, 2), z), interp1(tk, ck(:, 3), z)];
img = im2double(render_stim_from_ALLCOORDS(ALLCOORDS, ALLTAB, exampleStimNum));
bg = 0.5 * ones(H, W, 3);
if isDots
    [ux] = unique(lin);
    if isempty(copt.DotPx), dpx = min(12, max(4, 1.0 * sqrt(nnz(samp) / numel(ux)))); else, dpx = copt.DotPx; end
    msz = (dpx * 0.75)^2;
    underA = copt.UnderlayAlpha;
else
    underA = 0.9;
end

vw = VideoWriter(outFile, 'MPEG-4'); vw.FrameRate = copt.FrameRate; vw.Quality = 95; open(vw);
fig = figure('Visible', 'off', 'Units', 'pixels', 'Position', [50 50 W H], 'Color', [0.5 0.5 0.5]);
ax = axes(fig, 'Units', 'normalized', 'Position', [0 0 1 1]);
fracOn = nan(nT, 1);
for t = frames
    if tw(t, 2) <= 0, base = bg; else, base = img; end
    f = fieldAt(t);
    A = min(1, max(0, (f - thr) / (0.6 * (top - thr)))) .* sup * underA;
    z = min(1, max(0, (f - thr) / (top - thr)));
    col = reshape(cmapf(z(:)), H, W, 3);
    fr = base .* (1 - A) + col .* A;
    cla(ax); image(ax, fr); axis(ax, 'off'); axis(ax, 'image'); hold(ax, 'on');
    if isDots
        vs = VD(:, t); gate = zeros(nP, 1); gate(in) = f(lin);
        gA = min(1, max(0, (gate - thr) / (0.3 * (top - thr))));
        on = in & gA > 0 & vs > 0;
        fracOn(t) = mean(gate(in) > thr);
        if any(on)
            zz = min(1, max(0, (vs(on) - thr) / (top - thr)));
            aa = gA(on) .* min(1, vs(on) / thr);
            [~, so] = sort(zz); xo = X(on); yo = Y(on);
            hs = scatter(ax, xo(so), yo(so), msz, cmapf(zz(so)), 'filled', 'MarkerEdgeColor', 'none');
            hs.MarkerFaceAlpha = 'flat'; hs.AlphaDataMapping = 'none'; hs.AlphaData = 0.9 * aa(so);
        end
    else
        fracOn(t) = mean(A(samp) > 0);
    end
    hold(ax, 'off');
    xlim(ax, [0.5 W + 0.5]); ylim(ax, [0.5 H + 0.5]);
    text(ax, 14, 14, sprintf('%d ms', round(tC(t))), 'Color', [1 1 1], 'FontSize', 16, ...
        'FontWeight', 'bold', 'VerticalAlignment', 'top');
    if ~isempty(copt.Title)
        text(ax, W - 14, 14, copt.Title, 'Color', [1 1 1], 'FontSize', 14, ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
    end
    drawnow;
    fi = getframe(ax);
    writeVideo(vw, imresize(fi.cdata, [H W]));
end
close(vw); close(fig);
M = struct('thr', thr, 'top', top, 'nPts', nP, 'nSyn', nSyn, 'fracOn', fracOn, 'tC', tC, 'tw', tw, ...
    'lr', lr, 'frames', frames, 'copt', copt);
fprintf('clean act (%s): %s | pts %d | thr %.3g top %.3g | on at 100-200 ms %.0f%%\n', copt.Style, outFile, nP, thr, top, ...
    100 * mean(fracOn(tC > 100 & tC < 200), 'omitnan'));
fprintf('  time: %d frames %d..%d ms (10-ms bins, label = bin centre), Gaussian sigma %g ms, running median %d bins, low rank k = %d (%.0f%% of variance)\n', ...
    numel(frames), tw(frames(1), 1), tw(frames(end), 2), copt.TimeSigmaMs, copt.TimeMedian, lr.k, 100 * lr.varExpl);
end
