function [E2, M] = att_array_prep(E, OUT, chanOfSite, maxPx, g, minN, margin, medBins, opt)
% ATT_ARRAY_PREP  Per-array attention (T - D) projected onto the example stimulus (2026-12-18, user:
% "do the same for the array movie attention"). Same idea as array_proj_prep.m for activity:
%   points = the post-affine attention points of the smooth attention movie (5-ms cache OUT from
%   build_att_fine.m): every site x layout (quartet) gives one point on the target arm (value T-D)
%   and one on the distractor arm (value D-T), as in the standard attention movies
%   square per array x layout x arm: centre = median position of the array's points, side = larger
%   10-90th percentile range in x and y (>= 46 px), value = mean over the array's sites
%   a square only paints pixels closer to its own arm (no cancelling of target and distractor
%   squares at the junction); a pixel shows the mean of the (signed) squares covering it; shown where that mean passes thr
%   time: the same running median as the smooth attention movie (medBins bins = +-20 ms)
%   threshold = margin x 99.5th percentile of |square value| before stimulus onset (the rule of
%   render_att_clean, on the squares), colour max = 98th percentile after onset
% Squares with < minN sites or further than maxPx from the object are left out. Nothing synthesized.
%   E          : attention export (cache_dense_5ms/<Mk>_att_<ar>.mat), for image, arm map and time
%   chanOfSite : channel of every site number used in OUT.bins.siteIdx (array = ceil(chan / 64))
%   opt (2026-12-18, nested squares, see square_weights.m): .wN = weight squares by their number of
%   sites, .soft = taper fraction of the square edges, .combine = 'mean' (default) or 'max'
%   (upper envelope of the covering squares)
if nargin < 9 || isempty(opt), opt = struct(); end
opt = fill_opt(opt);
H = E.H; W = E.W;
b = OUT.bins; nT = numel(b);
assert(nT == numel(E.tC) && isequal(double(vertcat(b.timeWindow)), double(E.tw)), 'attention cache and export differ in time');
b1 = b(1); site = double(b1.siteIdx); qd = double(b1.quartetIdx); st = double(b1.stream);
X = double(b1.x_px); Y = double(b1.y_px);
D = nan(numel(site), nT);
for t = 1:nT
    assert(isequal(b(t).siteIdx, b1.siteIdx) && isequal(b(t).stream, b1.stream), 'points change over bins');
    D(:, t) = double(b(t).delta);
end
D(st == 2, :) = -D(st == 2, :);            % distractor arm shows D - T
arr = ceil(chanOfSite(site) / 64); arr = arr(:);
[key, ~, j] = unique([arr qd st], 'rows'); nK = size(key, 1);
n = accumarray(j, 1, [nK 1]);
cx = accumarray(j, X, [nK 1], @median); cy = accumarray(j, Y, [nK 1], @median);
rng10 = @(v) diff(prctile(v, [10 90]));
side = max(46, max(accumarray(j, X, [nK 1], rng10), accumarray(j, Y, [nK 1], rng10)));
inImg = cx >= 1 & cx <= W & cy >= 1 & cy <= H;
d = inf(nK, 1); d(inImg) = g.dObj(sub2ind([H W], round(cy(inImg)), round(cx(inImg))));
keep = n >= minN & inImg & d <= maxPx; k = find(keep); nSq = numel(k);
D(~isfinite(D)) = 0;
A = sparse(j, 1:numel(j), 1, nK, numel(j));
Vsq = (A * D) ./ n; Vsq = Vsq(k, :);
if medBins > 1, Vsq = movmedian(Vsq, medBins, 2); end
% own arm per pixel: the arm of the nearest attention point (target-arm vs distractor-arm points)
pin = @(m) sub2ind([H W], min(H, max(1, round(Y(m)))), min(W, max(1, round(X(m)))));
mT = false(H, W); mT(pin(st == 1)) = true; mD = false(H, W); mD(pin(st == 2)) = true;
dT = bwdist(mT); dD = bwdist(mD);
own = 1 + (dD < dT);
% pixel = weighted mean of the covering squares, weight = 1 / pre-stimulus variance of the square
% (a square of one array x one layout with few trials is noisy; well-measured squares count more)
pre = E.tC < 0; post = ~pre;
wq = 1 ./ max(var(Vsq(:, pre), 0, 2), 1e-6); wq = min(4, max(0.25, wq / median(wq)));   % capped at 0.25..4x
if opt.wN, wq = wq .* n(k) / median(n(k)); end
okPix = @(p, i) own(p) == key(k(i), 3);
[rr, cc, vv] = square_weights(cx(k), cy(k), side(k), H, W, opt.soft, okPix);
Pm = sparse(rr, cc, vv .* wq(cc), H * W, nSq);
den = full(sum(Pm, 2)); q = find(den > 0);
% threshold on the pixel map, as the smooth movie sets it on its pooled map, from the well-covered
% pixels (total weight >= median); thinly covered pixels fade (opacity ~ weight / median weight)
% threshold / colour scale always from the hard squares (as the original version), so the soft
% footprint (opt.soft) only changes how squares blend on screen, not how much passes the threshold
if opt.soft > 0
    [r0, c0, v0] = square_weights(cx(k), cy(k), side(k), H, W, 0, okPix);
    P0 = sparse(r0, c0, v0 .* wq(c0), H * W, nSq); d0 = full(sum(P0, 2)); q0 = find(d0 > 0);
else
    P0 = Pm; d0 = den; q0 = q;
end
Vpix = combine_squares(P0(q0, :), d0(q0), Vsq, opt.combine);
wc = d0(q0) >= median(d0(q0));
dm = median(den(q));
thr = margin * prctile(abs(Vpix(wc, pre)), 99.5, 'all');
top = prctile(max(0, Vpix(wc, post)), 98, 'all'); if ~(top > thr), top = 2 * thr; end
E2 = E;
E2.xs = cx(k); E2.ys = cy(k); E2.isSyn = false(nSq, 1); E2.arm = key(k, 3);
E2.V = Vsq; E2.G = Vsq; E2.thr = thr; E2.top = top;   % no Vs: tri_movie attention (hot) mode
pix = sub2ind([H W], round(cy(k)), round(cx(k)));
K = struct('c', 0, 'u', (1:nSq)', 'pix', pix, 'q', q, 'den', ones(numel(q), 1), ...
    'cov', min(1, den(q) / dm), 'Pm', Pm(q, :), 'Pden', den(q), 'combine', opt.combine);
M = struct('kind', 'field', 'sigma', 1, 'keep', (1:nSq)', 'cls', {{K}});
fprintf('att_array_prep: weights %.2f..%.2f, ', min(wq), max(wq));
fprintf('att_array_prep: %d squares (target %d, distractor %d; arrays %s; %d dropped: %d < %d sites, %d far), side median %.0f px | thr %.3g top %.3g\n', ...
    nSq, nnz(key(k, 3) == 1), nnz(key(k, 3) == 2), mat2str(unique(key(k, 1))'), nK - nSq, nnz(n < minN), minN, ...
    nnz(inImg & d > maxPx), median(side(k)), thr, top);
end

function o = fill_opt(o)
d = struct('wN', false, 'soft', 0, 'combine', 'mean');
f = fieldnames(d); for i = 1:numel(f), if ~isfield(o, f{i}), o.(f{i}) = d.(f{i}); end, end
end
