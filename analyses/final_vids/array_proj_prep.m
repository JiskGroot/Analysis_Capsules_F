function [E2, M] = array_proj_prep(E, P, ids, g, maxPx, minN, opt)
% ARRAY_PROJ_PREP  Per-array activity projected onto the example stimulus (2026-12-18, user: "project
% all activities towards this example stimulus; taking the whole array position and project that").
% For every array x stimulus group (Nilson: colour pair; Figaro: layout group) the array's sites
% are projected exactly as in the smooth movies (point cache P, GC-normalised projection), and
% together they make one square:
%   centre = median projected RF centre of the array's sites in that layout
%   side   = larger of the 10-90th percentile ranges of those centres in x and y, >= 46 px
%   value  = mean normalised activity of those sites in each time bin (P.Vm)
% Squares with fewer than minN sites, off the image, or further than maxPx from the object
% (Figaro, as the smooth movies' drop_far_rfs reach) are left out. A pixel shows the mean of all
% squares that cover it. Nothing synthesized; no spatial smoothing beyond the squares.
%   E   : activity cache (image, time bins, colour scale)   ids: chan, grp per point of P
%   g   : densify_geometry (for the distance to the object)
%   opt (2026-12-18, nested squares): .wN = weight squares by number of sites, .soft = taper
%   fraction of the edges (square_weights.m), .combine = 'mean' (default) or 'max' (combine_squares.m)
if nargin < 7 || isempty(opt), opt = struct(); end
if ~isfield(opt, 'wN'), opt.wN = false; end, if ~isfield(opt, 'soft'), opt.soft = 0; end
if ~isfield(opt, 'combine'), opt.combine = 'mean'; end
H = E.H; W = E.W;
arr = ceil(ids.chan / 64);
[key, ~, j] = unique([arr(:) ids.grp(:)], 'rows');
nK = size(key, 1);
cx = accumarray(j, P.X(:), [nK 1], @median); cy = accumarray(j, P.Y(:), [nK 1], @median);
n = accumarray(j, 1, [nK 1]);
rng10 = @(v) diff(prctile(v, [10 90]));
sx = accumarray(j, P.X(:), [nK 1], rng10); sy = accumarray(j, P.Y(:), [nK 1], rng10);
side = max(46, max(sx, sy));
inImg = cx >= 1 & cx <= W & cy >= 1 & cy <= H;
d = inf(nK, 1);
d(inImg) = g.dObj(sub2ind([H W], round(cy(inImg)), round(cx(inImg))));
keep = n >= minN & inImg & d <= maxPx;
k = find(keep); nSq = numel(k);
% values: mean over the square's points per bin
Vm = P.Vm; Vm(~isfinite(Vm)) = 0;
A = sparse(j, 1:numel(j), 1, nK, numel(j));
Vsq = (A * Vm) ./ n; Vsq = Vsq(k, :);
% pixel x square incidence (weights: taper x number of sites when opt.wN)
[rr, cc, vv] = square_weights(cx(k), cy(k), side(k), H, W, opt.soft);
wq = ones(nSq, 1); if opt.wN, wq = n(k) / median(n(k)); end
Pm = sparse(rr, cc, vv .* wq(cc), H * W, nSq);
den = full(sum(Pm, 2)); q = find(den > 0);
E2 = E;
E2.xs = cx(k); E2.ys = cy(k); E2.isSyn = false(nSq, 1); E2.arm = zeros(nSq, 1);
E2.Vs = Vsq; E2.V = max(0, Vsq); E2.G = E2.V; E2.Gs = Vsq;
pix = sub2ind([H W], round(cy(k)), round(cx(k)));
K = struct('c', 0, 'u', (1:nSq)', 'pix', pix, 'q', q, 'den', ones(numel(q), 1), ...
    'cov', min(1, den(q) / max(1e-12, min(1, median(den(q))))), 'Pm', Pm(q, :), 'Pden', den(q), 'combine', opt.combine);
M = struct('kind', 'field', 'sigma', 1, 'keep', (1:nSq)', 'cls', {{K}});
fprintf('array_proj_prep: %d squares (%d arrays x %d groups; %d dropped: %d < %d sites, %d off image, %d far), side median %.0f px\n', ...
    nSq, numel(unique(key(:, 1))), numel(unique(key(:, 2))), nK - nSq, nnz(n < minN), minN, nnz(~inImg), nnz(inImg & d > maxPx), median(side(k)));
end
