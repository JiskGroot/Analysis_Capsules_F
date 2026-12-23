function [E2, M] = array_square_prep(E, R, minN)
% ARRAY_SQUARE_PREP  Per-array activity drawn as the array's RF square on the example stimulus
% (2026-12-18, user: "use the true RF squares on the example stimulus").
%   E    : activity cache of the area (image, time bins, colour scale)
%   R    : export_array_rf.m output: X, Y = true RF centre of every selected site on the example
%          stimulus (px), chan = channel, V = normalised activity per bin for that stimulus
%   minN : arrays with fewer sites are not drawn
% Square of an array: centred on the median RF centre of its sites, side = the larger of the
% 10-90th percentile ranges of the centres in x and y (at least 46 px = one capsule width).
% Value = mean normalised activity of the array's sites in that bin (no smoothing, nothing
% synthesized). Where squares overlap the smaller one is drawn on top; all borders are drawn.
% Returns E2 (E with the sites as units) and M for tri_movie (field_value group branch).
H = E.H; W = E.W;
ok = isfinite(R.X) & isfinite(R.Y) & isfinite(R.chan);
arr = ceil(R.chan / 64);
A = unique(arr(ok))'; sq = zeros(0, 5);   % [array x0 x1 y0 y1]
for a = A
    s = ok & arr == a;
    if nnz(s) < minN, continue; end
    cx = median(R.X(s)); cy = median(R.Y(s));
    side = max([46, diff(prctile(R.X(s), [10 90])), diff(prctile(R.Y(s), [10 90]))]);
    sq(end + 1, :) = [a, cx - side / 2, cx + side / 2, cy - side / 2, cy + side / 2]; %#ok<AGROW>
end
[~, o] = sort(sq(:, 3) - sq(:, 2), 'descend'); sq = sq(o, :);
[PX, PY] = meshgrid(1:W, 1:H);
mapImg = zeros(H, W); bord = false(H, W);
for k = 1:size(sq, 1)
    in = PX >= sq(k, 2) & PX <= sq(k, 3) & PY >= sq(k, 4) & PY <= sq(k, 5);
    mapImg(in) = k;                                  % smaller squares overwrite larger ones
    bord = bord | (in & ~imerode(in, ones(5)));
end
u = find(ok & ismember(arr, sq(:, 1)));
[~, grp] = ismember(arr(u), sq(:, 1));
E2 = E;
E2.xs = R.X; E2.ys = R.Y; E2.isSyn = false(numel(R.X), 1); E2.arm = zeros(numel(R.X), 1);
E2.Vs = R.V; E2.V = max(0, R.V); E2.G = E2.V; E2.Gs = R.V; E2.chan = R.chan;
q = find(mapImg > 0);
pix = sub2ind([H W], min(H, max(1, round(R.Y(u)))), min(W, max(1, round(R.X(u)))));
K = struct('c', 0, 'u', u, 'pix', pix, 'q', q, 'den', ones(numel(q), 1), 'cov', ones(numel(q), 1), ...
    'grp', grp, 'map', mapImg(q), 'nG', size(sq, 1), 'soft', 0);
M = struct('kind', 'field', 'sigma', 1, 'keep', u, 'cls', {{K}}, 'seamPix', find(bord), 'squares', sq);
M.labels = struct('x', num2cell(sq(:, 2) + 14), 'y', num2cell(sq(:, 4) + 14), 'str', arrayfun(@(a) sprintf('%d', a), sq(:, 1), 'UniformOutput', false));
n = accumarray(grp, 1, [size(sq, 1) 1]);
fprintf('array squares: %s\n', strjoin(arrayfun(@(k) sprintf('A%d n=%d side %.0f px', sq(k, 1), n(k), sq(k, 3) - sq(k, 2)), 1:size(sq, 1), 'UniformOutput', false), ', '));
end
