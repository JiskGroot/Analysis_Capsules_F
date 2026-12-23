function M = tri_mesh(E, g, varargin)
% TRI_MESH  Triangle mosaic of REAL units only (2026-12-15, user: "no fake datapoints,
% average over pieces of area with an even number of datapoints, small triangles that
% fill an area"). Nothing is synthesized: every triangle shows the plain mean of a set of
% real units.
% Classes as densify_classes (activity: target arm / distractor arm / background;
% attention: arm 1 / arm 2); no triangle mixes classes.
%
% Mode 'equal' (default): equal-count pieces, shaped by the data
%   arms:       units sorted along the arm and cut into runs of N (N even). Each run is a
%               slab across the full arm width, from halfway to the previous run to
%               halfway to the next (at most Ext px beyond its own units, so long gaps
%               stay empty). The slab is cut by its diagonal into 2 triangles, and its
%               units by the same line into 2 halves of N/2: each triangle = mean of N/2.
%               Diagonals alternate, so the arm reads as a strip of triangles.
%   background: units split into groups of N by recursive median cuts along the wider
%               axis (k-d split; equal counts, so small pieces where units are dense);
%               Delaunay triangles between the group centres (edges <= MaxEdge px);
%               each triangle = mean of the 3N units of its 3 corner groups.
% Mode 'hex': hexagons (radius HexR px) clipped to each class region, each = mean of the
%   real units inside; fewer than MinN units -> empty.
% Mode 'lattice': fixed equal-size triangles (side = Side px; on the arms, one capsule
%   width along x the full width across), each = mean of the real units inside it;
%   triangles with fewer than MinN units stay empty.
%
% Returns M.id (H x W triangle index per pixel, 0 = none), M.gap (seam pixels),
% M.A (nTri x nUnits sparse averaging matrix: triangle values = M.A * V), M.cnt (units
% per triangle), M.keep (real units used).
p = inputParser;
p.addParameter('Mode', 'equal');
p.addParameter('N', 8);              % units per slab (arms) / group (background), even
p.addParameter('MaxEdge', 92);       % px, background Delaunay edges
p.addParameter('Ext', 46);           % px, how far an arm slab may reach beyond its units
p.addParameter('Side', 46);          % px, lattice triangle size
p.addParameter('MinN', 3);
p.addParameter('HexR', 14);         % px, hexagon centre-to-corner (Mode 'hex')           % lattice: fewer units -> empty
p.parse(varargin{:}); o = p.Results;
H = E.H; W = E.W; HW = H * W;
keep = find(~E.isSyn & all(isfinite(E.V), 2));
[lab, cls, regionOf] = densify_classes(E, g);
[PX, PY] = meshgrid(1:W, 1:H); PX = PX(:); PY = PY(:);
id = zeros(HW, 1); members = {};
for c = 1:numel(cls)
    u = keep(lab(keep) == c);
    if numel(u) < o.MinN, continue; end
    q = find(regionOf{c});
    isArm = c <= 2;
    if strcmp(o.Mode, 'hex')            % hexagons of radius HexR px, mean of units inside
        [hq, hr] = hexRound(E.xs(u), E.ys(u), o.HexR); [pq, pr] = hexRound(PX(q), PY(q), o.HexR);
        [pid, mem] = byCell(hq * 100003 + hr + 1e9, pq * 100003 + pr + 1e9, o.MinN);
    elseif isArm
        [su, pu] = armST(g, c, E.xs(u), E.ys(u)); [sq, pq] = armST(g, c, PX(q), PY(q));
        if strcmp(o.Mode, 'equal'), [pid, mem] = armEqual(su, pu, sq, pq, o);
        else, [pid, mem] = armLattice(su, pu, sq, pq, 2 * g.halfW(c), o); end
    else
        if strcmp(o.Mode, 'equal'), [pid, mem] = bgEqual(E.xs(u), E.ys(u), PX(q), PY(q), o);
        else, [pid, mem] = bgLattice(E.xs(u), E.ys(u), PX(q), PY(q), o); end
    end
    mem = cellfun(@(k) u(k), mem, 'UniformOutput', false);
    ok = pid > 0; id(q(ok)) = numel(members) + pid(ok);
    members = [members; mem(:)]; %#ok<AGROW>
end
cnt = cellfun(@numel, members);
ii = repelem((1:numel(members))', cnt); jj = vertcat(members{:});
M.A = sparse(ii, jj, repelem(1 ./ max(cnt, 1), cnt), numel(members), numel(E.xs));
id = reshape(id, H, W);
M.id = id; M.nTri = numel(members); M.cnt = cnt; M.keep = keep; M.N = o.N; M.mode = o.Mode;
M.gap = ((id ~= circshift(id, 1, 1)) | (id ~= circshift(id, 1, 2))) & id > 0;
end

% ------------------------------------------------------------------ arms
function [s, p] = armST(g, a, x, y)
% s = px along arm a from the shared start, p = across in half widths
v = g.e(a, :) - g.s0; L = norm(v); uu = v / L; n = [-uu(2) uu(1)];
P = [x(:) y(:)] - g.s0;
s = P * uu'; p = (P * n') / g.halfW(a);
end

function [pid, mem] = armEqual(su, pu, sq, pq, o)
[~, ord] = sort(su); n = o.N; m = max(1, floor(numel(su) / n));
runs = cell(m, 1);
for r = 1:m
    k = (r - 1) * n + 1 : r * n; if r == m, k = (r - 1) * n + 1 : numel(su); end
    runs{r} = ord(k);
end
lo = cellfun(@(k) min(su(k)), runs); hi = cellfun(@(k) max(su(k)), runs);
a = zeros(m, 1); b = a;
for r = 1:m
    if r == 1, a(r) = lo(r) - o.Ext; else, a(r) = max((hi(r - 1) + lo(r)) / 2, lo(r) - o.Ext); end
    if r == m, b(r) = hi(r) + o.Ext; else, b(r) = min((hi(r) + lo(r + 1)) / 2, hi(r) + o.Ext); end
end
pid = zeros(numel(sq), 1); mem = cell(2 * m, 1);
for r = 1:m
    dg = diagFun(r, a(r), b(r));
    k = runs{r}; d = pu(k) - dg(su(k)); [~, s2] = sort(d); h = floor(numel(k) / 2);
    mem{2 * r - 1} = k(s2(1:h)); mem{2 * r} = k(s2(h + 1:end));
    in = sq >= a(r) & sq < b(r);
    up = pq(in) >= dg(sq(in));
    t = zeros(nnz(in), 1); t(~up) = 2 * r - 1; t(up) = 2 * r; pid(in) = t;
end
end

function f = diagFun(r, a, b)
% slab diagonal across the full width (p from -1 to +1), alternating direction
if mod(r, 2), f = @(s) -1 + 2 * (s - a) / (b - a); else, f = @(s) 1 - 2 * (s - a) / (b - a); end
end

function [pid, mem] = armLattice(su, pu, sq, pq, Ls, o)
s0 = min(sq); idx = @(s, p) 2 * floor((s - s0) / Ls) + 1 + ...
    (p >= diagLat(floor((s - s0) / Ls), mod(s - s0, Ls) / Ls));
tu = idx(su, max(-1, min(1, pu))); tq = idx(sq, pq);
[pid, mem] = byCell(tu, tq, o.MinN);
end

function d = diagLat(r, f)
d = -1 + 2 * f; odd = mod(r, 2) == 1; d(odd) = 1 - 2 * f(odd);
end

% ------------------------------------------------------------------ background
function [pid, mem] = bgEqual(x, y, qx, qy, o)
G = kdGroups((1:numel(x))', x, y, o.N);
cx = cellfun(@(k) mean(x(k)), G); cy = cellfun(@(k) mean(y(k)), G);
[~, iu] = unique(round([cx cy]), 'rows', 'stable'); cx = cx(iu); cy = cy(iu);
T = delaunay(cx, cy);
L = max([hypot(cx(T(:, 1)) - cx(T(:, 2)), cy(T(:, 1)) - cy(T(:, 2))), ...
         hypot(cx(T(:, 2)) - cx(T(:, 3)), cy(T(:, 2)) - cy(T(:, 3))), ...
         hypot(cx(T(:, 3)) - cx(T(:, 1)), cy(T(:, 3)) - cy(T(:, 1)))], [], 2);
T = T(L <= o.MaxEdge, :);
TR = triangulation(T, cx, cy);
pid = pointLocation(TR, qx, qy); pid(isnan(pid)) = 0;
G = G(iu); mem = cell(size(T, 1), 1);
for k = 1:size(T, 1), mem{k} = [G{T(k, 1)}; G{T(k, 2)}; G{T(k, 3)}]; end
end

function [pid, mem] = bgLattice(x, y, qx, qy, o)
s = o.Side; h = s * sqrt(3) / 2;
x0 = min([x; qx]) - s; y0 = min([y; qy]) - s;
nr = ceil((max([y; qy]) - y0) / h) + 2; nc = ceil((max([x; qx]) - x0) / s) + 2;
[C, R] = meshgrid(0:nc, 0:nr);
LX = x0 + C(:) * s + mod(R(:), 2) * s / 2; LY = y0 + R(:) * h;
TR = triangulation(delaunay(LX, LY), LX, LY);
tq = pointLocation(TR, qx, qy); tq(isnan(tq)) = 0;
tu = pointLocation(TR, x, y); tu(isnan(tu)) = 0;
[pid, mem] = byCell(tu, tq, o.MinN);
end

% ------------------------------------------------------------------ shared
function [pid, mem] = byCell(tu, tq, minN)
% keep cells with >= minN units; renumber 1..K; pixels of dropped cells -> 0
[uc, ~, j] = unique(tu(tu > 0)); k = find(tu > 0);
mem = accumarray(j, k, [], @(v) {v});
ok = cellfun(@numel, mem) >= minN; uc = uc(ok); mem = mem(ok);
[tf, loc] = ismember(tq, uc); pid = zeros(size(tq)); pid(tf) = loc(tf);
end

function G = kdGroups(u, x, y, n)
% equal-count groups: recursive split at a multiple of n along the wider axis
m = floor(numel(u) / n);
if m <= 1, G = {u(:)}; return; end
if range(x) >= range(y), [~, s] = sort(x); else, [~, s] = sort(y); end
k = floor(m / 2) * n; a = s(1:k); b = s(k + 1:end);
G = [kdGroups(u(a), x(a), y(a), n); kdGroups(u(b), x(b), y(b), n)];
end

function [q, r] = hexRound(x, y, R)
% axial hex coordinates (pointy top), as style_prep
qf = (sqrt(3) / 3 * x - 1 / 3 * y) / R; rf = (2 / 3 * y) / R;
xc = qf; zc = rf; yc = -xc - zc;
rx = round(xc); ry = round(yc); rz = round(zc);
ddx = abs(rx - xc); ddy = abs(ry - yc); ddz = abs(rz - zc);
a = ddx > ddy & ddx > ddz; rx(a) = -ry(a) - rz(a);
b = ~a & ddy > ddz; ry(b) = -rx(b) - rz(b);
c = ~a & ~b; rz(c) = -rx(c) - ry(c);
q = rx; r = rz;
end
