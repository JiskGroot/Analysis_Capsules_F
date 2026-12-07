function P = style_prep(E)
% Static maps for style_frame: background colour, object mask/outline, hex and
% Voronoi (RF mosaic) tile maps.
H = E.H; W = E.W;
P.bgc = squeeze(E.img(5, 5, :))';
P.obj = any(abs(E.img - reshape(P.bgc, 1, 1, 3)) > 0.04, 3);
P.obj = bwareaopen(P.obj, 50);
P.edge = imdilate(bwperim(P.obj), strel('disk', 1));

% ---- hex lattice (pointy top), centre spacing ~1.6 dot diameters
s = max(8, E.dotPx * 1.6); R = s / sqrt(3);
[PX, PY] = meshgrid(1:W, 1:H);
[hq, hr] = hexRound(PX(:), PY(:), R);
[dq, dr] = hexRound(E.xs, E.ys, R);
cx = R * sqrt(3) * (hq + hr / 2); cy = R * 1.5 * hr;
dx = abs(PX(:) - cx); dy = abs(PY(:) - cy);
hn = max(dx / (sqrt(3) / 2 * R), (0.5 * dx + sqrt(3) / 2 * dy) / (sqrt(3) / 2 * R));
kp = hq * 100003 + hr; kd = dq * 100003 + dr;
[uk, ~, dotHex] = unique(kd);                 % only tiles that contain dots
[tf, loc] = ismember(kp, uk);
P.hexId = zeros(H, W); P.hexId(tf) = loc(tf);
P.hexGap = reshape(hn > 0.84, H, W);
P.dotHex = dotHex;

% ---- Voronoi mosaic of the dot positions, cut at 1.3 dot diameters
gq = 0.9 * E.dotPx;                            % merge dots closer than ~1 dot into one cell
xi = min(W, max(1, round(round(E.xs / gq) * gq))); yi = min(H, max(1, round(round(E.ys / gq) * gq)));
lin = sub2ind([H W], yi, xi);
[ul, ~, dotVor] = unique(lin);
seed = false(H, W); seed(ul) = true;
[Dd, IDX] = bwdist(seed);
lut = zeros(H * W, 1); lut(ul) = 1:numel(ul);
id = lut(IDX); id(Dd > 1.5 * E.dotPx) = 0;
if strcmp(E.kind, 'att'), id(E.sup < 0.3) = 0; end
P.vorId = reshape(id, H, W);
P.vorGap = (P.vorId ~= circshift(P.vorId, 1, 1)) | (P.vorId ~= circshift(P.vorId, 1, 2));
P.dotVor = dotVor;
end

function [q, r] = hexRound(x, y, R)
qf = (sqrt(3) / 3 * x - 1 / 3 * y) / R; rf = (2 / 3 * y) / R;
xc = qf; zc = rf; yc = -xc - zc;
rx = round(xc); ry = round(yc); rz = round(zc);
ddx = abs(rx - xc); ddy = abs(ry - yc); ddz = abs(rz - zc);
a = ddx > ddy & ddx > ddz; rx(a) = -ry(a) - rz(a);
b = ~a & ddy > ddz; ry(b) = -rx(b) - rz(b);
c = ~a & ~b; rz(c) = -rx(c) - ry(c);
q = rx; r = rz;
end
