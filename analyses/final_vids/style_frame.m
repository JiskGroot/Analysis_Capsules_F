function fr = style_frame(E, P, t, S)
% STYLE_FRAME  Render bin t of exported clean-movie data E in style S (RGB, H x W x 3).
% P = style_prep(E). Values/gates/thresholds are exactly those of the clean movies;
% only the drawing differs.
H = E.H; W = E.W;
post = E.tw(t, 1) >= 0;
bgc = reshape(P.bgc, 1, 1, 3);
switch S.base
    case 'stim'
        if post, fr = E.img; else, fr = repmat(bgc, H, W); end
    case 'dim'
        if post, fr = 0.6 * E.img; else, fr = repmat(0.6 * bgc, H, W); end
    case 'dark'
        fr = 0.03 * ones(H, W, 3);
        if post, fr = paint(fr, P.obj, [0.11 0.11 0.13]); fr = paint(fr, P.edge, [0.42 0.42 0.45]); end
    case 'paper'
        fr = 0.97 * ones(H, W, 3);
        if post, fr = paint(fr, P.obj, [0.86 0.86 0.86]); fr = paint(fr, P.edge, [0.55 0.55 0.55]); end
end
thr = E.thr; top = E.top;
v = E.V(:, t); g = E.G(:, t);
z = clamp((v - thr) / (top - thr));
gA = clamp((g - thr) / (0.3 * (top - thr)));
aa = gA .* min(1, v / thr);
on = gA > 0 & v > 0 & isfinite(v);
armCol = isfield(S, 'armCol') && S.armCol && strcmp(E.kind, 'att');

% ---- smooth underlay / bands
if S.under > 0 || strcmp(S.dots, 'bands')
    f = E.field(t);
    zf = clamp((f - thr) / (top - thr));
    if strcmp(S.dots, 'bands')
        nb = 6; q = min(nb - 1, floor(zf * nb));
        A = double(f > thr) .* (E.sup > 0.5) * 0.85;
        colF = cmapRGB(S.cmap, (q + 0.6) / nb, []);
        e = (q ~= circshift(q, 1, 1) | q ~= circshift(q, 1, 2)) & A > 0;
        A(e) = 1; colF = reshape(colF, [], 3); colF(e(:), :) = colF(e(:), :) * 0.55; colF = reshape(colF, H, W, 3);
    else
        A = clamp((f - thr) / (0.6 * (top - thr))) .* E.sup * S.under;
        if armCol, colF = cmapArm(S.cmap, zf, E.armMap); else, colF = reshape(cmapRGB(S.cmap, zf(:), []), H, W, 3); end
        if isfield(S, 'underBlur') && S.underBlur > 0
            gk = fspecial('gaussian', 6 * S.underBlur + 1, S.underBlur);
            A2 = imfilter(A, gk, 'replicate'); colF = imfilter(colF .* A, gk, 'replicate') ./ max(A2, eps); A = max(A, 0.6 * A2);
        end
    end
    fr = fr .* (1 - A) + colF .* A;
end

% ---- signed, no fading (activity only, 2026-12-10, S.signed = true): every unit is
% drawn at full opacity in every frame; its own signed value sets the colour on a
% diverging scale: neutral pale at spontaneous, pale yellow -> orange -> deep red
% up to E.top, pale -> deep blue down to E.bot. Strongest dots are drawn on top.
if isfield(E, 'Vs') && isfield(S, 'signed') && S.signed
    u = double(E.Vs(:, t)); ok = isfinite(u);
    [col, mag] = divColour(u(ok), E.top, E.bot);
    [~, so] = sort(mag); x = E.xs(ok); y = E.ys(ok);
    r0 = E.dotPx * 0.75 / 2 * S.dotScale;
    fr = splat(fr, x(so), y(so), r0 * ones(nnz(ok), 1), col(so, :), 0.95 * ones(nnz(ok), 1), S.dots);
    return
end

% ---- suppression (activity only, 2026-12-10): dots whose signed gate field is below
% -thrNeg, coloured light -> deep blue by own value from -thrNeg to bot (mirror of the
% positive rule); drawn first, so active dots lie on top. S.neg = false switches it off.
if isfield(E, 'Vs') && ~(isfield(S, 'neg') && ~S.neg) && any(strcmp(S.dots, {'disc', 'soft'}))
    vn = -E.Vs(:, t); gn = -E.Gs(:, t); tN = E.thrNeg; bN = -E.bot;
    onN = gn > tN & vn > 0 & isfinite(vn);
    if any(onN)
        zN = clamp((vn(onN) - tN) / (bN - tN));
        aN = clamp((gn(onN) - tN) / (0.3 * (bN - tN))) .* min(1, vn(onN) / tN);
        ckN = [0.62 0.84 1.00; 0.25 0.62 1.00; 0.02 0.40 0.92]; tkN = [0 0.5 1];
        colN = [interp1(tkN, ckN(:, 1), zN), interp1(tkN, ckN(:, 2), zN), interp1(tkN, ckN(:, 3), zN)];
        [~, so] = sort(zN); xN = E.xs(onN); yN = E.ys(onN);
        r0 = E.dotPx * 0.75 / 2 * S.dotScale;
        fr = splat(fr, xN(so), yN(so), r0 * ones(nnz(onN), 1), colN(so, :), 0.9 * aN(so), S.dots);
    end
end

if ~any(on) || strcmp(S.dots, 'none') || strcmp(S.dots, 'bands'), return; end
x = E.xs(on); y = E.ys(on); zz = z(on); al = aa(on); arm = E.arm(on);
if armCol, col = cmapRGB(S.cmap, zz, arm); else, col = cmapRGB(S.cmap, zz, []); end
[~, so] = sort(zz); x = x(so); y = y(so); zz = zz(so); al = al(so); col = col(so, :);
r0 = E.dotPx * 0.75 / 2 * S.dotScale;     % radius equivalent to the movies' scatter marker
switch S.dots
    case {'disc', 'soft'}
        fr = splat(fr, x, y, r0 * ones(size(x)), col, 0.9 * al, S.dots);
    case 'size'
        r = r0 * (0.25 + 1.0 * zz);
        if isfield(S, 'fixedCol'), col = repmat(S.fixedCol, numel(x), 1); end
        fr = splat(fr, x, y, r, col, 0.95 * al, 'soft');
    case 'paperdot'
        a2 = al .* (0.3 + 0.7 * zz);
        fr = splat(fr, x, y, r0 * ones(size(x)), col, 0.95 * a2, 'disc');
    case 'glow'
        L = zeros(H, W, 3);
        L = glowAcc(L, x, y, r0, col, al * S.gain);
        fr = 1 - (1 - fr) .* (1 - min(1, L));
    case 'hex'
        fr = tiles(fr, P.hexId, P.hexGap, P.dotHex(on), E, v(on), g(on), S, arm, armCol);
    case 'voronoi'
        fr = tiles(fr, P.vorId, P.vorGap, P.dotVor(on), E, v(on), g(on), S, arm, armCol);
end
end

% ---------------------------------------------------------------------------
function fr = tiles(fr, idMap, gapMap, dotTile, E, v, g, S, arm, armCol)
thr = E.thr; top = E.top;
nT = max(idMap(:));
ok = dotTile > 0;
vm = accumarray(dotTile(ok), v(ok), [nT 1], @mean, 0);
gm = accumarray(dotTile(ok), g(ok), [nT 1], @mean, 0);
am = accumarray(dotTile(ok), arm(ok), [nT 1], @(q) mode(q), 0);
zt = clamp((vm - thr) / (top - thr));
at = clamp((gm - thr) / (0.3 * (top - thr))) .* min(1, vm / thr) * 0.9;
if armCol, ct = cmapRGB(S.cmap, zt, max(am, 1)); else, ct = cmapRGB(S.cmap, zt, []); end
pix = idMap > 0;
id = idMap(pix);
A = zeros(size(idMap)); A(pix) = at(id);
A(gapMap) = A(gapMap) * 0.4;
C = zeros(numel(idMap), 3); C(pix, :) = ct(id, :);
C = reshape(C, [size(idMap) 3]);
fr = fr .* (1 - A) + C .* A;
end

function L = glowAcc(L, x, y, r0, col, a)
[H, W, ~] = size(L);
s1 = 0.55 * r0; s2 = 1.9 * r0; R = ceil(3 * s2);
for i = 1:numel(x)
    xs = max(1, floor(x(i) - R)):min(W, ceil(x(i) + R));
    ys = max(1, floor(y(i) - R)):min(H, ceil(y(i) + R));
    if isempty(xs) || isempty(ys), continue; end
    d2 = (xs - x(i)).^2 + (ys' - y(i)).^2;
    w = a(i) * max(exp(-d2 / (2 * s1^2)), 0.35 * exp(-d2 / (2 * s2^2)));
    L(ys, xs, :) = max(L(ys, xs, :), w .* reshape(col(i, :), 1, 1, 3));   % max blend: no pile-up to white
end
end

function fr = splat(fr, x, y, r, col, a, prof)
[H, W, ~] = size(fr);
for i = 1:numel(x)
    R = ceil(r(i) * 1.6) + 1;
    xs = max(1, floor(x(i) - R)):min(W, ceil(x(i) + R));
    ys = max(1, floor(y(i) - R)):min(H, ceil(y(i) + R));
    if isempty(xs) || isempty(ys), continue; end
    d = sqrt((xs - x(i)).^2 + (ys' - y(i)).^2);
    if strcmp(prof, 'soft'), w = 1 ./ (1 + exp((d - r(i)) / max(0.6, 0.2 * r(i))));
    else, w = clamp(r(i) + 0.5 - d); end
    w = a(i) * w;
    fr(ys, xs, :) = fr(ys, xs, :) .* (1 - w) + reshape(col(i, :), 1, 1, 3) .* w;
end
end

function fr = paint(fr, m, c)
for k = 1:3, ch = fr(:, :, k); ch(m) = c(k); fr(:, :, k) = ch; end
end

function y = clamp(x), y = min(1, max(0, x)); end

function [C, mag] = divColour(u, top, bot)
% diverging colour for signed activity: 0 = spontaneous (neutral pale), +1 = top, -1 = bot
s = zeros(size(u)); s(u > 0) = u(u > 0) / top; s(u < 0) = u(u < 0) / abs(bot);
s = max(-1, min(1, s)); mag = abs(s);
[ck, tk] = divStops();
C = [interp1(tk, ck(:, 1), s), interp1(tk, ck(:, 2), s), interp1(tk, ck(:, 3), s)];
end

function C = cmapArm(name, zf, armMap)
[H, W] = size(zf);
C = reshape(cmapRGB(name, zf(:), max(1, armMap(:))), H, W, 3);
end

function C = cmapRGB(name, z, arm)
z = z(:);
switch name
    case 'hot'
        ck = [0.55 0.00 0.00; 0.90 0.10 0.05; 1.00 0.55 0.05; 1.00 0.95 0.30]; tk = [0 0.35 0.7 1];
    case 'inferno'
        ck = [87 16 110; 188 55 84; 249 142 9; 252 255 164] / 255; tk = [0 0.35 0.7 1];
    case 'green'
        ck = [0.05 0.30 0.10; 0.15 0.80 0.30; 0.60 1.00 0.60; 0.95 1.00 0.95]; tk = [0 0.4 0.8 1];
    case 'warm'
        ck = [1 0.80 0.40; 1 0.92 0.70]; tk = [0 1];
    case 'pub'
        ck = repmat([46 184 84] / 255, 2, 1); tk = [0 1];
    case 'red'
        ck = [0.80 0.20 0.10; 0.80 0.20 0.10]; tk = [0 1];
end
C = [interp1(tk, ck(:, 1), z), interp1(tk, ck(:, 2), z), interp1(tk, ck(:, 3), z)];
if ~isempty(arm)
    arm = arm(:);
    d = arm == 2;
    switch name
        case 'green'
            ckD = [0.30 0.08 0.40; 0.62 0.30 0.85; 0.88 0.70 1.00; 1.00 0.95 1.00]; tkD = [0 0.4 0.8 1];
        case 'pub'
            ckD = repmat([140 71 184] / 255, 2, 1); tkD = [0 1];
        otherwise
            ckD = [0.10 0.15 0.50; 0.20 0.40 0.95; 0.50 0.80 1.00; 0.85 0.97 1.00]; tkD = [0 0.35 0.7 1];
    end
    C(d, :) = [interp1(tkD, ckD(:, 1), z(d)), interp1(tkD, ckD(:, 2), z(d)), interp1(tkD, ckD(:, 3), z(d))];
end
end
