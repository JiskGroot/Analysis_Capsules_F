function [E, info] = densify_export(E, nTarget, varargin)
% DENSIFY_EXPORT  Add synthetic dots to exported clean-movie frame data (2026-12-09/10).
%
%   [E, info] = densify_export(E, nTarget, 'Geom', densify_geometry(Eatt), 'K', 4)
%
% E        frame data from render_att_clean / make_activity_movie_clean ('Export', true)
% nTarget  wanted number of dots per class (e.g. the Nilson real-RF counts), a struct
%          with fields named after the classes below (see densify_classes).
% Geom     arm capsules from densify_geometry (an attention export of the same stimulus)
%
% Classes (a synthetic dot only ever averages real dots of its own class):
%   attention / decoder: arm1 = target arm, arm2 = distractor arm
%   activity:            objT / objD = RF centre on the target / distractor arm,
%                        bg = RF centre off the object
%
% Method
%   1. The old synthetic fill dots of the clean movies are dropped; only real RFs are kept.
%   2. Positions: uniform random in the class's region (sub-pixel jitter).
%      - arm classes (att/dec arm1/arm2, act objT/objD): the full capsule of that arm
%        (densify_geometry), start to end -- also where real RFs are missing, e.g. at
%        the start of the arm (2026-12-10: whole leg filled).
%      - bg: off the object, only where the 4th-nearest real background RF is within
%        ReachPx in (x, y, DistWeight x distance-to-object) space.
%   3. Neighbours and values: the K nearest real dots of the same class; for bg the
%      distance includes DistWeight x the difference in distance to the object, so a
%      background dot borrows only from background RFs at a similar distance from the
%      object, never from RFs just off the edge that still see the object (2026-12-10).
%      Per 10-ms bin the new dot's value and gate = inverse-distance-weighted (1/d^Power)
%      mean of the neighbours' final displayed values. For activity the SIGNED values
%      (Vs, Gs) are averaged and V, G are their positive parts, so suppressed neighbours
%      pull a new dot down instead of being clipped to zero first (2026-12-10).
%      Mode 'copy' (default since 2026-12-10, user: "only dots, similar to Nilson"):
%      instead of the mean, each new dot takes the full time course of ONE of its K
%      neighbours, drawn with probability proportional to the same 1/d^Power weights.
%      The expected value equals the weighted mean, but neighbouring dots differ the way
%      real RFs do, so the fill reads as separate dots instead of a smooth smear.
%      Mode 'mean' gives the earlier weighted-mean fill. RUN_DENSE_F uses copy with K 8,
%      Power 0 (each of the 8 nearest equally likely): Figaro has ~15x fewer real RFs than
%      Nilson, so with 4 distance-weighted neighbours one RF's colour covered whole patches.
%      DistTol > 0 (2026-12-10, activity): neighbours are only real dots at the same
%      distance from the object (|dObj difference| <= DistTol), the K nearest of those in
%      (x, y); each new dot copies one of them with P ~ exp(-d^2 / 2 Sigma^2) (location
%      weight). Background dots go only where >= ReachK such dots lie within ReachPx.
%      See sameDistFill below. With Mode 'mean' + Iterative (2026-12-10, activity): the value
%      is the 1/d^Power-weighted mean of the K nearest same-class same-distance dots, and
%      new dots are made in batches nearest-first, each batch using real + earlier new dots.
%      Noise (2026-12-10, user: fill "blends in too cleanly"): value = weighted mean +
%      Noise x (one REAL same-class same-distance neighbour, drawn with P ~ weight, minus
%      the weighted mean of the K nearest real ones), i.e. part of a real unit's own
%      deviation from its neighbourhood (full time course) is added. Taken from real units
%      so it does not shrink as the iterative fill moves away from the data.
%      PosBins (pos_bins): new-dot positions are drawn so real + new follow Nilson's
%      spatial distribution (in object-relative coordinates) within the fillable region.
%   4. Dot size is scaled down with the density (sqrt rule of the clean movies, min 4 px).
p = inputParser;
p.addParameter('Geom', []);
p.addParameter('K', 4);
p.addParameter('Seed', 1);
p.addParameter('ReachPx', 46);      % background: reach in (x, y, w*dObj) space
p.addParameter('DistWeight', 2);    % weight of the distance-to-object difference (bg)
p.addParameter('Power', 2);         % inverse-distance weight power (0 = plain mean)
p.addParameter('Mode', 'copy', @(s) any(strcmp(s, {'copy', 'mean'})));
p.addParameter('ReachK', 4);        % background region: the ReachK-th neighbour must be within ReachPx
p.addParameter('DistTol', 0);       % >0: neighbours only real dots with |dObj - dObj(new)| <= DistTol px
p.addParameter('Sigma', 0);         % >0: Gaussian location weights exp(-d^2 / 2 Sigma^2) instead of 1/d^Power
p.addParameter('Iterative', false); % DistTol path, Mode mean: new dots may use earlier new dots as neighbours
p.addParameter('PosBins', []);      % pos_bins output: new-dot positions follow Nilson's distribution
p.addParameter('Batch', 50);
p.addParameter('Noise', 0);         % Mode mean: value = mean + Noise x (one neighbour - mean), neighbour P ~ weight        % Iterative: new dots made per step (nearest-to-data first)
p.parse(varargin{:});
o = p.Results;
assert(~isempty(o.Geom), 'densify_export: pass ''Geom'', densify_geometry(attention export)');
g = o.Geom;
rng(o.Seed);
H = E.H; W = E.W;
E0 = E;
signed = isfield(E, 'Vs');

keep = ~E.isSyn;
f = {'xs', 'ys', 'arm', 'isSyn'};
for i = 1:numel(f), E.(f{i}) = E.(f{i})(keep); end
vf = {'V', 'G'}; if signed, vf = [vf {'Vs', 'Gs'}]; end
for i = 1:numel(vf), E.(vf{i}) = E.(vf{i})(keep, :); end
nOld = numel(keep);

[lab, cls, regionOf] = densify_classes(E, g);
[PX, PY] = meshgrid(1:W, 1:H); PX = PX(:); PY = PY(:);
xi = min(W, max(1, round(E.xs))); yi = min(H, max(1, round(E.ys)));
dR = g.dObj(sub2ind([H W], yi, xi));

out = struct('xs', E.xs, 'ys', E.ys, 'arm', E.arm, 'isSyn', E.isSyn);
for i = 1:numel(vf), out.(vf{i}) = E.(vf{i}); end
info = struct('class', {}, 'nReal', {}, 'nNew', {}, 'regionPx', {});
for c = 1:numel(cls)
    m = lab == c; nR = nnz(m);
    nNew = max(0, nTarget.(cls{c}) - nR);
    info(c).class = cls{c}; info(c).nReal = nR; info(c).nNew = 0; info(c).regionPx = 0;
    if nNew == 0 || nR < max(o.K, o.ReachK), continue; end
    isBg = strcmp(cls{c}, 'bg');
    mi = find(m);
    if o.DistTol > 0                                % same-distance neighbours, location weights
        X = struct(); for i = 1:numel(vf), X.(vf{i}) = E.(vf{i})(mi, :); end
        pb = []; if ~isempty(o.PosBins), pb = o.PosBins.(cls{c}); end
        [q, Xn, info(c).regionPx] = sameDistFill(E.xs(m), E.ys(m), dR(m), X, regionOf{c}, g.dObj, ...
            nNew, isBg, o, H, W, pb);
        nNew = size(q, 1);
        if nNew == 0, continue; end
        for i = 1:numel(vf), out.(vf{i}) = [out.(vf{i}); Xn.(vf{i})]; end
        am = E.arm(m);
        out.xs = [out.xs; q(:, 1)]; out.ys = [out.ys; q(:, 2)];
        out.arm = [out.arm; repmat(am(1), nNew, 1)]; out.isSyn = [out.isSyn; true(nNew, 1)];
        info(c).nNew = nNew;
        continue
    end
    wz = o.DistWeight * isBg;                       % third coordinate only for background
    R = [E.xs(m) E.ys(m) wz * dR(m)];
    cand = find(regionOf{c});
    if isBg
        [~, dC] = knnsearch(R, [PX(cand) PY(cand) wz * g.dObj(cand)], 'K', o.ReachK);
        cand = cand(dC(:, end) <= o.ReachPx);
    end
    info(c).regionPx = numel(cand);
    if isempty(cand), continue; end
    pick = cand(randi(numel(cand), nNew, 1));
    q = [PX(pick) PY(pick)] + rand(nNew, 2) - 0.5;  % sub-pixel jitter
    qi = sub2ind([H W], min(H, max(1, round(q(:, 2)))), min(W, max(1, round(q(:, 1)))));
    [idx, dq] = knnsearch(R, [q wz * g.dObj(qi)], 'K', o.K);
    if o.Power > 0, w = 1 ./ max(dq, 1) .^ o.Power; else, w = ones(size(dq)); end
    w = w ./ sum(w, 2);
    if strcmp(o.Mode, 'copy')                       % one neighbour per new dot, P ~ weight
        kk = sum(rand(nNew, 1) > cumsum(w, 2), 2) + 1; kk = min(kk, o.K);
        src = idx(sub2ind(size(idx), (1:nNew)', kk));
    end
    for i = 1:numel(vf)
        Xr = E.(vf{i})(mi, :);
        if strcmp(o.Mode, 'copy')
            Xn = Xr(src, :);
        else
            Xn = zeros(nNew, size(Xr, 2));
            for k = 1:o.K, Xn = Xn + w(:, k) .* Xr(idx(:, k), :); end
        end
        out.(vf{i}) = [out.(vf{i}); Xn];
    end
    am = E.arm(m);
    out.xs = [out.xs; q(:, 1)]; out.ys = [out.ys; q(:, 2)];
    out.arm = [out.arm; repmat(am(1), nNew, 1)]; out.isSyn = [out.isSyn; true(nNew, 1)];
    info(c).nNew = nNew;
end
if all([info.nNew] == 0)       % already at least as dense as the target: leave unchanged
    E = E0; E.densify = struct('info', info, 'K', o.K, 'nBefore', nOld, 'nKeptReal', nnz(keep), 'nAfter', nOld);
    fprintf('densify %s: no class below target, frame data unchanged (%d dots)\n', E.kind, nOld);
    return;
end
fn = fieldnames(out);
for i = 1:numel(fn), E.(fn{i}) = out.(fn{i}); end
if signed                      % displayed values = positive part of the averaged signed values
    E.V = max(0, E.Vs); E.G = max(0, E.Gs);
end
nNow = numel(E.xs);
E.dotPx = max(4, E.dotPx * sqrt(nOld / nNow));
E.densify = struct('info', info, 'K', o.K, 'nBefore', nOld, 'nKeptReal', nnz(keep), 'nAfter', nNow, ...
    'reachPx', o.ReachPx, 'distWeight', o.DistWeight, 'power', o.Power, 'mode', o.Mode, ...
    'distTol', o.DistTol, 'sigma', o.Sigma);
for c = 1:numel(info)
    fprintf('densify %s: %s real %d + new %d (%d candidate px)\n', E.kind, info(c).class, ...
        info(c).nReal, info(c).nNew, info(c).regionPx);
end
fprintf('densify %s: dots %d (with old fill) -> %d real + %d new = %d | dotPx %.1f\n', E.kind, nOld, nnz(keep), ...
    nNow - nnz(keep), nNow, E.dotPx);
end

function [q, Xn, nRegion] = sameDistFill(rx, ry, rd, X, region, dObj, nNew, isBg, o, H, W, pb)
% New dots of one class whose neighbours are only dots of the same class at the same
% distance from the object (|dObj difference| <= DistTol; on the arms all dObj are 0).
% (2026-12-10, user: same-distance neighbours, location weights; later: weighted average
% of the 4 or 8 nearest, object only from object, background only from background at
% roughly the same distance, iterative so synthesized units can feed the next ones.)
%   region (bg): pixels with at least ReachK same-distance REAL dots within ReachPx;
%   region (arms): the whole capsule of the arm.
%   Mode copy: each new dot copies ONE of its K nearest real neighbours, P ~ weight.
%   Mode mean: value = weighted mean of its K nearest neighbours, w = 1/d^Power (or
%     Gaussian if Sigma > 0). Iterative: new dots are made in batches of Batch, nearest
%     to the existing dots first; each batch may use real AND earlier new dots.
fn = fieldnames(X);
[PX, PY] = meshgrid(1:W, 1:H); PX = PX(:); PY = PY(:);
cand = find(region); R = [rx ry]; rd = rd(:);
if isBg
    ok = false(numel(cand), 1);
    for s = 1:4000:numel(cand)
        ii = s:min(numel(cand), s + 3999); ci = cand(ii);
        D = pdist2([PX(ci) PY(ci)], R);
        D(abs(dObj(ci) - rd') > o.DistTol) = Inf;
        ok(ii) = sum(D <= o.ReachPx, 2) >= o.ReachK;
    end
    cand = cand(ok);
end
nRegion = numel(cand);
q = zeros(0, 2); Xn = struct(); for i = 1:numel(fn), Xn.(fn{i}) = zeros(0, size(X.(fn{i}), 2)); end
if isempty(cand), return; end
if isempty(pb)
    pick = cand(randi(numel(cand), nNew, 1));
else                                      % P(pixel) ~ Nilson shortfall of its bin / valid px in bin
    b = pb.bin(cand); ok = b > 0;
    nb = accumarray(b(ok), 1, [numel(pb.short) 1]);
    w = zeros(numel(cand), 1); w(ok) = pb.short(b(ok)) ./ nb(b(ok));
    if sum(w) == 0, w = ones(numel(cand), 1); end
    pick = cand(randsample(numel(cand), nNew, true, w));
end
q = [PX(pick) PY(pick)] + rand(nNew, 2) - 0.5;
dq = dObj(pick);
iter = strcmp(o.Mode, 'mean') && o.Iterative;
if iter                                   % grow outward: nearest to the real dots first
    D = nearestSame(q, dq, R, rd, o.DistTol);
    [~, ord] = sort(min(D, [], 2)); q = q(ord, :); dq = dq(ord);
    B = o.Batch;
else
    B = 4000;
end
P = R; pd = rd; PV = X;                   % neighbour pool (grows when iterative)
good = false(nNew, 1); for i = 1:numel(fn), Xn.(fn{i}) = zeros(nNew, size(X.(fn{i}), 2)); end
for s = 1:B:nNew
    ii = s:min(nNew, s + B - 1);
    D = nearestSame(q(ii, :), dq(ii), P, pd, o.DistTol);
    K = min(o.K, size(P, 1));
    [dk, ik] = mink(D, K, 2);
    if o.Sigma > 0
        w = exp(-(dk .^ 2 - dk(:, 1) .^ 2) / (2 * o.Sigma ^ 2));
    elseif o.Power > 0
        w = 1 ./ max(dk, 1) .^ o.Power;
    else
        w = ones(size(dk));
    end
    w(~isfinite(dk)) = 0; sw = sum(w, 2); g1 = sw > 0; w = w ./ max(sw, eps);
    good(ii) = g1;
    if strcmp(o.Mode, 'copy')
        kk = sum(rand(numel(ii), 1) > cumsum(w, 2), 2) + 1; kk = min(kk, K);
        src = ik(sub2ind(size(ik), (1:numel(ii))', kk));
        for i = 1:numel(fn), Xn.(fn{i})(ii, :) = PV.(fn{i})(src, :); end
    else
        if o.Noise > 0                    % deviation of one REAL neighbour from the real local mean
            Dr = nearestSame(q(ii, :), dq(ii), R, rd, o.DistTol);
            Kr = min(o.K, size(R, 1)); [dr, ir] = mink(Dr, Kr, 2);
            wr = 1 ./ max(dr, 1) .^ max(o.Power, 0); wr(~isfinite(dr)) = 0;
            wr = wr ./ max(sum(wr, 2), eps);
            kk = sum(rand(numel(ii), 1) > cumsum(wr, 2), 2) + 1; kk = min(kk, Kr);
            src = ir(sub2ind(size(ir), (1:numel(ii))', kk));
        end
        for i = 1:numel(fn)
            Y = zeros(numel(ii), size(X.(fn{i}), 2));
            for k = 1:K, Y = Y + w(:, k) .* PV.(fn{i})(ik(:, k), :); end
            if o.Noise > 0
                Mr = zeros(size(Y)); for k = 1:Kr, Mr = Mr + wr(:, k) .* X.(fn{i})(ir(:, k), :); end
                Y = Y + o.Noise * (X.(fn{i})(src, :) - Mr);
                if min(X.(fn{i})(:)) >= 0, Y = max(Y, 0); end   % non-negative fields stay so
            end
            Xn.(fn{i})(ii, :) = Y;
        end
    end
    if iter                               % this batch joins the pool for the next one
        a = ii(g1);
        P = [P; q(a, :)]; pd = [pd; dq(a)]; %#ok<AGROW>
        for i = 1:numel(fn), PV.(fn{i}) = [PV.(fn{i}); Xn.(fn{i})(a, :)]; end
    end
end
q = q(good, :); for i = 1:numel(fn), Xn.(fn{i}) = Xn.(fn{i})(good, :); end
end

function D = nearestSame(q, dq, P, pd, tol)
% x-y distances from q to the pool, Inf where the distance to the object differs by > tol
D = pdist2(q, P);
D(abs(dq(:) - pd(:)') > tol) = Inf;
end
