function [E, nDrop] = drop_far_rfs(E, g, maxPx, dropSyn, linkPx)
% DROP_FAR_RFS  Remove dots of exported clean-movie frame data E whose position lies
% further than maxPx from the object (arm capsules of g = densify_geometry(...)).
% With dropSyn = true the synthetic fill dots of the clean movies are removed too,
% so only real RFs remain (as in the Nilson clean movies, which have none).
%
% 2026-12-10 (user: "Figaro has some RFs that are not even close to the objects, those
% can be removed"): Figaro V1 has a group of real RFs 300-450 px from the object while
% no Nilson V1 RF lies beyond 172 px. The runners pass maxPx = the largest distance of
% any real Nilson RF of the same area (nilson_reach), so Figaro covers the same extent.
%
% Islands: Figaro's far RFs come in isolated clusters (one array position each). With
% linkPx > 0, real dots are linked when closer than linkPx; only connected groups that
% reach the object (a dot within linkPx of it) are kept, so islands separated from the
% main cloud by a gap wider than linkPx go, however far out they are.
if nargin < 4, dropSyn = false; end
if nargin < 5, linkPx = 0; end
xi = min(E.W, max(1, round(E.xs))); yi = min(E.H, max(1, round(E.ys)));
d = g.dObj(sub2ind([E.H E.W], yi, xi));
off = E.xs < 1 | E.xs > E.W | E.ys < 1 | E.ys > E.H;
keep = d <= maxPx & ~off;
if dropSyn, keep = keep & ~E.isSyn; end
if linkPx > 0
    r = find(keep & ~E.isSyn);
    G = graph(squareform(pdist([E.xs(r) E.ys(r)]) < linkPx) & ~eye(numel(r)));
    comp = conncomp(G);
    good = unique(comp(d(r) <= linkPx));
    isl = r(~ismember(comp, good));
    keep(isl) = false;
    if any(E.isSyn & keep)            % synthetic dots near a removed island go too
        s = find(E.isSyn & keep); kr = find(keep & ~E.isSyn);
        [~, dn] = knnsearch([E.xs(kr) E.ys(kr)], [E.xs(s) E.ys(s)]);
        keep(s(dn > linkPx)) = false;
    end
end
nDrop = nnz(~keep);
f = {'xs', 'ys', 'arm', 'isSyn'};
for i = 1:numel(f), E.(f{i}) = E.(f{i})(keep); end
vf = {'V', 'G', 'Vs', 'Gs'};
for i = 1:numel(vf), if isfield(E, vf{i}), E.(vf{i}) = E.(vf{i})(keep, :); end, end
end
