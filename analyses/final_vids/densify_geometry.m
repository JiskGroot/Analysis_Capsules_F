function g = densify_geometry(E)
% DENSIFY_GEOMETRY  Full capsule of each arm, reconstructed from the stimulus image of an
% attention / decoder export (2026-12-10). Used by densify_export and RUN_DENSE_F.
%
% The two arms are drawn in two flat colours. For each colour: axis = principal axis of
% its pixels; the two axes cross at the shared start point s0; the arm runs from s0 to the
% furthest pixel minus half a width; half width = 99.5th percentile of the pixels'
% distance to the axis. Pixels within half a width of the segment belong to that arm
% (where the capsules overlap near s0: the arm with the nearer axis). So the part of an
% arm hidden under the other arm at the start is included.
% Arm 1 (target) / arm 2 (distractor) colours are taken from the real dots' arm labels.
%
% g.arm   H x W, 0 = background, 1 = target arm, 2 = distractor arm
% g.obj   H x W logical, on either arm
% g.dObj  H x W, distance (px) to the nearest object pixel (0 on the object)
% g.s0, g.e (2 x 2, row = arm), g.halfW, g.col (2 x 3 arm colours)
H = E.H; W = E.W;
im = reshape(E.img, [], 3);
bgc = squeeze(E.img(5, 5, :))';
[u, ~, j] = unique(round(im * 1000), 'rows');
c = accumarray(j, 1);
isBg = all(abs(u / 1000 - bgc) < 0.01, 2);
c(isBg) = 0;
[~, o] = sort(c, 'descend'); o = o(1:2);        % the two arm colours (largest non-background)
assert(all(c(o) > 2000), 'densify_geometry: arm colours not found');
r = ~E.isSyn & E.arm > 0;
xi = min(W, max(1, round(E.xs(r)))); yi = min(H, max(1, round(E.ys(r))));
pixCol = j(sub2ind([H W], yi, xi)); armR = E.arm(r);
votes = [nnz(pixCol == o(1) & armR == 1) - nnz(pixCol == o(1) & armR == 2), ...
         nnz(pixCol == o(2) & armR == 1) - nnz(pixCol == o(2) & armR == 2)];
if votes(2) > votes(1), o = o([2 1]); end       % o(1) = target colour
[PX, PY] = meshgrid(1:W, 1:H);
ax = struct('m', {}, 'u', {});
for a = 1:2
    q = [PX(j == o(a)) PY(j == o(a))];
    m = mean(q, 1); [V, D] = eig(cov(q)); [~, k] = max(diag(D));
    ax(a).m = m; ax(a).u = V(:, k)'; ax(a).q = q;
end
% crossing of the two axes = shared start
A = [ax(1).u' -ax(2).u']; b = (ax(2).m - ax(1).m)';
tt = A \ b; s0 = ax(1).m + tt(1) * ax(1).u;
e = zeros(2, 2); hw = zeros(2, 1);
for a = 1:2
    u1 = ax(a).u; pr = (ax(a).q - s0) * u1';
    if median(pr) < 0, u1 = -u1; pr = -pr; end
    pp = abs((ax(a).q - s0) * [-u1(2); u1(1)]);
    hw(a) = prctile(pp, 99.5);
    e(a, :) = s0 + (max(pr) - hw(a)) * u1;
end
dSeg = zeros(H * W, 2);
P = [PX(:) PY(:)];
for a = 1:2
    v = e(a, :) - s0; L2 = v * v';
    t = min(1, max(0, ((P - s0) * v') / L2));
    dSeg(:, a) = sqrt(sum((P - (s0 + t * v)).^2, 2));
end
inA = dSeg <= hw';
arm = zeros(H * W, 1);
arm(inA(:, 1) & ~inA(:, 2)) = 1; arm(inA(:, 2) & ~inA(:, 1)) = 2;
both = all(inA, 2); [~, nearer] = min(dSeg(both, :), [], 2); arm(both) = nearer;
g.arm = reshape(arm, H, W);
g.obj = g.arm > 0;
g.dObj = bwdist(g.obj);
g.s0 = s0; g.e = e; g.halfW = hw; g.col = u(o, :) / 1000;
end
