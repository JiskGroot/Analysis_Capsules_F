function C = obj_coords(g, H, W)
% OBJ_COORDS  Object-relative coordinates of every pixel (2026-12-10), so RF positions of
% two monkeys with different stimuli can be compared (used by pos_bins).
%   C.a     H*W x 1, nearest arm (1 target, 2 distractor; nearest axis segment)
%   C.t     position along that arm, 0 = shared start s0, 1 = arm end (not clamped)
%   C.p     signed distance from that arm's axis in half capsule widths;
%           positive = towards the other arm (inner side), negative = outer side
[PX, PY] = meshgrid(1:W, 1:H); P = [PX(:) PY(:)];
s0 = g.s0; T = zeros(H * W, 2); Pp = T; D = T;
for a = 1:2
    v = g.e(a, :) - s0; L = norm(v); u = v / L; n = [-u(2) u(1)];
    other = g.e(3 - a, :) - s0;
    if n * other' < 0, n = -n; end                 % + = side of the other arm
    T(:, a) = ((P - s0) * u') / L;
    Pp(:, a) = ((P - s0) * n') / g.halfW(a);
    tc = min(1, max(0, T(:, a)));
    D(:, a) = sqrt(sum((P - (s0 + tc * v)).^2, 2));
end
[~, C.a] = min(D, [], 2);
ix = sub2ind(size(T), (1:H * W)', C.a);
C.t = T(ix); C.p = Pp(ix);
end
