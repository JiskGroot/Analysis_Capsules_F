function E = scale_att_own(E, s, varargin)
% SCALE_ATT_OWN  Attention (T-D) at each distance from the cue relative to its own end level
% (2026-12-23, user: one fixed threshold made positions with a weak end level, near the cue, light up
% late although their modulation starts first). Like the half-maximum times of the GC analysis:
%   L(a)   = mean pooled profile (E.G of the target arm) at distance a over LateMs
%   V, G   -> V / L, G / L; thr = Half (drawn from half the end level), top = 1 (end level)
% L is not allowed below Floor x its maximum, so places with almost no attention are not blown up.
% The noise rule is kept: E.G must also pass the pre-stimulus threshold E.thr x Noise in the original
% units. Colours then show WHEN attention arrives, not how strong it is.
p = inputParser; p.addParameter('LateMs', [300 500]); p.addParameter('Half', 0.5); p.addParameter('Floor', 0.35); p.addParameter('Noise', 1);
p.parse(varargin{:}); o = p.Results;
a = hypot(E.xs - s(1), E.ys - s(2)); late = E.tC >= o.LateMs(1) & E.tC <= o.LateMs(2);
i1 = find(E.arm == 1); l1 = mean(double(E.G(i1, late)), 2, 'omitnan');
[ag, ~, k] = unique(round(a(i1) / 4) * 4); Lg = smoothdata(accumarray(k, l1, [], @mean), 'gaussian', 7);
Lg = max(Lg, o.Floor * max(Lg));
L = interp1(ag, Lg, min(max(a, ag(1)), ag(end)));
pass = double(E.G) > E.thr * o.Noise;
E.V = double(E.V) ./ L; E.G = double(E.G) ./ L .* pass;
E.own = struct('a', ag, 'L', Lg, 'thrAbs', E.thr * o.Noise); E.thr = o.Half; E.top = 1;
end
