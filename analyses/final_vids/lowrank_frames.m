function [L, info] = lowrank_frames(P, preMask, varargin)
% LOWRANK_FRAMES  Denoise a space x time matrix by projecting every frame onto
% its dominant spatial patterns (2026-12-04, display versions of the movies).
%
%   L(:, t) = U_k * (U_k' * P(:, t))
%
% U_k are the first k left singular vectors of P (all frames). The amplitude at
% frame t is computed from frame t alone, so nothing is mixed across time bins:
% the temporal resolution is exactly that of the input bins and nothing can
% appear before it is in the data. Only the spatial pattern is shared.
%
% Rank: components whose singular value is above RankFac x the noise floor.
% The noise floor is the largest singular value of the pre-stimulus frames
% (preMask), scaled by sqrt(nT / nPre) to the length of the whole matrix.
% k is clipped to [KMin KMax]; 'Rank' forces a value.

p = inputParser;
p.addParameter('RankFac', 1.5);
p.addParameter('KMin', 2);
p.addParameter('KMax', 8);
p.addParameter('Rank', []);
p.parse(varargin{:});
o = p.Results;

P0 = P; bad = ~isfinite(P0); P0(bad) = 0;
[U, S, ~] = svd(P0, 'econ');
s = diag(S);
sPre = svd(P0(:, preMask));
noiseS = sPre(1) * sqrt(size(P0, 2) / nnz(preMask));
if isempty(o.Rank)
    k = min(o.KMax, max(o.KMin, nnz(s > o.RankFac * noiseS)));
else
    k = o.Rank;
end
Uk = U(:, 1:k);
L = Uk * (Uk' * P0);
L(all(bad, 2), :) = NaN;
info = struct('k', k, 's', s, 'noiseS', noiseS, 'varExpl', sum(s(1:k).^2) / sum(s.^2));
end
