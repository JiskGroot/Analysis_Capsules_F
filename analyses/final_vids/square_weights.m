function [rows, cols, vals] = square_weights(cx, cy, side, H, W, soft, okPix)
% SQUARE_WEIGHTS  Pixel x square incidence for the array movies (2026-12-18, user: a small array
% without activity inside a large active one left a hole in the middle; ways to improve).
%   soft = 0     : hard square, weight 1 over its pixels (as before)
%   soft = f > 0 : raised-cosine taper over the outer fraction f of the half-side (separable in x
%                  and y), so a square's weight falls to 0 at its edge and nested squares blend
%                  smoothly instead of leaving a hard-edged hole
%   okPix(p, i)  : optional function handle, true for pixels p square i may paint (own arm)
nSq = numel(cx); rows = cell(nSq, 1); cols = rows; vals = rows;
tap = @(u) (u <= 1 - soft) + (u > 1 - soft & u < 1) .* 0.5 .* (1 + cos(pi * (u - (1 - soft)) / max(soft, eps)));
for i = 1:nSq
    h = side(i) / 2;
    x0 = max(1, round(cx(i) - h)); x1 = min(W, round(cx(i) + h));
    y0 = max(1, round(cy(i) - h)); y1 = min(H, round(cy(i) + h));
    [YY, XX] = ndgrid(y0:y1, x0:x1); p = sub2ind([H W], YY(:), XX(:));
    if soft > 0, w = tap(abs(XX(:) - cx(i)) / h) .* tap(abs(YY(:) - cy(i)) / h); else, w = ones(numel(p), 1); end
    m = w > 1e-3;
    if nargin > 6 && ~isempty(okPix), m = m & okPix(p, i); end
    rows{i} = p(m); cols{i} = i * ones(nnz(m), 1); vals{i} = w(m);
end
rows = vertcat(rows{:}); cols = vertcat(cols{:}); vals = vertcat(vals{:});
end
