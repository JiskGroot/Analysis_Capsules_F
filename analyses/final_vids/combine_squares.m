function v = combine_squares(Pm, Pden, src, mode)
% COMBINE_SQUARES  Pixel values from the square values src (nSq x nT) for the array movies.
%   'mean' : weighted mean of the covering squares (weights = Pm entries)
%   'max'  : the covering square with the largest |value| (upper envelope; 2026-12-18 option
%            against holes where a small inactive array sits inside a large active one)
if nargin < 4 || isempty(mode) || strcmp(mode, 'mean')
    v = (Pm * src) ./ Pden; return
end
B = spones(Pm); [nP, nSq] = size(B); v = zeros(nP, size(src, 2));
for t = 1:size(src, 2)
    s = src(:, t); c = max(abs(s)) + 1;
    hi = full(max(B * spdiags(s + c, 0, nSq, nSq), [], 2)) - c;     % largest value
    lo = c - full(max(B * spdiags(c - s, 0, nSq, nSq), [], 2));     % smallest value
    v(:, t) = hi; neg = -lo > hi; v(neg, t) = lo(neg);
end
end
