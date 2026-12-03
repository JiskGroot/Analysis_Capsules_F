function [t0, prm] = en_fit_onsets(t, Y, mode, rng_, start)
% Logistic onset fits for the columns of Y (time x width), as en_nature_compute.m:
% y = b + a / (1 + exp(-(t - t0) / s)); b and a solved linearly, t0 and log(s) searched.
% mode 'shared' (one s for all columns) or 'free'. t0 = NaN when a <= 0, t0 outside
% 0-450 ms or s outside 3-150 ms. prm = [b a t0 s] per column.
t = double(t(:));  use = t >= rng_(1) & t <= rng_(2);  t = t(use);  Y = double(Y(use, :));  nW = size(Y, 2);
if nargin < 5 || any(~isfinite(start)), start = [150 200 250]; else, start = start(:)'; end
opt = optimset('Display', 'off', 'MaxFunEvals', 2000, 'MaxIter', 2000, 'TolX', 1e-3, 'TolFun', 1e-8);
t0 = nan(1, nW);  prm = nan(nW, 4);
switch mode
    case 'free'
        for w = 1:nW
            best = Inf;
            for s0 = unique([start(min(w, end)) 150 250])
                q = fminsearch(@(q) sse1(q, t, Y(:, w)), [s0 log(20)], opt);  e = sse1(q, t, Y(:, w));
                if e < best, best = e; qb = q; end
            end
            [~, ba] = sse1(qb, t, Y(:, w));  prm(w, :) = [ba' qb(1) exp(qb(2))];
        end
    case 'shared'
        if numel(start) ~= nW, start = repmat(200, 1, nW); end
        best = Inf;
        for sh = [0 -40 40]
            q = fminsearch(@(q) sseShared(q, t, Y), [start + sh, log(20)], opt);  e = sseShared(q, t, Y);
            if e < best, best = e; qb = q; end
        end
        [~, BA] = sseShared(qb, t, Y);
        for w = 1:nW, prm(w, :) = [BA(:, w)' qb(w) exp(qb(end))]; end
end
for w = 1:nW
    if prm(w, 2) > 0 && prm(w, 3) > 0 && prm(w, 3) < 450 && prm(w, 4) > 3 && prm(w, 4) < 150, t0(w) = prm(w, 3); end
end
end

function [e, ba] = sse1(q, t, y)
g = 1 ./ (1 + exp(-(t - q(1)) / exp(q(2))));  M = [ones(size(t)) g];
warning('off', 'MATLAB:rankDeficientMatrix');  ba = M \ y;
e = sum((y - M * ba).^2);
end

function [e, BA] = sseShared(q, t, Y)
nW = size(Y, 2);  e = 0;  BA = zeros(2, nW);
for w = 1:nW, [ew, ba] = sse1([q(w) q(end)], t, Y(:, w));  e = e + ew;  BA(:, w) = ba; end
end
