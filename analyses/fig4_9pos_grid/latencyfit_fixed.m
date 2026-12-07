function [lat, coeff, rs, converge, yf] = latencyfit_fixed(y, t)
% Copy of latencyfit4AM (M.W. Self 2014, _code\code_utils) for modulation
% curves (peak = 2), with one fix: the start point is passed to fitoptions.
% The original does set(fo,'Startpoint',guess), which has no effect because
% fitoptions objects are values, so every fit started from a random point
% and repeated runs gave different latencies. The guess is clipped to the
% bounds (the original guess for the Gaussian SDs, 0.03, exceeds the 0.025
% upper bound). Model: 2 Gaussians + cumulative Gaussian; latency = first
% time the fit reaches 33% of its maximum. t in s.

y = y(:)';
t = t(:)';
g1g = [0 0.004 0.2];  g1m = [0.05 0.1 0.125];  g1s = [0.005 0.03 0.025];
g2g = [0 0.004 0.3];  g2m = [0.1 0.15 0.2];    g2s = [0.005 0.03 0.025];
cg  = [0 0.06 0.5];   cm  = [0.05 0.15 0.4];   cs  = [0.005 0.05 0.2];
P = [g1g; g1m; g1s; g2g; g2m; g2s; cg; cm; cs];
guess = min(max(P(:, 2), P(:, 1)), P(:, 3))';

ft = fittype('a.*normpdf(t,b,c) + d.*normpdf(t,e,f) +g.*normcdf(t,h,k);', ...
    'independent', {'t'}, 'coefficients', {'a', 'b', 'c', 'd', 'e', 'f', 'g', 'h', 'k'});
fo = fitoptions('Method', 'NonlinearLeastSquares', 'MaxFunEvals', 1000, ...
    'Lower', P(:, 1)', 'Upper', P(:, 3)', 'StartPoint', guess);
[cfun, gof, output] = fit(t', y', ft, fo);
converge = output.exitflag;
coeff = coeffvalues(cfun);
rs = gof.adjrsquare;
yf = coeff(1) .* normpdf(t, coeff(2), coeff(3)) + coeff(4) .* normpdf(t, coeff(5), coeff(6)) + ...
    coeff(7) .* normcdf(t, coeff(8), coeff(9));

[mf, mfix] = max(yf);
perc = 0;
ix = [];
while isempty(ix)
    perc = perc + 0.01;
    ix = find(abs(yf(1:mfix) - mf * 0.33) < perc * mf, 1, 'first');
end
lat = t(ix);
end
