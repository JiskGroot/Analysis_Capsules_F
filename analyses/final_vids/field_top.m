function top = field_top(E, M, pct)
% FIELD_TOP  pct-th percentile of the smoothed signed activity map (pixels weighted by
% coverage > 0.5) over the post-stimulus frames 50-500 ms: the value drawn as full
% enhancement colour when the movie's colour scale is set from the map itself (2026-12-15).
H = E.H; W = E.W; vals = [];
for t = find(E.tw(:, 1) >= 50 & E.tw(:, 1) < 500)'
    src = double(E.Vs(:, t)); src(~isfinite(src)) = 0;
    for c = 1:numel(M.cls)
        K = M.cls{c};
        num = imgaussfilt(reshape(accumarray(K.pix, src(K.u), [H * W 1]), H, W), M.sigma, 'FilterSize', 2 * ceil(3 * M.sigma) + 1);
        v = num(K.q) ./ K.den; vals = [vals; v(K.cov > 0.5)]; %#ok<AGROW>
    end
end
top = prctile(vals, pct);
end
