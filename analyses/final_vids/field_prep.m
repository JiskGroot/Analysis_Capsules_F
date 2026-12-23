function M = field_prep(E, g, varargin)
% FIELD_PREP  Smooth local-average field of REAL units only (2026-12-15, user: "something
% that averages over a space so we do not have the dots but still clearly see the
% activity and attention effects"). No data are synthesized: the value at a pixel is the
% Gaussian-weighted mean of the real units of the same class around it (normalized
% convolution: blur(sum of values) / blur(count)), shown only inside that class's region
% (target arm / distractor arm / background) and only where enough units are near:
% opacity rises from 0 at 0.5 to 1 at CovN unit-equivalents of kernel weight, so places
% without units stay empty instead of being filled in.
% Used by tri_movie (M.kind = 'field').
p = inputParser;
p.addParameter('Sigma', 16);      % px; Figaro capsule width 46 px
p.addParameter('CovN', 2);        % unit-equivalents for full opacity
p.addParameter('CovLo', 0.5);     % unit-equivalents where opacity starts
p.addParameter('MaskSigma', []);  % px, kernel for the coverage (outline) only; [] = Sigma
p.addParameter('FillSigma', []);  % px; where the Sigma kernel has (almost) no unit, use the mean at this wider kernel (2026-12-18)
p.parse(varargin{:}); o = p.Results;
H = E.H; W = E.W;
keep = find(~E.isSyn & all(isfinite(E.V), 2));
[lab, ~, regionOf] = densify_classes(E, g);
pix = sub2ind([H W], min(H, max(1, round(E.ys))), min(W, max(1, round(E.xs))));
M.kind = 'field'; M.sigma = o.Sigma; M.keep = keep; M.cls = {};
for c = 1:numel(regionOf)
    u = keep(lab(keep) == c);
    if isempty(u), continue; end
    q = find(regionOf{c});
    cnt = reshape(accumarray(pix(u), 1, [H * W 1]), H, W);
    D = gblur(cnt, o.Sigma);
    if isempty(o.MaskSigma), ms = o.Sigma; else, ms = o.MaskSigma; end
    d = gblur(cnt, ms); d = d(q) * 2 * pi * ms^2;   % unit-equivalents of weight
    cov = min(1, max(0, (d - o.CovLo) / (o.CovN - o.CovLo)));
    if isempty(o.FillSigma)
        k = cov > 0 & D(q) > 1e-12;
        M.cls{end + 1} = struct('c', c, 'u', u, 'pix', pix(u), 'q', q(k), 'den', D(q(k)), 'cov', cov(k));
    else
        % narrow kernel inside, blending to the wide-kernel mean where the narrow one has
        % less than ~half a unit at 2 sigma (removes the square holes at the 3-sigma cut)
        DW = gblur(cnt, o.FillSigma); k = cov > 0 & DW(q) > 1e-12;
        M.cls{end + 1} = struct('c', c, 'u', u, 'pix', pix(u), 'q', q(k), 'den', D(q(k)), 'cov', cov(k), ...
            'denW', DW(q(k)), 'sigW', o.FillSigma, 'c0', 0.5 * exp(-2) / (2 * pi * o.Sigma^2));
    end
end
end

function B = gblur(A, s)
% Gaussian blur with the kernel kept to 3 sigma (imgaussfilt's default cut at 2 sigma
% gave square, jagged outlines)
B = imgaussfilt(A, s, 'FilterSize', 2 * ceil(3 * s) + 1);
end
