function M = even_prep(E, g, varargin)
% EVEN_PREP  Evenly smooth local-average field of REAL units (2026-12-23, user: "the smoothing uses
% gaussians which make circles; it should be equal and transition to gray at the edges").
% Replaces field_prep for the smooth movies. field_prep drew the union of one round patch per
% unit (round bulges, holes) and copied the nearest unit where units are sparse (flat plates).
%   value    at each pixel the weighted mean of the real units of the same class, at the narrowest
%            of a series of kernels (Sigma*Scales) that holds enough units (~Nmin unit-equivalents),
%            blended softly between kernels, then one equal Gaussian blur (Blur px) everywhere.
%            Only averages of recorded units: never outside the range of the data.
%            Split false: arms and background in one field, so no border is imposed at the arms.
%   outline  one region around all units of the class: gaps narrower than 2*Reach px are bridged,
%            the region ends Margin px outside the outer units, and the opacity goes gradually to
%            0 (grey) at the edge (Gaussian edge, Edge px).
% Drawn by tri_movie (M.kind 'field') through field_value (K.lev).
p = inputParser;
p.addParameter('Sigma', 10); p.addParameter('Scales', [1 1.5 2.25 3.4 5 7.5]); p.addParameter('Nmin', 3);
p.addParameter('Blur', 10); p.addParameter('Reach', 60); p.addParameter('Margin', 26); p.addParameter('Edge', 16);
p.addParameter('Split', true);   % false = one field over arms and background together (2026-12-23, user)
p.parse(varargin{:}); o = p.Results;
H = E.H; W = E.W;
keep = find(~E.isSyn & all(isfinite(E.V), 2));
[lab, ~, regionOf] = densify_classes(E, g);
pix = sub2ind([H W], min(H, max(1, round(E.ys))), min(W, max(1, round(E.xs))));
% class regions follow the drawn stimulus: arm-region pixels outside it (a crescent at the fixation
% point) belong to the background, so no hard-edged gap is left there
st = max(abs(E.img - reshape(squeeze(E.img(5, 5, :)), 1, 1, 3)), [], 3) > 0.04; st = imfill(imdilate(st, strel('disk', 1)), 'holes') & (st | imdilate(st, strel('disk', 1)));
bgC = numel(regionOf); hasBg = bgC == 3;
if hasBg, for c = 1:2, r = reshape(regionOf{c}, H, W); regionOf{3} = reshape(regionOf{3}, H, W) | (r & ~st); regionOf{c} = r & st; end, end
if ~o.Split, lab = ones(size(lab)); regionOf = {true(H * W, 1)}; end
M.kind = 'field'; M.sigma = o.Sigma; M.keep = keep; M.cls = {};
pad = 200;     % so the outline is not cut or thinned at the frame border
for c = 1:numel(regionOf)
    u = keep(lab(keep) == c);
    if isempty(u), continue; end
    inReg = reshape(regionOf{c}, H, W);
    cnt = reshape(accumarray(pix(u), 1, [H * W 1]), H, W);
    near = bwdist(padarray(cnt > 0, [pad pad])) <= o.Reach;
    reg = bwdist(~near) > o.Reach - o.Margin;                 % closing with Margin left over
    cov = min(1, max(0, (gblur(double(reg), o.Edge) - 0.05) / 0.9)); cov = cov .^ 2 .* (3 - 2 * cov);
    cov = cov(pad + (1:H), pad + (1:W));
    q = find(inReg & cov > 1e-3);
    % kernel weights per pixel: narrowest kernel first, the rest passed on to the wider ones
    s = o.Sigma * o.Scales; left = ones(H, W); lev = struct('s', {}, 'w', {}, 'den', {});
    for k = 1:numel(s)
        den = gblur(cnt, s(k)); ne = den * 2 * pi * s(k)^2;
        if k < numel(s), f = min(1, ne / o.Nmin); f = f .^ 2 .* (3 - 2 * f); else, f = double(ne > 1e-6); end
        lev(k) = struct('s', s(k), 'w', left .* f, 'den', max(den, 1e-14)); left = left .* (1 - f);
    end
    lev = lev(arrayfun(@(l) max(l.w(q)) > 1e-4, lev) | numel(lev) == 1);   % kernels no drawn pixel needs
    tot = zeros(H, W); for k = 1:numel(lev), tot = tot + lev(k).w; end
    rg = double(inReg & tot > 1e-3);                     % blur stays inside the class region
    M.cls{end + 1} = struct('c', c, 'u', u, 'pix', pix(u), 'q', q, 'cov', cov(q), 'lev', lev, ...
        'tot', max(tot, 1e-12), 'rg', rg, 'blur', o.Blur, 'rgB', max(gblur(rg, o.Blur), 1e-9));
end
end

function B = gblur(A, s)
B = imgaussfilt(A, s, 'FilterSize', 2 * ceil(3 * s) + 1, 'Padding', 0);
end
