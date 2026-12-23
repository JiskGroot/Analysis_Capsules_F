function v = field_value(K, src, M, H, W, top)
% FIELD_VALUE  Per-pixel field value of one class (K from field_prep) for one frame.
% Still only real units, averaged; never synthesized (2026-12-15, user: "size change
% based on activity ... similar activity gets morphed more into a common field").
%   default        Gaussian-weighted local mean at M.sigma (field_prep / tri_movie).
%   M.adapt        ADAPTIVE SIZE: means at growing kernels M.sigma*M.adapt.scales; at each
%                  pixel the kernel keeps growing while the wider mean stays within
%                  M.adapt.tol*top of the narrower one (soft, so no seams). Where activity
%                  is uniform the field becomes one wide, calm patch; where it changes
%                  (arm edge, a hot spot) it keeps the narrow kernel.
%   M.bilat        SIMILARITY MERGE (bilateral): each unit is weighted by distance (kernel
%                  M.bilat.ss) AND by how close its value is to the local mean
%                  (Gaussian, M.bilat.sr*top), so units with similar activity pool into
%                  one common field and dissimilar outliers are down-weighted.
acc = @(x) reshape(accumarray(K.pix, x, [H * W 1]), H, W);
if isfield(K, 'lev')
    % EVEN SMOOTHING (2026-12-23, even_prep): mean at the narrowest kernel with enough units, blended
    % between kernels, then one equal blur inside the class region
    A = acc(src(K.u)); v = zeros(H, W);
    for k = 1:numel(K.lev)
        s = K.lev(k).s; n = imgaussfilt(A, s, 'FilterSize', 2 * ceil(3 * s) + 1, 'Padding', 0);
        v = v + K.lev(k).w .* n ./ K.lev(k).den;
    end
    v = v ./ K.tot .* K.rg;
    v = imgaussfilt(v, K.blur, 'FilterSize', 2 * ceil(3 * K.blur) + 1, 'Padding', 0) ./ K.rgB; v = v(K.q);
    return
end
if isfield(K, 'Pm')
    % PROJECTED ARRAY SQUARES (2026-12-18, array_proj_prep): mean of the squares covering a pixel
    if isfield(K, 'combine'), v = combine_squares(K.Pm, K.Pden, src(K.u), K.combine); else, v = (K.Pm * src(K.u)) ./ K.Pden; end
    return
end
if isfield(K, 'grp')
    % PIECES / UNIT TILES (2026-12-18): every pixel of K.q belongs to one group (K.map); its
    % value is the plain mean of the real units in that group (K.grp = group of each unit),
    % edges optionally softened by a small blur inside the region (K.soft px)
    gm = accumarray(K.grp, src(K.u), [K.nG 1], @mean, 0);
    v = gm(K.map);
    if isfield(K, 'soft') && K.soft > 0
        I = zeros(H, W); I(K.q) = v; Mk = zeros(H, W); Mk(K.q) = 1;
        n = gblur(I, K.soft); d = gblur(Mk, K.soft); v = n(K.q) ./ max(d(K.q), 1e-12);
    end
    return
end
num = gblur(acc(src(K.u)), M.sigma);
if isfield(K, 'denW')
    % FillSigma (2026-12-18): narrow-kernel mean, blended into the wide-kernel mean where
    % the narrow kernel holds almost no unit
    nW = gblur(acc(src(K.u)), K.sigW); w = K.den ./ (K.den + K.c0);
    v = w .* (num(K.q) ./ max(K.den, 1e-12)) + (1 - w) .* (nW(K.q) ./ K.denW);
else
    v = num(K.q) ./ K.den;
end
if isfield(M, 'adapt') && ~isempty(M.adapt)
    sc = M.adapt.scales; tol = M.adapt.tol * top; c = ones(size(v)); prev = v;
    for k = 2:numel(sc)
        s = M.sigma * sc(k);
        d = gblur(acc(ones(numel(K.u), 1)), s); n = gblur(acc(src(K.u)), s);
        fk = n(K.q) ./ max(d(K.q), 1e-12);
        c = c .* exp(-0.5 * ((fk - prev) / tol) .^ 2);   % keeps growing only while it agrees
        v = v + c .* (fk - prev); prev = fk;
    end
elseif isfield(M, 'bilat') && ~isempty(M.bilat)
    sr = M.bilat.sr * top; x = src(K.u);
    L = max(6, ceil((max(x) - min(x)) / sr) + 2);
    lv = linspace(min(x), max(x), L); r = v;                  % guide = plain local mean
    Nl = zeros(numel(K.q), L); Dl = Nl;
    for j = 1:L
        w = exp(-0.5 * ((x - lv(j)) / sr) .^ 2);
        n = gblur(acc(w .* x), M.bilat.ss); d = gblur(acc(w), M.bilat.ss);
        Nl(:, j) = n(K.q); Dl(:, j) = d(K.q);
    end
    % interpolate numerator and weight at the guide value, then divide
    pos = (min(max(r, lv(1)), lv(end)) - lv(1)) / max(lv(end) - lv(1), eps) * (L - 1) + 1;
    i0 = min(L - 1, floor(pos)); f = pos - i0;
    ix = @(A, i) A(sub2ind(size(A), (1:numel(r))', i));
    Nr = (1 - f) .* ix(Nl, i0) + f .* ix(Nl, i0 + 1);
    Dr = (1 - f) .* ix(Dl, i0) + f .* ix(Dl, i0 + 1);
    b = Nr ./ max(Dr, 1e-12);
    % where almost no unit is near the guide value, stay with the plain mean
    wt = Dr ./ (Dr + 0.05 * max(Dl, [], 2) + 1e-12);
    v = wt .* b + (1 - wt) .* v;
end
end

function B = gblur(A, s)
B = imgaussfilt(A, s, 'FilterSize', 2 * ceil(3 * s) + 1);   % as field_prep
end
