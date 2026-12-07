%% gap_examples.m
% Example pictures behind gap_profile.m: the real stimulus, both animal
% outlines, and every lines-SNR RF centre of that layout coloured by where it
% falls (on an animal / in the gap between the animals / on the open side /
% flank). For a few background RFs the two distances used in the analysis are
% drawn: dT to the nearer animal (treated as target) and dD to the other one.
%
% Output: results/dataset_pooling/gap/gap_examples.png/.pdf

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
CACHE = fullfile(OUT, 'sameobj', 'cache'); FIG = fullfile(OUT, 'gap');
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
EX = {'F', 'comp_nat', 'comp_nat', 'grey', 0; 'F', 'nat_9pos4', '9pos_nat', 'grey', 0; ...
      'F', 'comp_back100', 'comp_back100', 'city', 2; 'F', 'back_grid_half_NEW1', 'back_grid_half_NEW', 'city', 0};
PPD = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'back_grid_half_NEW1'}, {22.85, 22.85, 22.85, 25.62});
SNR_TH = 0.5; GAP_ANG = 120; OPEN_ANG = 60;
[gx, gy] = meshgrid(linspace(-1, 1, 9)); in_ = gx .^ 2 + gy .^ 2 <= 1; DISC = gx(in_) + 1i * gy(in_);
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62];
RC = [1 0.85 0.15; 1 1 1; 0.7 0.7 0.7];      % gap / open / flank
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 26 21], 'Color', 'w');
for e = 1:size(EX, 1)
    [M, ds, fold, bgName, bk] = EX{e, :}; ppd = PPD(ds);
    L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = L_.Dk;
    R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim'); st = R.stim; TPL = Dk.TPL;
    C = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)), 'T');
    keepT = true(height(C.T), 1);
    if bk > 0, K_ = load(fullfile(CACHE, sprintf('bk_%s_%s.mat', M, ds)), 'AL8'); keepT = K_.AL8(C.T.trial) == bk; end
    s = Dk.site; pass = s.snr >= SNR_TH & ~s.noisy & s.area <= 2;
    key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
    i2 = find(st.fg == 2 & Dk.cnt > 0); i1 = find(st.fg == 1 & Dk.cnt > 0);
    [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
    sc = s.c(pass); sa = s.area(pass); sr = s.r(pass);
    % pick the layout with the most gap RFs (V1/V4) that has a bitmap
    best = -1;
    for j = 1:size(pairs, 1)
        [pP, pS] = polys(st, pairs(j, 1), TPL);
        on = inpolygon(real(sc), imag(sc), real(pP), imag(pP)) | inpolygon(real(sc), imag(sc), real(pS), imag(pS));
        z = sc(~on); if isempty(z), continue; end
        [~, qP] = near_poly(z, pP); [~, qS] = near_poly(z, pS);
        ang = abs(angle((qS - z) ./ (qP - z))) * 180 / pi;
        sc_ = sum(ang >= GAP_ANG) + 0.3 * sum(ang <= OPEN_ANG);
        if sc_ > best, best = sc_; jb = j; end
    end
    g2 = pairs(jb, 1); [pP, pS] = polys(st, g2, TPL);
    zz = C.T.z(R.trialStim == g2 & keepT); I = [];
    if ~isempty(zz)
        f = sprintf('%s_stims%smonkey%s%s%s%s%03d.bmp', B, filesep, M, filesep, fold, filesep, mode(zz));
        if isfile(f), I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end, end
    end
    ax = axes(fig, 'Units', 'centimeters', 'Position', [0.4 + mod(e - 1, 2) * 12.9, 11 - floor((e - 1) / 2) * 10.2, 12.4, 9.0]); hold(ax, 'on');
    if ~isempty(I)
        hx = size(I, 2) / 2; hy = size(I, 1) / 2;
        image(ax, 'XData', (1:size(I, 2)) - hx, 'YData', hy - (1:size(I, 1)), 'CData', I);
    end
    plot(ax, real([pP; pP(1)]), imag([pP; pP(1)]), '-', 'Color', CT, 'LineWidth', 1.2);
    plot(ax, real([pS; pS(1)]), imag([pS; pS(1)]), '-', 'Color', CD, 'LineWidth', 1.2);
    onP = inpolygon(real(sc), imag(sc), real(pP), imag(pP)); onS = inpolygon(real(sc), imag(sc), real(pS), imag(pS)) & ~onP;
    bg = ~onP & ~onS; z = sc(bg); zA = sa(bg); zr = sr(bg);
    [dP, qP] = near_poly(z, pP); [dS, qS] = near_poly(z, pS); nearP = dP <= dS;
    qN = qP; qN(~nearP) = qS(~nearP); qF = qS; qF(~nearP) = qP(~nearP);
    dN = min(dP, dS); dF = max(dP, dS);
    ang = abs(angle((qF - z) ./ (qN - z))) * 180 / pi;
    side = 3 * ones(numel(z), 1); side(ang >= GAP_ANG) = 1; side(ang <= OPEN_ANG) = 2;
    mk = {'o', 's'};
    for a = 1:2
        g = sa == a;
        scatter(ax, real(sc(onP & g)), imag(sc(onP & g)), 9, CT, mk{a}, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.2);
        scatter(ax, real(sc(onS & g)), imag(sc(onS & g)), 9, CD, mk{a}, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.2);
        g = zA == a; scatter(ax, real(z(g)), imag(z(g)), 9, RC(side(g), :), mk{a}, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.2);
    end
    % distance illustration: one gap RF and one open-side RF (V1, mid-range distance)
    for sd = 1:2
        cand = find(side == sd & zA == 1 & dN / ppd > 0.5 & dN / ppd < 3 & zr <= 1.2 * median(zr(zA == 1)));
        if isempty(cand), continue; end
        [~, o] = sort(abs(dN(cand) / ppd - 1.5)); i = cand(o(1));
        plot(ax, real([z(i) qN(i)]), imag([z(i) qN(i)]), '-', 'Color', [0 0.35 0], 'LineWidth', 1.4);
        plot(ax, real([z(i) qF(i)]), imag([z(i) qF(i)]), '--', 'Color', [0.35 0 0.45], 'LineWidth', 1.2);
        th = linspace(0, 2 * pi, 60); plot(ax, real(z(i) + zr(i) * exp(1i * th)), imag(z(i) + zr(i) * exp(1i * th)), 'k-', 'LineWidth', 0.6);
        lab = {'gap', 'open'};
        HA = {'right', 'left'}; VA = {'bottom', 'top'}; off = [-1 1] * 10;
        text(ax, real(z(i)) + off(sd), imag(z(i)) - off(sd), sprintf('%s: dT %.1f\\circ, dD %.1f\\circ', lab{sd}, dN(i) / ppd, dF(i) / ppd), ...
            'FontSize', 6.5, 'Color', 'k', 'BackgroundColor', [1 1 1 0.75], 'Margin', 0.5, 'HorizontalAlignment', HA{sd}, 'VerticalAlignment', VA{sd});
    end
    ap = [pP; pS; sc]; xr = [min(real(ap)) max(real(ap))]; yr = [min(imag(ap)) max(imag(ap))];
    w = max(diff(xr), diff(yr) * 12.4 / 9) / 2 + 20; cx = mean(xr); cy = mean(yr);
    axis(ax, 'equal'); xlim(ax, cx + [-w w]); ylim(ax, cy + [-w w] * 9 / 12.4); axis(ax, 'off');
    plot(ax, cx - w + 15 + [0 2 * ppd], (cy - w * 9 / 12.4 + 12) * [1 1], 'w-', 'LineWidth', 2.5);
    plot(ax, 0, 0, 'r+', 'MarkerSize', 6);
    title(ax, sprintf('%s (%s, monkey %s): %d gap, %d open-side, %d on-animal RFs', strrep(ds, '_', '\_'), bgName, M, sum(side == 1), sum(side == 2), sum(onP | onS)), ...
        'FontSize', 8, 'FontWeight', 'normal');
end
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [0.4 20.1 25 0.9], 'EdgeColor', 'none', 'FontSize', 7, 'String', ...
    ['Example layouts used in gap\_profile (lines SNR, V1 circles / V4 squares). Green outline = target (P, fg 2), purple = other animal. ' ...
    'RF centres: green/purple = on an animal, yellow = in the gap between them, white = open side, grey = flank. Solid line = dT (to the nearer animal, ' ...
    'treated as target for that RF), dashed = dD (to the other animal); circle = RF. White bar = 2 deg, red + = fixation.']);
exportgraphics(fig, fullfile(FIG, 'gap_examples.png'), 'Resolution', 200);
exportgraphics(fig, fullfile(FIG, 'gap_examples.pdf'), 'ContentType', 'image', 'Resolution', 300);
close(fig);

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w + st.bS(gi); end
pP = pP(:); pS = pS(:);
end

function [d, q] = near_poly(p, poly)
a = poly(:); b = a([2:end 1]); ab = b - a; L2 = abs(ab) .^ 2; L2(L2 == 0) = eps;
d = inf(numel(p), 1); q = complex(nan(numel(p), 1));
for s = 1:numel(a)
    t = real((p - a(s)) .* conj(ab(s))) / L2(s); t = min(max(t, 0), 1);
    c = a(s) + t * ab(s); dd = abs(p - c); u = dd < d;
    d(u) = dd(u); q(u) = c(u);
end
end
