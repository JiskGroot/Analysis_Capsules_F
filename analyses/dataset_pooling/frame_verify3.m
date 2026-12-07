%% frame_verify3.m
% Model-free RF check (2026-12-03). For every site, map on the screen where an object must be
% to raise the onset response: per pixel, correlation across stimuli between the 40-100 ms
% response and "object covers this pixel". The peak of that map is the site's RF as seen
% through the stimuli, independent of any RF file. Compare it with the RF position used in
% the analyses: eccentricity ratio |peak| / |assumed| (scale about fixation; 1 = correct)
% and the median offset peak - assumed.
% Screen: 1024 x 768 px, centred, y up; maps at 1/4 resolution, Gaussian smoothed.
% Output: results/dataset_pooling/gap/frame_verify/fv3_log.txt, fv3.mat, fv3_maps_<M>.png

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
RES = [ROOT 'results\']; DM = [ROOT 'data\data_mat\'];
OUT = fullfile(RES, 'dataset_pooling'); CACHE = fullfile(OUT, 'sameobj', 'cache');
OUTD = fullfile(OUT, 'gap', 'frame_verify');
HX = 512; HY = 384; DS = 4; RMIN = 0.3;
LG = load(fullfile(OUT, 'gap', 'lines_gap', 'lg_obs.mat'), 'O'); LG = LG.O;
XS = struct('N', load(fullfile(OUT, 'gap', 'nat_xsection', 'xs_obs.mat'), 'X'), 'F', load(fullfile(OUT, 'gap', 'nat_xsection', 'xs_obs_F.mat'), 'X'));
diary(fullfile(OUTD, 'fv3_log.txt')); diary on
fprintf('\n==== frame_verify3 %s (sites with peak r >= %.2f) ====\n', datestr(now), RMIN);
RESU = {};
for M = 'NF'
    TH = load([DM sprintf('THINGS_RF1s_%s.mat', M)]);
    Dk = load(fullfile(CACHE, sprintf('obs_%s_comp_nat.mat', M)), 'Dk'); Dk = Dk.Dk; s2 = Dk.site;
    % ---- lines
    G_ = load([RES sprintf('Tall_IT_lines_%s.mat', M)]); AC = G_.ALLCOORDS;
    if isfield(G_, 'ALLTAB'), TAB = double(G_.ALLTAB); else, TAB = double(G_.RTAB384); end
    nSt = size(TAB, 1);
    RF_ = struct('N', 'Resp_capsules_N_d12.mat', 'F', 'Resp_capsules_F_d12_daycorr.mat');
    R = load([RES RF_.(M)]); R = R.R; tw = R.timeWindows; bE = tw(:, 1) >= 40 & tw(:, 2) <= 100;
    EARLY = mean(R.meanAct(:, :, bE), 3);
    maskL = false(2 * HY / DS, 2 * HX / DS, nSt);
    for j = 1:nSt
        c = AC.(sprintf('stim_%d', j)); sP = double(c.s(1)) + 1i * double(c.s(2)); m = false(2 * HY, 2 * HX);
        for e = {c.t_fig, c.t_back}
            p = capsule(sP, double(e{1}(1)) + 1i * double(e{1}(2)), TAB(j, 7));
            m = m | poly2mask(real(p) + HX, HY - imag(p), 2 * HY, 2 * HX);
        end
        maskL(:, :, j) = imresize(m, 1 / DS, 'box') > 0.5;
    end
    % ---- comp_nat
    keep = find(s2.snr >= -inf & ~s2.noisy);
    Rc = load(fullfile(OUT, sprintf('resp_%s_comp_nat.mat', M)), 'stim', 'trialStim', 'Wearly'); st = Rc.stim; ts = Rc.trialStim;
    We = double(Rc.Wearly); H = load(fullfile(OUT, sprintf('resp_%s_comp_nat_hi.mat', M)), 'Wearly'); We = [We; double(H.Wearly)];
    okS = find(accumarray(ts, 1, [height(st) 1]) > 0); Ec = zeros(size(We, 1), numel(okS));
    for j = 1:numel(okS), Ec(:, j) = mean(We(:, ts == okS(j)), 2); end
    maskC = false(2 * HY / DS, 2 * HX / DS, numel(okS));
    for j = 1:numel(okS)
        [pP, pS] = polys(st, okS(j), Dk.TPL);
        m = poly2mask(real(pP) + HX, HY - imag(pP), 2 * HY, 2 * HX) | poly2mask(real(pS) + HX, HY - imag(pS), 2 * HY, 2 * HX);
        maskC(:, :, j) = imresize(m, 1 / DS, 'box') > 0.5;
    end
    for a = 1:2
        ch = unique(LG.ch(LG.M == M & LG.area == a));
        zt = double(TH.all_centrex(ch)') + 1i * double(TH.all_centrey(ch)'); zt(abs(zt) > 1000) = NaN;
        sa = s2(s2.area == a, :); [f_, i_] = ismember(ch, sa.ch); z2 = nan(numel(ch), 1); z2(f_) = sa.c(i_(f_));
        P = peaks(EARLY(ch, :), maskL, HX, HY, DS);
        RESU(end + 1, :) = {M, sprintf('lines %s vs raw THINGS', AREAS_(a)), cmp(P, zt, RMIN)}; %#ok<SAGROW>
        RESU(end + 1, :) = {M, sprintf('lines %s vs animal frame', AREAS_(a)), cmp(P, z2, RMIN)}; %#ok<SAGROW>
        u = unique(XS.(M).X{1}.site(XS.(M).X{1}.area == a)); chc = s2.ch(keep(u));
        P2 = peaks(Ec(chc, :), maskC, HX, HY, DS);
        RESU(end + 1, :) = {M, sprintf('comp_nat %s vs animal frame', AREAS_(a)), cmp(P2, s2.c(keep(u)), RMIN)}; %#ok<SAGROW>
        zt2 = double(TH.all_centrex(chc)) + 1i * double(TH.all_centrey(chc)); zt2 = zt2(:); zt2(abs(zt2) > 1000) = NaN;
        RESU(end + 1, :) = {M, sprintf('comp_nat %s vs raw THINGS', AREAS_(a)), cmp(P2, zt2, RMIN)}; %#ok<SAGROW>
        % same channels in both sets: lines peak vs comp_nat peak (screen vs screen)
        [f3, i3] = ismember(ch, chc); q = cmp(P(f3, :), P2(i3(f3), 1), RMIN);
        RESU(end + 1, :) = {M, sprintf('%s: lines peak vs comp_nat peak', AREAS_(a)), q}; %#ok<SAGROW>
        if a == 1, MAPS.(M) = struct('P', P2, 'z', s2.c(keep(u))); end
    end
end
for i = 1:size(RESU, 1)
    q = RESU{i, 3};
    fprintf('%s %-34s n %3d: ecc ratio median %.2f [IQR %.2f %.2f], OLS slope %.2f, rev %.2f, offset (%+.0f, %+.0f) px\n', ...
        RESU{i, 1}, RESU{i, 2}, q.n, q.ratio, q.iqr, q.ols, q.rev, real(q.off), imag(q.off));
end
save(fullfile(OUTD, 'fv3.mat'), 'RESU', 'MAPS');
diary off
% ---- figure: comp_nat V1, measured peak vs assumed position
fig = figure('Units', 'centimeters', 'Position', [1 1 24 10], 'Color', 'w', 'Visible', 'off');
for mi = 1:2
    M = 'NF'; M = M(mi); P = MAPS.(M).P; z = MAPS.(M).z; ok = P(:, 2) >= RMIN & isfinite(z);
    ax = subplot(1, 2, mi); hold(ax, 'on');
    fill(ax, [-HX HX HX -HX], [-HY -HY HY HY], [0.95 0.95 0.95], 'EdgeColor', 'k');
    plot(ax, [real(z(ok)) real(P(ok, 1))]', [imag(z(ok)) imag(P(ok, 1))]', '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.4);
    plot(ax, real(z(ok)), imag(z(ok)), 'o', 'MarkerSize', 3, 'Color', [0.1 0.3 0.8]);
    plot(ax, real(P(ok, 1)), imag(P(ok, 1)), '.', 'MarkerSize', 7, 'Color', [0.85 0.2 0.1]);
    plot(ax, 0, 0, 'k+', 'MarkerSize', 10, 'LineWidth', 1.2);
    axis(ax, 'equal'); xlim(ax, [-HX HX]); ylim(ax, [-HY HY]);
    title(ax, sprintf('%s comp\\_nat V1: blue = RF used, red = RF measured from the stimuli (%d sites)', M, nnz(ok)), 'FontSize', 7, 'FontWeight', 'normal');
end
exportgraphics(fig, fullfile(OUTD, 'fv3_peaks_V1.png'), 'Resolution', 200); close(fig);

%% ===================================================================
function a = AREAS_(i)
L = {'V1', 'V4', 'IT'}; a = L{i};
end

function P = peaks(resp, mask, HX, HY, DS)
% per site: [peak position (complex, centred px, y up), peak r]
nS = size(resp, 1); [h, w, nSt] = size(mask);
M2 = double(reshape(mask, [], nSt)); M2 = M2 - mean(M2, 2); sm = sqrt(sum(M2 .^ 2, 2));
Rz = resp - mean(resp, 2); Rz = Rz ./ sqrt(sum(Rz .^ 2, 2));
C = (Rz * M2.') ./ sm.'; C(:, ~(sm > 0)) = 0;
P = nan(nS, 2); g = fspecial('gaussian', 9, 2);
[xx, yy] = meshgrid(((1:w) - 0.5) * DS - HX, HY - ((1:h) - 0.5) * DS);
for s = 1:nS
    if any(~isfinite(resp(s, :))), continue, end
    m = imfilter(reshape(C(s, :), h, w), g, 'replicate'); [mx, b] = max(m(:));
    sel = m >= 0.8 * mx; P(s, :) = [sum(xx(sel) .* m(sel)) / sum(m(sel)) + 1i * sum(yy(sel) .* m(sel)) / sum(m(sel)), mx];
end
end

function q = cmp(P, z, RMIN)
z = z(:); ok = isfinite(z) & isfinite(P(:, 1)) & P(:, 2) >= RMIN & abs(z) > 20; p = P(ok, 1); z = z(ok);
rt = abs(p) ./ abs(z);
q.n = nnz(ok); q.ratio = median(rt); q.iqr = prctile(rt, [25 75]);
X = [z ones(size(z))]; b = X \ p; q.ols = abs(b(1));
X2 = [p ones(size(p))]; b2 = X2 \ z; q.rev = 1 / abs(b2(1));
q.off = median(real(p - z)) + 1i * median(imag(p - z));
end

function p = capsule(a, b, w)
u = (b - a) / abs(b - a); th = linspace(-pi / 2, pi / 2, 30);
p = [b + (w / 2) * u .* exp(1i * th), a - (w / 2) * u .* exp(1i * th)].';
end

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w(:) + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w(:)) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w(:) + st.bS(gi); end
end
