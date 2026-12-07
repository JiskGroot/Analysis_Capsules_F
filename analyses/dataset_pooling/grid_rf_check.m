%% grid_rf_check.m
% Where are the V1 RFs during the 2025 grid task (back_grid_half_NEW1)?
% The picture (monkey + crocodile) is translated over 60 grid positions, so
% every site sees its RF covered by the animals in some layouts and not in
% others. The early visual response (Wearly - Wbase, both attention
% conditions) should follow the fraction of the RF disc covered by either
% animal. For candidate frames
%     screen RF = k * (x_file + 1i * sy * y_file) + t_array,  radius k * r_file
% we correlate, per site, the early response across stimuli with the
% predicted coverage, and take the frame with the highest mean correlation.
%   step 1: k and sy (no shift), all sites of the monkey
%   step 2: per-array shift t (+/- SHIFT_MAX px) at the best k, sy
% Reference: the frame assumed so far (gB_field.m): k = 0.85 * 25.62 / 22.85,
% sy = +1 (N) / -1 (F), t = 0.
% Output: results/dataset_pooling/grid_rf_frame.mat, grid_rf_check_<M>.png

OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
SNR_MIN = 2; KS = 0.4:0.05:1.6; SHIFT_MAX = 48; SHIFT_STEP = 4;
MIN_GAIN = 0.03; MIN_SITES = 10; MAX_APPLY = 40;   % shift applied: gain >= MIN_GAIN, >= MIN_SITES sites, |shift| <= MAX_APPLY px
MIN_R = 0.15;                                     % array kept only if its RFs are localised: mean r >= MIN_R
K0 = 0.85 * 25.62 / 22.85; SY0 = struct('N', 1, 'F', -1);
HX = 512; HY = 384;
[gx, gy] = meshgrid(linspace(-1, 1, 7)); in = gx .^ 2 + gy .^ 2 <= 1; disc = gx(in) + 1i * gy(in);
FR = struct();
for M = MONKEYS
    R = load(fullfile(OUT, sprintf('resp_%s_back_grid_half_NEW1.mat', M)));
    G = load(fullfile(OUT, sprintf('cov_%s_back_grid_half_NEW1.mat', M)), 'site', 'info');
    TPL = G.info.TPL; st = R.stim; nS = height(st);
    % object mask per stimulus (screen pixels, y up -> image rows down)
    mask = false(2 * HY, 2 * HX, nS);
    for j = 1:nS
        pP = st.aP(j) * TPL(st.cls(j)).w + st.bP(j);
        if st.refl(j), pS = st.aS(j) * conj(TPL(3 - st.cls(j)).w) + st.bS(j); else, pS = st.aS(j) * TPL(3 - st.cls(j)).w + st.bS(j); end
        mask(:, :, j) = poly2mask(real(pP) + HX, HY - imag(pP), 2 * HY, 2 * HX) | poly2mask(real(pS) + HX, HY - imag(pS), 2 * HY, 2 * HX);
    end
    % early response per site and stimulus
    Avg = spdiags(1 ./ st.nTr, 0, nS, nS) * sparse(R.trialStim, 1:numel(R.trialStim), 1, nS, numel(R.trialStim));
    E = double(R.Wearly - R.Wbase) * Avg';                         % 512 x nS
    site = G.site;
    raw = site.c / G.info.k; rraw = abs(site.r / G.info.k);
    good = R.SNR_day(site.ch) >= SNR_MIN & isfinite(raw);
    site = site(good, :); raw = raw(good); rraw = rraw(good);
    Es = E(site.ch, :);
    nSite = height(site);
    cov_ = @(c, r) coverage(mask, c + r .* disc.', HX, HY);         % nSite x nS
    score = @(Cv) mean(rowcorr(Es, Cv), 'omitnan');
    % step 1: scale and y sign
    S1 = nan(numel(KS), 2);
    for ik = 1:numel(KS)
        for is = 1:2
            sy = 3 - 2 * is;                                       % +1, -1
            S1(ik, is) = score(cov_(KS(ik) * (real(raw) + 1i * sy * imag(raw)), KS(ik) * rraw));
        end
    end
    [best, ib] = max(S1(:)); [ik, is] = ind2sub(size(S1), ib); kB = KS(ik); syB = 3 - 2 * is;
    s0 = score(cov_(K0 * (real(raw) + 1i * SY0.(M) * imag(raw)), K0 * rraw));
    fprintf('\nmonkey %s: %d sites (SNR >= %d), %d stimuli\n', M, nSite, SNR_MIN, nS);
    fprintf('  assumed frame k %.3f sy %+d: mean r = %.3f\n', K0, SY0.(M), s0);
    fprintf('  best frame    k %.3f sy %+d: mean r = %.3f   (other sign best r = %.3f)\n', kB, syB, best, max(S1(:, 3 - is)));
    % step 2: per-array shift at the best k, sy
    sh = -SHIFT_MAX:SHIFT_STEP:SHIFT_MAX; [SX, SYg] = meshgrid(sh); T_ = SX(:) + 1i * SYg(:);
    arrays = unique(site.array)'; tArr = zeros(size(arrays)); gain = zeros(size(arrays)); nA = zeros(size(arrays));
    rUsed = nan(size(arrays)); keepArr = false(size(arrays));
    cB = kB * (real(raw) + 1i * syB * imag(raw)); rB = kB * rraw;
    for a = 1:numel(arrays)
        s = site.array == arrays(a); nA(a) = sum(s);
        sc = nan(numel(T_), 1);
        for q = 1:numel(T_)
            Cv = coverage(mask, cB(s) + T_(q) + rB(s) .* disc.', HX, HY);
            sc(q) = mean(rowcorr(Es(s, :), Cv), 'omitnan');
        end
        [mx, iq] = max(sc); gain(a) = mx - sc(T_ == 0);
        big = max(abs(real(T_(iq))), abs(imag(T_(iq)))) > MAX_APPLY;
        use = gain(a) >= MIN_GAIN && nA(a) >= MIN_SITES && ~big;
        if use, tArr(a) = T_(iq); rUsed(a) = mx; lab_ = 'shift applied'; else, rUsed(a) = sc(T_ == 0); lab_ = 'no shift'; end
        keepArr(a) = rUsed(a) >= MIN_R && nA(a) >= 3;
        if ~keepArr(a), lab_ = [lab_ ', ARRAY EXCLUDED (RFs not localised)']; end
        fprintf('  array %d (%2d sites): best shift (%+3.0f, %+3.0f) px, r %.3f -> %.3f; used r %.3f  %s\n', arrays(a), nA(a), ...
            real(T_(iq)), imag(T_(iq)), sc(T_ == 0), mx, rUsed(a), lab_);
    end
    FR.(M) = struct('k', kB, 'sy', syB, 'arrays', arrays, 'shift', tArr, 'gain', gain, 'nSites', nA, 'rUsed', rUsed, 'keep', keepArr, ...
        'S1', S1, 'KS', KS, 'r_assumed', s0, 'r_best', best, 'k0', K0, 'sy0', SY0.(M));
    % figure: score vs k for both signs
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 9 6], 'Visible', 'off');
    plot(KS, S1(:, 1), 'k-', KS, S1(:, 2), 'r-'); hold on; xline(K0, ':');
    legend({'y as stored', 'y flipped', 'assumed k'}, 'Box', 'off', 'Location', 'best');
    xlabel('scale k'); ylabel('mean r (early response vs coverage)'); title(sprintf('monkey %s grid', M));
    exportgraphics(fig, fullfile(OUT, sprintf('grid_rf_check_%s.png', M)), 'Resolution', 150); close(fig);
end
save(fullfile(OUT, 'grid_rf_frame.mat'), 'FR');

function Cv = coverage(mask, P, HX, HY)
% fraction of each RF's sample points that fall on an object, per stimulus
col = round(real(P) + HX); row = round(HY - imag(P));
ok = col >= 1 & col <= size(mask, 2) & row >= 1 & row <= size(mask, 1);
nS = size(mask, 3); [ns, nd] = size(P);
Cv = zeros(ns, nS);
idx = sub2ind([size(mask, 1) size(mask, 2)], max(1, min(row, size(mask, 1))), max(1, min(col, size(mask, 2))));
for j = 1:nS
    m = mask(:, :, j);
    v = m(idx) & ok;
    Cv(:, j) = sum(v, 2) / nd;
end
end

function r = rowcorr(A, B)
A = A - mean(A, 2); B = B - mean(B, 2);
r = sum(A .* B, 2) ./ sqrt(sum(A .^ 2, 2) .* sum(B .^ 2, 2));
end
