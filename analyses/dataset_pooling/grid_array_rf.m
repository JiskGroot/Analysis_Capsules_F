%% grid_array_rf.m
% Array-level RF centres for the grid task (back_grid_half_NEW1), fitted on
% the early visual response, so that every channel of an array can be used
% (also channels without an entry in the RF maps).
% For each V1 array: all channels with SNR_day >= 2; one RF disc (radius =
% median RF radius of the array's 2024 map in the fitted frame, or the
% design-map radius for arrays without one) placed at candidate centres
% within SEARCH px of the start position (median of the array's 2024-map RFs
% in the fitted frame; for the targeted array also the designed RF). The
% centre with the highest mean correlation between early response
% (Wearly - Wbase, both conditions) and the coverage of the disc by either
% animal is taken; arrays with best r < MIN_R are not localised.
% Output: results/dataset_pooling/grid_array_rf.mat (struct AR.<M>)

DP = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
SEARCH = 60; STEP = 4; MIN_R = 0.15; SNR_FIT = 2;
HX = 512; HY = 384;
[gx, gy] = meshgrid(linspace(-1, 1, 7)); in = gx .^ 2 + gy .^ 2 <= 1; disc = gx(in) + 1i * gy(in);
FRm = load(fullfile(DP, 'grid_rf_frame.mat')); FR = FRm.FR;
AR = struct();
for M = MONKEYS
    R = load(fullfile(DP, sprintf('resp_%s_back_grid_half_NEW1.mat', M)));
    C = load(fullfile(DP, sprintf('cov_%s_back_grid_half_NEW1.mat', M)), 'site', 'info');
    TPL = C.info.TPL; st = R.stim; nS = height(st); f = FR.(M);
    mask = false(2 * HY, 2 * HX, nS);
    for j = 1:nS
        pP = st.aP(j) * TPL(st.cls(j)).w + st.bP(j);
        if st.refl(j), pS = st.aS(j) * conj(TPL(3 - st.cls(j)).w) + st.bS(j); else, pS = st.aS(j) * TPL(3 - st.cls(j)).w + st.bS(j); end
        mask(:, :, j) = poly2mask(real(pP) + HX, HY - imag(pP), 2 * HY, 2 * HX) | poly2mask(real(pS) + HX, HY - imag(pS), 2 * HY, 2 * HX);
    end
    nT = numel(R.trialStim); cnt = accumarray(R.trialStim, 1, [nS 1]);
    Avg = spdiags(1 ./ max(cnt, 1), 0, nS, nS) * sparse(R.trialStim, 1:nT, 1, nS, nT);
    E = double(R.Wearly - R.Wbase) * Avg';
    s = C.site; raw = s.c / C.info.k; rraw = abs(s.r / C.info.k);
    s.c = f.k * (real(raw) + 1i * f.sy * imag(raw)); s.r = f.k * rraw;
    tgt = C.info.arrays;
    arrays = 1:8; A = struct('array', {}, 'start', {}, 'centre', {}, 'radius', {}, 'r0', {}, 'r', {}, 'nCh', {}, 'keep', {});
    fprintf('\nmonkey %s (targeted array %d, designed RF %s)\n', M, tgt, num2str(C.info.designedRF));
    for a = arrays
        ch = 64 * (a - 1) + (1:64); ch = ch(R.SNR_day(ch) >= SNR_FIT);
        sa = s(s.array == a & isfinite(s.c), :);
        if numel(ch) < 3, continue; end
        if height(sa) >= 3, c0 = median(real(sa.c)) + 1i * median(imag(sa.c)); rad = median(sa.r);
        elseif a == tgt, c0 = C.info.designedRF; rad = median(s.r(isfinite(s.r)));
        else, continue; end
        starts = c0; if a == tgt, starts = [c0, C.info.designedRF]; end
        best = -Inf; bc = c0;
        for c1 = starts
            [sx, sy] = meshgrid(-SEARCH:STEP:SEARCH); cand = c1 + sx(:) + 1i * sy(:);
            for q = 1:numel(cand)
                v = coverage1(mask, cand(q) + rad * disc, HX, HY);
                sc = mean(rowcorr(E(ch, :), v), 'omitnan');
                if sc > best, best = sc; bc = cand(q); end
            end
        end
        r0 = mean(rowcorr(E(ch, :), coverage1(mask, c0 + rad * disc, HX, HY)), 'omitnan');
        edge = max(abs(real(bc - starts)), [], 'all') >= SEARCH && max(abs(imag(bc - starts)), [], 'all') >= SEARCH;
        keep = best >= MIN_R;
        A(end + 1) = struct('array', a, 'start', c0, 'centre', bc, 'radius', rad, 'r0', r0, 'r', best, 'nCh', numel(ch), 'keep', keep); %#ok<SAGROW>
        fprintf('  array %d%s: %2d channels, start (%.0f, %.0f) r %.3f -> centre (%.0f, %.0f) r %.3f, radius %.0f px  %s\n', a, ...
            repmat('*', 1, a == tgt), numel(ch), real(c0), imag(c0), r0, real(bc), imag(bc), best, rad, ...
            string(ternary(keep, 'kept', 'NOT localised')));
    end
    AR.(M) = A;
end
save(fullfile(DP, 'grid_array_rf.mat'), 'AR', 'SEARCH', 'MIN_R');

function o = ternary(c, a, b)
if c, o = a; else, o = b; end
end

function v = coverage1(mask, P, HX, HY)
col = round(real(P) + HX); row = round(HY - imag(P));
ok = col >= 1 & col <= size(mask, 2) & row >= 1 & row <= size(mask, 1);
idx = sub2ind([size(mask, 1) size(mask, 2)], row(ok), col(ok));
v = zeros(1, size(mask, 3));
for j = 1:size(mask, 3), m = mask(:, :, j); v(j) = mean(m(idx)); end
end

function r = rowcorr(A, b)
A = A - mean(A, 2); b = b - mean(b);
r = (A * b(:)) ./ sqrt(sum(A .^ 2, 2) * sum(b .^ 2));
end
