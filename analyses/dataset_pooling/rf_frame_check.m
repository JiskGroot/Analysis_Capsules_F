%% rf_frame_check.m
% Where are the V1 RFs on the screen, relative to the RF-file coordinates?
% Test: the early visual response of a site (ONSET_WIN, minus baseline) should
% grow with the fraction of its RF covered by an object (grey background).
% For each candidate frame, screen RF = k * (sx * x_file + i * sy * y_file),
% with radius k * r_file, we correlate per site the response across stimuli
% with the predicted object coverage. The frame with the highest mean
% correlation is where the RFs really are.
%
% Uses nat_9pos4 (grey background, 180-280 stimuli, all V1 arrays):
%   responses  results/fig4/fig4_proj_cache_<M>.mat (stimMean per stimulus z)
%   geometry   results/dataset_pooling/cov_<M>_nat_9pos4.mat (cov_build.m)
% Output: results/dataset_pooling/rf_frame_check_<M>.png and rf_frame_check.mat
%
% Inputs (workspace, optional): MONKEYS, ONSET_WIN, SNR_MIN, KS

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('ONSET_WIN', 'var'), ONSET_WIN = [40 100]; end
if ~exist('SNR_MIN', 'var'), SNR_MIN = 2; end
if ~exist('KS', 'var'), KS = 0.5:0.025:1.5; end
if ~exist('DS', 'var'), DS = 'nat_9pos4'; end
R4 = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4';
OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
HX = 512; HY = 384;
SIGNS = [1 1; 1 -1; -1 1; -1 -1];       % [sx sy]
[gx, gy] = meshgrid(linspace(-1, 1, 9)); in = gx .^ 2 + gy .^ 2 <= 1;
disc = gx(in) + 1i * gy(in);             % unit-disc sample points
RES = struct();

for M = MONKEYS
    if strcmp(DS, 'nat_9pos4'), C = load(fullfile(R4, sprintf('fig4_proj_cache_%s.mat', M)));
    else, C = load(fullfile(OUT, sprintf('rf_resp_%s_%s.mat', M, DS))); end
    G = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, DS)));
    T = G.T; site = G.site; TPL = G.info.TPL;
    raw = site.c / G.info.k; rraw = site.r / G.info.k;      % back to RF-file coordinates

    % one geometry row per stimulus z, object mask per stimulus
    [zz, iz] = unique(T.z);
    [~, ic] = ismember(zz, C.z);
    keepS = ic > 0 & C.nTr(max(ic, 1)) > 0;
    zz = zz(keepS); iz = iz(keepS); ic = ic(keepS);
    nS = numel(zz);
    mask = false(2 * HY, 2 * HX, nS);
    for j = 1:nS
        t = T(iz(j), :);
        pP = t.aP * TPL(t.cls).w + t.bP;
        if t.refl, pS = t.aS * conj(TPL(3 - t.cls).w) + t.bS; else, pS = t.aS * TPL(3 - t.cls).w + t.bS; end
        mask(:, :, j) = poly2mask(real(pP) + HX, HY - imag(pP), 2 * HY, 2 * HX) | ...
                        poly2mask(real(pS) + HX, HY - imag(pS), 2 * HY, 2 * HX);
    end

    % onset response per site and stimulus (baseline-subtracted)
    tb = C.tbin;
    on = tb >= ONSET_WIN(1) & tb <= ONSET_WIN(2); bl = tb >= -100 & tb < 0;
    resp = mean(C.stimMean(site.ch, ic, on), 3, 'omitnan');
    if any(bl), resp = resp - mean(C.stimMean(site.ch, ic, bl), 3, 'omitnan'); end
    good = C.SNR_day(site.ch) >= SNR_MIN & all(isfinite(resp), 2);
    resp = resp(good, :); raw_ = raw(good); rr_ = rraw(good); arr = site.array(good);
    nSite = sum(good);
    fprintf('\nmonkey %s: %d stimuli, %d sites (SNR >= %g), onset %d-%d ms\n', M, nS, nSite, SNR_MIN, ONSET_WIN);

    score = nan(numel(KS), 4); scoreArr = nan(numel(KS), 4, 8);
    for si = 1:4
        for ki = 1:numel(KS)
            k = KS(ki);
            ctr = k * (SIGNS(si, 1) * real(raw_) + 1i * SIGNS(si, 2) * imag(raw_));
            P = ctr + k * rr_ .* disc.';                     % nSite x nPts
            col = round(real(P) + HX); row = round(HY - imag(P));
            okp = col >= 1 & col <= 2 * HX & row >= 1 & row <= 2 * HY;
            cov = zeros(nSite, nS);
            lin = sub2ind([2 * HY, 2 * HX], min(max(row, 1), 2 * HY), min(max(col, 1), 2 * HX));
            for j = 1:nS
                m = mask(:, :, j);
                v = m(lin) & okp;
                cov(:, j) = mean(v, 2);
            end
            r = nan(nSite, 1);
            for s = 1:nSite
                if std(cov(s, :)) > 0, r(s) = corr(cov(s, :)', resp(s, :)'); end
            end
            score(ki, si) = tanh(mean(atanh(max(min(r, 0.999), -0.999)), 'omitnan'));
            for a = 1:8, scoreArr(ki, si, a) = mean(r(arr == a), 'omitnan'); end
        end
    end
    [best, bi] = max(score(:)); [kb, sb] = ind2sub(size(score), bi);
    fprintf('best frame: k = %.3f, sx = %+d, sy = %+d, mean r = %.3f\n', KS(kb), SIGNS(sb, 1), SIGNS(sb, 2), best);
    for si = 1:4
        [b, kk] = max(score(:, si));
        fprintf('   sx %+d sy %+d: best k %.3f, r %.3f;  r at k = 0.721 / 0.849 / 1.000: %.3f / %.3f / %.3f\n', SIGNS(si, :), KS(kk), b, ...
            interp1(KS, score(:, si), 0.721), interp1(KS, score(:, si), 0.849), interp1(KS, score(:, si), 1));
    end
    for a = unique(arr)'
        [b, kk] = max(squeeze(scoreArr(:, :, a)), [], 1);
        fprintf('   array %d (%d sites): best r per sign %s at k %s\n', a, sum(arr == a), mat2str(round(b, 2)), mat2str(KS(kk)));
    end
    RES.([M '_' DS]) = struct('KS', KS, 'SIGNS', SIGNS, 'score', score, 'scoreArr', scoreArr, 'best', [KS(kb) SIGNS(sb, :) best], 'nSite', nSite, 'nStim', nS, 'designK', G.info.k);

    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 12 8], 'Visible', 'off');
    hold on
    cl = [0.15 0.15 0.15; 0.75 0.30 0.10; 0.45 0.45 0.45; 0.95 0.65 0.40];
    for si = 1:4
        plot(KS, score(:, si), 'Color', cl(si, :), 'LineWidth', 1.4, 'DisplayName', sprintf('x %+d, y %+d', SIGNS(si, :)));
    end
    xline(G.info.k, ':', 'design', 'HandleVisibility', 'off', 'FontSize', 7);
    xlabel('scale k (screen px per RF-file px)'); ylabel('mean r (onset response vs RF coverage)');
    title(sprintf('Monkey %s, %s: %d V1 sites, %d stimuli', M, strrep(DS, '_', '\_'), nSite, nS), 'FontWeight', 'normal', 'FontSize', 9);
    legend('Location', 'best', 'Box', 'off', 'FontSize', 7); set(gca, 'TickDir', 'out', 'FontSize', 8);
    exportgraphics(fig, fullfile(OUT, sprintf('rf_frame_check_%s_%s.png', M, DS)), 'Resolution', 170);
    close(fig);
end
f = fullfile(OUT, 'rf_frame_check.mat'); if isfile(f), O = load(f); for fn = fieldnames(RES)', O.RES.(fn{1}) = RES.(fn{1}); end, RES = O.RES; end
save(f, 'RES');
