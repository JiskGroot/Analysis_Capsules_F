%% gA_frame_hi.m
% RF frame test for V4 (and V1 as a control) on the group-A sets with a grey
% background (comp4, comp_nat, comp_text): per site, the onset response
% (ONSET ms, minus -100-0 ms) across stimuli is correlated with the
% fraction of its RF covered by the objects, for screen RF = k * (sx * x +
% i * sy * y) of the RF-file coordinates. Best frame = highest mean r
% (Fisher z over sites, SNR >= SNR_TH). Same logic as rf_frame_check.m.
% Output: results/dataset_pooling/gA/gA_frame_hi_<M>.png, gA_frame_hi.mat
%
% Inputs (workspace, optional): MONKEYS, SNR_TH, KS

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('SNR_TH', 'var'), SNR_TH = 2; end
if ~exist('KS', 'var'), KS = 0.4:0.05:1.6; end
OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
FIG = fullfile(OUT, 'gA');
SETS = {'comp4', 'comp_nat', 'comp_text'};
SIGNS = [1 1; 1 -1; -1 1; -1 -1];
HX = 512; HY = 384;
[gx, gy] = meshgrid(linspace(-1, 1, 7)); DISC = gx(gx .^ 2 + gy .^ 2 <= 1) + 1i * gy(gx .^ 2 + gy .^ 2 <= 1);
AR.N = struct('V1', 1:8, 'V4', 9:12); AR.F = struct('V1', 1:8, 'V4', 14:16);
ONSET = struct('V1', [40 100], 'V4', [50 120]);
FR = struct();
for M = MONKEYS
    if M == 'N', per = '2022'; else, per = 'F'; end
    for area = {'V1', 'V4'}
        area = area{1}; %#ok<FXSET>
        site = pool_rf_sites(M, per, AR.(M).(area));
        resp = []; cov = {}; nSt = 0;
        allR = []; allMask = {};
        for k = 1:numel(SETS)
            sfx = ''; if strcmp(area, 'V4'), sfx = '_hi'; end
            R = load(fullfile(OUT, sprintf('resp_%s_%s%s.mat', M, SETS{k}, sfx)), 'stim', 'stimMean', 'tbin', 'SNR_day', 'chans');
            C = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, SETS{k})), 'info');
            if ~isfield(R, 'chans'), R.chans = 1:512; end
            TPL = C.info.TPL;
            [okc, row] = ismember(site.ch, R.chans);
            tb = double(R.tbin);
            on = tb >= ONSET.(area)(1) & tb <= ONSET.(area)(2); bl = tb < 0;
            X = double(R.stimMean(row(okc), :, :));
            v = nan(height(site), height(R.stim));
            v(okc, :) = mean(X(:, :, on), 3) - mean(X(:, :, bl), 3);
            allR = [allR, v]; %#ok<AGROW>
            st = R.stim;
            for g = 1:height(st)
                pP = st.aP(g) * TPL(st.cls(g)).w + st.bP(g);
                Q = TPL(3 - st.cls(g)).w; if st.refl(g), Q = conj(Q); end
                pS = st.aS(g) * Q + st.bS(g);
                allMask{end + 1} = poly2mask(real(pP) + HX, HY - imag(pP), 2 * HY, 2 * HX) | ...
                    poly2mask(real(pS) + HX, HY - imag(pS), 2 * HY, 2 * HX); %#ok<AGROW>
            end
            snr = nan(height(site), 1); snr(okc) = R.SNR_day(row(okc));
            if k == 1, snrAll = snr; else, snrAll = min(snrAll, snr); end
        end
        good = snrAll >= SNR_TH & all(isfinite(allR), 2);
        S = site(good, :); V = allR(good, :); nS = size(V, 2);
        score = nan(numel(KS), 4);
        for si = 1:4
            for ki = 1:numel(KS)
                kk = KS(ki);
                ctr = kk * (SIGNS(si, 1) * real(S.c) + 1i * SIGNS(si, 2) * imag(S.c));
                P = ctr + kk * S.r .* DISC.';                       % nSite x nPts
                col = round(real(P) + HX); row = round(HY - imag(P));
                okp = col >= 1 & col <= 2 * HX & row >= 1 & row <= 2 * HY;
                lin = sub2ind([2 * HY, 2 * HX], min(max(row, 1), 2 * HY), min(max(col, 1), 2 * HX));
                cv = zeros(height(S), nS);
                for g = 1:nS
                    m_ = allMask{g};
                    cv(:, g) = mean(m_(lin) & okp, 2);
                end
                r = nan(height(S), 1);
                for s_ = 1:height(S), if std(cv(s_, :)) > 0, r(s_) = corr(cv(s_, :)', V(s_, :)'); end, end
                score(ki, si) = tanh(mean(atanh(max(min(r, 0.999), -0.999)), 'omitnan'));
            end
        end
        [best, bi] = max(score(:)); [kb, sb] = ind2sub(size(score), bi);
        fprintf('%s %s: %d sites, %d stimuli; best k %.2f, sx %+d sy %+d, r %.3f; as stored best r %.3f (k %.2f), y flipped best r %.3f (k %.2f)\n', ...
            M, area, height(S), nS, KS(kb), SIGNS(sb, :), best, max(score(:, 1)), KS(find(score(:, 1) == max(score(:, 1)), 1)), ...
            max(score(:, 2)), KS(find(score(:, 2) == max(score(:, 2)), 1)));
        FR.([M '_' area]) = struct('KS', KS, 'score', score, 'best', [KS(kb) SIGNS(sb, :) best], 'nSite', height(S));
    end
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 6], 'Visible', 'off');
    cl = [0.15 0.15 0.15; 0.75 0.30 0.10; 0.45 0.45 0.45; 0.95 0.65 0.40];
    for q = 1:2
        area = {'V1', 'V4'}; X = FR.([M '_' area{q}]);
        ax = subplot(1, 2, q); hold(ax, 'on');
        for si = 1:4, plot(ax, KS, X.score(:, si), 'Color', cl(si, :), 'LineWidth', 1.3, 'DisplayName', sprintf('x %+d, y %+d', SIGNS(si, :))); end
        xlabel(ax, 'scale k'); ylabel(ax, 'mean r (onset vs RF coverage)');
        title(ax, sprintf('Monkey %s, %s (%d sites)', M, area{q}, X.nSite), 'FontWeight', 'normal');
        legend(ax, 'Location', 'best', 'Box', 'off', 'FontSize', 6); set(ax, 'TickDir', 'out', 'FontSize', 7);
    end
    exportgraphics(fig, fullfile(FIG, sprintf('gA_frame_hi_%s.png', M)), 'Resolution', 200); close(fig);
end
save(fullfile(FIG, 'gA_frame_hi.mat'), 'FR', 'KS', 'SIGNS');
