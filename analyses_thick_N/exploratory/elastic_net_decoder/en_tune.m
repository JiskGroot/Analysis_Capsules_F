% en_tune.m
% Width-blind tuning of the elastic-net attention decoder (thick2; written for Figaro).
% Grid: alpha x lambda path x SNR threshold x RF margin x training window. Every setting is
% scored by cross-validated deviance of the T/D classifier on the training window, pooled
% over all widths (the width effect is never looked at during tuning).
%   features : Pieter's site normalisation, image-pair centring with training-fold means,
%              signed by RF role (+1 target, -1 distractor), as en_insample.m / en_decode.m
%   trials   : fixed per area = trials with >= 1 site on an object under the most inclusive
%              setting (SNR 0.1, margin 1 deg); trials without a site in a stricter setting
%              keep zero features, so all settings are scored on the same trials
%   CV       : 10 folds x 2 repeats, stratified by stimulus, identical for all settings;
%              weights balance width x class; held-out deviance per trial (null = 2 ln 2)
%   lambda   : 30 values per alpha and feature set (fraction 1e-3..1 of lambda_max);
%              the minimum-deviance lambda is kept for each alpha
% Afterwards the TOPN best settings are read out in-sample over time (weights fitted on all
% trials at the chosen alpha/lambda) to show how stable the onsets are across good settings.
% Set MONKEY (default 'F') and AREAS (default 1:3).
% Output: <resultsDir>/elastic_net_decoder/en_tune_<MONKEY>_<area>.mat

if ~exist('MONKEY', 'var'), MONKEY = 'F'; end
if ~exist('AREAS', 'var'), AREAS = 1:3; end
if MONKEY == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
outDir = fullfile(cfg.resultsDir, 'elastic_net_decoder');
C = load(fullfile(cfg.resultsDir, 'signed_decoder', 'sd_cache.mat'));
[pSpont, pScale] = en_pieter_norm(cfg, MONKEY, size(C.X, 1));
GR = struct('ALPHA', [0.05 0.1 0.25 0.5 1], 'SNR', [0.1 0.2 0.3 0.5], 'MARGIN', [0.5 1], ...
    'WIN', {{[250 500], [300 500]}}, 'NLAMBDA', 30, 'LRATIO', 1e-3, 'K', 10, 'REPS', 2, 'TOPN', 5, ...
    'FIT', [-100 500], 'SEED', 20261019);
% GR_SET (optional struct) overrides grid fields, e.g. struct('SNR', 0.5, 'MARGIN', 0,
% 'WIN', {{[300 500]}}) to tune only alpha and lambda; TAG is appended to the output name.
% MARGIN 0 = RF centre inside the object (the 'strict' rule of sd_compute.m).
if ~exist('TAG', 'var'), TAG = ''; end
if exist('GR_SET', 'var'), fn_ = fieldnames(GR_SET); for k_ = 1:numel(fn_), GR.(fn_{k_}) = GR_SET.(fn_{k_}); end, end
if exist('QUICK', 'var') && QUICK
    GR.ALPHA = 0.5;  GR.SNR = [0.1 0.3];  GR.MARGIN = [0.5 1];  GR.WIN = {[300 500]};  GR.NLAMBDA = 8;  GR.K = 3;  GR.REPS = 1;  GR.TOPN = 2;
end
tC = C.tC(:);  nB = numel(tC);
nStim = numel(C.PAIR);
cls = ones(nStim, 1);  cls(C.PAIR(:) < (1:nStim)') = -1;
Wm = arrayfun(@(m) en_rf_assign(C, m), GR.MARGIN, 'UniformOutput', false);
nMis = NaN;
if any(GR.MARGIN == 0.5), nMis = nnz(Wm{GR.MARGIN == 0.5} ~= C.Wmargin); end
if any(GR.MARGIN == 0), fprintf('[%s] margin 0 vs sd_cache Wstrict: %d mismatching entries\n', MONKEY, nnz(Wm{GR.MARGIN == 0} ~= C.Wstrict)); end

for ai = AREAS
    area = C.areaNames{ai};  tA = tic;  rng(GR.SEED + ai, 'twister');
    ok = isfinite(pScale) & isfinite(pSpont);
    [~, mBig] = max(GR.MARGIN);
    cand0 = find(C.chArea == ai & C.SNRch >= min(GR.SNR) & any(Wm{mBig} ~= 0, 2) & ok);
    keepTr = any(Wm{mBig}(cand0, C.TR.stim) ~= 0, 1)';
    stim = C.TR.stim(keepTr);  tierV = C.tier(stim);  tierV = tierV(:);  cV = cls(stim);  y = cV == 1;
    nTr = numel(stim);
    Xall = (double(C.X(cand0, keepTr, :)) - pSpont(cand0)) ./ pScale(cand0);
    wts = balance_weights(tierV, cV);
    folds = zeros(nTr, GR.REPS);
    for r = 1:GR.REPS, folds(:, r) = make_folds(stim, GR.K); end
    fprintf('[%s %s] %d candidate sites (SNR >= %.1f, margin %.1f), %d trials\n', MONKEY, area, numel(cand0), ...
        min(GR.SNR), max(GR.MARGIN), nTr);

    rows = {};
    for wi = 1:numel(GR.WIN)
        win = GR.WIN{wi};  wm = tC > win(1) & tC < win(2);
        Xw = mean(Xall(:, :, wm), 3);
        for mi = 1:numel(GR.MARGIN)
            for si = 1:numel(GR.SNR)
                uSel = C.SNRch(cand0) >= GR.SNR(si) & any(Wm{mi}(cand0, :) ~= 0, 2);
                nU = nnz(uSel);
                if nU < 3, continue; end
                Wt = double(Wm{mi}(cand0(uSel), stim));
                X = Xw(uSel, :);
                trWithSite = mean(any(Wt ~= 0, 1));
                Fall = (cV' .* (Wt .* centre(X, stim, C.PAIR, true(nTr, 1))))';
                for a = GR.ALPHA
                    [~, pil] = lassoglm(Fall, y, 'binomial', 'Alpha', a, 'NumLambda', GR.NLAMBDA, ...
                        'LambdaRatio', GR.LRATIO, 'Standardize', true, 'Weights', wts);
                    grid = max(pil.Lambda) * logspace(log10(GR.LRATIO), 0, GR.NLAMBDA);
                    [dSum, aSum, wSum] = deal(zeros(1, GR.NLAMBDA), zeros(1, GR.NLAMBDA), 0);
                    for r = 1:GR.REPS
                        for kf = 1:GR.K
                            tr = folds(:, r) ~= kf;  te = ~tr;
                            Fm = (cV' .* (Wt .* centre(X, stim, C.PAIR, tr)))';
                            [B, FI] = lassoglm(Fm(tr, :), y(tr), 'binomial', 'Alpha', a, 'Lambda', grid, ...
                                'Standardize', true, 'Weights', wts(tr));
                            [~, ord] = sort(FI.Lambda);  B = B(:, ord);  b0 = FI.Intercept(ord);
                            eta = Fm(te, :) * B + b0;
                            p = min(max(1 ./ (1 + exp(-eta)), 1e-6), 1 - 1e-6);
                            ww = wts(te);
                            dSum = dSum + sum(-2 * ww .* (y(te) .* log(p) + (~y(te)) .* log(1 - p)), 1);
                            aSum = aSum + sum(ww .* ((eta > 0) == y(te)), 1);
                            wSum = wSum + sum(ww);
                        end
                    end
                    dev = dSum / wSum;  acc = aSum / wSum;
                    [dmin, li] = min(dev);
                    rows(end + 1, :) = {win(1), GR.MARGIN(mi), GR.SNR(si), a, nU, trWithSite, grid(li), li, dmin, acc(li), max(acc)}; %#ok<SAGROW>
                end
            end
        end
        fprintf('   window %d-%d done (%.0f s)\n', win, toc(tA));
    end
    T = cell2table(rows, 'VariableNames', {'winStart', 'margin', 'snr', 'alpha', 'nUnits', 'fracTrialsWithSite', ...
        'lambda', 'lambdaIdx', 'cvDeviance', 'cvAccAtBest', 'cvAccMax'});
    T = sortrows(T, 'cvDeviance');
    T.devGain = 2 * log(2) - T.cvDeviance;                         % deviance reduction vs chance (per trial)

    % ---- in-sample read-out over time for the TOPN settings ----
    nTop = min(GR.TOPN, height(T));
    T.t0 = nan(height(T), 3);  T.nNonzero = nan(height(T), 1);
    for k = 1:nTop
        mi = find(GR.MARGIN == T.margin(k));  win = [T.winStart(k) 500];  wm = tC > win(1) & tC < win(2);
        uSel = C.SNRch(cand0) >= T.snr(k) & any(Wm{mi}(cand0, :) ~= 0, 2);
        Wt = double(Wm{mi}(cand0(uSel), stim));
        Z = Wt .* centre(Xall(uSel, :, :), stim, C.PAIR, true(nTr, 1));
        Fm = (cV' .* mean(Z(:, :, wm), 3))';
        b = lassoglm(Fm, y, 'binomial', 'Alpha', T.alpha(k), 'Lambda', T.lambda(k), 'Standardize', true, 'Weights', wts);
        T.nNonzero(k) = nnz(b);
        S = squeeze(sum(Z .* b, 1));  S = S / std(reshape(S(:, wm), [], 1));
        T.t0(k, :) = en_fit_onsets(tC, image_width_curves(S, stim, tierV, C.img), 'shared', GR.FIT);
    end
    disp(T(1:min(12, height(T)), :));
    if exist('QUICK', 'var') && QUICK, continue; end
    save(fullfile(outDir, sprintf('en_tune_%s_%s%s.mat', MONKEY, area, TAG)), 'T', 'GR', 'cand0', 'nTr', 'nMis');
    fprintf('[%s %s] saved en_tune_%s_%s%s.mat (%.0f s)\n', MONKEY, area, MONKEY, area, TAG, toc(tA));
end

% =============================================================================
function Xt = centre(X, stim, PAIR, tr)
% subtract each site's mean response to the same image (both stimuli of the pair), using
% training trials tr only; X is sites x trials (x bins)
sz = size(X);  if numel(sz) == 2, sz(3) = 1; end
Mst = nan(sz(1), numel(PAIR), sz(3));
for s = unique(stim)'
    r = tr & stim == s;
    if any(r), Mst(:, s, :) = mean(X(:, r, :), 2); end
end
Img = 0.5 * (Mst + Mst(:, PAIR, :));
Xt = X - Img(:, stim, :);
Xt(~isfinite(Xt)) = 0;
end

function Y = image_width_curves(S, stim, tierV, img)
imgTr = img(stim);  imgTr = imgTr(:);
[~, ~, ii] = unique(imgTr);  nIm = max(ii);
M = zeros(nIm, size(S, 2));  n = accumarray(ii, 1);  tI = zeros(nIm, 1);
for k = 1:nIm, M(k, :) = mean(S(ii == k, :), 1);  tI(k) = tierV(find(ii == k, 1)); end
Y = zeros(size(S, 2), 3);
for t = 1:3, m = tI == t;  Y(:, t) = (sum(M(m, :) .* n(m), 1) / sum(n(m)))'; end
end

function fold = make_folds(stim, K)
fold = zeros(size(stim));
for s = unique(stim)'
    r = find(stim == s);  r = r(randperm(numel(r)));
    fold(r) = mod((0:numel(r) - 1) + randi(K), K) + 1;
end
end

function w = balance_weights(tierV, cV)
w = zeros(size(cV));  n = numel(cV);  cells = false(3, 2);
for t = 1:3, for c = 1:2, cells(t, c) = any(tierV == t & cV == 2 * c - 3); end, end
for t = 1:3
    for c = 1:2
        r = tierV == t & cV == 2 * c - 3;
        if any(r), w(r) = n / (nnz(cells) * nnz(r)); end
    end
end
end
