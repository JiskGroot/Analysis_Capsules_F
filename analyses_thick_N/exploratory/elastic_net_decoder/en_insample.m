% en_insample.m
% In-sample (no cross-validation) elastic-net attention read-out for thick2, to ask
% WHEN attention information can first be read out per object width, not how well
% it generalises. Trains and reads out on the same trials (performance is inflated by
% design; the onsets are the quantity of interest).
%
% Same features as en_decode.m with NORM = 'pieter': site-normalised MUA
% ((normMUA - spontaneous) / (top - spontaneous)), image-pair centring (all trials),
% signed by RF role (+1 target, -1 distractor; 'margin' rule). No day centring.
% Model choice as Pieter's in-sample comparison (Attention_decoding_sparse_linear_V1_V4.m):
% alpha = 0.5, 60-lambda path (ratio 1e-4), lambda with the highest in-sample
% accuracy (ties: fewest nonzero weights, then largest lambda). Weights balance width x
% class. The 300-500 ms weights are applied to every 10-ms bin of the same trials.
% Onsets: image-mean output per width, logistic fits with a shared slope (t0 per
% width) and with free slopes (t0 and tau per width) to check whether the widths have
% similar steepness. Image bootstrap (CIs), width-label permutation (thin vs thick).
% Set MONKEY ('N'/'F'); SNR threshold N 0.7, F 0.5 unless SNR_THR is given.
% TUNED = true: per area, SNR threshold, RF margin, training window, alpha and lambda are
% taken from the best (minimum CV deviance) setting of en_tune.m instead of the defaults;
% output then en_insample_<MONKEY>_tuned.mat.
% Output: <resultsDir>/elastic_net_decoder/en_insample_<MONKEY>_snr<SNR_THR>.mat

if ~exist('MONKEY', 'var'), MONKEY = 'N'; end
if MONKEY == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
if ~exist('SNR_THR', 'var'), SNR_THR = 0.7 * (MONKEY == 'N') + 0.5 * (MONKEY == 'F'); end
outDir = fullfile(cfg.resultsDir, 'elastic_net_decoder');
C = load(fullfile(cfg.resultsDir, 'signed_decoder', 'sd_cache.mat'));
[pSpont, pScale] = en_pieter_norm(cfg, MONKEY, size(C.X, 1));
P = struct('SNR_THR', SNR_THR, 'LATE', [300 500], 'ALPHA', 0.5, 'NLAMBDA', 60, 'LAMBDA_RATIO', 1e-4, ...
    'FIT', [-100 500], 'NBOOT', 1000, 'NPERM', 1000, 'SIG_P', 0.01, 'SIG_RUN', 3, 'COEF_TOL', 1e-8, 'SEED', 20261016);
rng(P.SEED, 'twister');
tC = C.tC(:);  nB = numel(tC);
lateM = tC > P.LATE(1) & tC < P.LATE(2);
nStim = numel(C.PAIR);
cls = ones(nStim, 1);  cls(C.PAIR(:) < (1:nStim)') = -1;
Wall = C.Wmargin;
OUT = struct('monkey', MONKEY, 'P', P, 'tC', tC);
if ~exist('TUNED', 'var'), TUNED = false; end
% Optional: BASE_CORR = true / 'trial' subtracts each trial's pre-stimulus mean (-100..0 ms) per
% site, 'stim' the mean pre-stimulus activity of the trial's stimulus (averaged over its trials);
% MARGIN (deg) replaces the default 'margin' RF rule (0.5 deg); FTAG is appended to the file name
if ~exist('BASE_CORR', 'var'), BASE_CORR = false; end
if ~exist('MARGIN', 'var'), MARGIN = []; end
if ~exist('FTAG', 'var'), FTAG = ''; end
OUT.baseCorr = BASE_CORR;  OUT.margin = MARGIN;

for ai = 1:3
    area = C.areaNames{ai};  tStart = tic;
    snrA = P.SNR_THR;  lateM = tC > P.LATE(1) & tC < P.LATE(2);  Wall = C.Wmargin;  tune = [];
    if ~isempty(MARGIN), Wall = en_rf_assign(C, MARGIN); end
    if TUNED
        if ~exist('TAG', 'var'), TAG = ''; end
        TT = load(fullfile(outDir, sprintf('en_tune_%s_%s%s.mat', MONKEY, area, TAG)), 'T');  tune = TT.T(1, :);
        snrA = tune.snr;  lateM = tC > tune.winStart & tC < 500;  Wall = en_rf_assign(C, tune.margin);
    end
    cand = find(C.chArea == ai & C.SNRch >= snrA & any(Wall ~= 0, 2) & isfinite(pScale) & isfinite(pSpont));
    A = struct('area', area, 'nCand', numel(cand), 'ok', numel(cand) >= 5);
    if ~A.ok, fprintf('[%s %s] %d candidate units, skipped\n', MONKEY, area, numel(cand)); OUT.(area) = A; continue; end
    Wa = double(Wall(cand, :));
    keepTr = any(Wa(:, C.TR.stim) ~= 0, 1)';
    stim = C.TR.stim(keepTr);  tierV = C.tier(stim);  tierV = tierV(:);  cV = cls(stim);
    nTr = numel(stim);  nU = numel(cand);
    Xa = (double(C.X(cand, keepTr, :)) - pSpont(cand)) ./ pScale(cand);
    if isequal(BASE_CORR, true) || strcmp(BASE_CORR, 'trial')          % per trial
        Xa = Xa - mean(Xa(:, :, tC >= -100 & tC <= 0), 3);
    elseif strcmp(BASE_CORR, 'stim')                                    % per stimulus (mean over its trials)
        pre = mean(Xa(:, :, tC >= -100 & tC <= 0), 3);
        [~, ~, si] = unique(stim);
        for k = 1:max(si), Xa(:, si == k, :) = Xa(:, si == k, :) - mean(pre(:, si == k), 2); end
    end
    Z = Wa(:, stim) .* centre_pairs(Xa, stim, C.PAIR);                % nU x nTr x nB, target-aligned
    Zl = mean(Z(:, :, lateM), 3);
    w = balance_weights(tierV, cV);
    if TUNED
        [B, FI] = lassoglm((cV' .* Zl)', cV == 1, 'binomial', 'Alpha', tune.alpha, 'Lambda', tune.lambda, ...
            'Standardize', true, 'Weights', w);
    else
        [B, FI] = lassoglm((cV' .* Zl)', cV == 1, 'binomial', 'Alpha', P.ALPHA, 'NumLambda', P.NLAMBDA, ...
            'LambdaRatio', P.LAMBDA_RATIO, 'Standardize', true, 'Weights', w);
    end
    acc = mean(hit(Zl' * B), 1);                                       % in-sample, target-aligned
    nz = sum(abs(B) > P.COEF_TOL * max(max(abs(B), [], 1), 1), 1);
    cand_ = find(acc >= max(acc) - 1e-12);
    cand_ = cand_(nz(cand_) == min(nz(cand_)));
    [~, k] = max(FI.Lambda(cand_));  sel = cand_(k);
    b = B(:, sel);
    S = squeeze(sum(Z .* b, 1));                                       % nTr x nB
    sdLate = std(reshape(S(:, lateM), [], 1));  Sn = S / sdLate;
    A.nUnits = nU;  A.nNonzero = nz(sel);  A.lambda = FI.Lambda(sel);  A.inSampleAcc = acc(sel);
    A.nTrials = accumarray(tierV, 1, [3 1])';  A.beta = b;  A.channel = cand;  A.snr = snrA;  A.tune = tune;
    A.windowAcc = arrayfun(@(t) mean(hit(Zl(:, tierV == t)' * b)), 1:3);

    % per image, per width
    img = C.img(stim);  img = img(:);  [ims, ~, ii] = unique(img);  nIm = numel(ims);
    imgN = accumarray(ii, 1);  imgMean = zeros(nIm, nB);  imgAcc = zeros(nIm, nB);
    for kk = 1:nIm, imgMean(kk, :) = mean(Sn(ii == kk, :), 1);  imgAcc(kk, :) = mean(hit(Sn(ii == kk, :)), 1); end
    imgTier = arrayfun(@(kk) tierV(find(ii == kk, 1)), (1:nIm)');
    A.nImages = accumarray(imgTier, 1, [3 1])';
    [A.curve, A.sem, A.acc, A.accSem] = deal(zeros(nB, 3));  A.sig = false(nB, 3);
    for t = 1:3
        m = imgTier == t;
        A.curve(:, t) = wmean(imgMean(m, :), imgN(m));  A.sem(:, t) = std(imgMean(m, :), 0, 1)' / sqrt(nnz(m));
        A.acc(:, t) = wmean(imgAcc(m, :), imgN(m));  A.accSem(:, t) = std(imgAcc(m, :), 0, 1)' / sqrt(nnz(m));
        [~, pp] = ttest(imgMean(m, :), 0, 'Tail', 'right');
        A.sig(:, t) = runs_min(pp(:) < P.SIG_P & tC >= 0, P.SIG_RUN);
    end
    A.decodable = any(A.sig, 1);
    A.imgMean = imgMean;  A.imgTier = imgTier;  A.imgN = imgN;          % per-image output (alternative onset measures)

    % shared- and free-slope fits with image bootstrap
    for md = ["shared", "free"]
        mdc = char(md);
        [t0, prm] = fit_onsets(tC, A.curve, mdc, P.FIT);
        bt = nan(P.NBOOT, 3);  btau = nan(P.NBOOT, 3);
        for kb = 1:P.NBOOT
            Yb = zeros(nB, 3);
            for t = 1:3
                idx = find(imgTier == t);  pick = idx(randi(numel(idx), numel(idx), 1));
                Yb(:, t) = wmean(imgMean(pick, :), imgN(pick));
            end
            [bt(kb, :), pb] = fit_onsets(tC, Yb, mdc, P.FIT, t0);
            btau(kb, :) = pb(:, 4)';
        end
        F = struct('t0', t0, 'tau', prm(:, 4)', 'amp', prm(:, 2)', 'params', prm, 'boot', bt, 'bootTau', btau, ...
            'ci', prctile(bt, [2.5 97.5]), 'tauCI', prctile(btau, [2.5 97.5]), 'diff', t0(1) - t0(3), ...
            'diffCI', prctile(bt(:, 1) - bt(:, 3), [2.5 97.5]), 'fitFail', mean(isnan(bt), 1));
        if strcmp(mdc, 'free')
            F.tauDiffCI = prctile(btau(:, 1) - btau(:, 3), [2.5 97.5]);           % thin - thick steepness
            F.tauDiffP = 2 * min(mean(btau(:, 1) - btau(:, 3) <= 0, 'omitnan'), mean(btau(:, 1) - btau(:, 3) >= 0, 'omitnan'));
        end
        % thin vs thick: width labels permuted across images
        use = find(imgTier == 1 | imgTier == 3);  lab0 = imgTier(use);  nul = nan(P.NPERM, 1);
        for kp = 1:P.NPERM
            lab = lab0(randperm(numel(lab0)));  Yp = A.curve;
            Yp(:, 1) = wmean(imgMean(use(lab == 1), :), imgN(use(lab == 1)));
            Yp(:, 3) = wmean(imgMean(use(lab == 3), :), imgN(use(lab == 3)));
            tp = fit_onsets(tC, Yp, mdc, P.FIT, t0);  nul(kp) = tp(1) - tp(3);
        end
        nl = nul(isfinite(nul));
        F.pPerm = NaN;  if isfinite(F.diff) && ~isempty(nl), F.pPerm = (1 + nnz(abs(nl) >= abs(F.diff))) / (1 + numel(nl)); end
        A.fit.(mdc) = F;
    end
    OUT.(area) = A;
    fprintf(['[%s %s] SNR>=%.2g: %d units (%d nonzero), in-sample acc %.3f, window acc %s | decodable %s\n' ...
             '   shared t0 %s, tau %.0f ms; thin-thick %+.0f [%.0f %.0f] P %.3f\n' ...
             '   free   t0 %s, tau %s ms (CI thin %s, thick %s); thin-thick tau %s P %.3f; thin-thick t0 %+.0f P %.3f (%.0f s)\n'], ...
        MONKEY, area, snrA, nU, A.nNonzero, A.inSampleAcc, mat2str(A.windowAcc, 3), mat2str(A.decodable), ...
        mat2str(round(A.fit.shared.t0)), A.fit.shared.tau(1), A.fit.shared.diff, A.fit.shared.diffCI, A.fit.shared.pPerm, ...
        mat2str(round(A.fit.free.t0)), mat2str(round(A.fit.free.tau)), mat2str(round(A.fit.free.tauCI(:, 1)')), ...
        mat2str(round(A.fit.free.tauCI(:, 3)')), mat2str(round(A.fit.free.tauDiffCI)), A.fit.free.tauDiffP, ...
        A.fit.free.diff, A.fit.free.pPerm, toc(tStart));
end
if TUNED, fn = sprintf('en_insample_%s_tuned%s.mat', MONKEY, TAG); else, fn = sprintf('en_insample_%s_snr%g%s.mat', MONKEY, P.SNR_THR, FTAG); end
save(fullfile(outDir, fn), 'OUT', '-v7.3');
fprintf('[%s] saved %s\n', MONKEY, fn);

% =============================================================================
function Xt = centre_pairs(Xa, stim, PAIR)
% subtract each unit's mean response to the same image (both stimuli of the pair), all trials
[nU, ~, nB] = size(Xa);
Mst = nan(nU, numel(PAIR), nB);
for s = unique(stim)', Mst(:, s, :) = mean(Xa(:, stim == s, :), 2); end
Img = 0.5 * (Mst + Mst(:, PAIR, :));
Xt = Xa - Img(:, stim, :);
Xt(~isfinite(Xt)) = 0;
end

function [t0, prm] = fit_onsets(t, Y, mode, rng_, start)
% as en_nature_compute.m: logistic per width, b and a linear, t0 and log(s) searched
t = double(t(:));  use = t >= rng_(1) & t <= rng_(2);  t = t(use);  Y = double(Y(use, :));  nW = size(Y, 2);
if nargin < 5 || any(~isfinite(start)), start = [150 200 250]; else, start = start(:)'; end
opt = optimset('Display', 'off', 'MaxFunEvals', 2000, 'MaxIter', 2000, 'TolX', 1e-3, 'TolFun', 1e-8);
t0 = nan(1, nW);  prm = nan(nW, 4);
switch mode
    case 'free'
        for w = 1:nW
            best = Inf;
            for s0 = unique([start(min(w, end)) 150 250])
                q = fminsearch(@(q) sse1(q, t, Y(:, w)), [s0 log(20)], opt);  e = sse1(q, t, Y(:, w));
                if e < best, best = e; qb = q; end
            end
            [~, ba] = sse1(qb, t, Y(:, w));  prm(w, :) = [ba' qb(1) exp(qb(2))];
        end
    case 'shared'
        if numel(start) ~= nW, start = repmat(200, 1, nW); end
        best = Inf;
        for sh = [0 -40 40]
            q = fminsearch(@(q) sseShared(q, t, Y), [start + sh, log(20)], opt);  e = sseShared(q, t, Y);
            if e < best, best = e; qb = q; end
        end
        [~, BA] = sseShared(qb, t, Y);
        for w = 1:nW, prm(w, :) = [BA(:, w)' qb(w) exp(qb(end))]; end
end
for w = 1:nW
    if prm(w, 2) > 0 && prm(w, 3) > 0 && prm(w, 3) < 450 && prm(w, 4) > 3 && prm(w, 4) < 150, t0(w) = prm(w, 3); end
end
end

function [e, ba] = sse1(q, t, y)
g = 1 ./ (1 + exp(-(t - q(1)) / exp(q(2))));  M = [ones(size(t)) g];  ba = M \ y;  e = sum((y - M * ba).^2);
end

function [e, BA] = sseShared(q, t, Y)
nW = size(Y, 2);  e = 0;  BA = zeros(2, nW);
for w = 1:nW, [ew, ba] = sse1([q(w) q(end)], t, Y(:, w));  e = e + ew;  BA(:, w) = ba; end
end

function m = wmean(A, n), m = (sum(A .* n(:), 1) / sum(n))'; end
function h = hit(s), h = double(s > 0) + 0.5 * double(s == 0); end

function s = runs_min(mask, n)
m = mask(:)';  s = false(size(m));  d = diff([0 m 0]);  on = find(d == 1);  off = find(d == -1) - 1;
for k = 1:numel(on), if off(k) - on(k) + 1 >= n, s(on(k):off(k)) = true; end, end
s = s(:);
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
