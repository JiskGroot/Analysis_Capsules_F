% en_cv_accuracy.m
% Cross-validated decoding accuracy over time for the Fig_width_main decoder (option 1 of the
% figure: percent correct instead of decoder output). Same sites, features and model as
% en_insample.m (Pieter normalisation, 'margin' RF rule, image-pair centring, alpha 0.5,
% lambda = the in-sample choice stored in en_insample_<M>_snr<thr>.mat), but 10-fold CV over
% trials (stratified by stimulus): in each fold the image means used for centring and the
% weights come from the training trials only; the held-out trials are scored in every 10-ms bin.
% Accuracy = fraction of held-out trials with score > 0, averaged per image, then per width
% (image-weighted mean +- s.e.m. across images, as en_insample.m).
% Set MONKEY ('N'/'F'). Output: <resultsDir>/elastic_net_decoder/en_cv_acc_<M>.mat
if ~exist('MONKEY', 'var'), MONKEY = 'N'; end
if MONKEY == 'F', cfg = config_thick_F(); SNR_THR = 0.1; else, cfg = config_thick(); SNR_THR = 0.7; end
NFOLD = 10;  LATE = [300 500];
outDir = fullfile(cfg.resultsDir, 'elastic_net_decoder');
IN = load(fullfile(outDir, sprintf('en_insample_%s_snr%g.mat', MONKEY, SNR_THR))).OUT;
C = load(fullfile(cfg.resultsDir, 'signed_decoder', 'sd_cache.mat'));
[pSpont, pScale] = en_pieter_norm(cfg, MONKEY, size(C.X, 1));
rng(20261023, 'twister');
tC = C.tC(:);  nB = numel(tC);  lateM = tC > LATE(1) & tC < LATE(2);
nStim = numel(C.PAIR);  cls = ones(nStim, 1);  cls(C.PAIR(:) < (1:nStim)') = -1;
OUT = struct('monkey', MONKEY, 'tC', tC, 'nFold', NFOLD);
for ai = 1:3
    area = C.areaNames{ai};  A0 = IN.(area);
    if ~A0.ok, continue; end
    cand = A0.channel;  Wa = double(C.Wmargin(cand, :));
    keepTr = any(Wa(:, C.TR.stim) ~= 0, 1)';
    stim = C.TR.stim(keepTr);  stim = stim(:);  tierV = C.tier(stim);  tierV = tierV(:);  cV = cls(stim);  nTr = numel(stim);
    Xa = (double(C.X(cand, keepTr, :)) - pSpont(cand)) ./ pScale(cand);
    % folds stratified by stimulus
    fold = zeros(nTr, 1);
    for s = unique(stim)', k = find(stim == s);  fold(k(randperm(numel(k)))) = mod(0:numel(k) - 1, NFOLD) + 1; end
    fold = mod(fold + randi(NFOLD) - 1, NFOLD) + 1;
    S = nan(nTr, nB);
    for kf = 1:NFOLD
        tr = fold ~= kf;  te = fold == kf;
        Img = image_means(Xa(:, tr, :), stim(tr), C.PAIR, nStim);           % from training trials only
        Ztr = Wa(:, stim(tr)) .* (Xa(:, tr, :) - Img(:, stim(tr), :));
        Zte = Wa(:, stim(te)) .* (Xa(:, te, :) - Img(:, stim(te), :));
        Ztr(~isfinite(Ztr)) = 0;  Zte(~isfinite(Zte)) = 0;
        Zl = mean(Ztr(:, :, lateM), 3);
        w = balance_weights(tierV(tr), cV(tr));
        b = lassoglm((cV(tr)' .* Zl)', cV(tr) == 1, 'binomial', 'Alpha', 0.5, 'Lambda', A0.lambda, 'Standardize', true, 'Weights', w);
        S(te, :) = squeeze(sum(Zte .* b, 1));
    end
    H = double(S > 0) + 0.5 * double(S == 0);
    img = C.img(stim);  img = img(:);  [ims, ~, ii] = unique(img);  nIm = numel(ims);
    imgN = accumarray(ii, 1);  imgAcc = zeros(nIm, nB);
    for kk = 1:nIm, imgAcc(kk, :) = mean(H(ii == kk, :), 1); end
    imgTier = arrayfun(@(kk) tierV(find(ii == kk, 1)), (1:nIm)');
    A = struct('area', area, 'acc', zeros(nB, 3), 'accSem', zeros(nB, 3), 'windowAcc', zeros(1, 3));
    for t = 1:3
        m = imgTier == t;
        A.acc(:, t) = (sum(imgAcc(m, :) .* imgN(m), 1) / sum(imgN(m)))';
        A.accSem(:, t) = std(imgAcc(m, :), 0, 1)' / sqrt(nnz(m));
        A.windowAcc(t) = mean(double(mean(S(tierV == t, lateM), 2) > 0));
    end
    OUT.(area) = A;
    fprintf('[%s %s] CV window accuracy (300-500 ms mean score) thin/med/thick %s; per-bin late %s (in-sample window %s)\n', MONKEY, area, ...
        mat2str(A.windowAcc, 3), mat2str(mean(A.acc(lateM, :), 1), 3), mat2str(A0.windowAcc, 3));
end
save(fullfile(outDir, sprintf('en_cv_acc_%s.mat', MONKEY)), 'OUT');

function Img = image_means(X, stim, PAIR, nStim)
[nU, ~, nB] = size(X);  Mst = nan(nU, nStim, nB);
for s = unique(stim)', Mst(:, s, :) = mean(X(:, stim == s, :), 2); end
Img = 0.5 * (Mst + Mst(:, PAIR, :));
end

function w = balance_weights(tierV, cV)
w = zeros(size(cV));  n = numel(cV);  cells = false(3, 2);
for t = 1:3, for c = 1:2, cells(t, c) = any(tierV == t & cV == 2 * c - 3); end, end
for t = 1:3, for c = 1:2, r = tierV == t & cV == 2 * c - 3;  if any(r), w(r) = n / (nnz(cells) * nnz(r)); end, end, end
end
