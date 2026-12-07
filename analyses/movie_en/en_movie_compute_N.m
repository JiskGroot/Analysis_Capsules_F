function EN = en_movie_compute_N(varargin)
%EN_MOVIE_COMPUTE_N Time-resolved weights of Pieter's elastic-net T/D decoder.
%
% Nilson lines, V1 and V4. Uses the trial set, site set, normalisation,
% quartet centring and site polarity of Attention_decoding_sparse_linear_V1_V4.
% Hyper = 'insample' (default): alpha/lambda of Pieter's in-sample elastic net
% there (alpha 0.5, lambda with maximum in-sample accuracy, 300-500 ms); no
% cross-validation, training trials = test trials.
% Hyper = 'cv': alpha/lambda from Attention_decoding_elastic_net_CV_V1_V4.
% Per BinMs bin one lassoglm fit on all trials at that fixed alpha/lambda
% gives a weight vector; the weights are then averaged per site over a
% sliding window of MABins bins (1:8, 2:9, ...).
%
% Weight sign: features are response x site polarity, so a positive weight
% means the site responds more when it lies on the target curve (T > D).
%
% Run Attention_decoding_sparse_linear_V1_V4 first.

p = inputParser;
p.addParameter('Monkey', 'N', @(x) any(strcmp(x, {'N', 'F'})));
p.addParameter('BinMs', 10, @(x) isnumeric(x) && isscalar(x) && x >= 1);
p.addParameter('MABins', 8, @(x) isnumeric(x) && isscalar(x) && x >= 1);
p.addParameter('TimeRange', [-200 500], @(x) isnumeric(x) && numel(x) == 2);
p.addParameter('Hyper', 'insample', @(x) any(strcmp(x, {'insample', 'cv'})));
p.addParameter('DoCV', false, @(x) islogical(x) && isscalar(x));
p.addParameter('ChunkTrials', 100, @(x) isnumeric(x) && isscalar(x));
p.addParameter('SaveFile', '', @(x) ischar(x) || isstring(x));
p.addParameter('OnlyCache', false, @(x) islogical(x) && isscalar(x));
p.addParameter('Areas', {}, @iscell);
% Areas: subset to fit (default all of the monkey's areas); when SaveFile
% already exists, its other areas are kept and the new ones added
p.parse(varargin{:});
opt = p.Results;

cfg = config();
PP = en_paths(opt.Monkey);
outDir = PP.outDir;
if ~exist(outDir, 'dir'), mkdir(outDir); end
saveFile = char(opt.SaveFile);
if isempty(saveFile)
    saveFile = fullfile(outDir, sprintf('en_timeresolved_%s_bin%d_ma%d_%s.mat', ...
        opt.Monkey, opt.BinMs, opt.MABins, opt.Hyper));
end

baseFile = PP.baseFile;
assert(isfile(baseFile), 'Missing %s (N: en_base_N_IT; F: en_base_F).', baseFile);
BASE = load(baseFile, 'OUT'); BASE = BASE.OUT;

%% Read single-trial normMUA once, binned (cached)
cacheFile = fullfile(outDir, sprintf('binned_normMUA_%s_bin%d_%d_%d.mat', ...
    opt.Monkey, opt.BinMs, opt.TimeRange(1), opt.TimeRange(2)));
areas = PP.areas;
if isfile(cacheFile)
    load(cacheFile, 'binned', 'trialsAll', 'binWin');
    fprintf('Loaded %s\n', cacheFile);
    nBins = size(binWin, 1);
else
    dataDir = PP.dataDir;
    m1 = matfile(fullfile(dataDir, 'ObjAtt_lines_normMUA.mat'));
    m2 = matfile(fullfile(dataDir, 'ObjAtt_lines_MUA_trials.mat'));
    tb = double(m2.tb); tb = tb(:)';
    edges = opt.TimeRange(1):opt.BinMs:opt.TimeRange(2);
    nBins = numel(edges) - 1;
    binWin = [edges(1:end-1)' edges(2:end)'];
    binSamples = cell(nBins, 1);
    for k = 1:nBins
        binSamples{k} = find(tb >= edges(k) & tb < edges(k+1));
        assert(~isempty(binSamples{k}), 'Bin %d has no samples.', k);
    end

    trialsAll = [];
    siteHi = 0;
    for a = 1:numel(areas)
        trialsAll = union(trialsAll, BASE.(areas{a}).trialIndex(:));
        siteHi = max(siteHi, max(BASE.(areas{a}).siteIndexGlobal(:)));
    end
    nT = numel(trialsAll);
    rowOf = zeros(max(trialsAll), 1);
    rowOf(trialsAll) = 1:nT;
    binned = zeros(siteHi, nT, nBins, 'single');
    t0 = tic;
    for first = 1:opt.ChunkTrials:nT
        rows = first:min(nT, first + opt.ChunkTrials - 1);
        gTr = trialsAll(rows);
        raw = m1.normMUA(1:siteHi, gTr(1):gTr(end), :);
        raw = raw(:, gTr - gTr(1) + 1, :);
        for k = 1:nBins
            binned(:, rows, k) = single(mean(raw(:, :, binSamples{k}), 3, 'omitnan'));
        end
        fprintf('  read trials %d-%d of %d (%.0f s)\n', rows(1), rows(end), nT, toc(t0));
    end
    save(cacheFile, 'binned', 'trialsAll', 'binWin', '-v7.3');
    fprintf('Saved %s\n', cacheFile);
end
if opt.OnlyCache
    EN = [];
    return;
end
nT = numel(trialsAll);
rowOf = zeros(max(trialsAll), 1);
rowOf(trialsAll) = 1:nT;

if strcmp(opt.Hyper, 'cv') || opt.DoCV
    cvFile = fullfile(cfg.resultsDir, ...
        'Attention_decoder_elastic_net_CV_V1_V4_quartetCentered_minSites20_N.mat');
    assert(isfile(cvFile), 'Run Attention_decoding_elastic_net_CV_V1_V4 first.');
    CV = load(cvFile, 'OUT'); CV = CV.OUT;
end


fitAreas = areas;
if ~isempty(opt.Areas), fitAreas = opt.Areas; end
if strcmp(opt.Hyper, 'cv') || opt.DoCV
    fitAreas = fitAreas(isfield(CV, fitAreas)); % Pieter's CV script has V1/V4 only
end

%% Per area: fit per bin, then sliding average of the weights
EN = struct();
if isfile(saveFile)
    % keep areas fitted before (same bins and window)
    old = load(saveFile, 'EN');
    assert(isequal(old.EN.binWin, binWin) && old.EN.maBins == opt.MABins, ...
        'Existing %s uses other bins.', saveFile);
    EN = old.EN;
end
EN.description = ['Per-bin refit of Pieter''s elastic-net T/D decoder ' ...
    '(fixed alpha/lambda from his 300-500 ms fit), weights averaged over a ' ...
    'sliding window of bins.'];
EN.hyper = opt.Hyper;
EN.binMs = opt.BinMs;
EN.maBins = opt.MABins;
EN.binWin = binWin;
nMA = nBins - opt.MABins + 1;
EN.maWin = [binWin(1:nMA, 1), binWin(opt.MABins:nBins, 2)];

for a = 1:numel(fitAreas)
    area = fitAreas{a};
    D = BASE.(area);
    if strcmp(opt.Hyper, 'insample')
        M0 = D.elasticNetLogistic;
        alpha = M0.alpha;
        lambda = M0.lambda;
        refCoef = M0.coefficient;
        refAcc = M0.accuracy;
    else
        C = CV.(area);
        alpha = C.selectedAlpha;
        lambda = C.selectedLambda;
        refCoef = C.finalCoefficient;
        refAcc = C.selectedMeanAccuracy;
    end
    y = D.classLabel;
    w = classBalancingWeights(y);
    rows = rowOf(D.trialIndex);
    gs = D.siteIndexGlobal(:);
    base = double(D.baseline(D.siteIndexLocal(:)))';
    scl = double(D.responseScale(D.siteIndexLocal(:)))';
    nS = numel(gs);
    fprintf('\n%s: %d trials, %d sites, alpha %.3g, lambda %.4g\n', ...
        area, numel(y), nS, alpha, lambda);

    % normalised response per trial x site x bin
    Rn = permute(double(binned(gs, rows, :)), [2 1 3]);
    Rn = (Rn - base) ./ scl;

    % sanity: averaging the 300-500 ms bins reproduces Pieter's features
    late = binWin(:, 1) >= 300 & binWin(:, 2) <= 500;
    if nnz(late) * opt.BinMs == 200
        Rlate = mean(Rn(:, :, late), 3);
        dev = max(abs(Rlate(D.availability) - D.normalizedResponse(D.availability)));
        fprintf('  check vs Pieter late features: max |diff| = %.2g\n', dev);
        assert(dev < 1e-4, '%s binned responses do not match Pieter''s features.', area);
        Xchk = makeFeatures(Rlate, D, true(size(y)));
        Bchk = lassoglm(Xchk, y == 1, 'binomial', 'Alpha', alpha, ...
            'Lambda', lambda, 'Standardize', true, 'Weights', w);
        fprintf('  check vs Pieter final weights: corr %.4f\n', ...
            corr(Bchk, refCoef));
    end

    Braw = zeros(nS, nBins);
    Bstd = zeros(nS, nBins);
    b0 = zeros(1, nBins);
    accIn = nan(1, nBins);
    accCV = nan(1, nBins);
    nNZ = zeros(1, nBins);
    if opt.DoCV
        foldIdx = CV.(area).foldIndex(:, 1);
    end
    for k = 1:nBins
        X = makeFeatures(Rn(:, :, k), D, true(size(y)));
        [B, st] = lassoglm(X, y == 1, 'binomial', 'Alpha', alpha, ...
            'Lambda', lambda, 'Standardize', true, 'Weights', w);
        Braw(:, k) = B;
        Bstd(:, k) = B .* std(X, 0, 1)';
        b0(k) = st.Intercept;
        nNZ(k) = nnz(B);
        accIn(k) = mean(sign0(X * B + st.Intercept) == y);
        if opt.DoCV
            sc = nan(size(y));
            for f = 1:max(foldIdx)
                te = foldIdx == f;
                Xf = makeFeatures(Rn(:, :, k), D, ~te);
                [Bf, sf] = lassoglm(Xf(~te, :), y(~te) == 1, 'binomial', ...
                    'Alpha', alpha, 'Lambda', lambda, 'Standardize', true, ...
                    'Weights', classBalancingWeights(y(~te)));
                sc(te) = Xf(te, :) * Bf + sf.Intercept;
            end
            accCV(k) = mean(sign0(sc) == y);
        end
        fprintf('  bin %2d [%4d %4d] nonzero %3d  acc in %.3f  cv %.3f\n', ...
            k, binWin(k, 1), binWin(k, 2), nNZ(k), accIn(k), accCV(k));
    end

    maRaw = zeros(nS, nMA);
    maStd = zeros(nS, nMA);
    for f = 1:nMA
        maRaw(:, f) = mean(Braw(:, f:f + opt.MABins - 1), 2);
        maStd(:, f) = mean(Bstd(:, f:f + opt.MABins - 1), 2);
    end

    % per-site T-D (normalised units) per bin, for comparison with the old colouring
    tdBin = zeros(nS, nBins);
    for k = 1:nBins
        X = makeFeatures(Rn(:, :, k), D, true(size(y)));
        % feature x class = centred response x role, so its mean is (T-D)/2
        Z = X .* y;
        Z(~D.availability) = NaN;
        tdBin(:, k) = 2 * mean(Z, 1, 'omitnan')';
    end

    R = struct();
    R.alpha = alpha;
    R.lambda = lambda;
    R.siteIndexGlobal = gs;
    R.siteIndexLocal = D.siteIndexLocal(:);
    R.Braw = Braw;
    R.Bstd = Bstd;
    R.intercept = b0;
    R.nNonzero = nNZ;
    R.accInSample = accIn;
    R.accCV = accCV;
    R.maRaw = maRaw;
    R.maStd = maStd;
    R.tdBin = tdBin;
    R.pieterLateCoefficient = refCoef;
    R.pieterLateAccuracy = refAcc;
    EN.(area) = R;
end

save(saveFile, 'EN', '-v7.3');
fprintf('Saved %s\n', saveFile);
end

function X = makeFeatures(Rn, D, trainMask)
% Pieter's makeFoldFeatures for one time bin.
nQ = max(D.quartet);
qm = nan(nQ, size(Rn, 2));
for q = unique(D.quartet(:))'
    use = trainMask & D.quartet == q;
    qm(q, :) = mean(Rn(use, :), 1, 'omitnan');
end
X = (Rn - qm(D.quartet, :)) .* D.canonicalSign;
X(~D.availability | ~isfinite(X)) = 0;
end

function w = classBalancingWeights(y)
n = numel(y);
w = zeros(n, 1);
w(y == 1) = n / (2 * nnz(y == 1));
w(y == -1) = n / (2 * nnz(y == -1));
end

function c = sign0(s)
c = ones(size(s));
c(s < 0) = -1;
end
