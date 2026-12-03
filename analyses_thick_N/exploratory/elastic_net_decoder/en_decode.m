% en_decode.m
% Elastic-net version of the signed target/distractor decoder for the thick2
% datasets, following Pieter's V1/V4 attention decoder
% (analyses/decoding/Attention_decoding_elastic_net_CV_V1_V4.m), with a
% time-resolved read-out so that attention onsets can be compared across widths.
% Run sd_compute.m first (this script reuses signed_decoder/sd_cache.mat).
% Set MONKEY = 'N' / 'F' (default 'N'), optionally RULES = {'strict'} /
% {'strict','margin'} (default both), AREAS = 1:3, QUICK = true for a smoke test.
%
% Features (as sd_decode.m, all means from training trials only):
%   x~ = single-trial response, minus its own pre-stimulus mean, minus the
%        unit's recording-day mean, minus the unit's mean response to the same
%        image (average of the two stimuli of a same-image pair; T and D swapped).
%   z  = w * x~, with w = +1 (RF on target), -1 (distractor), 0 (elsewhere).
%        After centring, z = (T - D)/2 + noise for every unit on either object.
% Pieter's formulation: class c = +1 for the lower-numbered stimulus of each
% image pair and -1 for its partner, feature F = c * z (sign fixed per image
% and site, like his canonical quartet sign). Logistic regression of c on F is
% then a target/distractor read-out whose target-aligned score is
%       S = c * (F * beta) = z * beta        (> 0 = correct trial).
% The intercept is dropped from S: every image contributes both classes, so it
% carries no attention information, and it would not transfer across time bins.
%
% Decoder (one per area and RF rule, trained on all widths at once):
%   lassoglm(..., 'binomial', 'Alpha', a, 'Lambda', grid, 'Standardize', true)
%   observation weights balance class x width tier (equal total weight per cell).
%   Hyperparameters: alpha grid x 24-lambda grid, REPS x K-fold CV stratified by
%   stimulus (so by image, class and width), late window (300-500 ms) features;
%   one-standard-error rule -> sparsest model within 1 SE of the best mean
%   accuracy (Pieter's rule). The same CV folds give the held-out scores below.
%
% Read-outs over time (held-out trials, scored per width tier):
%   'late' : the selected late-window weights (per fold) applied to every 10-ms
%            bin. One decoder per fold, so the onset is the time at which the
%            late attention pattern appears. Primary measure.
%   'tr'   : weights refitted in every TR_BIN-ms bin with the selected alpha and
%            lambda (catches early signal carried by other units).
%   matched: 'late' read-out with K randomly drawn contributing units per trial
%            (K = median over thin trials), controlling for unit count.
% Onsets:
%   t50   : first time the 30-ms smoothed accuracy reaches half of its 300-500 ms
%           level and stays there >= HOLD_MS (same definition as sd_decode).
%   onset : first bin of a run of >= SIG_RUN bins above the familywise 95%
%           permutation chance level (image pairs relabelled, fixed alpha/lambda).
%   A width tier without any such run is 'not decodable': its t50s (all
%   read-outs) and the P values involving it are set to NaN (R.decodable).
% Statistics on t50 (thin vs thick):
%   site bootstrap (units resampled, weights fixed) -> 95% CI and P;
%   image-level tier permutation (width labels shuffled across images, the
%   decoder is shared by all widths so no refitting is needed) -> P.
%
% Output: <resultsDir>/elastic_net_decoder/en_results_<MONKEY>.mat

if ~exist('MONKEY', 'var'), MONKEY = 'N'; end
MONKEY = upper(MONKEY);
if ~exist('RULES', 'var'), RULES = {'strict', 'margin'}; end
if ~exist('AREAS', 'var'), AREAS = 1:3; end
if MONKEY == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
outDir = fullfile(cfg.resultsDir, 'elastic_net_decoder');
if ~exist(outDir, 'dir'), mkdir(outDir); end
C = load(fullfile(cfg.resultsDir, 'signed_decoder', 'sd_cache.mat'));
% NORM = 'trial' (default): per-trial pre-stimulus baseline + recording-day centring.
% NORM = 'pieter': Pieter's normalisation (Attention_decoding_V1_proof.m),
%   (normMUA - site's spontaneous mean) / (site's top response - spontaneous mean),
%   no per-trial baseline and no day centring; results saved with suffix '_pieter'.
if ~exist('NORM', 'var'), NORM = 'trial'; end
SUFFIX = '';
if strcmp(NORM, 'pieter')
    SUFFIX = '_pieter';
    [pSpont, pScale] = en_pieter_norm(cfg, MONKEY, size(C.X, 1));
end

P = struct( ...
    'SNR_THR',      0.7, ...
    'BASE',         [-150 0], ...
    'LATE',         [300 500], ...
    'ALPHA',        [0.1 0.25 0.5 0.75 1], ...
    'NLAMBDA',      24, ...
    'LAMBDA_RATIO', 1e-3, ...
    'K',            10, ...
    'REPS',         2, ...
    'COEF_TOL',     1e-8, ...
    'DO_TR',        true, ...
    'TR_BIN',       20, ...
    'NPERM',        100, ...
    'PERM_K',       5, ...
    'NBOOT',        1000, ...
    'NTIERPERM',    2000, ...
    'MATCH_REPS',   20, ...
    'HOLD_MS',      50, ...
    'SIG_RUN',      3, ...
    'SEED',         130926);
if MONKEY == 'F', P.SNR_THR = 0.1; end          % as sd_decode / nature_fig
if exist('QUICK', 'var') && QUICK
    P.ALPHA = [0.5 1];  P.NLAMBDA = 10;  P.K = 5;  P.REPS = 1;  P.TR_BIN = 50;
    P.NPERM = 3;  P.NBOOT = 50;  P.NTIERPERM = 50;  P.MATCH_REPS = 3;
end
rng(P.SEED, 'twister');

tC = C.tC;  nB = numel(tC);
baseM = tC > P.BASE(1) & tC < P.BASE(2);
lateM = tC > P.LATE(1) & tC < P.LATE(2);
post  = tC > 0 & tC < 500;
nStim = numel(C.PAIR);
cls = ones(nStim, 1);  cls(C.PAIR(:) < (1:nStim)') = -1;    % +1 = lower stimulus of each image pair
assert(isequal(cls(C.PAIR), -cls), 'Class labels are not mirrored across image pairs.');
f = P.TR_BIN / 10;  nBb = floor(nB / f);
tCb = mean(reshape(tC(1:nBb * f), f, nBb), 1)';

RES = struct();
for ri = 1:numel(RULES)
    rule = RULES{ri};
    if strcmp(rule, 'strict'), Wall = C.Wstrict; else, Wall = C.Wmargin; end
    for ai = AREAS
        tStart = tic;
        cand = find(C.chArea == ai & C.SNRch >= P.SNR_THR & any(Wall ~= 0, 2));
        if strcmp(NORM, 'pieter'), cand = cand(isfinite(pScale(cand)) & isfinite(pSpont(cand))); end
        R = struct('area', C.areaNames{ai}, 'rule', rule, 'cand', cand, 'nCand', numel(cand), 'tC', tC, 'tCb', tCb);
        if numel(cand) < 5
            fprintf('[%s %s %s] only %d candidate units, skipped\n', MONKEY, R.area, rule, numel(cand));
            R.tooFew = true;  RES(ri, ai).R = R;  continue;
        end
        R.tooFew = false;

        % ---- trials with at least one candidate unit on an object ----
        Wa = double(Wall(cand, :));
        keepTr = any(Wa(:, C.TR.stim) ~= 0, 1)';
        stim = C.TR.stim(keepTr);  day = C.TR.day(keepTr);
        tierV = C.tier(stim);  tierV = tierV(:);  cV = cls(stim);
        nTr = numel(stim);  nU = numel(cand);
        Xa = double(C.X(cand, keepTr, :));
        if strcmp(NORM, 'pieter')
            Xa = (Xa - pSpont(cand)) ./ pScale(cand);                % site normalisation, no trial baseline
            day = ones(size(day));                                   % no day centring
        else
            Xa = Xa - mean(Xa(:, :, baseM), 3);                      % per-trial baseline
        end
        Wt = Wa(:, stim);                                            % nU x nTr
        R.trialRow = C.TR.row(keepTr);  R.stim = stim;  R.tier = tierV;  R.class = cV;
        R.nTrials = accumarray(tierV, 1, [3 1])';
        R.nDropped = nnz(~keepTr);
        fprintf('[%s %s %s] %d units, trials thin/med/thick %s (%d without an on-object unit dropped)\n', ...
            MONKEY, R.area, rule, nU, mat2str(R.nTrials), R.nDropped);

        % ---- lambda grid per alpha (Pieter: pilot on all trials) ----
        allTr = true(nTr, 1);
        Xt = centre_trials(Xa, stim, day, C.PAIR, allTr);
        Zl = mean(Wt .* Xt(:, :, lateM), 3);                         % nU x nTr, target-aligned
        Fall = (cV' .* Zl)';
        wAll = balance_weights(tierV, cV);
        nA = numel(P.ALPHA);
        lambdaFraction = logspace(log10(P.LAMBDA_RATIO), 0, P.NLAMBDA);
        lambdaGrid = zeros(nA, P.NLAMBDA);
        for a = 1:nA
            [~, pilot] = lassoglm(Fall, cV == 1, 'binomial', 'Alpha', P.ALPHA(a), ...
                'NumLambda', P.NLAMBDA, 'LambdaRatio', P.LAMBDA_RATIO, ...
                'Standardize', true, 'Weights', wAll);
            lambdaGrid(a, :) = max(pilot.Lambda) * lambdaFraction;
        end

        % ---- tuning CV on the late window; keep test-trial features for read-out ----
        folds = zeros(nTr, P.REPS);
        Bst = cell(P.REPS, P.K, nA);
        scoreLate = nan(nTr, P.NLAMBDA, nA, P.REPS);
        nzFold = nan(nA, P.NLAMBDA, P.REPS, P.K);
        Zte = cell(P.REPS, 1);
        for rep = 1:P.REPS
            folds(:, rep) = make_folds(stim, P.K);
            Zte{rep} = zeros(nU, nTr, nB, 'single');
            for kf = 1:P.K
                tr = folds(:, rep) ~= kf;  te = ~tr;
                Z = Wt .* centre_trials(Xa, stim, day, C.PAIR, tr);
                Zte{rep}(:, te, :) = single(Z(:, te, :));
                Zl = mean(Z(:, :, lateM), 3);
                Ftr = (cV(tr)' .* Zl(:, tr))';
                w = balance_weights(tierV(tr), cV(tr));
                for a = 1:nA
                    B = lassoglm(Ftr, cV(tr) == 1, 'binomial', 'Alpha', P.ALPHA(a), ...
                        'Lambda', lambdaGrid(a, :), 'Standardize', true, 'Weights', w);
                    Bst{rep, kf, a} = B;
                    scoreLate(te, :, a, rep) = Zl(:, te)' * B;
                    nzFold(a, :, rep, kf) = count_nonzero(B, P.COEF_TOL);
                end
            end
            fprintf('   tuning repeat %d/%d done (%.0f s)\n', rep, P.REPS, toc(tStart));
        end

        % ---- one-SE selection (all widths pooled, so identical for every tier) ----
        accFold = nan(nA, P.NLAMBDA, P.REPS, P.K);
        accRep  = nan(nA, P.NLAMBDA, P.REPS);
        for rep = 1:P.REPS
            for a = 1:nA
                s = scoreLate(:, :, a, rep);
                accRep(a, :, rep) = mean(hit(s), 1);
                for kf = 1:P.K
                    accFold(a, :, rep, kf) = mean(hit(s(folds(:, rep) == kf, :)), 1);
                end
            end
        end
        meanAcc = mean(accRep, 3);
        fs = reshape(accFold, nA, P.NLAMBDA, []);
        accSE = std(fs, 0, 3) / sqrt(size(fs, 3));
        meanNZ = mean(reshape(nzFold, nA, P.NLAMBDA, []), 3);
        [aSel, lSel, bestAcc, thr1SE] = select_one_se(meanAcc, accSE, meanNZ);
        R.alphaGrid = P.ALPHA;  R.lambdaGrid = lambdaGrid;  R.lambdaFraction = lambdaFraction;
        R.meanAcc = meanAcc;  R.accSE = accSE;  R.meanNonzero = meanNZ;
        R.bestMeanAcc = bestAcc;  R.oneSEThreshold = thr1SE;
        R.selAlpha = P.ALPHA(aSel);  R.selLambda = lambdaGrid(aSel, lSel);
        R.selLambdaFraction = lambdaFraction(lSel);
        R.selAcc = meanAcc(aSel, lSel);  R.selSE = accSE(aSel, lSel);  R.selNonzero = meanNZ(aSel, lSel);
        R.folds = folds;
        % accuracy on the 300-500 ms window average (Pieter's number), per width
        selScore = mean(reshape(scoreLate(:, lSel, aSel, :), nTr, P.REPS), 2);
        R.windowAcc = arrayfun(@(t) mean(hit(selScore(tierV == t))), 1:3);
        fprintf(['   selected alpha %.2g, lambda fraction %.3g: late-window CV acc %.3f +/- %.3f, ' ...
                 '%.1f units; per width %s\n'], R.selAlpha, R.selLambdaFraction, R.selAcc, R.selSE, ...
            R.selNonzero, mat2str(R.windowAcc, 3));

        % ---- 'late' read-out over time: contributions beta_u * z_u per test trial ----
        Clate = zeros(nTr, nU, nB, 'single');
        betaFold = zeros(nU, P.REPS, P.K);
        for rep = 1:P.REPS
            for kf = 1:P.K
                te = folds(:, rep) == kf;
                b = Bst{rep, kf, aSel}(:, lSel);
                betaFold(:, rep, kf) = b;
                Clate(te, :, :) = Clate(te, :, :) + permute(Zte{rep}(:, te, :) .* single(b), [2 1 3]) / P.REPS;
            end
        end
        clear Zte Bst
        Slate = squeeze(sum(double(Clate), 2));                      % nTr x nB
        [R.acc.late, R.dp.late] = tier_curves(Slate, tierV);
        R.selectedInFolds = mean(reshape(betaFold ~= 0, nU, []), 2); % selection frequency per unit
        R.betaFoldMean = mean(reshape(betaFold, nU, []), 2);

        % ---- 'tr' read-out: refit per TR_BIN bin with the selected alpha/lambda ----
        if P.DO_TR
            Ctr = zeros(nTr, nU, nBb, 'single');
            for rep = 1:P.REPS
                for kf = 1:P.K
                    tr = folds(:, rep) ~= kf;  te = ~tr;
                    Z = Wt .* centre_trials(Xa, stim, day, C.PAIR, tr);
                    Zb = squeeze(mean(reshape(Z(:, :, 1:nBb * f), nU, nTr, f, nBb), 3));
                    w = balance_weights(tierV(tr), cV(tr));
                    for bb = 1:nBb
                        b = lassoglm((cV(tr)' .* Zb(:, tr, bb))', cV(tr) == 1, 'binomial', ...
                            'Alpha', R.selAlpha, 'Lambda', R.selLambda, 'Standardize', true, 'Weights', w);
                        Ctr(te, :, bb) = Ctr(te, :, bb) + single(Zb(:, te, bb)' .* b') / P.REPS;
                    end
                end
            end
            Str = squeeze(sum(double(Ctr), 2));
            [R.acc.tr, R.dp.tr] = tier_curves(Str, tierV);
            fprintf('   per-bin refit done (%.0f s)\n', toc(tStart));
        end

        % ---- unit-count matched 'late' read-out ----
        contrib = squeeze(any(Clate ~= 0, 3));                       % nTr x nU: unit contributes
        nOn = sum(contrib, 2);
        Kf = max(2, floor(median(nOn(tierV == 1))));
        Sm = nan(nTr, nB);
        for j = 1:nTr
            u = find(contrib(j, :));
            if numel(u) < Kf, continue; end
            a1 = zeros(1, nB);
            for r = 1:P.MATCH_REPS
                pick = u(randperm(numel(u), Kf));
                a1 = a1 + hit(reshape(sum(double(Clate(j, pick, :)), 2), 1, nB));
            end
            Sm(j, :) = a1 / P.MATCH_REPS;
        end
        R.Kmatch = Kf;
        R.nContrib = arrayfun(@(t) mean(nOn(tierV == t)), 1:3);
        R.nMatched = arrayfun(@(t) nnz(tierV == t & isfinite(Sm(:, 1))), 1:3);
        R.acc.matched = nan(nB, 3);
        for t = 1:3, R.acc.matched(:, t) = mean(Sm(tierV == t, :), 1, 'omitnan')'; end

        % ---- latencies ----
        hold10 = P.HOLD_MS / 10;
        R.t50acc.late = arrayfun(@(t) halfrise(tC, R.acc.late(:, t), 0.5, P.LATE, hold10), 1:3);
        R.t50dp.late  = arrayfun(@(t) halfrise(tC, R.dp.late(:, t), 0, P.LATE, hold10), 1:3);
        R.t50acc.matched = arrayfun(@(t) halfrise(tC, R.acc.matched(:, t), 0.5, P.LATE, hold10), 1:3);
        if P.DO_TR
            hb = max(1, round(P.HOLD_MS / P.TR_BIN));  sm = max(1, round(30 / P.TR_BIN));
            R.t50acc.tr = arrayfun(@(t) halfrise(tCb, R.acc.tr(:, t), 0.5, P.LATE, hb, sm), 1:3);
            R.t50dp.tr  = arrayfun(@(t) halfrise(tCb, R.dp.tr(:, t), 0, P.LATE, hb, sm), 1:3);
        end

        % ---- site bootstrap and image-level tier permutation on t50 ----
        R.boot.late = site_boot(Clate, tierV, tC, P, hold10, 3);
        R.tierPerm.late = tier_perm(Slate, tierV, stim, C.img, tC, P, hold10, 3);
        if P.DO_TR
            R.boot.tr = site_boot(Ctr, tierV, tCb, P, hb, sm);
            R.tierPerm.tr = tier_perm(Str, tierV, stim, C.img, tCb, P, hb, sm);
        end

        % ---- permutation chance (image pairs relabelled, fixed alpha/lambda) ----
        imgs = unique(C.img);
        nullAcc = nan(P.NPERM, nB, 3);
        for pI = 1:P.NPERM
            flip = imgs(rand(numel(imgs), 1) < 0.5);
            sgn = ones(1, nStim);  sgn(ismember(C.img, flip)) = -1;
            WtP = Wt .* sgn(stim);
            fold = make_folds(stim, P.PERM_K);
            S0 = zeros(nTr, nB);
            for kf = 1:P.PERM_K
                tr = fold ~= kf;  te = ~tr;
                Z = WtP .* centre_trials(Xa, stim, day, C.PAIR, tr);
                Zl = mean(Z(:, :, lateM), 3);
                b = lassoglm((cV(tr)' .* Zl(:, tr))', cV(tr) == 1, 'binomial', ...
                    'Alpha', R.selAlpha, 'Lambda', R.selLambda, 'Standardize', true, ...
                    'Weights', balance_weights(tierV(tr), cV(tr)));
                S0(te, :) = squeeze(sum(Z(:, te, :) .* b, 1));
            end
            nullAcc(pI, :, :) = tier_curves(S0, tierV);
        end
        R.chance.late = squeeze(prctile(max(movmean(nullAcc(:, post, :), 3, 2), [], 2), 95, 1))';
        R.nullMean = squeeze(mean(nullAcc, 1));
        accS = movmean(R.acc.late, 3);
        R.sig.late = runs_min((accS > R.chance.late) & post, P.SIG_RUN);
        R.onset.late = nan(1, 3);
        for t = 1:3
            k = find(R.sig.late(:, t), 1);
            if ~isempty(k), R.onset.late(t) = tC(k); end
        end
        R.preAcc = mean(R.acc.late(tC < 0, :), 1);
        R.lateAcc = mean(R.acc.late(lateM, :), 1);

        % ---- t50 only where the width tier is decodable at all ----
        % A half-rise time is undefined when the late level is at chance, so a
        % tier needs a sustained above-chance run ('late' read-out, 0-500 ms);
        % otherwise its t50s (all read-outs) and the P values involving it are NaN.
        R.decodable = any(R.sig.late, 1);
        R = gate_latencies(R);

        % ---- final model on all trials (weights to inspect / plot) ----
        Xt = centre_trials(Xa, stim, day, C.PAIR, allTr);
        Zl = mean(Wt .* Xt(:, :, lateM), 3);
        [bF, stF] = lassoglm((cV' .* Zl)', cV == 1, 'binomial', 'Alpha', R.selAlpha, ...
            'Lambda', R.selLambda, 'Standardize', true, 'Weights', wAll);
        R.finalBeta = bF;  R.finalIntercept = stF.Intercept;
        R.finalNonzero = count_nonzero(bF, P.COEF_TOL);
        R.finalFracPositive = mean(bF(bF ~= 0) > 0);
        R.channel = cand;

        fprintf('   decodable thin/med/thick %s\n', mat2str(R.decodable));
        fprintf(['   late acc thin/med/thick %s | chance %s | t50 late %s [boot P %.3f, tier-perm P %.3f]' ...
                 ' | onset %s | matched (K=%d) t50 %s\n'], mat2str(R.lateAcc, 3), mat2str(R.chance.late, 3), ...
            mat2str(R.t50acc.late), R.boot.late.pAcc(1), R.tierPerm.late.p(1), mat2str(R.onset.late), ...
            Kf, mat2str(R.t50acc.matched));
        if P.DO_TR
            fprintf('   t50 per-bin refit %s [boot P %.3f, tier-perm P %.3f]\n', ...
                mat2str(R.t50acc.tr), R.boot.tr.pAcc(1), R.tierPerm.tr.p(1));
        end
        fprintf('   final model: %d units, %.0f%% positive weights (%.0f s)\n', ...
            R.finalNonzero, 100 * R.finalFracPositive, toc(tStart));
        RES(ri, ai).R = R;
    end
end
if exist('QUICK', 'var') && QUICK, return; end
save(fullfile(outDir, sprintf('en_results_%s%s.mat', MONKEY, SUFFIX)), 'RES', 'P', 'RULES', 'MONKEY', 'NORM', '-v7.3');
fprintf('[%s] saved %s\n', MONKEY, fullfile(outDir, sprintf('en_results_%s%s.mat', MONKEY, SUFFIX)));

% =============================================================================
function Xt = centre_trials(Xa, stim, day, PAIR, tr)
% Day- and image-centred responses (unsigned); all means from training trials tr.
Xc = Xa;
for d = unique(day)'
    r = day == d;
    Xc(:, r, :) = Xa(:, r, :) - mean(Xa(:, r & tr, :), 2);
end
[nU, ~, nB] = size(Xa);
Mst = nan(nU, numel(PAIR), nB);
for s = unique(stim)'
    r = tr & stim == s;
    if any(r), Mst(:, s, :) = mean(Xc(:, r, :), 2); end
end
Img = 0.5 * (Mst + Mst(:, PAIR, :));
Xt = Xc - Img(:, stim, :);
Xt(~isfinite(Xt)) = 0;
end

function fold = make_folds(stim, K)
% Stratified by stimulus: every stimulus' trials are spread over the K folds.
fold = zeros(size(stim));
for s = unique(stim)'
    r = find(stim == s);  r = r(randperm(numel(r)));
    fold(r) = mod((0:numel(r) - 1) + randi(K), K) + 1;
end
end

function w = balance_weights(tierV, cV)
% Equal total weight for every width tier x class cell present.
w = zeros(size(cV));  n = numel(cV);
cells = false(3, 2);
for t = 1:3, for c = 1:2, cells(t, c) = any(tierV == t & cV == 2 * c - 3); end, end
for t = 1:3
    for c = 1:2
        r = tierV == t & cV == 2 * c - 3;
        if any(r), w(r) = n / (nnz(cells) * nnz(r)); end
    end
end
end

function h = hit(s)
% Correct = target-aligned score > 0; ties (no contributing unit) count half.
h = double(s > 0) + 0.5 * double(s == 0);
end

function n = count_nonzero(B, tol)
scale = max(abs(B), [], 1);
n = sum(abs(B) > tol .* max(scale, 1), 1);
end

function [aIdx, lIdx, best, thr] = select_one_se(meanAcc, accSE, meanNZ)
[best, iBest] = max(meanAcc(:));
thr = best - accSE(iBest);
cand = isfinite(meanAcc) & meanAcc >= thr & meanNZ > 0;
assert(any(cand(:)), 'No model satisfies the one-SE rule.');
fewest = min(meanNZ(cand));
cand = cand & abs(meanNZ - fewest) < 1e-12;
idx = find(cand);
[~, k] = max(meanAcc(idx));
[aIdx, lIdx] = ind2sub(size(meanAcc), idx(k));
end

function [acc, dp] = tier_curves(S, tierV)
nB = size(S, 2);  acc = nan(nB, 3);  dp = nan(nB, 3);
for t = 1:3
    s = S(tierV == t, :);
    acc(:, t) = mean(hit(s), 1)';
    dp(:, t) = (mean(s, 1) ./ std(s, 0, 1))';
end
end

function B = site_boot(Cc, tierV, tC, P, hold, sm)
% Resample units with replacement; weights and test contributions are kept, so
% the CI reflects which sites happened to be recorded.
[nT, nU, nB] = size(Cc);
M = reshape(permute(double(Cc), [1 3 2]), nT * nB, nU);
B.t50acc = nan(P.NBOOT, 3);  B.t50dp = nan(P.NBOOT, 3);
chunk = 100;
for b0 = 1:chunk:P.NBOOT
    nb = min(chunk, P.NBOOT - b0 + 1);
    cnt = zeros(nU, nb);
    for j = 1:nb, cnt(:, j) = accumarray(randi(nU, nU, 1), 1, [nU 1]); end
    Sb = reshape(M * cnt, nT, nB, nb);
    for t = 1:3
        s = Sb(tierV == t, :, :);
        a = squeeze(mean(hit(s), 1));
        d = squeeze(mean(s, 1) ./ std(s, 0, 1));
        for j = 1:nb
            B.t50acc(b0 + j - 1, t) = halfrise(tC, a(:, j), 0.5, P.LATE, hold, sm);
            B.t50dp(b0 + j - 1, t)  = halfrise(tC, d(:, j), 0, P.LATE, hold, sm);
        end
    end
end
B.ciAcc = prctile(B.t50acc, [2.5 97.5]);  B.ciDp = prctile(B.t50dp, [2.5 97.5]);
B.pAcc = [boot_p(B.t50acc(:, 1) - B.t50acc(:, 3)), boot_p(B.t50acc(:, 1) - B.t50acc(:, 2)), ...
          boot_p(B.t50acc(:, 2) - B.t50acc(:, 3))];
B.pDp  = [boot_p(B.t50dp(:, 1) - B.t50dp(:, 3)), boot_p(B.t50dp(:, 1) - B.t50dp(:, 2)), ...
          boot_p(B.t50dp(:, 2) - B.t50dp(:, 3))];
B.fracNaN = mean(isnan(B.t50acc), 1);
end

function T = tier_perm(S, tierV, stim, img, tC, P, hold, sm)
% Null for t50 differences: width labels shuffled across images (both stimuli of
% an image move together), decoder scores unchanged. Pairs: thin-thick,
% thin-medium, medium-thick.
imgTr = img(stim);  imgTr = imgTr(:);
pairs = [1 3; 1 2; 2 3];
T.obs = nan(1, 3);  T.null = nan(P.NTIERPERM, 3);  T.p = nan(1, 3);
for pp = 1:3
    t1 = pairs(pp, 1);  t2 = pairs(pp, 2);
    use = tierV == t1 | tierV == t2;
    ims = unique(imgTr(use));
    imTier = arrayfun(@(i) tierV(find(imgTr == i, 1)), ims);
    lat = @(lab) halfrise(tC, mean(hit(S(use & ismember(imgTr, ims(lab == t1)), :)), 1)', 0.5, P.LATE, hold, sm) - ...
                 halfrise(tC, mean(hit(S(use & ismember(imgTr, ims(lab == t2)), :)), 1)', 0.5, P.LATE, hold, sm);
    T.obs(pp) = lat(imTier);
    for k = 1:P.NTIERPERM
        T.null(k, pp) = lat(imTier(randperm(numel(imTier))));
    end
    nl = T.null(isfinite(T.null(:, pp)), pp);
    if isfinite(T.obs(pp)) && ~isempty(nl)
        T.p(pp) = (1 + nnz(abs(nl) >= abs(T.obs(pp)))) / (1 + numel(nl));
    end
end
T.fracNaN = mean(isnan(T.null), 1);
end

function R = gate_latencies(R)
bad = ~R.decodable;
pairs = [1 3; 1 2; 2 3];
badPair = bad(pairs(:, 1)) | bad(pairs(:, 2));
for nm = fieldnames(R.t50acc)', R.t50acc.(nm{1})(bad) = NaN; end
for nm = fieldnames(R.t50dp)',  R.t50dp.(nm{1})(bad)  = NaN; end
for nm = fieldnames(R.boot)'
    R.boot.(nm{1}).ciAcc(:, bad) = NaN;  R.boot.(nm{1}).ciDp(:, bad) = NaN;
    R.boot.(nm{1}).pAcc(badPair) = NaN;  R.boot.(nm{1}).pDp(badPair) = NaN;
end
for nm = fieldnames(R.tierPerm)'
    R.tierPerm.(nm{1}).obs(badPair) = NaN;  R.tierPerm.(nm{1}).p(badPair) = NaN;
end
end

function lat = halfrise(t, y, base, lateWin, hold, sm)
if nargin < 6, sm = 3; end
y = movmean(double(y(:)), sm);  t = double(t(:));
if base == 0, y = y - mean(y(t < 0)); else, y = y - base; end
lv = mean(y(t > lateWin(1) & t < lateWin(2)));
lat = NaN;
if ~(lv > 0), return; end
above = (y >= lv / 2) & t >= 0;
run = movsum(above, [0 hold - 1]) == hold;
k = find(run, 1);
if ~isempty(k), lat = t(k); end
end

function s = runs_min(mask, n)
s = false(size(mask));
for c = 1:size(mask, 2)
    m = mask(:, c)';  d = diff([0 m 0]);  on = find(d == 1);  off = find(d == -1) - 1;
    for k = 1:numel(on), if off(k) - on(k) + 1 >= n, s(on(k):off(k), c) = true; end, end
end
end

function p = boot_p(d)
d = d(isfinite(d));
if isempty(d), p = NaN; return; end
p = max(min(1, 2 * min(mean(d <= 0), mean(d >= 0))), 1 / numel(d));
end
