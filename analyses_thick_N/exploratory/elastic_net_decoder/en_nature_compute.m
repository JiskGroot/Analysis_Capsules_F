% en_nature_compute.m
% Data for the Nature-style elastic-net figure (en_nature_figure.m).
% Run sd_compute.m and en_decode.m first (both monkeys). Set MONKEYS / RULES
% to restrict (default: both monkeys, both RF rules).
%
% Decoder: exactly the en_decode.m model (Pieter's elastic net: alpha/lambda by
% 10x2-fold CV on the 300-500 ms window, one-SE rule, class x width balanced),
% re-fitted on en_decode's own folds with the selected alpha/lambda, and read out
% on held-out trials in every 10-ms bin with the fixed late-window weights.
%
% Onset measure: the decoder output (target-aligned score S = z * beta, pooled
% late-window s.d. units) is averaged per width and fitted with a logistic
%       y(t) = b_w + a_w / (1 + exp(-(t - t0_w) / s))
% on -100..500 ms. t0 (the half-rise time) is the onset latency. 'free': each
% width its own slope; 'shared': one slope for all widths (fewer parameters, the
% widths differ only in offset, amplitude and timing). b and a are solved
% linearly for every (t0, s), so only the timing parameters are searched.
%
% Statistics, all with images (same-image stimulus pairs) as the unit:
%   95% CIs : image bootstrap within each width
%   P       : width labels permuted across images (thin vs thick etc.); the
%             decoder is shared by all widths, so no refitting is needed
%   bars    : bins where the image-mean output exceeds 0 (one-sided t-test
%             across images, P < SIG_P) for >= SIG_RUN consecutive bins
% Control: unit-matched read-out (K contributing units drawn per trial,
% K = median of the thin trials).
%
% Output: <resultsDir>/elastic_net_decoder/en_nature_cache_<MONKEY>.mat

if ~exist('MONKEYS', 'var'), MONKEYS = {'N', 'F'}; end
if ~exist('RULES', 'var'), RULES = {'margin', 'strict'}; end
if ~exist('NORM', 'var'), NORM = 'trial'; end                   % 'pieter': see en_decode.m
SUFFIX = '';  if strcmp(NORM, 'pieter'), SUFFIX = '_pieter'; end
P = struct('NBOOT', 1000, 'NPERM', 1000, 'FIT', [-100 500], 'LATE', [300 500], 'BASE', [-150 0], ...
    'SIG_P', 0.01, 'SIG_RUN', 3, 'MATCH_REPS', 20, 'SEED', 20261013);
if exist('QUICK', 'var') && QUICK, P.NBOOT = 50; P.NPERM = 50; P.MATCH_REPS = 3; end

for mi = 1:numel(MONKEYS)
    MONKEY = MONKEYS{mi};
    rng(P.SEED, 'twister');
    if MONKEY == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
    outDir = fullfile(cfg.resultsDir, 'elastic_net_decoder');
    C = load(fullfile(cfg.resultsDir, 'signed_decoder', 'sd_cache.mat'));
    E = load(fullfile(outDir, sprintf('en_results_%s%s.mat', MONKEY, SUFFIX)));
    if strcmp(NORM, 'pieter'), [pSpont, pScale] = en_pieter_norm(cfg, MONKEY, size(C.X, 1)); end
    tC = C.tC(:);  nB = numel(tC);
    baseM = tC > P.BASE(1) & tC < P.BASE(2);
    lateM = tC > P.LATE(1) & tC < P.LATE(2);
    nStim = numel(C.PAIR);
    cls = ones(nStim, 1);  cls(C.PAIR(:) < (1:nStim)') = -1;
    uw = C.uw(:);  tierWidthPx = arrayfun(@(t) [min(uw(ceil((1:numel(uw)) * 3 / numel(uw)) == t)), ...
        max(uw(ceil((1:numel(uw)) * 3 / numel(uw)) == t))], 1:3, 'UniformOutput', false);
    NAT = struct('monkey', MONKEY, 'P', P, 'tC', tC, 'ppd', C.ppd, ...
        'tierWidthDeg', cell2mat(tierWidthPx') / C.ppd, 'areaNames', {C.areaNames});

    for ri = 1:numel(RULES)
        rule = RULES{ri};
        eri = find(strcmp(E.RULES, rule));
        if strcmp(rule, 'strict'), Wall = C.Wstrict; else, Wall = C.Wmargin; end
        for ai = 1:3
            R = E.RES(eri, ai).R;
            area = C.areaNames{ai};
            if isempty(R) || R.tooFew, NAT.(rule).(area) = struct('ok', false); continue; end
            tStart = tic;
            % ---- same units / trials / folds as en_decode ----
            cand = R.cand;
            Wa = double(Wall(cand, :));
            keepTr = any(Wa(:, C.TR.stim) ~= 0, 1)';
            assert(isequal(C.TR.row(keepTr), R.trialRow), 'Trial set differs from en_decode.');
            stim = C.TR.stim(keepTr);  day = C.TR.day(keepTr);
            tierV = C.tier(stim);  tierV = tierV(:);  cV = cls(stim);
            nTr = numel(stim);  nU = numel(cand);
            Xa = double(C.X(cand, keepTr, :));
            if strcmp(NORM, 'pieter')
                Xa = (Xa - pSpont(cand)) ./ pScale(cand);  day = ones(size(day));
            else
                Xa = Xa - mean(Xa(:, :, baseM), 3);
            end
            Wt = Wa(:, stim);
            folds = R.folds;  nRep = size(folds, 2);  K = max(folds(:));

            % ---- held-out read-out with the selected late-window model ----
            S = zeros(nTr, nB);
            Cu = zeros(nTr, nU, nB, 'single');                       % unit contributions
            for rep = 1:nRep
                for kf = 1:K
                    tr = folds(:, rep) ~= kf;  te = ~tr;
                    Z = Wt .* centre_trials(Xa, stim, day, C.PAIR, tr);
                    Zl = mean(Z(:, tr, lateM), 3);
                    b = lassoglm((cV(tr)' .* Zl)', cV(tr) == 1, 'binomial', 'Alpha', R.selAlpha, ...
                        'Lambda', R.selLambda, 'Standardize', true, 'Weights', balance_weights(tierV(tr), cV(tr)));
                    S(te, :) = S(te, :) + squeeze(sum(Z(:, te, :) .* b, 1)) / nRep;
                    Cu(te, :, :) = Cu(te, :, :) + single(permute(Z(:, te, :) .* b, [2 1 3])) / nRep;
                end
            end
            sdLate = std(reshape(S(:, lateM), [], 1));
            Sn = S / sdLate;                                         % s.d. units of the late output

            % ---- per-image curves (unit of inference) ----
            imgTr = C.img(stim);  imgTr = imgTr(:);
            [ims, ~, ii] = unique(imgTr);
            nIm = numel(ims);
            imgN = accumarray(ii, 1);
            imgMean = zeros(nIm, nB);  imgAcc = zeros(nIm, nB);
            for k = 1:nIm
                imgMean(k, :) = mean(Sn(ii == k, :), 1);
                imgAcc(k, :) = mean(hit(Sn(ii == k, :)), 1);
            end
            imgTier = arrayfun(@(k) tierV(find(ii == k, 1)), (1:nIm)');

            A = struct('ok', true, 'area', area, 'rule', rule, 'nUnits', nU, ...
                'nNonzero', R.finalNonzero, 'fracPositive', R.finalFracPositive, ...
                'alpha', R.selAlpha, 'lambda', R.selLambda, 'alphaGrid', R.alphaGrid, ...
                'cvAcc', R.meanAcc, 'cvSE', R.accSE, 'cvNonzero', R.meanNonzero, ...
                'selAcc', R.selAcc, 'selSE', R.selSE, 'selNonzero', R.selNonzero, ...
                'oneSE', R.oneSEThreshold, 'windowAcc', R.windowAcc, 'decodable', R.decodable, ...
                'sdLate', sdLate, 'nTrials', accumarray(tierV, 1, [3 1])', ...
                'nImages', accumarray(imgTier, 1, [3 1])');
            A.curve = zeros(nB, 3);  A.sem = zeros(nB, 3);  A.acc = zeros(nB, 3);  A.accSem = zeros(nB, 3);
            for t = 1:3
                m = imgTier == t;
                A.curve(:, t) = wmean(imgMean(m, :), imgN(m));
                A.sem(:, t) = std(imgMean(m, :), 0, 1)' / sqrt(nnz(m));
                A.acc(:, t) = wmean(imgAcc(m, :), imgN(m));
                A.accSem(:, t) = std(imgAcc(m, :), 0, 1)' / sqrt(nnz(m));
                [~, pp] = ttest(imgMean(m, :), 0, 'Tail', 'right');
                A.sig(:, t) = runs_min(pp(:) < P.SIG_P & tC >= 0, P.SIG_RUN);
            end
            A.onsetSig = arrayfun(@(t) first_t(tC, A.sig(:, t)), 1:3);

            % ---- logistic fits (free and shared slope) ----
            for mode = ["free", "shared"]
                md = char(mode);
                [t0, fitP, yFit] = fit_onsets(tC, A.curve, md, P.FIT);
                F = struct('t0', t0, 'params', fitP, 'yFit', yFit);
                % image bootstrap (within width)
                bt = nan(P.NBOOT, 3);
                for k = 1:P.NBOOT
                    Yb = zeros(nB, 3);
                    for t = 1:3
                        idx = find(imgTier == t);
                        pick = idx(randi(numel(idx), numel(idx), 1));
                        Yb(:, t) = wmean(imgMean(pick, :), imgN(pick));
                    end
                    bt(k, :) = fit_onsets(tC, Yb, md, P.FIT, t0);
                end
                F.boot = bt;
                F.ci = prctile(bt, [2.5 97.5]);
                pairs = [1 3; 1 2; 2 3];
                F.diff = t0(pairs(:, 1)) - t0(pairs(:, 2));
                F.diffCI = prctile(bt(:, pairs(:, 1)) - bt(:, pairs(:, 2)), [2.5 97.5]);
                F.fitFail = mean(isnan(bt), 1);
                % width labels permuted across images, per pair of widths
                F.pPerm = nan(1, 3);  F.null = nan(P.NPERM, 3);
                for pp = 1:3
                    t1 = pairs(pp, 1);  t2 = pairs(pp, 2);
                    use = find(imgTier == t1 | imgTier == t2);
                    lab0 = imgTier(use);
                    for k = 1:P.NPERM
                        lab = lab0(randperm(numel(lab0)));
                        Yp = A.curve;
                        Yp(:, t1) = wmean(imgMean(use(lab == t1), :), imgN(use(lab == t1)));
                        Yp(:, t2) = wmean(imgMean(use(lab == t2), :), imgN(use(lab == t2)));
                        tp = fit_onsets(tC, Yp, md, P.FIT, t0);
                        F.null(k, pp) = tp(t1) - tp(t2);
                    end
                    nl = F.null(isfinite(F.null(:, pp)), pp);
                    if isfinite(F.diff(pp)) && ~isempty(nl)
                        F.pPerm(pp) = (1 + nnz(abs(nl) >= abs(F.diff(pp)))) / (1 + numel(nl));
                    end
                end
                A.fit.(md) = F;
            end

            % ---- unit-matched read-out ----
            contrib = squeeze(any(Cu ~= 0, 3));
            nOn = sum(contrib, 2);
            Km = max(2, floor(median(nOn(tierV == 1))));
            Sm = nan(nTr, nB);
            for j = 1:nTr
                u = find(contrib(j, :));
                if numel(u) < Km, continue; end
                acc = zeros(1, nB);
                for r = 1:P.MATCH_REPS
                    acc = acc + reshape(sum(double(Cu(j, u(randperm(numel(u), Km)), :)), 2), 1, nB);
                end
                Sm(j, :) = acc / P.MATCH_REPS / sdLate;
            end
            A.matchK = Km;
            A.matchCurve = nan(nB, 3);
            for t = 1:3, A.matchCurve(:, t) = mean(Sm(tierV == t & isfinite(Sm(:, 1)), :), 1)'; end
            A.matchN = arrayfun(@(t) nnz(tierV == t & isfinite(Sm(:, 1))), 1:3);
            A.matchT0 = fit_onsets(tC, A.matchCurve, 'shared', P.FIT);

            NAT.(rule).(area) = A;
            fprintf(['[%s %s %s] t0 free %s [thin-thick %+.0f, CI %s, P %.3f] | shared %s ' ...
                     '[%+.0f, CI %s, P %.3f] | matched (K=%d) %s | sig onset %s (%.0f s)\n'], ...
                MONKEY, area, rule, mat2str(round(A.fit.free.t0)), A.fit.free.diff(1), ...
                mat2str(round(A.fit.free.diffCI(:, 1)')), A.fit.free.pPerm(1), ...
                mat2str(round(A.fit.shared.t0)), A.fit.shared.diff(1), ...
                mat2str(round(A.fit.shared.diffCI(:, 1)')), A.fit.shared.pPerm(1), ...
                Km, mat2str(round(A.matchT0)), mat2str(A.onsetSig), toc(tStart));
            fprintf('   CI width (thin, med, thick) free %s | shared %s | boot fit failures free %s shared %s\n', ...
                mat2str(round(diff(A.fit.free.ci))), mat2str(round(diff(A.fit.shared.ci))), ...
                mat2str(A.fit.free.fitFail, 2), mat2str(A.fit.shared.fitFail, 2));
        end
    end
    if exist('QUICK', 'var') && QUICK, continue; end
    save(fullfile(outDir, sprintf('en_nature_cache_%s%s.mat', MONKEY, SUFFIX)), 'NAT', 'NORM', '-v7.3');
    fprintf('[%s] saved en_nature_cache_%s%s.mat\n', MONKEY, MONKEY, SUFFIX);
end

% =============================================================================
function [t0, prm, yFit] = fit_onsets(t, Y, mode, rng_, start)
% Logistic onset fits for the columns of Y (time x width). b and a are solved
% linearly for given (t0, s); t0 and log(s) are searched. NaN when the fit has
% no positive amplitude, t0 outside 0-450 ms or s outside 3-150 ms.
t = double(t(:));  use = t >= rng_(1) & t <= rng_(2);
t = t(use);  Y = double(Y(use, :));  nW = size(Y, 2);
if nargin < 5 || any(~isfinite(start)), start = [150 200 250]; else, start = start(:)'; end
opt = optimset('Display', 'off', 'MaxFunEvals', 2000, 'MaxIter', 2000, 'TolX', 1e-3, 'TolFun', 1e-8);
t0 = nan(1, nW);  prm = nan(nW, 4);  yFit = nan(numel(use), nW);
switch mode
    case 'free'
        for w = 1:nW
            best = Inf;
            for s0 = unique([start(min(w, end)) 150 250])
                q = fminsearch(@(q) sse1(q, t, Y(:, w)), [s0 log(20)], opt);
                e = sse1(q, t, Y(:, w));
                if e < best, best = e; qb = q; end
            end
            [~, ba] = sse1(qb, t, Y(:, w));
            prm(w, :) = [ba' qb(1) exp(qb(2))];
        end
    case 'shared'
        if numel(start) ~= nW, start = repmat(200, 1, nW); end
        best = Inf;
        for sh = [0 -40 40]
            q0 = [start + sh, log(20)];
            q = fminsearch(@(q) sseShared(q, t, Y), q0, opt);
            e = sseShared(q, t, Y);
            if e < best, best = e; qb = q; end
        end
        [~, BA] = sseShared(qb, t, Y);
        for w = 1:nW, prm(w, :) = [BA(:, w)' qb(w) exp(qb(end))]; end
end
for w = 1:nW
    ok = prm(w, 2) > 0 && prm(w, 3) > 0 && prm(w, 3) < 450 && prm(w, 4) > 3 && prm(w, 4) < 150;
    if ok, t0(w) = prm(w, 3); end
    g = 1 ./ (1 + exp(-(double(t) - prm(w, 3)) / prm(w, 4)));
    yFit(use, w) = prm(w, 1) + prm(w, 2) * g;
end
end

function [e, ba] = sse1(q, t, y)
g = 1 ./ (1 + exp(-(t - q(1)) / exp(q(2))));
M = [ones(size(t)) g];
ba = M \ y;
e = sum((y - M * ba).^2);
end

function [e, BA] = sseShared(q, t, Y)
nW = size(Y, 2);  e = 0;  BA = zeros(2, nW);
for w = 1:nW
    [ew, ba] = sse1([q(w) q(end)], t, Y(:, w));
    e = e + ew;  BA(:, w) = ba;
end
end

function m = wmean(A, n)
m = (sum(A .* n(:), 1) / sum(n))';
end

function h = hit(s)
h = double(s > 0) + 0.5 * double(s == 0);
end

function v = first_t(t, mask)
k = find(mask, 1);
if isempty(k), v = NaN; else, v = t(k); end
end

function s = runs_min(mask, n)
m = mask(:)';  s = false(size(m));
d = diff([0 m 0]);  on = find(d == 1);  off = find(d == -1) - 1;
for k = 1:numel(on), if off(k) - on(k) + 1 >= n, s(on(k):off(k)) = true; end, end
s = s(:);
end

function Xt = centre_trials(Xa, stim, day, PAIR, tr)
Xc = Xa;
for dd = unique(day)'
    r = day == dd;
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

function w = balance_weights(tierV, cV)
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
