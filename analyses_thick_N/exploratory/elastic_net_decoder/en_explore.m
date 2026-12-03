% en_explore.m
% Robustness of the thin-vs-thick attention onset difference across analysis
% choices (run sd_compute.m and en_decode.m first). Set MONKEY = 'N' / 'F'.
%
% All variants share one test, fixed in advance: the thin - thick latency
% difference against an image-level permutation null (width labels shuffled
% across images; both stimuli of an image move together). The decoder is shared
% by all widths, so scores are computed once per variant and only the labels
% are permuted. Read the table as a whole: an effect that is real should hold
% across reasonable choices; do not pick the variant with the smallest P.
%
% Scores (held-out, K-fold CV stratified by stimulus, features as en_decode):
%   'en_late'  elastic net, alpha/lambda as selected by en_decode, trained on
%              300-500 ms, read out every 10 ms (the main analysis)
%   'en_early' same, trained on 150-300 ms
%   'en_wide'  same, trained on 100-500 ms
%   'template' no decoder: mean of w * x~ over the units on an object (T-D)/2
%   'win50'    elastic net refitted in 50-ms windows stepped by 25 ms
%              (Pieter-style window averages, alpha/lambda fixed)
%   'unit_match' en_late with K units drawn per trial among the contributing
%              ones (K = median over thin trials; trials with fewer dropped)
%   'snr_lo' / 'snr_hi' : en_late with a lower / higher SNR threshold
% Latency metrics per width tier:
%   't50acc'   half-rise of the 30-ms smoothed accuracy (en_decode definition)
%   't50score' half-rise of the mean target-aligned score (continuous; more
%              sensitive than accuracy)
%   'sigmoid'  t0 of a logistic fitted to the mean score from -100 to 500 ms
%   'sigshared' same, fitted jointly to the three widths with one shared slope
%              (the onset measure of en_nature_compute / the Nature figure)
%
% Output: <resultsDir>/elastic_net_decoder/en_explore_<MONKEY>.mat / .csv / .png

if ~exist('MONKEY', 'var'), MONKEY = 'N'; end
MONKEY = upper(MONKEY);
if ~exist('RULES', 'var'), RULES = {'strict', 'margin'}; end
if ~exist('AREAS', 'var'), AREAS = 1:3; end
if MONKEY == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
outDir = fullfile(cfg.resultsDir, 'elastic_net_decoder');
C = load(fullfile(cfg.resultsDir, 'signed_decoder', 'sd_cache.mat'));
E = load(fullfile(outDir, sprintf('en_results_%s.mat', MONKEY)));

X = struct('K', 10, 'NPERM', 1000, 'NPERM_SIG', 200, 'BASE', [-150 0], 'LATE', [300 500], 'HOLD_MS', 50, ...
    'SNR', E.P.SNR_THR, 'SNR_LO', E.P.SNR_THR / 2, 'SNR_HI', E.P.SNR_THR * 1.5, ...
    'WIN', 50, 'WIN_STEP', 25, 'FIT', [-100 500], 'SEED', 7);
if exist('QUICK', 'var') && QUICK, X.K = 5; X.NPERM = 50; X.NPERM_SIG = 10; end
rng(X.SEED, 'twister');

tC = C.tC;  nB = numel(tC);
baseM = tC > X.BASE(1) & tC < X.BASE(2);
nStim = numel(C.PAIR);
cls = ones(nStim, 1);  cls(C.PAIR(:) < (1:nStim)') = -1;
winStart = -100:X.WIN_STEP:(500 - X.WIN);
tW = winStart' + X.WIN / 2;
SCORES = {'en_late', 'en_early', 'en_wide', 'template', 'win50', 'unit_match', 'snr_lo', 'snr_hi'};
METRICS = {'t50acc', 't50score', 'sigmoid', 'sigshared'};

rows = {};
OUT = struct();
for ri = 1:numel(RULES)
    rule = RULES{ri};
    eri = find(strcmp(E.RULES, rule));
    if strcmp(rule, 'strict'), Wall = C.Wstrict; else, Wall = C.Wmargin; end
    for ai = AREAS
        Rsel = E.RES(eri, ai).R;
        if isempty(Rsel) || Rsel.tooFew, continue; end
        alpha = Rsel.selAlpha;  lambda = Rsel.selLambda;
        area = C.areaNames{ai};
        tStart = tic;
        for sv = 1:numel(SCORES)
            sc = SCORES{sv};
            thr = X.SNR;
            if strcmp(sc, 'snr_lo'), thr = X.SNR_LO; elseif strcmp(sc, 'snr_hi'), thr = X.SNR_HI; end
            % trial set and centring identical to en_decode (per SNR set)
            if sv == 1 || any(strcmp(sc, {'snr_lo', 'snr_hi'}))
                cand = find(C.chArea == ai & C.SNRch >= thr & any(Wall ~= 0, 2));
                if numel(cand) < 5, continue; end
                Wa = double(Wall(cand, :));
                keepTr = any(Wa(:, C.TR.stim) ~= 0, 1)';
                stim = C.TR.stim(keepTr);  day = C.TR.day(keepTr);
                tierV = C.tier(stim);  tierV = tierV(:);  cV = cls(stim);
                Xa = double(C.X(cand, keepTr, :));
                Xa = Xa - mean(Xa(:, :, baseM), 3);
                Wt = Wa(:, stim);
                fold = make_folds(stim, X.K);
                Zf = cell(X.K, 1);
                for kf = 1:X.K
                    Zf{kf} = single(Wt .* centre_trials(Xa, stim, day, C.PAIR, fold ~= kf));
                end
                imgTr = C.img(stim);  imgTr = imgTr(:);
            end
            [S, tS] = variant_scores(sc, Zf, fold, cV, tierV, Wt, tC, tW, winStart, X, alpha, lambda);
            ok = all(isfinite(S), 2);                     % unit_match drops trials with too few units
            for mi = 1:numel(METRICS)
                [lat, d, p, nullD] = tier_test(S(ok, :), tS, tierV(ok), imgTr(ok), METRICS{mi}, X);
                rows(end + 1, :) = {MONKEY, rule, area, sc, METRICS{mi}, lat(1), lat(2), lat(3), d, p, ...
                    numel(cand)}; %#ok<SAGROW>
                OUT.(rule).(area).(sc).(METRICS{mi}) = struct('lat', lat, 'diff', d, 'p', p, 'null', nullD);
            end
            OUT.(rule).(area).(sc).acc = tier_mean(hit(S(ok, :)), tierV(ok));
            OUT.(rule).(area).(sc).score = tier_mean(S(ok, :), tierV(ok));
            OUT.(rule).(area).(sc).t = tS;
            fprintf('[%s %s %s] %-10s t50acc %s  t50score %s  sigmoid %s  shared %s\n', MONKEY, area, rule, ...
                sc, fmt(OUT.(rule).(area).(sc).t50acc), fmt(OUT.(rule).(area).(sc).t50score), ...
                fmt(OUT.(rule).(area).(sc).sigmoid), fmt(OUT.(rule).(area).(sc).sigshared));
        end
        fprintf('   (%.0f s)\n', toc(tStart));
    end
end

T = cell2table(rows, 'VariableNames', {'monkey', 'rule', 'area', 'scores', 'metric', ...
    'thin', 'medium', 'thick', 'thin_minus_thick', 'p_perm', 'nUnits'});
if exist('QUICK', 'var') && QUICK, disp(T); return; end
save(fullfile(outDir, sprintf('en_explore_%s.mat', MONKEY)), 'T', 'OUT', 'X', 'SCORES', 'METRICS', '-v7.3');
writetable(T, fullfile(outDir, sprintf('en_explore_%s.csv', MONKEY)));
plot_summary(T, MONKEY, SCORES, METRICS, fullfile(outDir, sprintf('en_explore_%s', MONKEY)));
fprintf('[%s] saved en_explore_%s.mat/.csv/.png\n', MONKEY, MONKEY);

% =============================================================================
function [S, tS] = variant_scores(sc, Zf, fold, cV, tierV, Wt, tC, tW, winStart, X, alpha, lambda)
K = numel(Zf);  nTr = numel(cV);  nB = numel(tC);
switch sc
    case {'en_late', 'en_early', 'en_wide', 'snr_lo', 'snr_hi'}
        switch sc
            case 'en_early', trainWin = [150 300];
            case 'en_wide',  trainWin = [100 500];
            otherwise,       trainWin = X.LATE;
        end
        m = tC > trainWin(1) & tC < trainWin(2);
        S = zeros(nTr, nB);
        for kf = 1:K
            tr = fold ~= kf;  te = ~tr;  Z = double(Zf{kf});
            b = fit_en(mean(Z(:, tr, m), 3), cV(tr), tierV(tr), alpha, lambda);
            S(te, :) = squeeze(sum(Z(:, te, :) .* b, 1));
        end
        tS = tC;
    case 'unit_match'
        m = tC > X.LATE(1) & tC < X.LATE(2);
        B = zeros(size(Wt, 1), K);
        for kf = 1:K
            tr = fold ~= kf;  Z = double(Zf{kf});
            B(:, kf) = fit_en(mean(Z(:, tr, m), 3), cV(tr), tierV(tr), alpha, lambda);
        end
        nOn = arrayfun(@(j) nnz(Wt(:, j) ~= 0 & B(:, fold(j)) ~= 0), (1:nTr)');
        Km = max(2, floor(median(nOn(tierV == 1))));
        S = nan(nTr, nB);
        for j = 1:nTr
            u = find(Wt(:, j) ~= 0 & B(:, fold(j)) ~= 0);
            if numel(u) < Km, continue; end
            Zj = reshape(double(Zf{fold(j)}(:, j, :)), [], nB);      % nU x nB
            acc = zeros(1, nB);
            for r = 1:20
                pick = u(randperm(numel(u), Km));
                acc = acc + B(pick, fold(j))' * Zj(pick, :);
            end
            S(j, :) = acc / 20;
        end
        tS = tC;
    case 'template'
        % untrained: average (T-D)/2 over the units on an object in this trial
        on = Wt ~= 0;
        S = zeros(nTr, nB);
        for kf = 1:K
            te = fold == kf;  Z = double(Zf{kf});
            S(te, :) = squeeze(sum(Z(:, te, :), 1)) ./ sum(on(:, te), 1)';
        end
        tS = tC;
    case 'win50'
        nW = numel(winStart);
        S = zeros(nTr, nW);
        for kf = 1:K
            tr = fold ~= kf;  te = ~tr;  Z = double(Zf{kf});
            for w = 1:nW
                m = tC > winStart(w) & tC < winStart(w) + X.WIN;
                Zw = mean(Z(:, :, m), 3);
                b = fit_en(Zw(:, tr), cV(tr), tierV(tr), alpha, lambda);
                S(te, w) = Zw(:, te)' * b;
            end
        end
        tS = tW;
end
end

function b = fit_en(Ztr, cTr, tierTr, alpha, lambda)
% Ztr: nU x nTrain target-aligned features; feature = class * z (Pieter's sign)
b = lassoglm((cTr' .* Ztr)', cTr == 1, 'binomial', 'Alpha', alpha, 'Lambda', lambda, ...
    'Standardize', true, 'Weights', balance_weights(tierTr, cTr));
end

function [lat, d, p, nullD] = tier_test(S, tS, tierV, imgTr, metric, X)
% Latency per tier, thin - thick difference, image-level permutation P.
if strcmp(metric, 'sigshared')
    [lat, d, p, nullD] = tier_test_shared(S, tS, tierV, imgTr, X);
    return;
end
step = median(diff(tS));
hold = max(1, round(X.HOLD_MS / step));  sm = max(1, round(30 / step));
latOf = @(rowsMask) latency(S(rowsMask, :), tS, metric, X.LATE, hold, sm);
lat = arrayfun(@(t) latOf(tierV == t), 1:3);
d = lat(1) - lat(3);
use = tierV == 1 | tierV == 3;
ims = unique(imgTr(use));
imTier = arrayfun(@(i) tierV(find(imgTr == i, 1)), ims);
nPerm = X.NPERM;
if strcmp(metric, 'sigmoid'), nPerm = X.NPERM_SIG; end     % fits are slow
nullD = nan(nPerm, 1);
for k = 1:nPerm
    lab = imTier(randperm(numel(imTier)));
    nullD(k) = latOf(use & ismember(imgTr, ims(lab == 1))) - latOf(use & ismember(imgTr, ims(lab == 3)));
end
nl = nullD(isfinite(nullD));
p = NaN;
if isfinite(d) && ~isempty(nl), p = (1 + nnz(abs(nl) >= abs(d))) / (1 + numel(nl)); end
end

function [lat, d, p, nullD] = tier_test_shared(S, tS, tierV, imgTr, X)
% Joint shared-slope fit; thin and thick labels permuted across images, medium fixed.
med = mean(S(tierV == 2, :), 1)';
f3 = @(m1, m3) fit_shared(tS, [mean(S(m1, :), 1)', med, mean(S(m3, :), 1)'], X.FIT);
lat = f3(tierV == 1, tierV == 3);
d = lat(1) - lat(3);
use = tierV == 1 | tierV == 3;
ims = unique(imgTr(use));
imTier = arrayfun(@(i) tierV(find(imgTr == i, 1)), ims);
nullD = nan(X.NPERM_SIG, 1);
for k = 1:X.NPERM_SIG
    lab = imTier(randperm(numel(imTier)));
    lp = f3(use & ismember(imgTr, ims(lab == 1)), use & ismember(imgTr, ims(lab == 3)));
    nullD(k) = lp(1) - lp(3);
end
nl = nullD(isfinite(nullD));
p = NaN;
if isfinite(d) && ~isempty(nl), p = (1 + nnz(abs(nl) >= abs(d))) / (1 + numel(nl)); end
end

function t0 = fit_shared(t, Y, rng_)
% As en_nature_compute fit_onsets(..., 'shared'): b, a solved linearly; t0 per
% width and one log-slope searched. NaN outside 0-450 ms, slope outside 3-150 ms
% or amplitude <= 0.
t = double(t(:));  use = t >= rng_(1) & t <= rng_(2);
t = t(use);  Y = double(Y(use, :));  nW = size(Y, 2);
opt = optimset('Display', 'off', 'MaxFunEvals', 2000, 'MaxIter', 2000, 'TolX', 1e-3, 'TolFun', 1e-8);
best = Inf;
for sh = [0 -40 40]
    q = fminsearch(@(q) sse_shared(q, t, Y), [repmat(200 + sh, 1, nW) log(20)], opt);
    e = sse_shared(q, t, Y);
    if e < best, best = e; qb = q; end
end
[~, BA] = sse_shared(qb, t, Y);
s = exp(qb(end));
t0 = qb(1:nW);
t0(~(BA(2, :) > 0 & t0 > 0 & t0 < 450 & s > 3 & s < 150)) = NaN;
end

function [e, BA] = sse_shared(q, t, Y)
nW = size(Y, 2);  e = 0;  BA = zeros(2, nW);
for w = 1:nW
    g = 1 ./ (1 + exp(-(t - q(w)) / exp(q(end))));
    M = [ones(size(t)) g];
    ba = M \ Y(:, w);
    e = e + sum((Y(:, w) - M * ba).^2);  BA(:, w) = ba;
end
end

function lat = latency(S, tS, metric, lateWin, hold, sm)
switch metric
    case 't50acc'
        lat = halfrise(tS, mean(hit(S), 1)', 0.5, lateWin, hold, sm);
    case 't50score'
        lat = halfrise(tS, mean(S, 1)', 0, lateWin, hold, sm);
    case 'sigmoid'
        lat = sigmoid_t0(tS, mean(S, 1)', lateWin);
end
end

function t0 = sigmoid_t0(t, y, lateWin)
% y = b + a / (1 + exp(-(t - t0) / s)), fitted on -100..500 ms; NaN if the late
% level does not exceed the pre-stimulus level or the fit is at its bounds.
t = double(t(:));  y = double(y(:));
use = t >= -100 & t <= 500;  t = t(use);  y = y(use);
b0 = mean(y(t < 0));  a0 = mean(y(t > lateWin(1) & t < lateWin(2))) - b0;
t0 = NaN;
if ~(a0 > 0), return; end
sse = @(q) sum((y - (q(1) + q(2) ./ (1 + exp(-(t - q(3)) ./ exp(q(4)))))).^2);
best = Inf;
for start = [150 250]
    q = fminsearch(sse, [b0 a0 start log(20)], optimset('Display', 'off', 'MaxFunEvals', 4000));
    if sse(q) < best, best = sse(q); qb = q; end
end
if qb(2) > 0 && qb(3) > 0 && qb(3) < 450 && exp(qb(4)) < 150, t0 = qb(3); end
end

function m = tier_mean(A, tierV)
m = nan(size(A, 2), 3);
for t = 1:3, m(:, t) = mean(A(tierV == t, :), 1)'; end
end

function h = hit(s)
h = double(s > 0) + 0.5 * double(s == 0);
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

function fold = make_folds(stim, K)
fold = zeros(size(stim));
for s = unique(stim)'
    r = find(stim == s);  r = r(randperm(numel(r)));
    fold(r) = mod((0:numel(r) - 1) + randi(K), K) + 1;
end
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

function lat = halfrise(t, y, base, lateWin, hold, sm)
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

function s = fmt(r)
s = sprintf('%s d=%4.0f P=%.3f', mat2str(r.lat), r.diff, r.p);
end

function plot_summary(T, MONKEY, SCORES, METRICS, base)
areas = {'V1', 'V4', 'IT'};  rules = unique(T.rule, 'stable');
mk = {'o', 's', '^', 'd'};  col = lines(numel(SCORES));
f = figure('Units', 'centimeters', 'Position', [2 2 26 9 * numel(rules)], 'Color', 'w');
tl = tiledlayout(numel(rules), 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for r = 1:numel(rules)
    for a = 1:3
        ax = nexttile; hold on;
        xline(0, 'Color', [0.8 0.8 0.8]);
        for s = 1:numel(SCORES)
            for m = 1:numel(METRICS)
                k = strcmp(T.rule, rules{r}) & strcmp(T.area, areas{a}) & strcmp(T.scores, SCORES{s}) & ...
                    strcmp(T.metric, METRICS{m});
                if ~any(k) || ~isfinite(T.thin_minus_thick(k)), continue; end
                y = s + (m - 2.5) * 0.18;
                if T.p_perm(k) < 0.05, fc = col(s, :); else, fc = 'w'; end
                plot(T.thin_minus_thick(k), y, mk{m}, 'MarkerEdgeColor', col(s, :), 'MarkerFaceColor', fc, ...
                    'MarkerSize', 5);
            end
        end
        set(ax, 'YTick', 1:numel(SCORES), 'YTickLabel', strrep(SCORES, '_', '\_'), 'YDir', 'reverse', ...
            'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
        ylim([0.4 numel(SCORES) + 0.6]);
        xlabel('t_{thin} - t_{thick} (ms)', 'FontSize', 8);
        title(sprintf('%s %s', areas{a}, rules{r}), 'FontWeight', 'normal', 'FontSize', 8);
    end
end
title(tl, sprintf(['Monkey %s - thin-thick latency across analysis choices. Markers: t50 accuracy (o), ' ...
    't50 score (square), sigmoid (triangle), shared-slope sigmoid (diamond); filled = image-permutation P < 0.05'], MONKEY), 'FontSize', 8);
for a = findall(f, 'Type', 'axes')', a.Toolbar.Visible = 'off'; end
exportgraphics(f, [base '.png'], 'Resolution', 200);
exportgraphics(f, [base '.pdf'], 'ContentType', 'vector');
end
