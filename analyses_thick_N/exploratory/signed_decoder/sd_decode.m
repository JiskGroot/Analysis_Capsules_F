% sd_decode.m
% Signed (geometry-weighted) target/distractor decoder, one per area and monkey.
% Run sd_compute.m first. Set MONKEY = 'N' / 'F' (default 'N') and optionally
% RULES = {'strict'} / {'strict','margin'} (default both).
%
% Idea. For stimulus s every unit u gets a geometric sign w_u(s): +1 if its RF
% is on the target, -1 on the distractor, 0 elsewhere. The decision variable of
% a trial is
%       S(t) = sum_u  beta_u(t) * w_u(s) * x~_u(t)
% and the trial is decoded correctly when S > 0. x~ is the single-trial response
% with (i) its own pre-stimulus mean removed, (ii) the unit's recording-day mean
% removed and (iii) the unit's mean response to the same image removed (the image
% mean is the average of the two stimuli that share the image, target and
% distractor swapped). After (iii) only the attentional difference is left:
% w * x~ = (T - D) / 2 + noise for every unit on either object.
% All means in (ii)-(iii), the unit selection and the weights come from the
% training trials only.
%
% Unit selection (per training fold): SNR >= SNR_THR and a significant
% attentional difference in the training trials (one-sided t-test of w * x~,
% 300-500 ms, P < 0.05).
%
% Decoders (all trained on all widths at once, width-balanced, then fixed and
% tested on held-out thin / medium / thick trials separately; 5-fold CV):
%   'tr'   : beta_u(t) = mu_u(t) / var_u(t) per bin (diagonal LDA in signed space),
%            bin sizes 10, 20, 50 ms
%   'late' : one beta_u from the 300-500 ms window, applied to every 10-ms bin
%   'tmpl' : untrained template, beta_u = 1 for every selected unit
%   'quart': one decoder per time quarter (0-125-250-375-500 ms), 4x4 cross-quarter
%   'gen'  : temporal generalisation, 50-ms bins
% Unit-count control: every test trial re-scored with K randomly drawn contributing
% units (K = median number over thin test trials; trials with fewer are dropped).
% Target and distractor units are pooled: in thick2 the selected RFs of a stimulus
% mostly lie on one of the two objects.
%
% Latency: t50 = first time the 30-ms-smoothed curve reaches 50% of its
% 300-500 ms level (accuracy above 0.5; d' above its pre-stimulus mean) and stays
% there >= 50 ms. CI: bootstrap over recording sites (weights held fixed).
% Chance: image pairs relabelled at random (w flipped for both stimuli of a
% pair), full CV incl. unit selection, max over 0-500 ms (familywise 95%).
%
% Output: <resultsDir>/signed_decoder/sd_results.mat

if ~exist('MONKEY', 'var'), MONKEY = 'N'; end
MONKEY = upper(MONKEY);
if ~exist('RULES', 'var'), RULES = {'strict', 'margin'}; end
if MONKEY == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
outDir = fullfile(cfg.resultsDir, 'signed_decoder');
C = load(fullfile(outDir, 'sd_cache.mat'));

P = struct( ...
    'SNR_THR',   0.7, ...
    'SEL_P',     0.05, ...
    'MIN_SEL_N', 10, ...           % training trials with the unit on an object
    'BASE',      [-150 0], ...
    'LATE',      [300 500], ...
    'K',         5, ...
    'REPS',      5, ...
    'NPERM',     100, ...
    'NBOOT',     1000, ...
    'MATCH_REPS', 20, ...
    'HOLD_MS',   50, ...
    'BINS',      [10 20 50], ...
    'QUART',     [0 125; 125 250; 250 375; 375 500], ...
    'SEED',      1);
if MONKEY == 'F', P.SNR_THR = 0.1; end          % as nature_fig: F has much lower SNR
if exist('QUICK', 'var') && QUICK, P.REPS = 1; P.NPERM = 2; P.NBOOT = 50; P.MATCH_REPS = 3; end
rng(P.SEED);

tC = C.tC;  nB = numel(tC);
stim = C.TR.stim;  day = C.TR.day;  nTr = numel(stim);
tierTr = C.tier(stim);
baseM = tC > P.BASE(1) & tC < P.BASE(2);
lateM = tC > P.LATE(1) & tC < P.LATE(2);

RES = struct();
for ri = 1:numel(RULES)
    rule = RULES{ri};
    if strcmp(rule, 'strict'), Wall = C.Wstrict; else, Wall = C.Wmargin; end
    for ai = 1:3
        cand = find(C.chArea == ai & C.SNRch >= P.SNR_THR & any(Wall ~= 0, 2));
        R = struct('area', C.areaNames{ai}, 'rule', rule, 'cand', cand, 'nCand', numel(cand));
        fprintf('[%s %s %s] %d candidate units (SNR >= %.2g, RF on an object at least once)\n', ...
            MONKEY, R.area, rule, numel(cand), P.SNR_THR);
        if numel(cand) < 5, R.tooFew = true; RES(ri, ai).R = R; continue; end
        R.tooFew = false;
        Xa = double(C.X(cand, :, :));
        Xa = Xa - mean(Xa(:, :, baseM), 3);                        % per-trial baseline
        Wa = double(Wall(cand, :));                                % nU x nStim

        % ---- real decoding: REPS x K-fold ----
        acc = struct();  first = true;
        for rep = 1:P.REPS
            fold = make_folds(stim, P.K);
            O = run_cv(Xa, Wa, stim, day, tierTr, C.PAIR, fold, P, tC, true);
            if first
                acc = O;  first = false;
                Csum = O.Ctr;  Lsum = O.Clate;
            else
                acc = add_struct(acc, O);
                Csum = Csum + O.Ctr;  Lsum = Lsum + O.Clate;
            end
        end
        acc = scale_struct(acc, 1 / P.REPS);
        Ctr = Csum / P.REPS;  Clate = Lsum / P.REPS;               % trials x units x bins (test contributions)

        R.acc = rmfield(acc, {'Ctr', 'Clate'});
        R.tC = tC;

        % ---- latencies (10-ms trained, fixed-late, template) ----
        hold10 = P.HOLD_MS / 10;
        for nm = ["tr10", "late", "tmpl"]
            a = R.acc.(char("acc_" + nm));  d = R.acc.(char("dp_" + nm));
            R.t50acc.(char(nm)) = arrayfun(@(t) halfrise(tC, a(:, t), 0.5, P.LATE, hold10), 1:3);
            R.t50dp.(char(nm))  = arrayfun(@(t) halfrise(tC, d(:, t), 0, P.LATE, hold10), 1:3);
            am = R.acc.(char("accM_" + nm));
            R.t50accM.(char(nm)) = arrayfun(@(t) halfrise(tC, am(:, t), 0.5, P.LATE, hold10), 1:3);
        end

        for bs = P.BINS(2:end)
            f = bs / 10;  nb2 = floor(nB / f);
            tCb = mean(reshape(tC(1:nb2 * f), f, nb2), 1)';
            nm = sprintf('tr%d', bs);  R.tCb.(nm) = tCb;
            hb = max(1, round(P.HOLD_MS / bs));  sm = max(1, round(30 / bs));
            R.t50acc.(nm) = arrayfun(@(t) halfrise(tCb, R.acc.(['acc_' nm])(:, t), 0.5, P.LATE, hb, sm), 1:3);
            R.t50dp.(nm)  = arrayfun(@(t) halfrise(tCb, R.acc.(['dp_' nm])(:, t), 0, P.LATE, hb, sm), 1:3);
        end

        % ---- site bootstrap (weights fixed) for the trained and fixed-late decoders ----
        valid = R.acc.valid;
        [R.boot.tr10] = site_boot(Ctr(valid, :, :), tierTr(valid), tC, P, hold10);
        [R.boot.late] = site_boot(Clate(valid, :, :), tierTr(valid), tC, P, hold10);

        % ---- permutation null: random relabelling of image pairs ----
        imgs = unique(C.img);
        nullTr = nan(P.NPERM, nB, 3);  nullLate = nullTr;  nullTm = nullTr;
        for pI = 1:P.NPERM
            flip = imgs(rand(numel(imgs), 1) < 0.5);
            sgn = ones(1, size(Wa, 2));  sgn(ismember(C.img, flip)) = -1;
            fold = make_folds(stim, P.K);
            O = run_cv(Xa, Wa .* sgn, stim, day, tierTr, C.PAIR, fold, P, tC, false);
            nullTr(pI, :, :) = O.acc_tr10;  nullLate(pI, :, :) = O.acc_late;  nullTm(pI, :, :) = O.acc_tmpl;
        end
        post = tC > 0 & tC < 500;
        R.chance.tr10 = squeeze(prctile(max(nullTr(:, post, :), [], 2), 95, 1))';
        R.chance.late = squeeze(prctile(max(nullLate(:, post, :), [], 2), 95, 1))';
        R.chance.tmpl = squeeze(prctile(max(nullTm(:, post, :), [], 2), 95, 1))';
        R.nullMean.tr10 = squeeze(mean(nullTr, 1));
        for nm = ["tr10", "late", "tmpl"]
            a = R.acc.(char("acc_" + nm));  thr = R.chance.(char(nm));
            R.sig.(char(nm)) = runs_min((a > thr(:)') & post, 3);
        end
        R.preAcc = mean(R.acc.acc_tr10(tC < 0, :), 1);

        fprintf(['[%s %s %s] units selected per fold: %s | contributing per trial thin/med/thick %s | K_match %s\n' ...
                 '   late acc (300-500) tr10 %s late %s tmpl %s | matched tr10 %s | chance(max) %s\n' ...
                 '   t50 acc tr10 %s [CI thin %s thick %s] P(thin-thick)=%.3f | late %s P=%.3f | tmpl %s\n' ...
                 '   t50 dp  tr10 %s late %s P=%.3f | quarters acc thin %s thick %s | pre-stim acc %s\n'], ...
            MONKEY, R.area, rule, mat2str(round(R.acc.nSel)), mat2str(R.acc.nContrib, 3), mat2str(R.acc.Kmatch), ...
            mat2str(mean(R.acc.acc_tr10(lateM, :)), 3), mat2str(mean(R.acc.acc_late(lateM, :)), 3), ...
            mat2str(mean(R.acc.acc_tmpl(lateM, :)), 3), mat2str(mean(R.acc.accM_tr10(lateM, :)), 3), mat2str(R.chance.tr10, 3), ...
            mat2str(R.t50acc.tr10), mat2str(round(R.boot.tr10.ciAcc(:, 1)')), mat2str(round(R.boot.tr10.ciAcc(:, 3)')), ...
            R.boot.tr10.pAcc(1), mat2str(R.t50acc.late), R.boot.late.pAcc(1), mat2str(R.t50acc.tmpl), ...
            mat2str(R.t50dp.tr10), mat2str(R.t50dp.late), R.boot.late.pDp(1), ...
            mat2str(diag(squeeze(R.acc.quart(:, :, 1)))', 3), mat2str(diag(squeeze(R.acc.quart(:, :, 3)))', 3), mat2str(R.preAcc, 2));
        RES(ri, ai).R = R;
    end
end
if exist('QUICK', 'var') && QUICK, return; end
save(fullfile(outDir, 'sd_results.mat'), 'RES', 'P', 'RULES', 'MONKEY', '-v7.3');
fprintf('[%s] saved %s\n', MONKEY, fullfile(outDir, 'sd_results.mat'));

% =============================================================================
function fold = make_folds(stim, K)
% Stratified by stimulus: every stimulus' trials are spread over the K folds.
fold = zeros(size(stim));
for s = unique(stim)'
    r = find(stim == s);  r = r(randperm(numel(r)));
    fold(r) = mod((0:numel(r) - 1) + randi(K), K) + 1;
end
end

function O = run_cv(Xa, Wa, stim, day, tierTr, PAIR, fold, P, tC, full)
% One K-fold cross-validation pass. full = false: only the 10-ms trained,
% fixed-late and template accuracies (permutation runs).
[nU, nTr, nB] = size(Xa);
nStim = size(Wa, 2);  K = max(fold);
lateM = tC > P.LATE(1) & tC < P.LATE(2);
Wt = Wa(:, stim);                                           % nU x nTr
S.tr10 = nan(nTr, nB);  S.late = nan(nTr, nB);  S.tmpl = nan(nTr, nB);
if full
    Ctr = zeros(nTr, nU, nB, 'single');  Clate = Ctr;
    binSets = P.BINS(2:end);
    for bi = 1:numel(binSets), Sb{bi} = nan(nTr, floor(nB * 10 / binSets(bi))); end %#ok<AGROW>
    nQ = size(P.QUART, 1);  Sq = nan(nTr, nQ, nQ);
    nG = floor(nB / 5);  Sg = nan(nTr, nG, nG);
    SM.tr10 = nan(nTr, nB);  SM.late = nan(nTr, nB);  SM.tmpl = nan(nTr, nB);
    nSel = zeros(1, K);  Kmatch = zeros(1, K);  nContrib = nan(nTr, 1);
end
valid = false(nTr, 1);
for kf = 1:K
    tr = fold ~= kf;  te = fold == kf;
    % (ii) day centring, training trials
    Xc = Xa;
    for d = unique(day)'
        r = day == d;
        Xc(:, r, :) = Xc(:, r, :) - mean(Xa(:, r & tr, :), 2);
    end
    % (iii) image centring, training trials
    Mst = nan(nU, nStim, nB);
    for s = 1:nStim
        r = tr & stim == s;
        if any(r), Mst(:, s, :) = mean(Xc(:, r, :), 2); end
    end
    Img = 0.5 * (Mst + Mst(:, PAIR, :));
    ok = squeeze(all(isfinite(Img(1, :, :)), 3))';              % stimulus usable in this fold
    okTr = ok(stim);
    Z = Wt .* (Xc - Img(:, stim, :));                           % nU x nTr x nB (signed, centred)
    Z(:, ~okTr, :) = 0;
    on = Wt ~= 0 & okTr';                                       % unit on an object in this trial
    trR = tr & okTr;  teR = te & okTr;
    valid(teR) = true;

    % unit selection: SNR already applied; attentional difference in training trials
    zl = mean(Z(:, trR, lateM), 3);  m = on(:, trR);
    n  = sum(m, 2);  mu = sum(zl .* m, 2) ./ max(n, 1);
    sd = sqrt(sum(((zl - mu) .* m).^2, 2) ./ max(n - 1, 1));
    tt = mu ./ (sd ./ sqrt(max(n, 1)));
    pp = 1 - tcdf(tt, max(n - 1, 1));
    sel = n >= P.MIN_SEL_N & pp < P.SEL_P & mu > 0;

    % weights (width-balanced)
    bTr  = lda_w(Z, on, trR, tierTr, sel);                      % nU x nB
    zLate = mean(Z(:, :, lateM), 3);
    bLate = lda_w(zLate, on, trR, tierTr, sel);                 % nU x 1
    bTm  = double(sel);
    % scale every decoder by its training-score SD so test scores are comparable across folds
    [S.tr10(teR, :), Ctr_f]  = score(Z, bTr, trR, teR);
    [S.late(teR, :), Clt_f]  = score(Z, repmat(bLate, 1, nB), trR, teR);
    S.tmpl(teR, :) = score(Z, repmat(bTm, 1, nB), trR, teR);
    if ~full, continue; end
    Ctr(teR, :, :) = permute(single(Ctr_f), [2 1 3]);  Clate(teR, :, :) = permute(single(Clt_f), [2 1 3]);
    nSel(kf) = nnz(sel);
    nContrib(teR) = sum(on(:, teR) & sel, 1);
    % coarser bins
    for bi = 1:numel(binSets)
        f = binSets(bi) / 10;  nb2 = floor(nB / f);
        Zb = squeeze(mean(reshape(Z(:, :, 1:nb2 * f), nU, nTr, f, nb2), 3));
        Sb{bi}(teR, :) = score(Zb, lda_w(Zb, on, trR, tierTr, sel), trR, teR);
    end
    % time quarters
    Zq = zeros(nU, nTr, nQ);
    for q = 1:nQ, Zq(:, :, q) = mean(Z(:, :, tC > P.QUART(q, 1) & tC < P.QUART(q, 2)), 3); end
    for q = 1:nQ
        bq = lda_w(Zq(:, :, q), on, trR, tierTr, sel);
        Sq(teR, q, :) = score(Zq, repmat(bq, 1, nQ), trR, teR);
    end
    % temporal generalisation, 50-ms bins
    Zg = squeeze(mean(reshape(Z(:, :, 1:nG * 5), nU, nTr, 5, nG), 3));
    bG = lda_w(Zg, on, trR, tierTr, sel);
    for g = 1:nG, Sg(teR, g, :) = score(Zg, repmat(bG(:, g), 1, nG), trR, teR); end
    % unit-count control: K contributing units per trial (target and distractor
    % pooled: in thick2 most stimuli put the selected RFs on one object only)
    nOn = sum(Wt(:, teR) ~= 0 & sel, 1);  tq = tierTr(teR);
    Kf = max(2, floor(median(nOn(tq == 1))));                   % thin-tier median; trials with fewer are dropped
    Kmatch(kf) = Kf;
    Ctm = Z .* bTm;                                             % template contributions
    rows = find(teR);
    for i = 1:numel(rows)
        j = rows(i);
        uOn = find(Wt(:, j) ~= 0 & sel);
        if numel(uOn) < Kf, continue; end
        a1 = zeros(1, nB);  a2 = a1;  a3 = a1;
        for r = 1:P.MATCH_REPS
            u = uOn(randperm(numel(uOn), Kf));
            a1 = a1 + (reshape(sum(Ctr_f(u, i, :), 1), 1, nB) > 0);
            a2 = a2 + (reshape(sum(Clt_f(u, i, :), 1), 1, nB) > 0);
            a3 = a3 + (reshape(sum(Ctm(u, j, :), 1), 1, nB) > 0);
        end
        SM.tr10(j, :) = a1 / P.MATCH_REPS;
        SM.late(j, :) = a2 / P.MATCH_REPS;
        SM.tmpl(j, :) = a3 / P.MATCH_REPS;
    end
end
% summaries per tier
for nm = ["tr10", "late", "tmpl"]
    [O.(char("acc_" + nm)), O.(char("dp_" + nm))] = tier_acc(S.(char(nm)), tierTr, valid);
end
if ~full, return; end
for nm = ["tr10", "late", "tmpl"]
    O.(char("accM_" + nm)) = tier_mean(SM.(char(nm)), tierTr);
end
for bi = 1:numel(binSets)
    [O.(sprintf('acc_tr%d', binSets(bi))), O.(sprintf('dp_tr%d', binSets(bi)))] = tier_acc(Sb{bi}, tierTr, valid);
end
O.quart = nan(nQ, nQ, 3);  O.gen = nan(nG, nG, 3);
for t = 1:3
    r = tierTr == t & valid;
    O.quart(:, :, t) = squeeze(mean(Sq(r, :, :) > 0, 1));
    O.gen(:, :, t)   = squeeze(mean(Sg(r, :, :) > 0, 1));
end
O.nSel = nSel;  O.Kmatch = Kmatch;
O.nContrib = arrayfun(@(t) mean(nContrib(tierTr == t & valid)), 1:3);
O.nTrials = arrayfun(@(t) nnz(tierTr == t & valid), 1:3);
O.nMatched = arrayfun(@(t) nnz(tierTr == t & all(isfinite(SM.tr10), 2)), 1:3);
O.valid = valid;
O.Ctr = Ctr;  O.Clate = Clate;
end

function b = lda_w(Z, on, trR, tierTr, sel)
% Diagonal LDA weight per unit (and bin) in the signed space: width-balanced mean
% of w * x~ over training trials with the unit on an object, divided by the
% pooled within-width variance. Units not selected get 0.
[nU, ~, nB] = size(Z);
mt = zeros(nU, 3, nB);  ss = zeros(nU, nB);  nn = zeros(nU, 1);  okT = false(nU, 3);
for t = 1:3
    r = trR & tierTr == t;
    m = on(:, r);  zt = Z(:, r, :);
    n = sum(m, 2);
    mu = sum(zt .* m, 2) ./ max(n, 1);                          % nU x 1 x nB
    mt(:, t, :) = mu;  okT(:, t) = n >= 2;
    ss = ss + squeeze(sum(((zt - mu) .* m).^2, 2));
    nn = nn + max(n - 1, 0);
end
mt(~repmat(okT, 1, 1, nB)) = NaN;
mu = squeeze(mean(mt, 2, 'omitnan'));                          % nU x nB
v  = ss ./ max(nn, 1) + 1e-6;
b  = mu ./ v;
b(~isfinite(b)) = 0;
b(~sel, :) = 0;
if nB == 1, b = b(:); end
end

function [Ste, Cte] = score(Z, b, trR, teR)
% Decision variable sum_u b_u * Z_u, divided by the SD of the training scores.
Ctr = Z(:, trR, :) .* reshape(b, size(b, 1), 1, []);
Str = squeeze(sum(Ctr, 1));
sdv = std(Str, 0, 1);  sdv(sdv == 0) = 1;
Cte = Z(:, teR, :) .* reshape(b, size(b, 1), 1, []) ./ reshape(sdv, 1, 1, []);
Ste = reshape(sum(Cte, 1), nnz(teR), []);
end

function [acc, dp] = tier_acc(S, tierTr, valid)
nB = size(S, 2);  acc = nan(nB, 3);  dp = nan(nB, 3);
for t = 1:3
    r = tierTr == t & valid;
    s = S(r, :);
    nz = s ~= 0 & isfinite(s);                                  % S = 0: no unit contributes
    acc(:, t) = (sum((s > 0) & nz, 1) ./ max(sum(nz, 1), 1))';
    dp(:, t)  = (mean(s, 1, 'omitnan') ./ std(s, 0, 1, 'omitnan'))';
end
end

function m = tier_mean(A, tierTr)
m = nan(size(A, 2), 3);
for t = 1:3, m(:, t) = mean(A(tierTr == t, :), 1, 'omitnan')'; end
end

function B = site_boot(Cc, tierV, tC, P, hold)
% Resample recording sites with replacement; weights and test contributions are
% kept, so the CI reflects which sites happened to be recorded.
[nT, nU, nB] = size(Cc);
M = reshape(permute(double(Cc), [1 3 2]), nT * nB, nU);         % (trial,bin) x unit
B.t50acc = nan(P.NBOOT, 3);  B.t50dp = nan(P.NBOOT, 3);
B.acc = nan(nB, 3, P.NBOOT, 'single');
chunk = 100;
for b0 = 1:chunk:P.NBOOT
    nb = min(chunk, P.NBOOT - b0 + 1);
    cnt = zeros(nU, nb);
    for j = 1:nb, cnt(:, j) = accumarray(randi(nU, nU, 1), 1, [nU 1]); end
    Sb = reshape(M * cnt, nT, nB, nb);
    for t = 1:3
        s = Sb(tierV == t, :, :);
        nz = s ~= 0;
        a = squeeze(sum((s > 0) & nz, 1) ./ max(sum(nz, 1), 1));        % nB x nb
        d = squeeze(mean(s, 1) ./ std(s, 0, 1));
        B.acc(:, t, b0:b0 + nb - 1) = single(a);
        for j = 1:nb
            B.t50acc(b0 + j - 1, t) = halfrise(tC, a(:, j), 0.5, P.LATE, hold);
            B.t50dp(b0 + j - 1, t)  = halfrise(tC, d(:, j), 0, P.LATE, hold);
        end
    end
end
B.ciAcc = prctile(B.t50acc, [2.5 97.5]);  B.ciDp = prctile(B.t50dp, [2.5 97.5]);       % 2 x 3 (lo; hi)
B.pAcc = [boot_p(B.t50acc(:, 1) - B.t50acc(:, 3)), boot_p(B.t50acc(:, 1) - B.t50acc(:, 2)), boot_p(B.t50acc(:, 2) - B.t50acc(:, 3))];
B.pDp  = [boot_p(B.t50dp(:, 1) - B.t50dp(:, 3)), boot_p(B.t50dp(:, 1) - B.t50dp(:, 2)), boot_p(B.t50dp(:, 2) - B.t50dp(:, 3))];
B.fracNaN = mean(isnan(B.t50acc), 1);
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

function a = add_struct(a, b)
f = fieldnames(a);
for i = 1:numel(f)
    if isnumeric(a.(f{i})) && ~islogical(a.(f{i})), a.(f{i}) = a.(f{i}) + b.(f{i}); end
end
end

function a = scale_struct(a, k)
f = fieldnames(a);
for i = 1:numel(f)
    if isnumeric(a.(f{i})) && ~islogical(a.(f{i})) && ~ismember(f{i}, {'Ctr', 'Clate'}), a.(f{i}) = a.(f{i}) * k; end
end
end
