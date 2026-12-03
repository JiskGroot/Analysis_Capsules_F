% rt_compute.m
% Attentional modulation (T-D) split by saccadic reaction time, Nilson.
% Set DATASET = 'lines' / 'thick2' before running (default 'lines').
%
% Groups (correct trials only; RT = saccade bit re go cue, go = stim + 500 ms):
%   1 ANT   anticipatory, RT < ANT_MS (dip of the bimodal RT distribution)
%   2-5 Q1..Q4  quartiles of the remaining trials on residual RT
%               (RT with additive block + stimulus effects removed), Q1 = fast
%   6 NON   all non-anticipatory trials (Q1-Q4 pooled)
%
% T-D per site and image (geometry group: same junction, same two arms, same
% width; colour assignments pooled): mean over target-role stimuli minus mean
% over distractor-role stimuli, each stimulus mean computed from the group's
% trials only, so every stimulus contributes equally. Sites are signed by the
% arm their RF sits on (lines: Tall assignment, overlap excluded; thick2:
% sd_cache 'margin' rule). MUA: 10-ms bins, per-trial baseline (-200..0 ms),
% per-site day-centring. Site trace = mean over the site's images.
%
% Statistics: shared-slope logistic (t0, amplitude) per group on the
% population trace; hierarchical bootstrap CIs (trials resampled within
% block x stimulus, then sites); permutation null by shuffling group labels
% within block x stimulus. Continuous: per-trial signed score vs
% residual RT (Spearman) per bin, and anticipatory vs other (AUC).
%
% Output: results_thick/saccade_rt/rt_results_<DATASET>.mat

if ~exist('DATASET', 'var'), DATASET = 'lines'; end
ANT_MS   = 100;
SNR_THR  = 0.7;
if ~exist('N_BOOT', 'var'), N_BOOT = 500; end
if ~exist('N_PERM', 'var'), N_PERM = 1000; end
FIT_WIN  = [0 500];
LATE_WIN = [300 500];
EARLY_WIN = [150 250];
rng(7);

here = fileparts(mfilename('fullpath'));
repo = fullfile(here, '..', '..', '..');
addpath(genpath(fullfile(repo, 'core')), genpath(fullfile(repo, 'utils')));
cfgL = config();  cfgT = config_thick();
outDir = fullfile(cfgT.resultsDir, 'saccade_rt');
S = load(fullfile(outDir, 'sacc_times_N.mat'), 'S');  S = S.S.(DATASET);
areaNames = {'V1', 'V4', 'IT'};

%% ---- Trials, geometry, RF assignment, SNR, binned MUA ---------------------------
switch DATASET
    case 'lines'
        cacheFile = fullfile(outDir, 'rt_cache_lines.mat');
        m2 = matfile(fullfile(cfgL.dataRoot, 'Mr Nilson', 'ObjAtt_lines_MUA_trials.mat'));
        A = m2.ALLMAT;  tbms = double(m2.tb);  tbms = tbms(:)';
        Sit = load(fullfile(cfgL.matDir, 'Tall_IT_lines_N.mat'), 'ALLCOORDS');  AC = Sit.ALLCOORDS;
        nStim = max(A(:, 1));
        nCh = 1024;
        Wst = zeros(nCh, nStim);  SNRch = nan(nCh, 1);  chArea = zeros(nCh, 1);
        R3 = load_capsules_struct_exclusion_aware(fullfile(cfgL.matDir, 'SNR_capsules_N_d12.mat'), "N", 'cfg', cfgL);
        for ai = 1:3
            St = load(fullfile(cfgL.matDir, sprintf('Tall_%s_lines_N.mat', areaNames{ai})));
            Tall = St.(['Tall_' areaNames{ai}]);
            if ai == 1, rows = (1:512)'; else, rows = St.RFrange(:); end
            chArea(rows) = ai;
            for k = 1:nStim
                T = Tall(k).T;  assert(Tall(k).stimNum == k);
                ok = T.inBounds & ~T.overlap;
                Wst(rows(ok & T.assignment == "target"), k) = 1;
                Wst(rows(ok & T.assignment == "distractor"), k) = -1;
            end
            R = R3;  R.meanAct = R3.meanAct(rows, :, :);  R.meanSqAct = R3.meanSqAct(rows, :, :);
            if ismatrix(R3.nTrials) && size(R3.nTrials, 1) >= max(rows), R.nTrials = R3.nTrials(rows, :); end
            sr = (1:numel(rows))';
            SN = compute_snr_per_color_sites(R, Tall, sr, 'Verbose', false);
            SNRch(rows) = max([double(SN.yellowEarly(sr)), double(SN.yellowLate(sr)), ...
                               double(SN.purpleEarly(sr)), double(SN.purpleLate(sr))], [], 2, 'omitnan');
        end
        G = nan(nStim, 6);
        for k = 1:nStim
            g = AC.(sprintf('stim_%d', k));
            G(k, :) = double([g.s(:)' g.t_fig(:)' g.t_back(:)']);
        end
        okTr = A(:, 9) == 1;
        if ~isfile(cacheFile)
            m1 = matfile(fullfile(cfgL.dataRoot, 'Mr Nilson', 'ObjAtt_lines_normMUA.mat'));
            EDGES = -200:10:500;  nB = numel(EDGES) - 1;  binIdx = discretize(tbms, EDGES);
            tr = find(okTr);
            X = zeros(nCh, numel(tr), nB, 'single');  tic;
            for b = 0:(nCh / 32 - 1)
                rr = b*32 + (1:32);
                raw = m1.normMUA(rr, :, :);  raw = raw(:, tr, :);
                for kb = 1:nB, X(rr, :, kb) = single(mean(raw(:, :, binIdx == kb), 3)); end
                fprintf('  chunk %d/32 (%.0f s)\n', b + 1, toc);
            end
            tC = (EDGES(1:end-1) + EDGES(2:end))' / 2;  rowsTr = tr;
            save(cacheFile, 'X', 'tC', 'rowsTr', '-v7.3');
        else
            load(cacheFile, 'X', 'tC', 'rowsTr');
        end
        trRows = rowsTr;
        % session exclusions (site x day) -> NaN
        EX = site_session_exclusions("N");
        dayTr = A(trRows, 11);
        for i = 1:height(EX), X(EX.siteGlobal(i), dayTr == EX.day(i), :) = NaN; end

    case 'thick2'
        C = load(fullfile(cfgT.resultsDir, 'signed_decoder', 'sd_cache.mat'), ...
            'X', 'TR', 'tC', 'meta', 'Wmargin', 'SNRch', 'chArea', 'G');
        m2 = matfile(fullfile(cfgT.monkeyDir, cfgT.trialsFile));  A = m2.ALLMAT;
        X = C.X;  tC = C.tC;  trRows = C.TR.row;  Wst = double(C.Wmargin);
        SNRch = C.SNRch;  chArea = C.chArea;  G = C.G;  nStim = size(G, 1);
        nCh = size(X, 1);
end
nB = numel(tC);  nTr = numel(trRows);
stimTr = A(trRows, 1);  dayTr = A(trRows, 11);  blkTr = dayTr * 10 + A(trRows, 10);
assert(all(S.correct(trRows) == 1));
rt = S.rt_go_ms(trRows);

%% ---- Image groups (geometry), canonical arm, role per stimulus ---------------------
wid = nan(nStim, 1);  for k = 1:nStim, wid(k) = A(find(A(:, 1) == k, 1), 7); end
armA = G(:, 3:4);  armB = G(:, 5:6);
swap = armA(:, 1) > armB(:, 1) | (armA(:, 1) == armB(:, 1) & armA(:, 2) > armB(:, 2));
canon = armA;  canon(swap, :) = armB(swap, :);  other = armB;  other(swap, :) = armA(swap, :);
key = round([G(:, 1:2) canon other wid]);
[~, ~, img] = unique(key, 'rows');  nImg = max(img);
role = ones(nStim, 1);  role(swap) = -1;          % +1: target arm = canonical arm
% canonical-arm assignment per site and image (must agree across the image's stimuli)
aSite = zeros(nCh, nImg);
for q = 1:nImg
    ks = find(img == q);
    V = Wst(:, ks) .* role(ks)';                  % +1: RF on canonical arm
    agree = all(V == V(:, 1), 2);
    aSite(agree, q) = V(agree, 1);
end
nRoles = accumarray([img (role > 0) + 1], 1, [nImg 2]);
fprintf('[%s] %d stimuli -> %d images (stimuli per role: %s)\n', DATASET, nStim, nImg, ...
    mat2str(unique(nRoles, 'rows')));
assert(all(nRoles(:) >= 1), 'Every image needs stimuli in both roles.');

%% ---- Preprocess: per-trial baseline, per-site day-centring ------------------------
base = mean(X(:, :, tC < 0), 3, 'omitnan');
X = X - base;
for d = unique(dayTr)'
    ii = dayTr == d;
    X(:, ii, :) = X(:, ii, :) - mean(X(:, ii, :), 2, 'omitnan');
end

%% ---- RT groups -----------------------------------------------------------------
isAnt = rt < ANT_MS;
rres = nan(nTr, 1);
na = ~isAnt;
[~, ~, gb] = unique(blkTr(na));  [~, ~, gs] = unique(stimTr(na));
r = rt(na) - mean(rt(na));
for it = 1:50                                     % additive block + stimulus fit (alternating projections)
    mb = accumarray(gb, r, [], @mean);  r = r - mb(gb);
    ms = accumarray(gs, r, [], @mean);  r = r - ms(gs);
end
rres(na) = r;
qEdges = prctile(r, [0 25 50 75 100]);  qEdges(end) = inf;  qEdges(1) = -inf;
lab = zeros(nTr, 1);  lab(isAnt) = 1;  lab(na) = 1 + discretize(r, qEdges);
grpNames = {'ANT', 'Q1 fast', 'Q2', 'Q3', 'Q4 slow', 'NON'};
fprintf('[%s] %d correct trials: ANT %d (%.0f%%), Q1-4 %s\n', DATASET, nTr, sum(isAnt), ...
    100 * mean(isAnt), mat2str(accumarray(lab(na), 1)'));
grpRT = arrayfun(@(g) median(rt(lab == g)), 1:5);
grpRT(6) = median(rt(na));

% behaviour (all trials incl. errors): accuracy per group, errors assigned by same rule
allRT = S.rt_go_ms;  allC = S.correct == 1;
beh.rtAll = allRT;  beh.correct = allC;  beh.antMs = ANT_MS;
beh.accAnt = mean(allC(allRT < ANT_MS));  beh.accNon = mean(allC(allRT >= ANT_MS));

%% ---- Site selection per area ----------------------------------------------------
selU = cell(1, 3);
for ai = 1:3
    selU{ai} = find(chArea == ai & SNRch > SNR_THR & any(aSite ~= 0, 2));
    fprintf('[%s %s] %d sites (SNR > %.2f, RF on an object)\n', DATASET, areaNames{ai}, numel(selU{ai}), SNR_THR);
end

%% ---- Core: site-level T-D traces per group ----------------------------------------
fitFn   = @(P) rt_fit_shared(P, tC, FIT_WIN);
inWin   = @(w) tC >= w(1) & tC < w(2);

strata = findgroups(blkTr, stimTr);
permLab = @() permute_within(lab, strata);

RES = struct();
for ai = 1:3
    U = selU{ai};
    [X2, V2] = rt_prep(X(U, :, :));
    traceFn = @(labels, wts) rt_site_traces(X2, V2, numel(U), nB, labels, wts, stimTr, img, role, aSite(U, :), nStim, 6);
    one = ones(nTr, 1);
    D = traceFn(lab, one);                          % nU x nB x 6
    P = squeeze(mean(D, 1, 'omitnan'));           % nB x 6
    F = fitFn(P);
    late = mean(P(inWin(LATE_WIN), :), 1);  early = mean(P(inWin(EARLY_WIN), :), 1);

    % hierarchical bootstrap: trials within block x stimulus, then sites
    nU = numel(U);  bt0 = nan(N_BOOT, 6);  bA = bt0;  bLate = bt0;  bEarly = bt0;  bP = nan(nB, 6, N_BOOT, 'single');
    for b = 1:N_BOOT
        Db = traceFn(lab, boot_weights(strata));
        Pb = squeeze(mean(Db(randi(nU, nU, 1), :, :), 1, 'omitnan'));
        Fb = fitFn(Pb);
        bt0(b, :) = Fb.t0;  bA(b, :) = Fb.A;
        bLate(b, :) = mean(Pb(inWin(LATE_WIN), :), 1);  bEarly(b, :) = mean(Pb(inWin(EARLY_WIN), :), 1);
        bP(:, :, b) = Pb;
    end

    % permutation null (labels shuffled within block x stimulus)
    pt0 = nan(N_PERM, 6);  pLate = pt0;  pEarly = pt0;
    for p = 1:N_PERM
        Dp = traceFn(permLab(), one);
        Pp = squeeze(mean(Dp, 1, 'omitnan'));
        Fp = fitFn(Pp);
        pt0(p, :) = Fp.t0;
        pLate(p, :) = mean(Pp(inWin(LATE_WIN), :), 1);  pEarly(p, :) = mean(Pp(inWin(EARLY_WIN), :), 1);
    end

    % comparisons: [a b] -> a minus b
    CMP = [2 5; 1 6; 1 2];
    cmpNames = {'Q1 fast - Q4 slow', 'ANT - NON', 'ANT - Q1 fast'};
    stat = struct();
    for c = 1:size(CMP, 1)
        a = CMP(c, 1);  bb = CMP(c, 2);
        stat(c).name = cmpNames{c};
        stat(c).dt0 = F.t0(a) - F.t0(bb);
        stat(c).dt0CI = prctile(bt0(:, a) - bt0(:, bb), [2.5 97.5]);
        stat(c).dt0P = perm_p(F.t0(a) - F.t0(bb), pt0(:, a) - pt0(:, bb));
        stat(c).dLate = late(a) - late(bb);
        stat(c).dLateCI = prctile(bLate(:, a) - bLate(:, bb), [2.5 97.5]);
        stat(c).dLateP = perm_p(late(a) - late(bb), pLate(:, a) - pLate(:, bb));
        stat(c).dEarly = early(a) - early(bb);
        stat(c).dEarlyCI = prctile(bEarly(:, a) - bEarly(:, bb), [2.5 97.5]);
        stat(c).dEarlyP = perm_p(early(a) - early(bb), pEarly(:, a) - pEarly(:, bb));
    end
    % monotonic trend over Q1..Q4 (slope of late amplitude and t0 on quartile index)
    trendLate = polyfit(1:4, late(2:5), 1);  trendT0 = polyfit(1:4, F.t0(2:5), 1);
    pTrendLate = nan(N_PERM, 1);  pTrendT0 = nan(N_PERM, 1);
    for p = 1:N_PERM
        q = polyfit(1:4, pLate(p, 2:5), 1);  pTrendLate(p) = q(1);
        q = polyfit(1:4, pt0(p, 2:5), 1);    pTrendT0(p) = q(1);
    end

    % continuous: single-trial signed score vs residual RT
    sc = rt_trial_score(X(U, :, :), stimTr, img, role, aSite(U, :), nStim);   % nTr x nB
    rhoRT = nan(nB, 1);  aucAnt = nan(nB, 1);
    for kb = 1:nB
        rhoRT(kb) = corr(sc(na, kb), rres(na), 'type', 'Spearman', 'rows', 'complete');
        aucAnt(kb) = auc_fast(sc(:, kb), isAnt);
    end
    pRho = nan(nB, N_PERM);  pAuc = nan(nB, N_PERM);
    for p = 1:N_PERM
        pr = rres;  pr(na) = permute_within(rres(na), strata(na));  pa = permute_within(double(isAnt), strata) > 0;
        for kb = 1:nB
            pRho(kb, p) = corr(sc(na, kb), pr(na), 'type', 'Spearman', 'rows', 'complete');
            pAuc(kb, p) = auc_fast(sc(:, kb), pa);
        end
    end
    % familywise (max over 0-500 ms bins) thresholds
    post = tC > 0;
    rhoThr = prctile(max(abs(pRho(post, :)), [], 1), 95);
    aucThr = prctile(max(abs(pAuc(post, :) - 0.5), [], 1), 95);

    RES(ai).area = areaNames{ai};  RES(ai).nSites = nU;  RES(ai).P = P;  RES(ai).fit = F;
    RES(ai).late = late;  RES(ai).early = early;
    RES(ai).bootP_CI = cat(3, prctile(bP, 2.5, 3), prctile(bP, 97.5, 3));
    RES(ai).boot_t0CI = prctile(bt0, [2.5 97.5]);  RES(ai).boot_lateCI = prctile(bLate, [2.5 97.5]);
    RES(ai).boot_earlyCI = prctile(bEarly, [2.5 97.5]);
    RES(ai).stat = stat;
    RES(ai).trendLate = trendLate(1);  RES(ai).trendLateP = perm_p(trendLate(1), pTrendLate);
    RES(ai).trendT0 = trendT0(1);      RES(ai).trendT0P = perm_p(trendT0(1), pTrendT0);
    RES(ai).rhoRT = rhoRT;  RES(ai).rhoThr = rhoThr;  RES(ai).aucAnt = aucAnt;  RES(ai).aucThr = aucThr;
    RES(ai).rhoNull95 = prctile(abs(pRho), 95, 2);  RES(ai).aucNull95 = prctile(abs(pAuc - 0.5), 95, 2);

    fprintf('\n[%s %s] n=%d sites, shared tau %.0f ms\n', DATASET, areaNames{ai}, nU, F.tau);
    for g = 1:6
        fprintf('  %-8s t0 %5.0f [%4.0f %4.0f]  late %.3f [%.3f %.3f]\n', grpNames{g}, F.t0(g), ...
            RES(ai).boot_t0CI(1, g), RES(ai).boot_t0CI(2, g), late(g), RES(ai).boot_lateCI(1, g), RES(ai).boot_lateCI(2, g));
    end
    for c = 1:numel(stat)
        fprintf('  %-18s dt0 %+5.0f [%+4.0f %+4.0f] P=%.3f | dLate %+.3f P=%.3f | dEarly %+.3f P=%.3f\n', stat(c).name, ...
            stat(c).dt0, stat(c).dt0CI, stat(c).dt0P, stat(c).dLate, stat(c).dLateP, stat(c).dEarly, stat(c).dEarlyP);
    end
    fprintf('  Q-trend: late slope %+.4f/quartile P=%.3f; t0 slope %+.1f ms/quartile P=%.3f\n', ...
        RES(ai).trendLate, RES(ai).trendLateP, RES(ai).trendT0, RES(ai).trendT0P);
    sig = post & abs(rhoRT) > rhoThr;
    fprintf('  rho(score, resid RT): min %.3f at %d ms; FWE-sig bins: %s\n', min(rhoRT(post)), ...
        round(tC(find(rhoRT == min(rhoRT(post)), 1))), mat2str(round(tC(sig))'));
    sig = post & abs(aucAnt - 0.5) > aucThr;
    fprintf('  AUC(score, ANT): max |AUC-.5| %.3f; FWE-sig bins: %s\n', max(abs(aucAnt(post) - 0.5)), mat2str(round(tC(sig))'));
end

save(fullfile(outDir, sprintf('rt_results_%s.mat', DATASET)), 'RES', 'tC', 'grpNames', 'grpRT', ...
    'lab', 'rt', 'rres', 'beh', 'ANT_MS', 'SNR_THR', 'FIT_WIN', 'LATE_WIN', 'EARLY_WIN', 'N_BOOT', 'N_PERM', 'DATASET');
fprintf('\nSaved %s\n', fullfile(outDir, sprintf('rt_results_%s.mat', DATASET)));

%% ===================================================================================
function [X2, V2] = rt_prep(X)
% (site,bin) x trial double matrices for sparse group averaging; NaN -> 0 + validity mask.
[nU, ~, nB] = size(X);
X2 = double(reshape(permute(X, [1 3 2]), nU * nB, []));
V2 = double(~isnan(X2));  X2(isnan(X2)) = 0;
end

function D = rt_site_traces(X2, valid, nU, nB, labels, wts, stimTr, img, role, aSite, nStim, nG)
% Site x bin x group T-D. Group 6 = all labels 2..5. wts = trial weights
% (bootstrap draw counts; ones for the observed data).
nImg = size(aSite, 2);
D = nan(nU, nB, nG);
for g = 1:nG
    if g == 6, inG = labels >= 2 & labels <= 5; else, inG = labels == g; end
    inG = inG & wts > 0;
    cnt = accumarray(stimTr(inG), 1, [nStim 1]);
    Z = sparse(find(inG), stimTr(inG), wts(inG), numel(labels), nStim);
    Ssum = X2 * Z;  Nval = valid * Z;     % per (u,bin) x stim
    M = Ssum ./ Nval;  M(Nval == 0) = NaN;
    M = reshape(M, nU, nB, nStim);
    % role means per image: average over available stimuli of each role
    has = cnt > 0;
    Dimg = nan(nU, nB, nImg);
    for q = 1:nImg
        kp = find(img == q & role > 0 & has);  km = find(img == q & role < 0 & has);
        if isempty(kp) || isempty(km), continue; end
        Dimg(:, :, q) = mean(M(:, :, kp), 3, 'omitnan') - mean(M(:, :, km), 3, 'omitnan');
    end
    Dimg = Dimg .* reshape(aSite, nU, 1, nImg);
    Dimg(repmat(reshape(aSite == 0, nU, 1, nImg), 1, nB, 1)) = NaN;
    D(:, :, g) = mean(Dimg, 3, 'omitnan');
end
end

function sc = rt_trial_score(X, stimTr, img, role, aSite, nStim)
% Per-trial signed score: mean over sites with an RF on an object of
% sign * (x - image mean), image mean = average of the two role means.
[nU, nTr, nB] = size(X);
M = nan(nU, nB, nStim);
for k = 1:nStim, M(:, :, k) = mean(X(:, stimTr == k, :), 2, 'omitnan'); end
nImg = size(aSite, 2);  mImg = nan(nU, nB, nImg);
for q = 1:nImg
    mImg(:, :, q) = (mean(M(:, :, img == q & role > 0), 3, 'omitnan') + ...
                     mean(M(:, :, img == q & role < 0), 3, 'omitnan')) / 2;
end
sc = nan(nTr, nB);
for t = 1:nTr
    q = img(stimTr(t));  w = aSite(:, q) * role(stimTr(t));
    u = w ~= 0;
    if ~any(u), continue; end
    v = (reshape(X(u, t, :), sum(u), nB) - mImg(u, :, q)) .* w(u);
    sc(t, :) = mean(v, 1, 'omitnan');
end
end

function F = rt_fit_shared(P, tC, win)
% y_g(t) = b_g + A_g / (1 + exp(-(t - t0_g)/tau)), tau shared across groups.
ii = tC >= win(1) & tC <= win(2);  t = tC(ii);  Y = P(ii, :);  nG = size(Y, 2);
p0 = [repmat(0, 1, nG), max(Y, [], 1) - min(Y, [], 1), repmat(200, 1, nG), 40];
lb = [-inf(1, nG), zeros(1, nG), repmat(win(1), 1, nG), 5];
ub = [ inf(1, nG), inf(1, nG), repmat(win(2), 1, nG), 150];
mdl = @(p, t) p(1:nG) + p(nG+1:2*nG) ./ (1 + exp(-(t - p(2*nG+1:3*nG)) / p(end)));
opt = optimoptions('lsqcurvefit', 'Display', 'off', 'MaxFunctionEvaluations', 4000);
p = lsqcurvefit(mdl, p0, t, Y, lb, ub, opt);
F.b = p(1:nG);  F.A = p(nG+1:2*nG);  F.t0 = p(2*nG+1:3*nG);  F.tau = p(end);
end

function y = permute_within(x, strata)
y = x;
for s = unique(strata)'
    ii = find(strata == s);
    y(ii) = x(ii(randperm(numel(ii))));
end
end

function w = boot_weights(strata)
% Draw counts for a with-replacement resample of trials within each stratum.
n = numel(strata);
[ss, ord] = sort(strata(:));
first = [1; find(diff(ss)) + 1];  sz = diff([first; n + 1]);
[~, ~, gi] = unique(ss);
pick = first(gi) + floor(rand(n, 1) .* sz(gi));   % random member of the same stratum
w = accumarray(ord(pick), 1, [n 1]);
end

function p = perm_p(obs, null)
null = null(isfinite(null));
p = (1 + sum(abs(null - mean(null)) >= abs(obs - mean(null)))) / (1 + numel(null));
end

function a = auc_fast(score, isPos)
ok = isfinite(score);  score = score(ok);  isPos = isPos(ok);
r = tiedrank(score);  nP = sum(isPos);  nN = sum(~isPos);
a = (sum(r(isPos)) - nP * (nP + 1) / 2) / (nP * nN);
end
