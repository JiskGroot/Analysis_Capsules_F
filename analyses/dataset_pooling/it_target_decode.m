%% it_target_decode.m
% "Idea 3": does IT (and V4) population activity carry the IDENTITY of the
% attended animal (crocodile vs monkey), and when, relative to V1 attention
% reaching the far end of the object?
%
% Data: pool A (comp4, comp_nat, comp_text, comp_back100, comp_half intact),
%   correct trials, per-trial 10-ms normMUA from it_trial_cache.m
%   (results/dataset_pooling/it_decode/cache/trials_<M>_<DS>.mat).
%   Sites: IT (N 769-1024 = arrays 13-16; F 513-832 = arrays 9-13, code split)
%   and V4 (N 513-768 = arrays 9-12, incl. the IT/V4 arrays 9, 10, 12; F 833-1024),
%   SNR_day >= SNR_TH (2) in at least one data set (union; a channel's data are
%   used wherever it is in the cache).
% Features: 20-ms windows in 10-ms steps (centres -90..490 ms); every channel x
%   window z-scored within recording day (label-blind; removes session offsets).
% Classifier: shrinkage LDA, refitted in every window. Covariance = total
%   covariance of the training trials, shrunk toward its mean variance
%   (GAMMA 0.5); with the total instead of the within-class covariance the
%   discriminant does not depend on the labels, so permutations only need new
%   class means (exact for gamma 0; a sensitivity check over gamma is printed).
%   Elastic net (en_decode.m) was not used: refitting it per window x fold x
%   500 permutations would take days; the LDA is the same kind of linear read-out.
% Cross-validation: 10 folds of whole LAYOUTS (a layout = data set + exact poses
%   of both animals; its fg 1 / fg 2 and both colours are always in the same fold),
%   so no tested picture was seen in training.
% Labels (+1 / -1):
%   ID    target identity: crocodile (+1) vs monkey (-1). fg 2: target = P (class
%         cls), fg 1: target = S (class 3 - cls). Main decoder.
%   FG    P attended vs S attended (P = the animal on the targeted V1 RF): a
%         location label tied to the layout design.
%   LR/UD target centroid left/right (up/down) of the distractor centroid.
%   STIM  which animal is P (cls): stimulus layout, the same in both fg -> a pure
%         visual benchmark, no attention.
%   COL   comp4 only: colour of the target silhouette (ALLMAT col 8: 1 = target
%         [.6 .6 .7] purple-grey, 2 = target [.6 .62 .47] yellow-grey).
% Identity decoders use class means balanced over STIM (mean of the two STIM cells
%   per class): identity = STIM x FG interaction, so the discriminant contains no
%   STIM ('where is the crocodile') and no FG ('P or S attended') main effect.
%   (A train-fg2 / test-fg1 decoder was tried and dropped: within one fg, identity
%   IS the stimulus layout, so it learns the stimulus code and falls below chance.)
%   The identity weight vectors are also projected orthogonal (per fold, training
%   trials) to the class-mean difference patterns of STIM, FG, target left/right and
%   up/down, and crocodile left of / above the monkey (= ID x side; stimulus codes): a site pattern that codes the layout, the attended side or position can
%   then add nothing to an identity score (otherwise it adds opposite offsets to the
%   two fg conditions of a layout).
% Identity controls:
%   fg / side    test trials of the main decoder split by fg and by target side.
%   (Train-left / test-right was dropped too: within one side, 'crocodile left of
%   the monkey' IS the identity, so it is either contaminated or projected away.)
%   ID x-pos     folds = targeted array (layout position on the screen).
%   ID x-rot     folds = quartiles of the template rotation (ALLMAT col 6).
%   ID x-col     comp4 only: train on one colour assignment, test on the other.
%   occlusion    the attended animal is always drawn on top, so the pixels
%                differ where the animals overlap. ID accuracy is split by the
%                layout's overlap (area of P n S / smaller animal, terciles), and
%                the early 40-100 ms window is tested.
% Chance: 500 permutations that flip the labels of whole layouts (keeps the
%   within-layout, within-session structure; labels stay balanced). Pointwise
%   95/99% bands; window p-values (late 200-500, early 40-100) from the same draws.
% CI: 1000 bootstraps of layouts (test predictions, no refit).
% Fixed read-outs: trained once on 300-500 ms (attention-era code) or 60-110 ms
%   (early visual / occlusion code) and applied to every window (as en_decode 'late').
% Timing: (1) significance onset = first window >= 0 ms that starts a run of 3
%   windows above the pointwise 99% permutation level; (2) half-rise t50 of the
%   accuracy (first time >= 40 ms at half the 300-500 ms level above 0.5, 3 windows),
%   layout-bootstrap CI. V1 far end: gA_<M>.mat observations (gA_attention.m,
%   group A, V1 RF on one animal, RF disc clear of the other), normalised
%   geodesic distance from the start cue dn >= 2/3 (far) vs <= 1/3 (near);
%   onset = half-rise of the pooled V1 curve + least-squares lag of the bin curve
%   (spread_compare.m method), site-bootstrap CI.
%
% Inputs (workspace, optional): MONKEYS ('NF'), SNR_TH (2), GAMMA (0.5),
%   NPERM (500), NBOOT (1000), AREAS ({'IT','V4'})
% Outputs: results/dataset_pooling/it_decode/it_decode_<M>.png/.pdf,
%   it_decode_stats_<M>.txt, it_decode_<M>.mat

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('SNR_TH', 'var'), SNR_TH = 2; end
if ~exist('GAMMA', 'var'), GAMMA = 0.5; end
if ~exist('NPERM', 'var'), NPERM = 500; end
if ~exist('NBOOT', 'var'), NBOOT = 1000; end
if ~exist('AREAS', 'var'), AREAS = {'IT', 'V4'}; end
RES = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
OUT = fullfile(RES, 'it_decode'); CDIR = fullfile(OUT, 'cache');
SETS = {'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half'};
CHR.N = struct('IT', 769:1024, 'V4', 513:768);
CHR.F = struct('IT', 513:832, 'V4', 833:1024);
FBAD_V1 = [20 24 27 30 31 32 35 37 39 40 45 46 47 48 51 52 53 54 55 56 60 61 62 63 64];
NF = 10;
GREEN = [46 184 84] / 255; PURPLE = [140 71 184] / 255;

for M = MONKEYS
    %% trials, geometry, labels
    D = struct('ds', [], 'day', [], 'fg', [], 'cls', [], 'arr', [], 'ang', [], 'col', [], 'lay', [], ...
        'cT', [], 'cD', [], 'ovl', []);
    XC = {}; CH = {}; SN = {}; layKey = []; tbin = [];
    for k = 1:numel(SETS)
        f = fullfile(CDIR, sprintf('trials_%s_%s.mat', M, SETS{k}));
        if ~isfile(f), fprintf('%s %s: no trial cache, skipped\n', M, SETS{k}); continue; end
        C = load(f); T = C.T; tbin = double(C.tbin);
        G = load(fullfile(RES, sprintf('cov_%s_%s.mat', M, SETS{k})), 'info'); TPL = G.info.TPL;
        n = height(T);
        key = [k * ones(n, 1), T.arr, round([real(T.aP) imag(T.aP) real(T.bP) imag(T.bP) real(T.aS) imag(T.aS) real(T.bS) imag(T.bS)] * 1e3), T.refl];
        [uk, ~, li] = unique(key, 'rows');
        % per layout: centroids and overlap of the two animals (screen px)
        nL = size(uk, 1); cP = zeros(nL, 1); cS = cP; ov = cP;
        for j = 1:nL
            r = find(li == j, 1);
            pc = T.cls(r); sc = 3 - pc;
            wP = T.aP(r) * TPL(pc).w + T.bP(r);
            wS = TPL(sc).w; if T.refl(r), wS = conj(wS); end; wS = T.aS(r) * wS + T.bS(r);
            ws = warning('off', 'all');
            pP = polyshape(real(wP), imag(wP)); pS = polyshape(real(wS), imag(wS));
            warning(ws);
            [x, y] = centroid(pP); cP(j) = x + 1i * y;
            [x, y] = centroid(pS); cS(j) = x + 1i * y;
            ov(j) = area(intersect(pP, pS)) / min(area(pP), area(pS));
        end
        isP = T.fg == 2;
        D.ds = [D.ds; k * ones(n, 1)]; D.day = [D.day; k * 1000 + T.day]; D.fg = [D.fg; T.fg]; D.cls = [D.cls; T.cls];
        D.arr = [D.arr; T.arr]; D.ang = [D.ang; C.AM(:, 6)];
        if k == 1, D.col = [D.col; C.AM(:, 8)]; else, D.col = [D.col; zeros(n, 1)]; end
        D.lay = [D.lay; li + size(layKey, 1)]; layKey = [layKey; uk(:, 1)]; %#ok<AGROW>
        D.cT = [D.cT; isP .* cP(li) + ~isP .* cS(li)]; D.cD = [D.cD; isP .* cS(li) + ~isP .* cP(li)];
        D.ovl = [D.ovl; ov(li)];
        XC{end + 1} = C.X; CH{end + 1} = C.chans(:); SN{end + 1} = C.SNR(:); %#ok<SAGROW>
        fprintf('%s %s: %d trials, %d layouts, %d channels in cache\n', M, SETS{k}, n, nL, numel(C.chans));
    end
    dsHave = unique(D.ds)'; nTr = numel(D.ds);
    idT = (D.fg == 2) .* D.cls + (D.fg == 1) .* (3 - D.cls);   % target class
    dX = real(D.cT - D.cD); dY = imag(D.cT - D.cD);
    L.ID = 3 - 2 * idT;                       % croc +1, monkey -1
    L.FG = 2 * (D.fg == 2) - 1;
    L.LR = sign(dX); L.UD = sign(dY);
    L.STIM = 3 - 2 * D.cls;
    L.COL = (D.col == 1) - (D.col == 2);      % comp4 only, 0 elsewhere
    nLay = max(D.lay);
    rng(7); fold = randi(NF, nLay, 1); fold = fold(D.lay);
    % position and rotation groups
    [~, ~, posG] = unique(D.arr);          % same targeted array = same screen position in every set
    angQ = discretize(D.ang, [-inf prctile(D.ang, [25 50 75]) inf]);
    % layout overlap terciles (over layouts)
    ovL = accumarray(D.lay, D.ovl, [nLay 1], @mean);
    ovT = discretize(ovL, [-inf prctile(ovL, [100/3 200/3]) inf]); ovT = ovT(D.lay);
    rng(11); FLIP = 2 * (rand(nLay, NPERM) > 0.5) - 1;   % layout-level label flips

    % design summary
    S = struct();
    S.nTr = nTr; S.nLay = nLay; S.dsN = accumarray(D.ds, 1)';
    S.corr_ID_FG = corr(L.ID, L.FG); S.corr_ID_LR = corr(L.ID, L.LR); S.corr_ID_UD = corr(L.ID, L.UD);
    S.corr_ID_STIM = corr(L.ID, L.STIM); S.corr_ID_x = corr(L.ID, real(D.cT)); S.corr_ID_y = corr(L.ID, imag(D.cT));
    S.ovl = prctile(ovL, [0 33.3 50 66.7 100]);

    %% V1 far / near onset (gA observations)
    V = load(fullfile(RES, 'gA', sprintf('gA_%s.mat', M)), 'O', 'TC', 'tbin');
    tv = double(V.tbin); ok = all(isfinite(V.TC), 2) & isfinite(V.O.dn);
    if M == 'F', ok = ok & ~ismember(V.O.ch, FBAD_V1); end
    TCv = V.TC(ok, :) - mean(V.TC(ok, tv < 0), 2); TCv = movmean(TCv, 5, 2);
    dn = V.O.dn(ok); [uch, ~, si] = unique(V.O.ch(ok)); nS = numel(uch);
    lateV = tv >= 300 & tv <= 500;
    SMA = site_mean(TCv, si, nS); SMF = site_mean(TCv(dn >= 2/3, :), si(dn >= 2/3), nS); SMN = site_mean(TCv(dn <= 1/3, :), si(dn <= 1/3), nS);
    ref = mean(SMA, 1, 'omitnan'); t50ref = onset_of(ref, tv, lateV);
    V1.far = t50ref + lag_fit(mean(SMF, 1, 'omitnan'), ref, tv);
    V1.near = t50ref + lag_fit(mean(SMN, 1, 'omitnan'), ref, tv);
    V1.all = t50ref;
    V1.farB = nan(NBOOT, 1); V1.nearB = V1.farB; V1.allB = V1.farB;
    rng(3);
    for b = 1:NBOOT
        p = randi(nS, nS, 1); rB = mean(SMA(p, :), 1, 'omitnan'); t0 = onset_of(rB, tv, lateV);
        V1.allB(b) = t0;
        V1.farB(b) = t0 + lag_fit(mean(SMF(p, :), 1, 'omitnan'), rB, tv);
        V1.nearB(b) = t0 + lag_fit(mean(SMN(p, :), 1, 'omitnan'), rB, tv);
    end
    V1.curveFar = mean(SMF, 1, 'omitnan'); V1.curveNear = mean(SMN, 1, 'omitnan'); V1.tv = tv;
    V1.nFar = sum(any(isfinite(SMF), 2)); V1.nNear = sum(any(isfinite(SMN), 2));
    fprintf('%s V1: near %.0f ms, far %.0f ms (half-rise + lag), all %.0f ms\n', M, V1.near, V1.far, V1.all);

    %% decoders per area
    RESA = struct();
    for ai = 1:numel(AREAS)
        aName = AREAS{ai};
        chU = [];
        for q = 1:numel(XC), chU = union(chU, CH{q}(SN{q} >= SNR_TH & ismember(CH{q}, CHR.(M).(aName)))); end
        p = numel(chU); nB = numel(tbin); nW = nB - 1;
        tw = tbin(1:nW) + 5;
        X = zeros(nTr, p, nW, 'single');
        for q = 1:numel(XC)
            rows = find(D.ds == dsHave(q));
            [has, loc] = ismember(chU, CH{q});
            Xq = XC{q}(loc(has), :, :);                               % ch x trials x bins
            Xq = (Xq(:, :, 1:nW) + Xq(:, :, 2:nB)) / 2;               % 20-ms windows
            Xq = permute(Xq, [2 1 3]);                                % trials x ch x win
            % z-score within day
            dq = D.day(rows);
            for d = unique(dq)'
                r = dq == d;
                mu = mean(Xq(r, :, :), 1); sd = std(Xq(r, :, :), 0, 1); sd(sd == 0) = 1;
                Xq(r, :, :) = (Xq(r, :, :) - mu) ./ sd;
            end
            X(rows, has, :) = Xq;
        end
        fprintf('\n%s %s: %d sites, %d trials, %d layouts\n', M, aName, p, nTr, nLay);
        all1 = true(nTr, 1); isC4 = D.ds == 1 & D.col > 0;
        R = struct();
        % identity decoders: class means balanced over 'which animal is P' (STIM), so the
        % discriminant is the STIM x attended-object interaction; STIM and FG main effects cancel
        % nuisance codes the identity read-out is made orthogonal to: which animal is P, P/S attended,
        % target left/right and up/down, crocodile left of / above the monkey (stimulus layout codes)
        NUI = [L.STIM L.FG L.LR L.UD L.ID .* L.LR L.ID .* L.UD];
        bID = struct('bal', L.STIM, 'orth', NUI); bIDx = struct('bal', L.STIM, 'orth', NUI, 'both', true);   % cross-condition (both ways)
        R.ID     = run_dec(X, L.ID, fold, all1, all1, FLIP, D.lay, GAMMA, NBOOT, bID);
        R.ID_xpos = run_dec(X, L.ID, posG, all1, all1, FLIP, D.lay, GAMMA, NBOOT, bID);
        R.ID_xrot = run_dec(X, L.ID, angQ, all1, all1, FLIP, D.lay, GAMMA, NBOOT, bID);
        R.ID_lowov = run_dec(X, L.ID, fold, ovT == 1, ovT == 1, FLIP, D.lay, GAMMA, NBOOT, bID);   % trained + tested on low-overlap layouts only
        R.ID_late = run_dec(X, L.ID, fold, all1, all1, FLIP, D.lay, GAMMA, NBOOT, struct('bal', L.STIM, 'orth', NUI, 'trainWin', tw >= 300 & tw <= 500));
        R.ID_early = run_dec(X, L.ID, fold, all1, all1, FLIP, D.lay, GAMMA, NBOOT, struct('bal', L.STIM, 'orth', NUI, 'trainWin', tw >= 60 & tw <= 110));
        R.FG     = run_dec(X, L.FG, fold, all1, all1, FLIP, D.lay, GAMMA, NBOOT);
        R.LR     = run_dec(X, L.LR, fold, L.LR ~= 0, L.LR ~= 0, FLIP, D.lay, GAMMA, NBOOT);
        R.UD     = run_dec(X, L.UD, fold, L.UD ~= 0, L.UD ~= 0, FLIP, D.lay, GAMMA, NBOOT);
        R.STIM   = run_dec(X, L.STIM, fold, all1, all1, FLIP, D.lay, GAMMA, NBOOT);
        if any(isC4)
            R.COL    = run_dec(X, L.COL, fold, isC4, isC4, FLIP, D.lay, GAMMA, NBOOT);
            R.ID_c4  = run_dec(X, L.ID, fold, isC4, isC4, FLIP, D.lay, GAMMA, NBOOT, bID);
            R.ID_xcol = run_dec(X, L.ID, fold, isC4 & L.COL > 0, isC4 & L.COL < 0, FLIP, D.lay, GAMMA, NBOOT, bIDx);
        end
        % test-trial splits of the main identity decoder (same predictions)
        for t3 = 1:3
            R.(sprintf('ID_ovl%d', t3)) = sub_acc(R.ID, ovT == t3, D.lay, NBOOT);
        end
        R.ID_fg2 = sub_acc(R.ID, D.fg == 2, D.lay, NBOOT); R.ID_fg1 = sub_acc(R.ID, D.fg == 1, D.lay, NBOOT);
        R.ID_left = sub_acc(R.ID, L.LR > 0, D.lay, NBOOT); R.ID_right = sub_acc(R.ID, L.LR < 0, D.lay, NBOOT);
        % gamma sensitivity (late window mean of the window accuracies)
        late = tw >= 200 & tw <= 500;
        gs = [0.05 0.2 0.5 0.8 0.99]; R.gammaSens = [gs; nan(1, numel(gs))];
        for g = 1:numel(gs)
            r = run_dec(X(:, :, late), L.ID, fold, all1, all1, FLIP(:, 1:2), D.lay, gs(g), 2, bID);
            R.gammaSens(2, g) = mean(r.acc);
        end
        % timing
        nm = fieldnames(R);
        for q = 1:numel(nm)
            if ~isstruct(R.(nm{q})) || ~isfield(R.(nm{q}), 'acc'), continue; end
            R.(nm{q}) = add_timing(R.(nm{q}), tw);
        end
        R.p = p; R.tw = tw; R.chans = chU;
        RESA.(aName) = R;
        fprintf('  ID late %.3f, early %.3f, sig onset %g ms, t50 %.0f [%.0f %.0f]\n', R.ID.late, R.ID.early, R.ID.onSig, R.ID.t50, R.ID.t50CI);
    end
    save(fullfile(OUT, sprintf('it_decode_%s.mat', M)), 'RESA', 'V1', 'S', 'D', 'L', 'SETS', 'SNR_TH', 'GAMMA', 'NPERM', 'NBOOT', '-v7.3');

    %% stats text
    fid = fopen(fullfile(OUT, sprintf('it_decode_stats_%s.txt', M)), 'w');
    pr = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
    pr('it_target_decode, monkey %s, pool A (%s). %d correct trials, %d layouts (trials per set %s).\n', M, strjoin(SETS(dsHave), ', '), nTr, nLay, mat2str(S.dsN));
    pr('Shrinkage LDA (gamma %.2f), 20-ms windows, 10-fold leave-layout-out CV; chance from %d layout-level label flips; CI = %d layout bootstraps.\n', GAMMA, NPERM, NBOOT);
    pr('Design correlations of target identity (croc +1) with: FG %+.3f, target left/right %+.3f, up/down %+.3f, P class %+.3f, target x %+.3f, y %+.3f.\n', ...
        S.corr_ID_FG, S.corr_ID_LR, S.corr_ID_UD, S.corr_ID_STIM, S.corr_ID_x, S.corr_ID_y);
    pr('Layout overlap (P n S / smaller animal), percentiles 0/33/50/67/100: %s\n', mat2str(S.ovl, 2));
    pr('V1 (gA, %d near / %d far sites): onset all %.0f [%.0f %.0f], near (dn<=1/3) %.0f [%.0f %.0f], far (dn>=2/3) %.0f [%.0f %.0f] ms\n', ...
        V1.nNear, V1.nFar, V1.all, prctile(V1.allB, [2.5 97.5]), V1.near, prctile(V1.nearB, [2.5 97.5]), V1.far, prctile(V1.farB, [2.5 97.5]));
    DEC = {'ID', 'target identity (leave-layout-out)'; 'ID_late', 'identity, read-out trained 300-500 ms'; 'ID_early', 'identity, read-out trained 60-110 ms';
        'ID_fg2', 'identity, test trials fg 2 (P attended)'; 'ID_fg1', 'identity, test trials fg 1 (S attended)';
        'ID_left', 'identity, test trials target left'; 'ID_right', 'identity, test trials target right';
        'ID_xpos', 'identity, leave-position-out'; 'ID_xrot', 'identity, leave-rotation-quartile-out'; 'ID_ovl1', 'identity, low-overlap layouts';
        'ID_ovl2', 'identity, mid-overlap layouts'; 'ID_ovl3', 'identity, high-overlap layouts'; 'ID_lowov', 'identity, trained+tested low-overlap only'; 'ID_c4', 'identity, comp4 only';
        'ID_xcol', 'identity comp4, train colour 1 <-> test colour 2'; 'COL', 'target colour (comp4)'; 'FG', 'P vs S attended';
        'LR', 'target left/right of distractor'; 'UD', 'target above/below distractor'; 'STIM', 'which animal is P (stimulus, no attention)'};
    for ai = 1:numel(AREAS)
        R = RESA.(AREAS{ai});
        pr('\n== %s, %d sites (SNR >= %g in >= 1 set)\n', AREAS{ai}, R.p, SNR_TH);
        pr('%-48s %-26s %-26s %-10s %-20s\n', 'decoder', '200-500 ms acc [CI] p', '40-100 ms acc [CI] p', 'sig onset', 't50 [CI]');
        for q = 1:size(DEC, 1)
            if ~isfield(R, DEC{q, 1}), continue; end
            r = R.(DEC{q, 1});
            pr('%-48s %.3f [%.3f %.3f] p %-6.3g %.3f [%.3f %.3f] p %-6.3g %-10s %4.0f [%4.0f %4.0f]\n', DEC{q, 2}, r.late, r.lateCI, r.lateP, ...
                r.early, r.earlyCI, r.earlyP, num2str(r.onSig), r.t50, r.t50CI);
        end
        dif = R.ID.t50B - V1.farB(randi(NBOOT, numel(R.ID.t50B), 1));
        pr('identity t50 - V1 far-end onset: %+.0f ms [%+.0f %+.0f] (independent layout / site bootstraps)\n', R.ID.t50 - V1.far, prctile(dif, [2.5 97.5]));
        dif = R.ID_late.t50B - V1.farB(randi(NBOOT, numel(R.ID_late.t50B), 1));
        pr('identity (300-500 read-out) t50 - V1 far-end onset: %+.0f ms [%+.0f %+.0f]\n', R.ID_late.t50 - V1.far, prctile(dif, [2.5 97.5]));
        dif = R.ID_lowov.t50B - V1.farB(randi(NBOOT, numel(R.ID_lowov.t50B), 1));
        pr('identity (low-overlap only) t50 - V1 far-end onset: %+.0f ms [%+.0f %+.0f]\n', R.ID_lowov.t50 - V1.far, prctile(dif, [2.5 97.5]));
        dif = R.ID_late.t50B - R.FG.t50B;
        pr('identity (300-500 read-out) t50 - FG t50: %+.0f ms [%+.0f %+.0f]\n', R.ID_late.t50 - R.FG.t50, prctile(dif, [2.5 97.5]));
        dif = R.ID.t50B - R.FG.t50B;
        pr('identity t50 - FG (P vs S attended) t50: %+.0f ms [%+.0f %+.0f] (same layout draws)\n', R.ID.t50 - R.FG.t50, prctile(dif, [2.5 97.5]));
        dif = R.ID.t50B - R.STIM.t50B;
        pr('identity t50 - STIM t50: %+.0f ms [%+.0f %+.0f]\n', R.ID.t50 - R.STIM.t50, prctile(dif, [2.5 97.5]));
        pr('gamma sensitivity, late-window identity accuracy: %s -> %s\n', mat2str(R.gammaSens(1, :)), mat2str(R.gammaSens(2, :), 3));
    end
    fclose(fid);

    %% figure
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 32 30], 'Visible', 'off', ...
        'DefaultAxesFontName', 'Arial', 'DefaultAxesFontSize', 7, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
    GR = [0.45 0.45 0.45];
    for ai = 1:numel(AREAS)
        R = RESA.(AREAS{ai}); tw = R.tw;
        % (1) identity + chance band + V1 onsets
        ax = nax(ai, 1, 1); hold(ax, 'on');
        band(ax, tw, R.ID.perm95, [0.85 0.85 0.85]);
        shade(ax, tw, R.ID, GREEN, 'target identity');
        h1 = [plot(ax, tw, R.ID.acc, 'Color', GREEN, 'LineWidth', 1.5), plot(ax, tw, movmean(R.ID_late.acc, 3), 'Color', [0.05 0.35 0.15], 'LineWidth', 1), ...
            plot(ax, tw, movmean(R.ID_early.acc, 3), '--', 'Color', [0.55 0.55 0.55], 'LineWidth', 1)];
        legend(h1, {'refit per window', 'read-out trained 300-500 ms', 'read-out trained 60-110 ms'}, 'Location', 'southoutside', 'Box', 'off', 'FontSize', 6, 'AutoUpdate', 'off');
        mark_v1(ax, V1);
        if isfinite(R.ID.onSig), plot(ax, R.ID.onSig, 0.26, '^', 'MarkerFaceColor', GREEN, 'MarkerEdgeColor', 'none', 'MarkerSize', 5); end
        fmt(ax, sprintf('%s (%d sites): target identity', AREAS{ai}, R.p), ai == numel(AREAS));
        % (2) identity generalisation controls
        ax = nax(ai, 2, 1); hold(ax, 'on');
        band(ax, tw, R.ID.perm95, [0.88 0.88 0.88]);
        cc = [GREEN; 0.10 0.40 0.20; 0.45 0.85 0.55; 0.30 0.30 0.70; 0.60 0.55 0.85; 0.25 0.60 0.60; 0.60 0.60 0.20];
        nmC = {'ID', 'ID_fg2', 'ID_fg1', 'ID_left', 'ID_right', 'ID_xpos', 'ID_xrot'};
        lbC = {'all test trials', 'test: P attended (fg 2)', 'test: S attended (fg 1)', 'test: target left', 'test: target right', 'leave position out', 'leave rotation out'};
        h = gobjects(0);
        for q = 1:numel(nmC), h(q) = plot(ax, tw, movmean(R.(nmC{q}).acc, 3), 'Color', cc(q, :), 'LineWidth', 1 + 0.5 * (q == 1)); end
        legend(h, lbC, 'Location', 'southoutside', 'Box', 'off', 'FontSize', 6, 'AutoUpdate', 'off');
        mark_v1(ax, V1); fmt(ax, 'identity: generalisation', ai == numel(AREAS));
        % (3) location / stimulus decoders
        ax = nax(ai, 3, 1); hold(ax, 'on');
        band(ax, tw, R.FG.perm95, [0.88 0.88 0.88]);
        nmC = {'ID', 'FG', 'LR', 'UD', 'STIM'}; lbC = {'target identity', 'P vs S attended', 'target left/right', 'target up/down', 'which animal is P (stimulus)'};
        cc = [GREEN; PURPLE; 0.35 0.35 0.75; 0.55 0.45 0.80; GR];
        h = gobjects(0);
        for q = 1:numel(nmC), h(q) = plot(ax, tw, movmean(R.(nmC{q}).acc, 3), 'Color', cc(q, :), 'LineWidth', 1 + 0.5 * (q == 1)); end
        legend(h, lbC, 'Location', 'southoutside', 'Box', 'off', 'FontSize', 6, 'AutoUpdate', 'off');
        mark_v1(ax, V1); fmt(ax, 'location and stimulus decoders', ai == numel(AREAS));
        % (4) occlusion + colour
        ax = nax(ai, 4, 1); hold(ax, 'on');
        band(ax, tw, R.ID.perm95, [0.88 0.88 0.88]);
        cc = [0.65 0.90 0.70; 0.30 0.70 0.40; 0.05 0.35 0.15];
        h = gobjects(0); lbC = {};
        for t3 = 1:3, h(end + 1) = plot(ax, tw, movmean(R.(sprintf('ID_ovl%d', t3)).acc, 3), 'Color', cc(t3, :), 'LineWidth', 1); %#ok<SAGROW>
            lbC{end + 1} = sprintf('identity, overlap tercile %d (test split)', t3); end %#ok<SAGROW>
        h(end + 1) = plot(ax, tw, movmean(R.ID_lowov.acc, 3), ':', 'Color', [0 0 0], 'LineWidth', 1.5); lbC{end + 1} = 'identity, trained + tested on tercile 1 only';
        if isfield(R, 'COL')
            h(end + 1) = plot(ax, tw, movmean(R.COL.acc, 3), 'Color', [0.80 0.65 0.10], 'LineWidth', 1); lbC{end + 1} = 'target colour (comp4)';
            h(end + 1) = plot(ax, tw, movmean(R.ID_xcol.acc, 3), '--', 'Color', [0.20 0.55 0.30], 'LineWidth', 1); lbC{end + 1} = 'identity, train/test across colour (comp4)';
        end
        legend(h, lbC, 'Location', 'southoutside', 'Box', 'off', 'FontSize', 6, 'AutoUpdate', 'off');
        xline(ax, [40 100], ':', 'Color', [0.6 0.6 0.6]);
        fmt(ax, 'occlusion and colour', ai == numel(AREAS));
    end
    % bottom row: timing comparison, each curve scaled to its 300-500 ms level
    ax = nax(3, 1, 2); hold(ax, 'on');
    sc = @(c, t) (c - 0) ./ mean(c(t >= 300 & t <= 500));
    plot(ax, V1.tv, sc(V1.curveNear, V1.tv), 'Color', [0.65 0.65 0.65], 'LineWidth', 1);
    plot(ax, V1.tv, sc(V1.curveFar, V1.tv), 'k', 'LineWidth', 1.5);
    hh = gobjects(0); lb = {'V1 near start cue (dn <= 1/3)', 'V1 far end (dn >= 2/3)'};
    ls = {'-', '--'};
    for ai = 1:numel(AREAS)
        R = RESA.(AREAS{ai});
        if R.ID_late.lateP < 0.05
            plot(ax, R.tw, sc(movmean(R.ID_late.acc - 0.5, 3), R.tw), ls{ai}, 'Color', GREEN, 'LineWidth', 1.5);
            lb = [lb {sprintf('%s identity, 300-500 read-out', AREAS{ai})}]; %#ok<AGROW>
        end
        plot(ax, R.tw, sc(movmean(R.FG.acc - 0.5, 3), R.tw), ls{ai}, 'Color', PURPLE, 'LineWidth', 1);
        lb = [lb {sprintf('%s P vs S attended', AREAS{ai})}]; %#ok<AGROW>
    end
    legend(ax, lb, 'Location', 'east', 'Box', 'off', 'FontSize', 6, 'AutoUpdate', 'off');
    yline(ax, [0 0.5 1], ':', 'Color', [0.7 0.7 0.7]); xline(ax, 0, ':');
    set(ax, 'XLim', [-100 500], 'YLim', [-0.4 1.5]); xlabel(ax, 'Time (ms)'); ylabel(ax, 'scaled to 300-500 ms');
    title(ax, 'timing: V1 attention near vs far, IT/V4 decoders (each scaled)', 'FontWeight', 'normal');
    ax = nax(3, 3, 2); hold(ax, 'on'); axis(ax, 'off');
    txt = {sprintf('V1 onset (half-rise + lag): near %.0f [%.0f %.0f], far %.0f [%.0f %.0f] ms', V1.near, prctile(V1.nearB, [2.5 97.5]), V1.far, prctile(V1.farB, [2.5 97.5]))};
    for ai = 1:numel(AREAS)
        R = RESA.(AREAS{ai});
        txt{end + 1} = sprintf('%s identity: late %.3f [%.3f %.3f], 40-100 ms %.3f (p %.2g), sig. onset %s ms, t50 %.0f [%.0f %.0f]', AREAS{ai}, ...
            R.ID.late, R.ID.lateCI, R.ID.early, R.ID.earlyP, num2str(R.ID.onSig), R.ID.t50, R.ID.t50CI); %#ok<SAGROW>
        txt{end + 1} = sprintf('     300-500 read-out: late %.3f, 40-100 ms %.3f (p %.2g), t50 %.0f [%.0f %.0f]', R.ID_late.late, R.ID_late.early, R.ID_late.earlyP, R.ID_late.t50, R.ID_late.t50CI); %#ok<SAGROW>
        txt{end + 1} = sprintf('     test P attended %.3f / S attended %.3f; leave-position-out %.3f; P vs S attended %.3f, t50 %.0f', ...
            R.ID_fg2.late, R.ID_fg1.late, R.ID_xpos.late, R.FG.late, R.FG.t50); %#ok<SAGROW>
        txt{end + 1} = sprintf('     low-overlap only: late %.3f (p %.2g), t50 %.0f [%.0f %.0f]; test target left %.3f / right %.3f', ...
            R.ID_lowov.late, R.ID_lowov.lateP, R.ID_lowov.t50, R.ID_lowov.t50CI, R.ID_left.late, R.ID_right.late); %#ok<SAGROW>
    end
    text(ax, 0, 1, txt, 'VerticalAlignment', 'top', 'FontSize', 7, 'Interpreter', 'none');
    annotation(fig, 'textbox', [0 0.965 1 0.03], 'String', sprintf('Monkey %s, pool A: decoding the attended animal (crocodile vs monkey) from single trials', M), 'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 9, 'FontName', 'Arial');
    exportgraphics(fig, fullfile(OUT, sprintf('it_decode_%s.png', M)), 'Resolution', 250);
    exportgraphics(fig, fullfile(OUT, sprintf('it_decode_%s.pdf', M)), 'ContentType', 'vector');
    close(fig);
end

%% ---------- functions ----------
function ax = nax(row, col, span)
% fixed axes grid: 4 columns, 3 rows; legends go below an axis without shrinking it
W = 0.185; G = 0.06; L0 = 0.05; H = 0.20; Y = [0.725 0.40 0.06];
ax = axes('Position', [L0 + (col - 1) * (W + G), Y(row), span * W + (span - 1) * G, H], 'PositionConstraint', 'innerposition');
end

function r = run_dec(X, y, fold, trSel, teSel, FLIP, lay, gamma, nboot, o)
% Shrinkage LDA per window. Train on trSel & fold ~= f, test on teSel & fold == f.
% o.both     also run with trSel / teSel swapped (cross-condition both ways)
% o.bal      nuisance label: class means are averages of the class means within each
%            level of o.bal (removes the o.bal main effect from the discriminant)
% o.trainWin logical over windows: train once on the mean of these windows, test the
%            same read-out in every window (fixed read-out over time)
if nargin < 10, o = struct(); end
if ~isfield(o, 'both'), o.both = false; end
if ~isfield(o, 'bal'), o.bal = []; end
if ~isfield(o, 'trainWin'), o.trainWin = []; end
if ~isfield(o, 'orth'), o.orth = []; end
nTr = size(X, 1); nW = size(X, 3); P = size(FLIP, 2);
corrT = nan(nTr, nW); cntP = zeros(nW, P); nTest = 0; tested = false(nTr, 1);
sets = {trSel, teSel}; if o.both, sets(2, :) = {teSel, trSel}; end
fl = FLIP(lay, :);                          % trial x perm
for s = 1:size(sets, 1)
    tr0 = sets{s, 1} & y ~= 0; te0 = sets{s, 2} & y ~= 0;
    for f = unique(fold(te0))'
        tr = find(tr0 & fold ~= f); te = find(te0 & fold == f);
        if numel(tr) < 20 || isempty(te) || numel(unique(y(tr))) < 2, continue; end
        ytr = y(tr); Yp = [ytr, double(ytr) .* fl(tr, :)];      % real + permuted labels
        [Wp, Wn] = class_weights(Yp, o.bal, tr);
        yte = [y(te), double(y(te)) .* fl(te, :)];
        if isempty(o.trainWin)
            for w = 1:nW
                [Wd, b, mu] = lda_fit(double(X(tr, :, w)), Wp, Wn, gamma, nui_dirs(o.orth, tr));
                c = sign((double(X(te, :, w)) - mu) * Wd + b) == yte;
                corrT(te, w) = c(:, 1); cntP(w, :) = cntP(w, :) + sum(c(:, 2:end), 1);
            end
        else
            [Wd, b, mu] = lda_fit(double(mean(X(tr, :, o.trainWin), 3)), Wp, Wn, gamma, nui_dirs(o.orth, tr));
            for w = 1:nW
                c = sign((double(X(te, :, w)) - mu) * Wd + b) == yte;
                corrT(te, w) = c(:, 1); cntP(w, :) = cntP(w, :) + sum(c(:, 2:end), 1);
            end
        end
        tested(te) = true; nTest = nTest + numel(te);
    end
end
r.tested = tested; r.corr = corrT(tested, :); r.lay = lay(tested);
r.acc = mean(r.corr, 1, 'omitnan');
r.accP = (cntP / nTest)';                     % P x nW
r.perm95 = prctile(r.accP, 95, 1); r.perm99 = prctile(r.accP, 99, 1);
r = boot_acc(r, nboot);
end

function [Wp, Wn] = class_weights(Yp, bal, tr)
if isempty(bal)
    Wp = (Yp > 0) ./ sum(Yp > 0, 1); Wn = (Yp < 0) ./ sum(Yp < 0, 1); return
end
bt = bal(tr); lv = unique(bt); Wp = zeros(size(Yp)); Wn = Wp;
for k = 1:numel(lv)
    m = bt == lv(k);
    Ps = (Yp > 0) & m; Ns = (Yp < 0) & m;
    Wp = Wp + Ps ./ max(sum(Ps, 1), 1); Wn = Wn + Ns ./ max(sum(Ns, 1), 1);
end
Wp = Wp ./ sum(Wp, 1); Wn = Wn ./ sum(Wn, 1);
end

function [Wd, b, mu] = lda_fit(A, Wp, Wn, gamma, Z)
% total-covariance shrinkage LDA for every label column at once.
% Z (optional, trials x k): nuisance labels; the weight vectors are projected
% orthogonal to each nuisance's class-mean difference pattern (training trials), so
% those codes add nothing to the score.
if nargin < 5, Z = []; end
mu = mean(A, 1); A = A - mu;
C = (A' * A) / (size(A, 1) - 1); pdim = size(C, 1);
C = (1 - gamma) * C + gamma * trace(C) / pdim * eye(pdim);
Mp = A' * Wp; Mn = A' * Wn;
Wd = C \ (Mp - Mn);
if ~isempty(Z)
    D = zeros(pdim, size(Z, 2));
    for k = 1:size(Z, 2)
        zp = Z(:, k) > 0; zn = Z(:, k) < 0;
        if any(zp) && any(zn), D(:, k) = mean(A(zp, :), 1)' - mean(A(zn, :), 1)'; end
    end
    Q = orth(D); Wd = Wd - Q * (Q' * Wd);
end
b = -sum(Wd .* (Mp + Mn), 1) / 2;
end

function Z = nui_dirs(orthLab, tr)
if isempty(orthLab), Z = []; else, Z = orthLab(tr, :); end
end

function s = sub_acc(r, sel, lay, nboot)
% accuracy of a decoder on a subset of its tested trials (same predictions)
t = find(r.tested); keep = sel(t);
s.tested = false(size(r.tested)); s.tested(t(keep)) = true;
s.corr = r.corr(keep, :); s.lay = lay(s.tested);
s.acc = mean(s.corr, 1, 'omitnan');
s.accP = r.accP; s.perm95 = r.perm95; s.perm99 = r.perm99;   % (null of the full set; subsets use their bootstrap CI)
s = boot_acc(s, nboot);
end

function r = boot_acc(r, nboot)
[ul, ~, li] = unique(r.lay); nL = numel(ul); nW = size(r.corr, 2);
Cs = zeros(nL, nW); for w = 1:nW, Cs(:, w) = accumarray(li, r.corr(:, w), [nL 1]); end
Ns = accumarray(li, 1, [nL 1]);
rng(5); r.accB = zeros(nboot, nW);
for b = 1:nboot
    cnt = accumarray(randi(nL, nL, 1), 1, [nL 1]);
    r.accB(b, :) = (cnt' * Cs) / (cnt' * Ns);
end
r.CI = prctile(r.accB, [2.5 97.5], 1);
end

function r = add_timing(r, tw)
late = tw >= 200 & tw <= 500; early = tw >= 40 & tw <= 100;
r.late = mean(r.acc(late)); r.early = mean(r.acc(early));
r.lateCI = prctile(mean(r.accB(:, late), 2), [2.5 97.5]); r.earlyCI = prctile(mean(r.accB(:, early), 2), [2.5 97.5]);
r.lateP = (1 + sum(mean(r.accP(:, late), 2) >= r.late)) / (1 + size(r.accP, 1));
r.earlyP = (1 + sum(mean(r.accP(:, early), 2) >= r.early)) / (1 + size(r.accP, 1));
above = r.acc > r.perm99 & tw >= 0;
run3 = above & [above(2:end) false] & [above(3:end) false false];
i = find(run3, 1); if isempty(i), r.onSig = NaN; else, r.onSig = tw(i); end
lt = tw >= 300 & tw <= 500;
r.t50 = onset_of(movmean(r.acc - 0.5, 3), tw, lt);
r.t50B = nan(size(r.accB, 1), 1);
for b = 1:size(r.accB, 1), r.t50B(b) = onset_of(movmean(r.accB(b, :) - 0.5, 3), tw, lt); end
r.t50CI = prctile(r.t50B, [2.5 97.5]);
end

function band(ax, tw, hi, col)
fill(ax, [tw fliplr(tw)], [hi fliplr(1 - hi)], col, 'EdgeColor', 'none');
end

function shade(ax, tw, r, col, ~)
fill(ax, [tw fliplr(tw)], [r.CI(1, :) fliplr(r.CI(2, :))], col, 'FaceAlpha', 0.25, 'EdgeColor', 'none');
plot(ax, tw, r.acc, 'Color', col, 'LineWidth', 1.5);
end

function mark_v1(ax, V1)
if ~isfinite(V1.near) || ~isfinite(V1.far), return; end
xline(ax, V1.near, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8);
xline(ax, V1.far, '-', 'Color', [0 0 0], 'LineWidth', 0.8);
yl = [0.25 0.85];
text(ax, V1.far, yl(2), ' V1 far', 'FontSize', 6, 'VerticalAlignment', 'top');
text(ax, V1.near, yl(2) - 0.02, 'V1 near ', 'FontSize', 6, 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', 'Color', [0.5 0.5 0.5]);
end

function fmt(ax, ttl, xl)
yline(ax, 0.5, 'Color', [0.78 0.78 0.78]); xline(ax, 0, ':');
set(ax, 'XLim', [-100 500], 'YLim', [0.25 0.85]);
ylabel(ax, 'accuracy'); if xl, xlabel(ax, 'Time (ms)'); end
title(ax, ttl, 'FontWeight', 'normal');
end

function sm = site_mean(X, si, nS)
cnt = accumarray(si, 1, [nS 1]);
sm = zeros(nS, size(X, 2));
for t = 1:size(X, 2), sm(:, t) = accumarray(si, X(:, t), [nS 1]); end
sm = sm ./ cnt; sm(cnt == 0, :) = NaN;
end

function t0 = onset_of(c, tb, late)
lv = mean(c(late)); t0 = NaN;
if ~(lv > 0), return; end
above = c >= lv / 2 & tb >= 40;
run3 = above & [above(2:end) false] & [above(3:end) false false];
i = find(run3, 1);
if ~isempty(i), t0 = tb(i); end
end

function lag = lag_fit(c, F, tb)
w = tb >= 0 & tb <= 500; best = inf; lag = NaN; F = F(:)'; c = c(:)';
for L = -200:2:200
    Fs = interp1(tb, F, tb - L, 'linear', NaN);
    Fs(tb - L < tb(1)) = 0; Fs(tb - L > tb(end)) = F(end);
    x = Fs(w); y = c(w); A = (x * y') / (x * x');
    if ~(A > 0), continue; end
    e = sum((y - A * x) .^ 2);
    if e < best, best = e; lag = L; end
end
end
