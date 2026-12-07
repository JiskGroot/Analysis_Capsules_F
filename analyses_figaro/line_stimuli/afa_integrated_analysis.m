%% afa_integrated_analysis.m
% Object-based attention, attentional field and receptive-field gain in IT
% (lines dataset; the 141 direction-tuned IT units of afa_pub_figure.m, F 37 / N 104;
% THINGS RF for 100). Integrated single-unit and population analysis.
%
% Measures (per unit and layout; late window 300-500 ms; z-scored to spontaneous activity;
% the two colour assignments averaged; arm 1 = t_fig of the layout's reference stimulus)
%   d     = R(arm 1 is target) - R(arm 2 is target): target-swap effect. The images differ
%           only at the junction (which arm is on top), so stimulus drive cancels.
%   r1,r2 = attention-related responses: late response minus the unit's own linear
%           prediction from its 40-100 ms response (before the target effect starts).
%   s_r   = (r1 + r2) / 2: attention-related response shared by both target assignments.
%
% Hypotheses and how each is measured
%   ORI   object-based T-D orientation: d = a cos(theta) + b sin(theta)  (theta = direction
%         from distractor end to target end), the same at every location
%   RF    RF gain: d = g (W_target - W_distractor), W = RF-weighted arm length (Gaussian at
%         the THINGS centre, sigma = THINGS size; independent mapping data)
%   FIELD attentional field (ramp): attention-related response rises with position along
%         an axis whichever arm is the target, i.e. s_r = c + k . (layout centre)
%
% Single units: cross-validated R2 (10 folds over unique layouts, repeats kept together),
%   unique variance of ORI (full - RF) and RF (full - ORI); per-unit permutation tests
%   (500 permutations over unique layouts). Ramp tested on s_r (centred CV R2 gain over an
%   intercept, permutation of layout positions).
% Population: step-or-ramp plot, RF gain curve, variance partitioning, population pattern
%   similarity between layouts as a function of T-D direction and location (Mantel-type
%   permutation), and time courses (50 ms windows; preferred direction estimated on the
%   other half of the layouts).
% Controls: pre-attention window, junction (depth-order) term, RF size 2 and 4 deg, per
%   monkey, stimulus direction sampling.
% Output: <resultsDir>/attentional_field/pub/integrated/integrated.mat, integrated_stats.txt

nFold = 10;  nPerm = 500;  nPermPop = 5000;  nBoot = 10000;  nG = 4;
winVis = [40 100];  tW = -100:20:500;  hw = 25;
PPD = [22.85 25.86];  mkS = 'FN';
cfg0 = config();
outDir = fullfile(cfg0.resultsDir, 'attentional_field', 'pub', 'integrated');
if ~exist(outDir, 'dir'), mkdir(outDir); end
D = load(fullfile(cfg0.resultsDir, 'attentional_field', 'pub', 'object_vs_field', 'object_vs_field.mat'), 'U', 'GEO', 'folds', 'hasRF', 'mk');
U = D.U;  GEO = D.GEO;  folds = D.folds;  hasRF = D.hasRF;  mk = D.mk;  nU = numel(U);
rng(11, 'twister');

%% Time-resolved target-swap effect (10 ms bins -> 50 ms windows)
Dt = cell(nU, 1);
for m = 1:2
    if m == 1, cfg = config_figaro(); else, cfg = config(); end
    B = load(fullfile(cfg.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', mkS(m))), 'OUT').OUT;
    RFrange = B.RFrange(:);  nSites = numel(RFrange);
    tallFile = fullfile(cfg.matDir, sprintf('Tall_IT_lines_%s.mat', mkS(m)));
    R3 = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, sprintf('SNR_capsules_%s_d12.mat', mkS(m))), mkS(m), 'cfg', cfg);
    Rs.meanAct = R3.meanAct(RFrange, :, :);  Rs.meanSqAct = R3.meanSqAct(RFrange, :, :);
    if isvector(R3.nTrials), Rs.nTrials = R3.nTrials(:);
    elseif ismatrix(R3.nTrials) && size(R3.nTrials, 1) >= max(RFrange), Rs.nTrials = R3.nTrials(RFrange, :);
    else, Rs.nTrials = R3.nTrials;
    end
    SNR = compute_snr_per_color_sites(Rs, load(tallFile, 'Tall_IT').Tall_IT, (1:nSites).', 'Verbose', false);
    RH = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, sprintf('Resp_capsules_%s_d12.mat', mkS(m))), mkS(m), 'cfg', cfg);
    tc = mean(double(RH.timeWindows), 2);  sr = GEO{m}.sr;
    for u = find(mk == m).'
        ch = U(u).chan;  iS = find(RFrange == ch);
        A = (double(squeeze(RH.meanAct(ch, :, :))) - SNR.muSpont(iS)) / SNR.sdSpont(iS);
        dt = nan(numel(sr), numel(tW));
        for w = 1:numel(tW)
            a = mean(A(:, tc >= tW(w) - hw & tc < tW(w) + hw), 2);
            dt(:, w) = (a(sr) + a(sr + 4)) / 2 - (a(sr + 1) + a(sr + 5)) / 2;
        end
        Dt{u} = dt;
    end
end

%% Regressors per unit
X = struct('th', {}, 'C', {}, 'dW', {}, 'dW2', {}, 'dW4', {}, 'J', {}, 'cen', {}, 'grp', {});
for u = 1:nU
    G = GEO{mk(u)};  th = G.th;  C = [cosd(th), sind(th)];
    vtx = cell2mat(cellfun(@(p) p(1, :), G.P1, 'UniformOutput', false));
    E = struct('th', th, 'C', C, 'dW', [], 'dW2', [], 'dW4', [], 'J', [], 'cen', (G.m1 + G.m2) / 2, 'grp', G.grp);
    if hasRF(u)
        rf = U(u).rf;  sz = U(u).rfSize;
        E.dW  = rf_len(G.P1, G.L(:, 1), rf, sz) - rf_len(G.P2, G.L(:, 2), rf, sz);
        E.dW2 = rf_len(G.P1, G.L(:, 1), rf, 2) - rf_len(G.P2, G.L(:, 2), rf, 2);
        E.dW4 = rf_len(G.P1, G.L(:, 1), rf, 4) - rf_len(G.P2, G.L(:, 2), rf, 4);
        E.J = exp(-sum((vtx - rf).^2, 2) / (2 * sz^2)) .* C;          % direction-tuned junction response, RF-weighted
    end
    X(u) = E; %#ok<SAGROW>
end

%% Single units: cross-validated variance partitioning and permutation tests
S = struct();
[S.r2ORI, S.r2RF, S.r2FULL, S.r2RFJ, S.r2FULLJ, S.uORI, S.uRF, S.uORI_J, S.pORI, S.pRF, ...
 S.uORI2, S.uRF2, S.uORI4, S.uRF4, S.g, S.ampORI, S.prefORI, S.ampRES, S.prefRES, S.prefRFdir, ...
 S.r2ORIvis, S.r2FULLvis] = deal(nan(nU, 1));
for u = 1:nU
    d = U(u).dL;  f = folds{mk(u)};  x = X(u);
    S.r2ORI(u) = cv_r2(d, x.C, f, nFold);
    b = x.C \ d;  S.prefORI(u) = atan2d(b(2), b(1));  S.ampORI(u) = hypot(b(1), b(2));
    S.r2ORIvis(u) = cv_r2(U(u).dV, x.C, f, nFold);
    if hasRF(u)
        S.r2RF(u) = cv_r2(d, x.dW, f, nFold);
        S.r2FULL(u) = cv_r2(d, [x.dW, x.C], f, nFold);
        S.r2RFJ(u) = cv_r2(d, [x.dW, x.J], f, nFold);
        S.r2FULLJ(u) = cv_r2(d, [x.dW, x.C, x.J], f, nFold);
        S.r2FULLvis(u) = cv_r2(U(u).dV, [x.dW, x.C], f, nFold);
        S.uORI(u) = S.r2FULL(u) - S.r2RF(u);  S.uRF(u) = S.r2FULL(u) - S.r2ORI(u);
        S.uORI_J(u) = S.r2FULLJ(u) - S.r2RFJ(u);
        S.uORI2(u) = cv_r2(d, [x.dW2, x.C], f, nFold) - cv_r2(d, x.dW2, f, nFold);
        S.uRF2(u)  = cv_r2(d, [x.dW2, x.C], f, nFold) - S.r2ORI(u);
        S.uORI4(u) = cv_r2(d, [x.dW4, x.C], f, nFold) - cv_r2(d, x.dW4, f, nFold);
        S.uRF4(u)  = cv_r2(d, [x.dW4, x.C], f, nFold) - S.r2ORI(u);
        bb = [x.dW, x.C] \ d;  S.g(u) = bb(1);  S.prefRES(u) = atan2d(bb(3), bb(2));  S.ampRES(u) = hypot(bb(2), bb(3));
        br = x.C \ x.dW;  S.prefRFdir(u) = atan2d(br(2), br(1));
        [nO, nR] = deal(nan(nPerm, 1));
        for p = 1:nPerm
            pg = perm_rows(x.grp);
            nO(p) = cv_r2(d, [x.dW, x.C(pg, :)], f, nFold) - S.r2RF(u);
            nR(p) = cv_r2(d, [x.dW(pg), x.C], f, nFold) - S.r2ORI(u);
        end
        S.pORI(u) = (1 + nnz(nO >= S.uORI(u))) / (1 + nPerm);
        S.pRF(u)  = (1 + nnz(nR >= S.uRF(u))) / (1 + nPerm);
    else
        nO = nan(nPerm, 1);
        for p = 1:nPerm, nO(p) = cv_r2(d, x.C(perm_rows(x.grp), :), f, nFold); end
        S.pORI(u) = (1 + nnz(nO >= S.r2ORI(u))) / (1 + nPerm);
    end
end
fprintf('single-unit models done\n');

%% Attentional field (ramp) on the shared attention-related response
[S.r2RAMP, S.pRAMP, S.rampAlongORI, S.rampAlongRF, S.rampDir] = deal(nan(nU, 1));
R1 = cell(nU, 1);  R2 = cell(nU, 1);
for u = 1:nU
    L1 = U(u).sL + U(u).dL / 2;  L2 = U(u).sL - U(u).dL / 2;  E1 = U(u).sV + U(u).dV / 2;  E2 = U(u).sV - U(u).dV / 2;
    bb = [ones(2 * numel(L1), 1), [E1; E2]] \ [L1; L2];
    R1{u} = L1 - (bb(1) + bb(2) * E1);  R2{u} = L2 - (bb(1) + bb(2) * E2);
    sr = (R1{u} + R2{u}) / 2;  x = X(u);  f = folds{mk(u)};  Xr = [ones(size(sr)), x.cen];
    S.r2RAMP(u) = cv_gain(sr, Xr, f, nFold);
    nr = nan(nPerm, 1);
    for p = 1:nPerm, pg = perm_rows(x.grp); nr(p) = cv_gain(sr, [ones(size(sr)), x.cen(pg, :)], f, nFold); end
    S.pRAMP(u) = (1 + nnz(nr >= S.r2RAMP(u))) / (1 + nPerm);
    k = Xr \ sr;  S.rampDir(u) = atan2d(k(3), k(2));
    pr0 = ternary(hasRF(u), S.prefRES(u), S.prefORI(u));
    S.rampAlongORI(u) = k(2:3).' * [cosd(pr0); sind(pr0)];
    if hasRF(u), S.rampAlongRF(u) = k(2:3).' * [cosd(S.prefRFdir(u)); sind(S.prefRFdir(u))]; end
end
fprintf('ramp done\n');

%% Population: step-or-ramp plot (all units, original preferred direction) and RF-removed version
P = struct();
[P.XP, P.YP, P.XA, P.YA, P.XPr, P.YPr, P.XAr, P.YAr] = deal(nan(nU, nG));
for u = 1:nU
    G = GEO{mk(u)};  x = X(u);
    [P.XP(u, :), P.YP(u, :), P.XA(u, :), P.YA(u, :)] = step_plot(R1{u}, R2{u}, G, S.prefORI(u), nG);
    if hasRF(u)
        r1 = R1{u} - S.g(u) * x.dW / 2;  r2 = R2{u} + S.g(u) * x.dW / 2;
        [P.XPr(u, :), P.YPr(u, :), P.XAr(u, :), P.YAr(u, :)] = step_plot(r1, r2, G, S.prefRES(u), nG);
    end
end
% RF gain curve: effect (preferred-facing target) by RF-overlap quartile of the target arm
P.Q2 = nan(nU, 4);  P.Q2x = nan(nU, 4);
for u = find(hasRF).'
    G = GEO{mk(u)};  Wt = rf_len(G.P1, G.L(:, 1), U(u).rf, U(u).rfSize);  Wd = rf_len(G.P2, G.L(:, 2), U(u).rf, U(u).rfSize);
    s1 = cosd(G.th - S.prefRES(u)) > cosd(45);  s2 = cosd(G.th - S.prefRES(u)) < -cosd(45);
    dd = [U(u).dL(s1); -U(u).dL(s2)];  wT = [Wt(s1); Wd(s2)];
    if numel(dd) < 8 || mean(dd) <= 0, continue; end
    wT = wT / max(wT);  [~, o] = sort(wT);  e = round(linspace(0, numel(dd), 5));
    for q = 1:4, k = o(e(q) + 1:e(q + 1)); P.Q2(u, q) = mean(dd(k)) / mean(dd); P.Q2x(u, q) = mean(wT(k)); end
end

%% Population pattern similarity between layouts (per monkey)
RSA = struct();
for m = 1:2
    G = GEO{m};  um = find(mk == m);  ug = unique(G.grp);  nL = numel(ug);
    Dm = nan(numel(um), nL);  thL = nan(nL, 1);  cL = nan(nL, 2);
    for j = 1:nL
        k = G.grp == ug(j);  thL(j) = G.th(find(k, 1));  cL(j, :) = mean((G.m1(k, :) + G.m2(k, :)) / 2, 1);
        for i = 1:numel(um), Dm(i, j) = mean(U(um(i)).dL(k)); end
    end
    Dm = Dm ./ std(Dm, 0, 2);                                       % each unit weighted equally
    Sim = corr(Dm);                                                  % layouts x layouts, across units
    [I, J] = find(triu(true(nL), 1));
    dth = abs(mod(thL(I) - thL(J) + 180, 360) - 180);  dist = vecnorm(cL(I, :) - cL(J, :), 2, 2);
    sv = Sim(sub2ind([nL nL], I, J));
    Xp = [ones(size(sv)), cosd(dth), cosd(dth) .* zscore(dist), zscore(dist)];
    bObs = Xp \ sv;
    [nb1, nb2] = deal(nan(nPermPop, 1));
    for p = 1:nPermPop
        pp = randperm(nL);  dthP = abs(mod(thL(pp(I)) - thL(pp(J)) + 180, 360) - 180);   % orientation shuffled
        b = [ones(size(sv)), cosd(dthP), cosd(dthP) .* zscore(dist), zscore(dist)] \ sv;  nb1(p) = b(2);
        pq = randperm(nL);  distP = vecnorm(cL(pq(I), :) - cL(pq(J), :), 2, 2);           % locations shuffled
        b = [ones(size(sv)), cosd(dth), cosd(dth) .* zscore(distP), zscore(distP)] \ sv;  nb2(p) = b(3);
    end
    RSA(m).sv = sv;  RSA(m).dth = dth;  RSA(m).dist = dist;  RSA(m).b = bObs;  RSA(m).nUnits = numel(um);  RSA(m).nL = nL;
    RSA(m).pDir = (1 + nnz(nb1 >= bObs(2))) / (1 + nPermPop);
    RSA(m).pInt = (1 + nnz(nb2 <= bObs(3))) / (1 + nPermPop);       % one-sided: similarity of same-direction pairs falls with distance
    % same-direction pairs far apart: similarity vs orientation-shuffled null
    far = dist > median(dist);  same = dth < 45;  opp = dth > 135;
    nf = nan(nPermPop, 1);
    for p = 1:nPermPop
        pp = randperm(nL);  dthP = abs(mod(thL(pp(I)) - thL(pp(J)) + 180, 360) - 180);
        nf(p) = mean(sv(far & dthP < 45)) - mean(sv(far & dthP > 135));
    end
    RSA(m).farContrast = mean(sv(far & same)) - mean(sv(far & opp));
    RSA(m).pFar = (1 + nnz(nf >= RSA(m).farContrast)) / (1 + nPermPop);
end
fprintf('population similarity done\n');

%% Time courses (split-half preferred direction to avoid selection bias)
TC = struct('ori', nan(nU, numel(tW)), 'rf', nan(nU, numel(tW)), 'oriAll', nan(nU, numel(tW)));
for u = 1:nU
    x = X(u);  grp = x.grp;  half = mod(grp, 2) == 0;  dL = U(u).dL;
    [o, r, oa] = deal(zeros(2, numel(tW)));
    for h = 1:2
        est = half == (h == 1);  tst = ~est;
        bo = x.C(est, :) \ dL(est);  phiO = atan2d(bo(2), bo(1));
        Ca = [cosd(x.th - phiO), sind(x.th - phiO)];
        for w = 1:numel(tW), bw = Ca(tst, :) \ Dt{u}(tst, w);  oa(h, w) = bw(1); end
        if hasRF(u)
            be = [x.dW(est), x.C(est, :)] \ dL(est);  phi = atan2d(be(3), be(2));
            Cr = [x.dW, cosd(x.th - phi), sind(x.th - phi)];
            for w = 1:numel(tW), bw = Cr(tst, :) \ Dt{u}(tst, w);  r(h, w) = bw(1);  o(h, w) = bw(2); end
        end
    end
    TC.oriAll(u, :) = mean(oa);
    if hasRF(u), TC.ori(u, :) = mean(o);  TC.rf(u, :) = mean(r); end
end
TC.t = tW;

%% Attention-specific version: late minus pre-attention (40-100 ms) target-swap effect
% (removes anything already present before attention starts, e.g. a visual response to the
% depth order or an RF-related signal that precedes the objects)
[S.r2ORI_A, S.r2RF_A, S.r2FULL_A, S.uORI_A, S.uRF_A] = deal(nan(nU, 1));
for u = find(hasRF).'
    dA = U(u).dL - U(u).dV;  f = folds{mk(u)};  x = X(u);
    S.r2ORI_A(u) = cv_r2(dA, x.C, f, nFold);  S.r2RF_A(u) = cv_r2(dA, x.dW, f, nFold);  S.r2FULL_A(u) = cv_r2(dA, [x.dW, x.C], f, nFold);
    S.uORI_A(u) = S.r2FULL_A(u) - S.r2RF_A(u);  S.uRF_A(u) = S.r2FULL_A(u) - S.r2ORI_A(u);
end

%% Stimulus sampling of T-D directions
SAMP = cell(2, 1);
for m = 1:2, G = GEO{m}; [ug, ia] = unique(G.grp); SAMP{m} = G.th(ia); end %#ok<ASGLU>

save(fullfile(outDir, 'integrated.mat'), 'S', 'P', 'RSA', 'TC', 'SAMP', 'mk', 'hasRF', 'nPerm', 'nPermPop', 'winVis', 'tW', 'hw', 'nG');

%% Report
W = boot_w(mk, nBoot);  WR = boot_w(mk(hasRF), nBoot);  ciw = @(v, Wm) prctile((Wm.' * v) / numel(v), [2.5 97.5]);
fid = fopen(fullfile(outDir, 'integrated_stats.txt'), 'w');
pr = @(varargin) cellfun(@(ff) fprintf(ff, varargin{:}), {1, fid}, 'UniformOutput', false);
h = hasRF;
pr('INTEGRATED ANALYSIS: %d direction-tuned IT units (F %d, N %d); %d with THINGS RF (F %d, N %d)\n', nU, nnz(mk == 1), nnz(mk == 2), nnz(h), nnz(h & mk == 1), nnz(h & mk == 2));
pr('Late 300-500 ms; CV over unique layouts (%d folds); %d permutations per unit; %d population permutations\n\n', nFold, nPerm, nPermPop);
pr('1. SINGLE UNITS (units with RF, n = %d): cross-validated R2 of the target-swap effect\n', nnz(h));
pr('   ORI only %.3f [%.3f %.3f]; RF only %.3f [%.3f %.3f]; ORI + RF %.3f [%.3f %.3f]\n', mean(S.r2ORI(h)), ciw(S.r2ORI(h), WR), ...
   mean(S.r2RF(h)), ciw(S.r2RF(h), WR), mean(S.r2FULL(h)), ciw(S.r2FULL(h), WR));
pr('   unique ORI %.3f [%.3f %.3f], significant (P < 0.05) in %d / %d (F %d/%d, N %d/%d)\n', mean(S.uORI(h)), ciw(S.uORI(h), WR), ...
   nnz(S.pORI(h) < 0.05), nnz(h), nnz(S.pORI(h & mk == 1) < 0.05), nnz(h & mk == 1), nnz(S.pORI(h & mk == 2) < 0.05), nnz(h & mk == 2));
pr('   unique RF  %.3f [%.3f %.3f], significant in %d / %d (F %d/%d, N %d/%d)\n', mean(S.uRF(h)), ciw(S.uRF(h), WR), ...
   nnz(S.pRF(h) < 0.05), nnz(h), nnz(S.pRF(h & mk == 1) < 0.05), nnz(h & mk == 1), nnz(S.pRF(h & mk == 2) < 0.05), nnz(h & mk == 2));
pr('   both significant %d; ORI only %d; RF only %d; neither %d\n', nnz(S.pORI(h) < .05 & S.pRF(h) < .05), nnz(S.pORI(h) < .05 & S.pRF(h) >= .05), ...
   nnz(S.pORI(h) >= .05 & S.pRF(h) < .05), nnz(S.pORI(h) >= .05 & S.pRF(h) >= .05));
pr('   RF gain g > 0 in %d / %d units (median %.3f)\n', nnz(S.g(h) > 0), nnz(h), median(S.g(h)));
pr('   units without RF (n = %d): ORI CV R2 %.3f, significant in %d\n', nnz(~h), mean(S.r2ORI(~h)), nnz(S.pORI(~h) < 0.05));
pr('   all units: ORI significant (alone or beyond RF) in %d / %d\n', nnz(S.pORI < 0.05), nU);
pr('2. ATTENTIONAL FIELD (ramp of the shared attention-related response with layout position)\n');
pr('   CV R2 gain %.3f [%.3f %.3f]; significant in %d / %d units\n', mean(S.r2RAMP), ciw(S.r2RAMP, W), nnz(S.pRAMP < 0.05), nU);
pr('   slope along the unit''s preferred direction: median %+.4f z/deg (signrank p = %.2g); along the RF direction: median %+.4f (p = %.2g)\n', ...
   median(S.rampAlongORI), signrank(S.rampAlongORI), median(S.rampAlongRF(h)), signrank(S.rampAlongRF(h)));
pr('3. RF BIAS OF THE PREFERRED DIRECTION (n = %d)\n', nnz(h));
ad = @(a, b) mod(a - b + 180, 360) - 180;
pr('   alignment with RF direction (mean cos): original %+.2f, RF removed %+.2f; rotation median |%.0f| deg\n', ...
   mean(cosd(ad(S.prefORI(h), S.prefRFdir(h)))), mean(cosd(ad(S.prefRES(h), S.prefRFdir(h)))), median(abs(ad(S.prefRES(h), S.prefORI(h)))));
pr('   amplitude ratio (RF removed / original) median %.2f\n', median(S.ampRES(h) ./ S.ampORI(h)));
pr('4. POPULATION PATTERN SIMILARITY (layouts compared through the population target-swap pattern)\n');
for m = 1:2
    pr('   monkey %s (%d units, %d layouts): direction term b = %+.3f (p = %.4f); direction x distance b = %+.3f (p = %.4f, one-sided decrease)\n', ...
       mkS(m), RSA(m).nUnits, RSA(m).nL, RSA(m).b(2), RSA(m).pDir, RSA(m).b(3), RSA(m).pInt);
    pr('      far-apart pairs (distance > median): same-direction minus opposite-direction similarity %+.3f (p = %.4f)\n', RSA(m).farContrast, RSA(m).pFar);
end
pr('5. TIME COURSE (split-half preferred direction)\n');
vis = tW >= winVis(1) & tW <= winVis(2);  lat = tW >= 300 & tW <= 500;
pr('   pre-attention window (%d-%d ms): ORI %+.4f, RF gain %+.4f; ORI (all units) %+.4f\n', winVis, mean(mean(TC.ori(h, vis), 2)), mean(mean(TC.rf(h, vis), 2)), mean(mean(TC.oriAll(:, vis), 2)));
pr('   late window: ORI %+.4f, RF gain %+.4f; ORI (all units) %+.4f\n', mean(mean(TC.ori(h, lat), 2)), mean(mean(TC.rf(h, lat), 2)), mean(mean(TC.oriAll(:, lat), 2)));
[lo, loCI] = latency(TC.ori(h, :), tW, mk(h), nBoot);  [lr, lrCI] = latency(TC.rf(h, :), tW, mk(h), nBoot);  [la, laCI] = latency(TC.oriAll, tW, mk, nBoot);
pr('   half-maximum latency: ORI %d ms [%d %d]; RF gain %d ms [%d %d]; ORI all units %d ms [%d %d]\n', lo, loCI, lr, lrCI, la, laCI);
pre = tW <= -40;
pv = mean(TC.rf(h, pre), 2);  po = mean(TC.ori(h, pre), 2);
pr('   before stimulus onset (window centres <= -40 ms): RF gain %+.4f (signrank p = %.2g), ORI %+.4f (p = %.2g)\n', mean(pv), signrank(pv), mean(po), signrank(po));
lv = mean(TC.rf(h, lat), 2);
pr('   RF gain late minus pre-stimulus %+.4f (p = %.2g; %d / %d units increase)\n', mean(lv - pv), signrank(lv - pv), nnz(lv > pv), nnz(h));
pr('6. CONTROLS\n');
pr('   attention-specific (late minus 40-100 ms): CV R2 ORI %.3f, RF %.3f, both %.3f; unique ORI %.3f [%.3f %.3f], unique RF %.3f [%.3f %.3f]\n', ...
   mean(S.r2ORI_A(h)), mean(S.r2RF_A(h)), mean(S.r2FULL_A(h)), mean(S.uORI_A(h)), ciw(S.uORI_A(h), WR), mean(S.uRF_A(h)), ciw(S.uRF_A(h), WR));
pr('   orientation weighted by RF coverage of the junction instead of plain orientation: CV R2 %.3f vs %.3f (plain better in %d / %d)\n', ...
   mean(S.r2RFJ(h)), mean(S.r2FULL(h)), nnz(S.r2FULL(h) > S.r2RFJ(h)), nnz(h));
pr('   pre-attention window (40-100 ms), CV R2: ORI %.3f, ORI + RF %.3f\n', mean(S.r2ORIvis), mean(S.r2FULLvis(h)));
pr('   with junction (depth-order) term: unique ORI %.3f (vs %.3f without); units with unique ORI > 0: %d / %d\n', mean(S.uORI_J(h)), mean(S.uORI(h)), nnz(S.uORI_J(h) > 0), nnz(h));
pr('   RF size 2 deg: unique ORI %.3f, unique RF %.3f; RF size 4 deg: unique ORI %.3f, unique RF %.3f\n', mean(S.uORI2(h)), mean(S.uRF2(h)), mean(S.uORI4(h)), mean(S.uRF4(h)));
for m = 1:2
    s = h & mk == m;
    pr('   monkey %s (n = %d with RF): unique ORI %.3f, unique RF %.3f, ORI-only CV R2 (all units) %.3f\n', mkS(m), nnz(s), mean(S.uORI(s)), mean(S.uRF(s)), mean(S.r2ORI(mk == m)));
end
for m = 1:2
    t = SAMP{m};  z2 = mean(exp(2i * deg2rad(t)));
    pr('   stimulus T-D directions monkey %s: %d layouts; axis bins H/45/V/135 %s; axis vector length %.2f\n', mkS(m), numel(t), ...
       mat2str(accumarray(mod(round(mod(t, 180) / 45), 4) + 1, 1, [4 1]).'), abs(z2));
end
sigR = h & S.pORI < 0.05;  z2 = mean(exp(2i * deg2rad(S.prefRES(sigR))));
pr('   RF-free preferred directions (significant units, n = %d): axis %.0f deg, vector length %.2f; axis bins %s\n', nnz(sigR), ...
   mod(rad2deg(angle(z2)) / 2, 180), abs(z2), mat2str(accumarray(mod(round(mod(S.prefRES(sigR), 180) / 45), 4) + 1, 1, [4 1]).'));
fclose(fid);

%% =====================================================================================
function o = ternary(c, a, b), if c, o = a; else, o = b; end, end

function W = rf_len(P, L, rf, sz)
W = cellfun(@(p) mean(exp(-sum((p - rf).^2, 2) / (2 * sz^2))), P) .* L;
end

function idx = perm_rows(grp)
% permutation of rows that moves whole unique layouts (repeats stay together)
ug = unique(grp);  pg = ug(randperm(numel(ug)));  first = arrayfun(@(g) find(grp == g, 1), pg);
idx = first(arrayfun(@(g) find(ug == g), grp));
end

function r2 = cv_r2(y, X, f, nFold)
ok = isfinite(y);  sse = 0;  sst = 0;
for k = 1:nFold
    tr = ok & f ~= k;  te = ok & f == k;  if ~any(te), continue; end
    b = X(tr, :) \ y(tr);  sse = sse + sum((y(te) - X(te, :) * b).^2);  sst = sst + sum(y(te).^2);
end
r2 = 1 - sse / sst;
end

function g = cv_gain(y, X, f, nFold)
% centred CV R2 gain of X (with intercept) over an intercept-only model
ok = isfinite(y);  s1 = 0;  s0 = 0;
for k = 1:nFold
    tr = ok & f ~= k;  te = ok & f == k;  if ~any(te), continue; end
    b = X(tr, :) \ y(tr);  s1 = s1 + sum((y(te) - X(te, :) * b).^2);  s0 = s0 + sum((y(te) - mean(y(tr))).^2);
end
g = 1 - s1 / s0;
end

function [xp, yp, xa, ya] = step_plot(r1, r2, G, pref, nG)
up = [cosd(pref), sind(pref)];  ad = mod(G.th - pref + 180, 360) - 180;  pA = abs(ad) <= 30;  pB = abs(ad) >= 150;
xP = [G.m1(pA, :) * up.'; G.m2(pB, :) * up.'];  yP = [r1(pA); r2(pB)];
xA = [G.m2(pA, :) * up.'; G.m1(pB, :) * up.'];  yA = [r2(pA); r1(pB)];
[xp, yp, xa, ya] = deal(nan(1, nG));
if numel(yP) < nG, return; end
gm = mean([yP; yA]);  yP = yP - gm;  yA = yA - gm;
[~, iP] = sort(xP);  [~, iA] = sort(xA);  e = round(linspace(0, numel(xP), nG + 1));
for g = 1:nG
    k = iP(e(g) + 1:e(g + 1));  xp(g) = mean(xP(k));  yp(g) = mean(yP(k));
    k = iA(e(g) + 1:e(g + 1));  xa(g) = mean(xA(k));  ya(g) = mean(yA(k));
end
end

function [L, ci] = latency(TCm, t, mkS, B)
f = @(M) half_max(mean(M, 1), t);  L = f(TCm);  bs = nan(B, 1);
for b = 1:B
    k = [];  for g = unique(mkS(:)).', kg = find(mkS == g); k = [k; kg(randi(numel(kg), numel(kg), 1))]; end %#ok<AGROW>
    bs(b) = f(TCm(k, :));
end
ci = round(prctile(bs, [2.5 97.5]));
end

function L = half_max(m, t)
late = mean(m(t >= 300 & t <= 500));  i = find(m >= 0.5 * late & t > 0, 1);
if isempty(i), L = NaN; else, L = t(i); end
end

function W = boot_w(mkS, B)
n = numel(mkS);  W = zeros(n, B);
for m = unique(mkS(:)).'
    k = find(mkS == m);
    for b = 1:B, W(:, b) = W(:, b) + accumarray(k(randi(numel(k), numel(k), 1)), 1, [n 1]); end
end
end
