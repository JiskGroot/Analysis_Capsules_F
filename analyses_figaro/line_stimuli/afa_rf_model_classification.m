%% afa_rf_model_classification.m
% Is the object-oriented / attentional-field classification (afa_pub_figure.m) driven
% by receptive-field (RF) position?
%
% 1. RF properties of the two classes: eccentricity, size, and the RF position along
%    and across the unit's preferred axis.
% 2. Pure-RF control: for every unit with a THINGS RF, the measured attentional
%    component is replaced by a pure spatial-attention model and the identical
%    pipeline (same quartets, same x, same position groups, same 100 CV splits, same
%    AIC rule) is run on the result.
%      act(k)      = z-scored late response to stimulus k (as afa_pub_figure.m)
%      b(k)        = mean of act over the two target assignments of the same image
%                    (stimulus k and its target-swapped partner) = visual drive
%      attn(k)     = act(k) - b(k)  (measured attentional component, +/- half delta)
%      model(k)    = g * (wT(k) - wD(k)) / 2, w = RF-weighted arm length (Gaussian at
%                    the THINGS centre, sigma = THINGS size), g fitted per unit
%      synthetic   = b + model                     ("RF model")
%                    b + model + shuffled residual ("RF model + noise": residual
%                    attn - model shuffled across images, 20 draws)
%    If pure spatial attention is classified as "object-oriented" for many units, the
%    classification partly reflects RF geometry rather than object-based attention.
%
% Output: <resultsDir>/attentional_field/pub/rf_model/AFA_rf_model.mat and stats txt

nGroups = 4;  n_cv = 100;  cv_train = 0.75;  x_deg = 30;  timeBin = 3;  nNoise = 20;
PPD = struct('F', 22.85, 'N', 25.86);
cfg0 = config();
outDir = fullfile(cfg0.resultsDir, 'attentional_field', 'pub', 'rf_model');
if ~exist(outDir, 'dir'), mkdir(outDir); end
rng(5, 'twister');

U = struct('monkey', {}, 'chan', {}, 'prefDeg', {}, 'rf', {}, 'rfSize', {}, 'g', {}, 'rModel', {}, ...
           'obs', {}, 'mdl', {}, 'mdlNoise', {}, 'vis', {}, 'att', {}, 'mdlAtt', {}, 'sdVis', {}, 'sdAtt', {});
for iMonkey = 1:2
    if iMonkey == 1, mkS = 'F'; cfg = config_figaro(); else, mkS = 'N'; cfg = config(); end
    ppd = PPD.(mkS);
    BASE = load(fullfile(cfg.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', mkS)), 'OUT').OUT;
    tallFile = fullfile(cfg.matDir, sprintf('Tall_IT_lines_%s.mat', mkS));
    FitLate = BASE.FitLate;  RFrange = BASE.RFrange(:);  nSites = numel(RFrange);
    prefDeg_all = mod([FitLate.prefDeg].', 360);
    pLate = [FitLate.pValueApprox].';  r2Late = [FitLate.r2TrainPct].';
    TQ = sortrows(table((1:nSites).', r2Late, isfinite(pLate) & pLate < 0.05, 'VariableNames', {'localIdx', 'r2', 'isSig'}), 'r2', 'descend');
    tunedRows = TQ(TQ.isSig, :);
    Stall = load(tallFile, 'ALLCOORDS');
    nStim = numel(fieldnames(Stall.ALLCOORDS));
    [armMid, armF, armB] = deal(cell(nStim, 1));  t_fig = nan(nStim, 2);  L = nan(nStim, 2);
    tt = linspace(0, 1, 60).';
    for k = 1:nStim
        g = Stall.ALLCOORDS.(sprintf('stim_%d', k));
        s = double(g.s(:)');  f = double(g.t_fig(:)');  b = double(g.t_back(:)');
        t_fig(k, :) = 0.5 * (s + f);
        armF{k} = (s + tt .* (f - s)) / ppd;  armB{k} = (s + tt .* (b - s)) / ppd;
        L(k, :) = [norm(f - s), norm(b - s)] / ppd;
    end
    partner = (1:nStim).' + 1;  partner(2:2:end) = (2:2:nStim).' - 1;   % stimulus with the same image, target swapped
    for k = 1:2:nStim
        g1 = Stall.ALLCOORDS.(sprintf('stim_%d', k));  g2 = Stall.ALLCOORDS.(sprintf('stim_%d', k + 1));
        assert(norm(double(g1.t_fig(:)) - double(g2.t_back(:))) < 1e-6 && norm(double(g1.s(:)) - double(g2.s(:))) < 1e-6, ...
            'Stimuli %d and %d are not target-swapped versions of the same image.', k, k + 1);
    end
    R3_full = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, sprintf('SNR_capsules_%s_d12.mat', mkS)), mkS, 'cfg', cfg);
    R3.meanAct = R3_full.meanAct(RFrange, :, :);  R3.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
    if isvector(R3_full.nTrials), R3.nTrials = R3_full.nTrials(:);
    elseif ismatrix(R3_full.nTrials) && size(R3_full.nTrials, 1) >= max(RFrange), R3.nTrials = R3_full.nTrials(RFrange, :);
    else, R3.nTrials = R3_full.nTrials;
    end
    SNR = compute_snr_per_color_sites(R3, load(tallFile, 'Tall_IT').Tall_IT, (1:nSites).', 'Verbose', false);
    QT = BASE.QuartetTable;
    RF = load(fullfile(cfg0.matDir, sprintf('THINGS_RF1s_%s.mat', mkS)), 'all_centrex', 'all_centrey', 'all_szx');
    for u = 1:height(tunedRows)
        iS = tunedRows.localIdx(u);  prefD = prefDeg_all(iS);
        muS = SNR.muSpont(iS);  sdS = SNR.sdSpont(iS);
        if ~(isfinite(muS) && isfinite(sdS) && sdS > 0), continue; end
        act = (double(squeeze(R3.meanAct(iS, :, timeBin))).' - muS) / sdS;
        P = prep_unit(act, prefD, t_fig, QT, nStim, x_deg, nGroups, ppd);
        if isempty(P), continue; end
        ch = RFrange(iS);
        rf = [RF.all_centrex(ch), RF.all_centrey(ch)] / ppd;  sz = RF.all_szx(ch) / ppd;
        E = struct('monkey', iMonkey, 'chan', ch, 'prefDeg', prefD, 'rf', rf, 'rfSize', sz, 'g', NaN, 'rModel', NaN, ...
                   'obs', P, 'mdl', [], 'mdlNoise', [], 'vis', [], 'att', [], 'mdlAtt', [], 'sdVis', NaN, 'sdAtt', NaN);
        b = 0.5 * (act + act(partner));  attn = act - b;
        E.att = prep_unit(attn, prefD, t_fig, QT, nStim, x_deg, nGroups, ppd);      % attentional component only (visual drive removed)
        E.vis = prep_unit(b, prefD, t_fig, QT, nStim, x_deg, nGroups, ppd);         % visual drive only (no attention)
        E.sdVis = std(b, 'omitnan');  E.sdAtt = std(attn, 'omitnan');
        if all(isfinite(rf)) && isfinite(sz) && sz > 0
            w = nan(nStim, 2);
            for k = 1:nStim
                w(k, 1) = mean(exp(-sum((armF{k} - rf).^2, 2) / (2 * sz^2))) * L(k, 1);
                w(k, 2) = mean(exp(-sum((armB{k} - rf).^2, 2) / (2 * sz^2))) * L(k, 2);
            end
            dm = (w(:, 1) - w(:, 2)) / 2;
            ok = isfinite(attn) & isfinite(dm);
            gU = (dm(ok).' * attn(ok)) / (dm(ok).' * dm(ok));
            E.g = gU;  E.rModel = corr(dm(ok), attn(ok));
            E.mdl = prep_unit(b + gU * dm, prefD, t_fig, QT, nStim, x_deg, nGroups, ppd);
            E.mdlAtt = prep_unit(gU * dm, prefD, t_fig, QT, nStim, x_deg, nGroups, ppd);   % RF model, attention only
            res = attn - gU * dm;  odd = (1:2:nStim).';
            for r = 1:nNoise
                rs = nan(nStim, 1);  po = odd(randperm(numel(odd)));
                rs(odd) = res(po);  rs(odd + 1) = -res(po);            % keep the within-image antisymmetry
                E.mdlNoise{r} = prep_unit(b + gU * dm + rs, prefD, t_fig, QT, nStim, x_deg, nGroups, ppd);
            end
        end
        U(end + 1) = E; %#ok<SAGROW>
    end
    fprintf('Monkey %s: %d units\n', mkS, nnz([U.monkey] == iMonkey));
end
nU = numel(U);

%% Cross-validated labels (same seeds and split rule as afa_pub_figure.m)
objObs = cv_objfrac({U.obs}, n_cv, cv_train);
hasRF = ~cellfun(@isempty, {U.mdl}).';
objMdl = nan(nU, 1);  objVis = nan(nU, 1);  objNoise = nan(nU, nNoise);
objMdl(hasRF) = cv_objfrac({U(hasRF).mdl}, n_cv, cv_train);
objVis = cv_objfrac({U.vis}, n_cv, cv_train);
objAtt = cv_objfrac({U.att}, n_cv, cv_train);
objMdlAtt = nan(nU, 1);  objMdlAtt(hasRF) = cv_objfrac({U(hasRF).mdlAtt}, n_cv, cv_train);
for r = 1:nNoise
    objNoise(hasRF, r) = cv_objfrac(cellfun(@(c) c{r}, {U(hasRF).mdlNoise}, 'UniformOutput', false), n_cv, cv_train);
end
mk = [U.monkey].';  isO = objObs > 0.5;
rf = vertcat(U.rf);  rfSize = [U.rfSize].';  prefDeg = [U.prefDeg].';
uPref = [cosd(prefDeg), sind(prefDeg)];
rfAlong = sum(rf .* uPref, 2);  rfAcross = rf(:, 1) .* -uPref(:, 2) + rf(:, 2) .* uPref(:, 1);
ecc = hypot(rf(:, 1), rf(:, 2));  gAll = [U.g].';  rM = [U.rModel].';
save(fullfile(outDir, 'AFA_rf_model.mat'), 'U', 'objObs', 'objMdl', 'objVis', 'objNoise', 'objAtt', 'objMdlAtt', 'hasRF', 'mk', 'rf', 'rfSize', ...
     'prefDeg', 'rfAlong', 'rfAcross', 'ecc', 'gAll', 'rM', 'nNoise', 'x_deg');

%% Report
fid = fopen(fullfile(outDir, 'AFA_rf_model_stats.txt'), 'w');
pr = @(varargin) cellfun(@(f) fprintf(f, varargin{:}), {1, fid}, 'UniformOutput', false);
pr('Object-oriented vs attentional-field classification and RF position (+/-%d deg window)\n', x_deg);
pr('Units %d (F %d, N %d); observed object-oriented %d, field %d (check: afa_pub_figure gives 70 / 71)\n', nU, nnz(mk == 1), nnz(mk == 2), nnz(isO), nnz(~isO));
pr('Units with a THINGS RF: %d\n\n', nnz(hasRF));
pr('1. RF PROPERTIES BY OBSERVED CLASS (units with an RF; median [IQR], rank-sum p)\n');
F = {'eccentricity (deg)', ecc; 'RF size (deg)', rfSize; 'RF position along preferred axis (deg)', rfAlong; ...
     'RF position across preferred axis (deg)', rfAcross; '|RF across| (deg)', abs(rfAcross)};
for k = 1:size(F, 1)
    v = F{k, 2};  a = v(hasRF & isO);  b2 = v(hasRF & ~isO);
    pr('   %-40s object %+.2f [%+.2f %+.2f]  field %+.2f [%+.2f %+.2f]  p = %.3f\n', F{k, 1}, median(a), prctile(a, [25 75]), ...
       median(b2), prctile(b2, [25 75]), ranksum(a, b2));
end
[rho, p] = corr(objObs(hasRF), rfAlong(hasRF), 'Type', 'Spearman');
pr('   objFrac vs RF along preferred axis: rho = %+.2f, p = %.3f\n', rho, p);
[rho, p] = corr(objObs(hasRF), ecc(hasRF), 'Type', 'Spearman');
pr('   objFrac vs eccentricity: rho = %+.2f, p = %.3f\n\n', rho, p);
pr('2. PURE-RF CONTROL\n');
pr('   model fit: g > 0 for %d / %d units; r(model, measured attention) median %+.2f\n', nnz(gAll(hasRF) > 0), nnz(hasRF), median(rM(hasRF)));
lm = objMdl > 0.5;  ln = mean(objNoise, 2) > 0.5;  lv = objVis > 0.5;
pr('   Labelled object-oriented: observed %d / %d (%.0f%%); RF model %d (%.0f%%); RF model + noise %d (%.0f%%, mean objFrac %.2f); visual drive only %d (%.0f%%)\n', ...
   nnz(isO & hasRF), nnz(hasRF), 100 * mean(isO(hasRF)), nnz(lm & hasRF), 100 * mean(lm(hasRF)), nnz(ln & hasRF), 100 * mean(ln(hasRF)), ...
   mean(objNoise(hasRF, :), 'all'), nnz(lv & hasRF), 100 * mean(lv(hasRF)));
for nm = {'RF model', lm; 'RF model + noise', ln}.'
    lab = nm{2};
    T = [nnz(hasRF & isO & lab), nnz(hasRF & isO & ~lab); nnz(hasRF & ~isO & lab), nnz(hasRF & ~isO & ~lab)];
    [~, pF] = fishertest(T);
    pr('   %-17s vs observed: [obs object: model object %d, model field %d | obs field: model object %d, model field %d]; agreement %.0f%%; Fisher p = %.3f\n', ...
       nm{1}, T(1, 1), T(1, 2), T(2, 1), T(2, 2), 100 * (T(1, 1) + T(2, 2)) / sum(T(:)), pF);
end
[rho, p] = corr(objObs(hasRF), mean(objNoise(hasRF, :), 2), 'Type', 'Spearman');
pr('   objFrac observed vs RF model + noise: rho = %+.2f, p = %.3f\n', rho, p);
for m = 1:2
    s = hasRF & mk == m;
    pr('   %s (n = %d with RF): observed object %d, RF model object %d, RF model + noise object %d\n', char('F' + (m == 2) * ('N' - 'F')), nnz(s), nnz(isO & s), nnz(lm & s), nnz(ln & s));
end

pr('\n3. VISUAL DRIVE VS ATTENTION IN THE CLASSIFIED SIGNAL\n');
sdV = [U.sdVis].';  sdA = [U.sdAtt].';
pr('   SD across stimuli: visual drive median %.2f z, attentional component median %.2f z (ratio median %.1f)\n', median(sdV), median(sdA), median(sdV ./ sdA));
la = objAtt > 0.5;
T = [nnz(isO & la), nnz(isO & ~la); nnz(~isO & la), nnz(~isO & ~la)];  [~, pF] = fishertest(T);
pr('   Attention-only classification (all %d units): object %d (%.0f%%); vs observed: [obs object -> att object %d, att field %d | obs field -> att object %d, att field %d]; agreement %.0f%%; Fisher p = %.3f\n', ...
   nU, nnz(la), 100 * mean(la), T(1, 1), T(1, 2), T(2, 1), T(2, 2), 100 * (T(1, 1) + T(2, 2)) / nU, pF);
[rho, p] = corr(objObs, objAtt, 'Type', 'Spearman');
pr('   objFrac observed vs attention-only: rho = %+.2f, p = %.3f\n', rho, p);
lma = objMdlAtt > 0.5;
T = [nnz(hasRF & la & lma), nnz(hasRF & la & ~lma); nnz(hasRF & ~la & lma), nnz(hasRF & ~la & ~lma)];  [~, pF] = fishertest(T);
pr('   RF model, attention only: object %d / %d (%.0f%%); vs attention-only data: agreement %.0f%%, Fisher p = %.3f\n', ...
   nnz(lma & hasRF), nnz(hasRF), 100 * mean(lma(hasRF)), 100 * (T(1, 1) + T(2, 2)) / sum(T(:)), pF);
[rho, p] = corr(objAtt(hasRF), rfAlong(hasRF), 'Type', 'Spearman');
pr('   attention-only objFrac vs RF along preferred axis: rho = %+.2f, p = %.3f\n', rho, p);
pr('\n4. WHAT PREDICTS THE OBSERVED LABEL (units with an RF; Spearman with observed objFrac)\n');
lv = objVis > 0.5;
[r1, p1] = corr(objObs(hasRF), objVis(hasRF), 'Type', 'Spearman');
[r2, p2] = corr(objObs(hasRF), objAtt(hasRF), 'Type', 'Spearman');
[r3, p3] = corr(objObs(hasRF), objMdl(hasRF), 'Type', 'Spearman');
pr('   visual drive only rho = %+.2f (p = %.3f); measured attention only rho = %+.2f (p = %.3f); visual drive + RF attention model rho = %+.2f (p = %.4f)\n', r1, p1, r2, p2, r3, p3);
visSlope = nan(nU, 1);
for u = 1:nU
    V = U(u).vis;  pp = polyfit([V.projPref; V.projAntip], [V.actPref_c; V.actAntip_c], 1);  visSlope(u) = pp(1);
end
pr('   visual-drive slope along the preferred axis (z/deg): object median %+.3f, field median %+.3f, rank-sum p = %.4f\n', ...
   median(visSlope(hasRF & isO)), median(visSlope(hasRF & ~isO)), ranksum(visSlope(hasRF & isO), visSlope(hasRF & ~isO)));
[rho, p] = corr(visSlope(hasRF), rfAlong(hasRF), 'Type', 'Spearman');
pr('   visual-drive slope vs RF position along the preferred axis: rho = %+.2f, p = %.4f\n', rho, p);
save(fullfile(outDir, 'AFA_rf_model.mat'), 'visSlope', '-append');
fclose(fid);

%% =====================================================================================
function P = prep_unit(act, prefD, t_fig, QT, nStim, x_deg, nGroups, ppd)
% Same quartet selection, projection, centring and position groups as afa_pub_figure.m
P = [];
u_pref = [cosd(prefD), sind(prefD)];  projAlong = t_fig * u_pref.';
stimRef_q = double(QT.stimRef(:));  targetDir_q = double(QT.targetDirDeg(:));  nQ = numel(stimRef_q);
[bPP, bPA, bAP, bAA] = deal(nan(nQ, 1));  nKept = 0;
for q = 1:nQ
    angDiff = mod((targetDir_q(q) - prefD) + 180, 360) - 180;
    pairA = stimRef_q(q) + [0 4];  pairB = stimRef_q(q) + 1 + [0 4];
    if abs(angDiff) <= x_deg, prefPair = pairA; antipPair = pairB;
    elseif abs(angDiff) >= 180 - x_deg, prefPair = pairB; antipPair = pairA;
    else, continue
    end
    if any(prefPair > nStim) || any(antipPair > nStim), continue; end
    ap = mean(act(prefPair), 'omitnan');  aa = mean(act(antipPair), 'omitnan');
    if ~isfinite(ap) || ~isfinite(aa), continue; end
    nKept = nKept + 1;
    bPP(nKept) = mean(projAlong(prefPair));  bPA(nKept) = mean(projAlong(antipPair));
    bAP(nKept) = ap;  bAA(nKept) = aa;
end
if nKept < nGroups, return; end
bPP = bPP(1:nKept);  bPA = bPA(1:nKept);  bAP = bAP(1:nKept);  bAA = bAA(1:nKept);
gm = mean([bAP; bAA], 'omitnan');  bAP = bAP - gm;  bAA = bAA - gm;
base = floor(nKept / nGroups);  r = mod(nKept, nGroups);  grp = cell(nGroups, 1);  s = 1;
for g = 1:nGroups, sz = base + (g > nGroups - r); grp{g} = (s:s + sz - 1).'; s = s + sz; end
[~, sP] = sort(bPP);  [~, sA] = sort(bPA);  qP = zeros(nKept, 1);  qA = qP;
for g = 1:nGroups, qP(sP(grp{g})) = g;  qA(sA(grp{g})) = g; end
P = struct('projPref', bPP / ppd, 'projAntip', bPA / ppd, 'actPref_c', bAP, 'actAntip_c', bAA, ...
           'qGroupP', qP, 'qGroupA', qA, 'nKept', nKept);
end

function of = cv_objfrac(pool, n_cv, cv_train)
% Fraction of CV iterations in which separate fits win AIC (seeds as afa_pub_figure.m;
% splits depend only on nKept, so every dataset of a unit gets the same splits)
nU = numel(pool);  Lab = false(nU, n_cv);  Inc = false(nU, n_cv);
for iCV = 1:n_cv
    rng(iCV + 10000, 'twister');
    for u = 1:nU
        nK = pool{u}.nKept;  nTr = round(cv_train * nK);  nTe = nK - nTr;
        if nTr < 4 || nTe < 1, continue; end
        idx = randperm(nK);  trI = idx(1:nTr);
        Lab(u, iCV) = aic_separate_better(pool{u}.projPref(trI), pool{u}.actPref_c(trI), pool{u}.projAntip(trI), pool{u}.actAntip_c(trI));
        Inc(u, iCV) = true;
    end
end
of = sum(Lab & Inc, 2) ./ sum(Inc, 2);
end

function label = aic_separate_better(xT, yT, xA, yA)
if numel(xT) < 2 || numel(xA) < 2, label = false; return; end
pT = polyfit(xT, yT, 1);  pA = polyfit(xA, yA, 1);  pC = polyfit([xT; xA], [yT; yA], 1);
RSS_sep = sum((yT - polyval(pT, xT)).^2) + sum((yA - polyval(pA, xA)).^2);
RSS_c   = sum(([yT; yA] - polyval(pC, [xT; xA])).^2);
if RSS_sep <= 0 || RSS_c <= 0, label = false; return; end
n = numel(xT) + numel(xA);
label = n * log(RSS_sep / n) + 8 < n * log(RSS_c / n) + 4;
end
