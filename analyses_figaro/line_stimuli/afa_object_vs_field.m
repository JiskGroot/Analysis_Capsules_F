%% afa_object_vs_field.m
% How do IT units compute their attentional direction preference?
%
%   Object-oriented (relative): the attentional effect depends on where the target lies
%       relative to the distractor (the T-D direction), wherever the pair is on the screen.
%   Attentional field (location): attention at locations further along the unit's
%       preferred direction gives a stronger response, so two layouts with the same T-D
%       direction give different effects when they sit at different locations.
%   Role of the RF: if the effect is location based, the location that matters should be
%       the unit's RF (attention on the RF boosts the unit).
%
% Units: the 141 direction-tuned IT units of afa_pub_figure.m (F 37, N 104); THINGS RF
% for 100. Lines dataset. Each layout (quartet) has 4 stimuli: arm 1 or arm 2 on top
% (= target) x two colour assignments. Per unit and layout q (colours averaged):
%   R1 = response with arm 1 as target, R2 = with arm 2 as target
%   d  = R1 - R2            target-swap effect (shared stimulus drive cancels)
%   s  = (R1 + R2) / 2      shared part (stimulus drive + any attention that does not
%                           depend on which arm is the target)
% Windows: late 300-500 ms (as the AFA analysis; 3-bin file); visual 40-100 ms (10 ms file,
% before the target effect starts at ~100 ms). z-scored to spontaneous activity.
%
% PART A. Models of the target-swap effect d (per unit, 10-fold CV over layouts, no intercept):
%   OBJ        a cos(theta) + b sin(theta)                       relative T-D direction only
%   OBJ+LOC    OBJ, with its coefficients varying linearly with layout position (6 params):
%              RF-free test of location dependence at fixed direction
%   FIELD      g [F(arm 1) - F(arm 2)], F = Gaussian attention-gain field (centre and width
%              fitted inside the training folds from a grid; RF-free)
%   FIELD+OBJ  both
%   RF         g [W(arm 1) - W(arm 2)], W = THINGS RF (centre, size) weighted arm length
%   RF+OBJ     both
% PART B. Shared part: does s_late contain an attentional-field term beyond the stimulus
%   drive measured in the visual window?  s_late = a + b s_vis [+ h (F1 + F2)/2], with F the
%   field fitted to d in the training folds.
% PART C. Fitted field centre vs THINGS RF; relation to the AFA object/field labels.
% Output: <resultsDir>/attentional_field/pub/object_vs_field/

nFold = 10;  nBoot = 10000;  nShuf = 10000;
winVis = [40 100];  winLate = [300 500];
PPD = [22.85 25.86];  mkS = 'FN';
gx = -6:1:6;  [GX, GY] = meshgrid(gx, gx);  CAND = [GX(:), GY(:)];  WID = [1.5 3 6];
nC = size(CAND, 1) * numel(WID);
cfg0 = config();
outDir = fullfile(cfg0.resultsDir, 'attentional_field', 'pub', 'object_vs_field');
if ~exist(outDir, 'dir'), mkdir(outDir); end
Ua = load(fullfile(cfg0.resultsDir, 'attentional_field', 'pub', 'AFA_units.mat')).Units;

%% Data
U = struct([]);  GEO = cell(2, 1);
for m = 1:2
    if m == 1, cfg = config_figaro(); else, cfg = config(); end
    B = load(fullfile(cfg.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', mkS(m))), 'OUT').OUT;
    RFrange = B.RFrange(:);  nSites = numel(RFrange);
    tallFile = fullfile(cfg.matDir, sprintf('Tall_IT_lines_%s.mat', mkS(m)));
    AC = load(tallFile, 'ALLCOORDS').ALLCOORDS;
    QT = B.QuartetTable;  sr = double(QT.stimRef(:));  th = double(QT.targetDirDeg(:));  nQ = numel(sr);
    tt = linspace(0, 1, 60).';
    [P1, P2] = deal(cell(nQ, 1));  [m1, m2, L] = deal(nan(nQ, 2));
    for q = 1:nQ
        g = AC.(sprintf('stim_%d', sr(q)));  g2 = AC.(sprintf('stim_%d', sr(q) + 1));
        assert(norm(double(g.t_fig(:)) - double(g2.t_back(:))) < 1e-6, 'stimRef+1 is not the target swap');
        s0 = double(g.s(:)') / PPD(m);  a1 = double(g.t_fig(:)') / PPD(m);  a2 = double(g.t_back(:)') / PPD(m);
        P1{q} = s0 + tt .* (a1 - s0);  P2{q} = s0 + tt .* (a2 - s0);
        m1(q, :) = mean(P1{q});  m2(q, :) = mean(P2{q});  L(q, :) = [norm(a1 - s0), norm(a2 - s0)];
    end
    % Gaussian field candidates: F(q, c) = Gaussian-weighted length of each arm
    % Same machinery attached to the object: the field centre is an offset from the layout
    % centre (Fo) or from the vertex (Fv), so the field moves with the layout. Equal
    % complexity; only the reference frame differs (screen vs object).
    cenQ = (m1 + m2) / 2;  vtxQ = cell2mat(cellfun(@(p) p(1, :), P1, 'UniformOutput', false));
    [F1, F2, Fo1, Fo2, Fv1, Fv2, GV] = deal(nan(nQ, nC));  k = 0;
    gw = @(P, c, w) mean(exp(-sum((P - c).^2, 2) / (2 * w^2)));
    for w = WID
        for c = 1:size(CAND, 1)
            k = k + 1;
            for q = 1:nQ
                F1(q, k) = gw(P1{q}, CAND(c, :), w) * L(q, 1);             F2(q, k) = gw(P2{q}, CAND(c, :), w) * L(q, 2);
                Fo1(q, k) = gw(P1{q}, cenQ(q, :) + CAND(c, :), w) * L(q, 1); Fo2(q, k) = gw(P2{q}, cenQ(q, :) + CAND(c, :), w) * L(q, 2);
                Fv1(q, k) = gw(P1{q}, vtxQ(q, :) + CAND(c, :), w) * L(q, 1); Fv2(q, k) = gw(P2{q}, vtxQ(q, :) + CAND(c, :), w) * L(q, 2);
                GV(q, k) = gw(vtxQ(q, :), CAND(c, :), w);                      % screen-fixed weight at the junction
            end
        end
    end
    % location-free shape descriptors and unique-layout id (monkey F shows each of 18 layouts 3 times)
    v1 = cell2mat(cellfun(@(p) p(end, :) - p(1, :), P1, 'UniformOutput', false));
    v2 = cell2mat(cellfun(@(p) p(end, :) - p(1, :), P2, 'UniformOutput', false));
    ang = acosd(sum(v1 .* v2, 2) ./ (vecnorm(v1, 2, 2) .* vecnorm(v2, 2, 2)));
    vtx = cell2mat(cellfun(@(p) p(1, :), P1, 'UniformOutput', false));
    [~, ~, grp] = unique(round([vtx, v1, v2] * 4) / 4, 'rows');
    GEO{m} = struct('P1', {P1}, 'P2', {P2}, 'm1', m1, 'm2', m2, 'L', L, 'th', th, 'cen', (m1 + m2) / 2, 'F1', F1, 'F2', F2, 'sr', sr, ...
                    'DFo', Fo1 - Fo2, 'DFv', Fv1 - Fv2, 'GV', GV, ...
                    'sep', vecnorm(m1 - m2, 2, 2), 'ang', ang, 'grp', grp);
    % responses
    R3 = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, sprintf('SNR_capsules_%s_d12.mat', mkS(m))), mkS(m), 'cfg', cfg);
    Rs.meanAct = R3.meanAct(RFrange, :, :);  Rs.meanSqAct = R3.meanSqAct(RFrange, :, :);
    if isvector(R3.nTrials), Rs.nTrials = R3.nTrials(:);
    elseif ismatrix(R3.nTrials) && size(R3.nTrials, 1) >= max(RFrange), Rs.nTrials = R3.nTrials(RFrange, :);
    else, Rs.nTrials = R3.nTrials;
    end
    SNR = compute_snr_per_color_sites(Rs, load(tallFile, 'Tall_IT').Tall_IT, (1:nSites).', 'Verbose', false);
    RH = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, sprintf('Resp_capsules_%s_d12.mat', mkS(m))), mkS(m), 'cfg', cfg);
    tc = mean(double(RH.timeWindows), 2);  vb = tc >= winVis(1) & tc < winVis(2);  lb = tc >= winLate(1) & tc < winLate(2);
    RF = load(fullfile(cfg0.matDir, sprintf('THINGS_RF1s_%s.mat', mkS(m))), 'all_centrex', 'all_centrey', 'all_szx');
    for r = find(Ua.monkey == m).'
        ch = Ua.chan(r);  iS = find(RFrange == ch);  mu = SNR.muSpont(iS);  sd = SNR.sdSpont(iS);
        late = (double(squeeze(Rs.meanAct(iS, :, 3))).' - mu) / sd;
        hv = (mean(double(squeeze(RH.meanAct(ch, :, vb))), 2) - mu) / sd;
        hl = (mean(double(squeeze(RH.meanAct(ch, :, lb))), 2) - mu) / sd;
        [dL, sL] = swap_shared(late, sr);  [dV, sV] = swap_shared(hv, sr);
        rf = [RF.all_centrex(ch), RF.all_centrey(ch)] / PPD(m);  rs = RF.all_szx(ch) / PPD(m);
        E = struct('monkey', m, 'chan', ch, 'prefDeg', Ua.prefDeg(r), 'objFrac', Ua.objFrac(r), ...
            'dL', dL, 'sL', sL, 'dV', dV, 'sV', sV, 'rf', rf, 'rfSize', rs, 'chkLate', corr(late, hl, 'rows', 'complete'));
        % time course (10 ms bins): target-swap effect in the unit's preferred direction and the
        % shared-part gradient along its preferred axis; used to place the visual window
        A = (double(squeeze(RH.meanAct(ch, :, :))) - mu) / sd;
        Rt1 = (A(sr, :) + A(sr + 4, :)) / 2;  Rt2 = (A(sr + 1, :) + A(sr + 5, :)) / 2;
        wpd = cosd(th - Ua.prefDeg(r));  xc = ((m1 + m2) / 2) * [cosd(Ua.prefDeg(r)); sind(Ua.prefDeg(r))];
        E.tcSwap = mean((Rt1 - Rt2) .* wpd) / mean(wpd.^2);
        bb = [ones(nQ, 1), xc] \ ((Rt1 + Rt2) / 2);  E.tcGrad = bb(2, :);  E.tcT = tc.';
        if isempty(U), U = E; else, U(end + 1) = E; end %#ok<AGROW>
    end
end
nU = numel(U);  mk = [U.monkey].';  isO = [U.objFrac].' > 0.5;
tcT = U(1).tcT;  TCswap = vertcat(U.tcSwap);  TCgrad = vertcat(U.tcGrad);
lateLvl = mean(mean(TCswap(:, tcT >= winLate(1) & tcT < winLate(2)), 2));
onset = tcT(find(mean(TCswap) > 0.25 * lateLvl & tcT > 0, 1));
fprintf('target-swap effect: %.0f%% of its late level in the visual window; reaches 25%% at %.0f ms\n', ...
    100 * mean(mean(TCswap(:, tcT >= winVis(1) & tcT < winVis(2)), 2)) / lateLvl, onset);
hasRF = arrayfun(@(u) all(isfinite(u.rf)) && isfinite(u.rfSize) && u.rfSize > 0, U).';
fprintf('%d units (F %d, N %d), %d with RF; late window check r(3-bin, 10-ms file) median %.3f\n', nU, nnz(mk == 1), nnz(mk == 2), nnz(hasRF), median([U.chkLate]));

%% PART A: models of the target-swap effect
mNames = {'OBJ', 'OBJ3', 'OBJ+SHAPE', 'OBJ+SHAPE+LOC', 'FIELD', 'FIELD+OBJ', 'OBJFIELD-centre', 'OBJFIELD-vertex', 'RF', 'RF+OBJ'};
iRF = 9;                                             % models from here on need a THINGS RF
R2 = nan(nU, numel(mNames));  R2j = nan(nU, 2);   % junction control: JUNC, FIELD+JUNC  R2vis = nan(nU, 2);  cHat = nan(nU, 2);  wHat = nan(nU, 1);
rng(3, 'twister');
folds = cell(2, 1);
for m = 1:2                                          % folds over unique layouts (repeats stay together)
    nG = max(GEO{m}.grp);  fa = mod(randperm(nG), nFold) + 1;  folds{m} = fa(GEO{m}.grp).';
end
fprintf('unique layouts: F %d, N %d\n', max(GEO{1}.grp), max(GEO{2}.grp));
for u = 1:nU
    G = GEO{mk(u)};  f = folds{mk(u)};  d = U(u).dL;  th = G.th;  c = G.cen;
    Xobj = [cosd(th), sind(th)];
    sepZ = (G.sep - mean(G.sep)) / std(G.sep);  angZ = (G.ang - mean(G.ang)) / std(G.ang);
    Xobj3 = [Xobj, cosd(3 * th), sind(3 * th)];
    Xshape = [Xobj3, Xobj .* sepZ, Xobj .* angZ];                    % direction x location-free shape
    Xshloc = [Xshape, Xobj .* c(:, 1), Xobj .* c(:, 2)];            % + location
    DF = G.F1 - G.F2;
    R2(u, 1) = cv_lin(d, Xobj, f, nFold);
    R2(u, 2) = cv_lin(d, Xobj3, f, nFold);
    R2(u, 3) = cv_lin(d, Xshape, f, nFold);
    R2(u, 4) = cv_lin(d, Xshloc, f, nFold);
    R2(u, 5) = cv_field(d, DF, [], f, nFold);
    R2(u, 6) = cv_field(d, DF, Xobj, f, nFold);
    R2(u, 7) = cv_field(d, G.DFo, [], f, nFold);
    R2(u, 8) = cv_field(d, G.DFv, [], f, nFold);
    R2j(u, :) = [cv_junc(d, G.GV, th, DF, f, nFold, false), cv_junc(d, G.GV, th, DF, f, nFold, true)];
    R2vis(u, :) = [cv_lin(U(u).dV, Xobj, f, nFold), cv_field(U(u).dV, DF, [], f, nFold)];
    kb = best_cand(d, DF, true(size(d)), []);
    [cHat(u, :), wHat(u)] = cand_xy(kb, CAND, WID);
    if hasRF(u)
        W = rf_weights(G, U(u).rf, U(u).rfSize);
        R2(u, 9) = cv_lin(d, W(:, 1) - W(:, 2), f, nFold);
        R2(u, 10) = cv_lin(d, [W(:, 1) - W(:, 2), Xobj], f, nFold);
    end
end
Wb = boot_w(mk, nBoot);  WbRF = boot_w(mk(hasRF), nBoot);
popCI = @(v, W) prctile((W.' * v) / size(v, 1), [2.5 97.5]);

%% PART B: shared part, stimulus drive vs attentional field
R2s = nan(nU, 3);  hCoef = nan(nU, 1);  gCoef = nan(nU, 1);
for u = 1:nU
    G = GEO{mk(u)};  f = folds{mk(u)};  s = U(u).sL;  sv = U(u).sV;  d = U(u).dL;
    R2s(u, 1) = cv_lin(s, [ones(size(s)), sv], f, nFold, true);
    [R2s(u, 2), R2s(u, 3)] = cv_shared_field(s, sv, d, G.F1, G.F2, f, nFold);
    kb = best_cand(d, G.F1 - G.F2, true(size(d)), []);
    X = [ones(size(s)), sv, (G.F1(:, kb) + G.F2(:, kb)) / 2];  b = X \ s;  hCoef(u) = b(3);
    gCoef(u) = (G.F1(:, kb) - G.F2(:, kb)) \ d;
end
% shared gradient along the preferred axis (layout centre), visual vs late
% AFA-style slope: the quantity the AFA classifier sees. Layouts within +/-30 deg of the
% preferred (or anti-preferred) direction; the shared part is placed at both arm positions
% along the preferred axis (as the preferred and anti-preferred points of the AFA plot)
afaV = nan(nU, 1);  afaL = nan(nU, 1);
for u = 1:nU
    G = GEO{mk(u)};  up = [cosd(U(u).prefDeg), sind(U(u).prefDeg)];
    ad = mod(G.th - U(u).prefDeg + 180, 360) - 180;  sel = abs(ad) <= 30 | abs(ad) >= 150;
    xx = [G.m1(sel, :) * up.'; G.m2(sel, :) * up.'];
    p = polyfit(xx, [U(u).sV(sel); U(u).sV(sel)], 1);  afaV(u) = p(1);
    p = polyfit(xx, [U(u).sL(sel); U(u).sL(sel)], 1);  afaL(u) = p(1);
end
gradV = nan(nU, 1);  gradL = nan(nU, 1);
for u = 1:nU
    x = GEO{mk(u)}.cen * [cosd(U(u).prefDeg); sind(U(u).prefDeg)];
    b = [ones(size(x)) x] \ U(u).sV;  gradV(u) = b(2);  b = [ones(size(x)) x] \ U(u).sL;  gradL(u) = b(2);
end

%% PART C: fitted field centre vs THINGS RF
rfAll = vertcat(U.rf);  k = find(hasRF);
dObs = median(vecnorm(cHat(k, :) - rfAll(k, :), 2, 2));
dNull = nan(nShuf, 1);  rng(5, 'twister');
for p = 1:nShuf
    kp = k;
    for m = 1:2, km = find(mk(k) == m); kp(km) = k(km(randperm(numel(km)))); end
    dNull(p) = median(vecnorm(cHat(k, :) - rfAll(kp, :), 2, 2));
end
% field centre along the preferred axis vs fixation (all units)
uPref = [cosd([U.prefDeg].'), sind([U.prefDeg].')];
cAlong = sum(cHat .* uPref, 2);  rfAlong = sum(rfAll .* uPref, 2);

%% Thought experiment: same T-D direction (within 45 deg of preferred), different location
% effect relative to what relative direction alone predicts (OBJ fit on all layouts):
% 1 = exactly as the T-D direction predicts, wherever the layout is
binE = -5:1.25:5;  nB = numel(binE) - 1;  TEfix = nan(nU, nB);  TErf = nan(nU, nB);  objAmp = nan(nU, 1);
for u = 1:nU
    G = GEO{mk(u)};  Xo = [cosd(G.th), sind(G.th)];  bo = Xo \ U(u).dL;  objAmp(u) = hypot(bo(1), bo(2));
    pref = atan2d(bo(2), bo(1));  pred = Xo * bo;
    sel = cosd(G.th - pref) > cosd(45);  d = U(u).dL(sel);
    if nnz(sel) < 6, continue; end
    dn = d ./ pred(sel);                                      % pred >= 0.7 x amplitude here
    up = [cosd(pref), sind(pref)];
    xT = G.m1(sel, :) * up.';                                 % target-arm midpoint along the preferred axis
    TEfix(u, :) = bin_mean(xT, dn, binE);
    if hasRF(u), TErf(u, :) = bin_mean(xT - U(u).rf * up.', dn, binE); end
end

%% Report
fid = fopen(fullfile(outDir, 'object_vs_field_stats.txt'), 'w');
pr = @(varargin) cellfun(@(ff) fprintf(ff, varargin{:}), {1, fid}, 'UniformOutput', false);
pr('OBJECT-ORIENTED vs ATTENTIONAL FIELD (lines, IT, %d direction-tuned units: F %d, N %d; %d with THINGS RF)\n', nU, nnz(mk == 1), nnz(mk == 2), nnz(hasRF));
pr('late %d-%d ms, visual %d-%d ms; d = target-swap effect per layout (colours averaged); %d-fold CV over layouts\n\n', winLate, winVis, nFold);
pr('Time course: the target-swap effect (preferred direction) is %.0f%% of its late level at %d-%d ms and reaches 25%% at %.0f ms\n\n', ...
   100 * mean(mean(TCswap(:, tcT >= winVis(1) & tcT < winVis(2)), 2)) / lateLvl, winVis, onset);
pr('A. TARGET-SWAP EFFECT: population CV R2 (mean [95%% CI], units improved vs OBJ)\n');
for j = 1:numel(mNames)
    sel = ternary(j >= iRF, hasRF, true(nU, 1));  v = R2(sel, j);  ci = popCI(v, ternary(j >= iRF, WbRF, Wb));
    pr('   %-10s %.3f [%.3f, %.3f]  (n = %d)\n', mNames{j}, mean(v), ci, nnz(sel));
end
cmp = {5, 7, 'KEY: screen-fixed field vs object-centred field (centre frame)'; 5, 8, 'KEY: screen-fixed field vs object-centred field (vertex frame)'; ...
       5, 1, 'screen-fixed field vs relative direction (FIELD - OBJ)'; 7, 1, 'object-centred field vs relative direction'; ...
       6, 5, 'relative direction beyond the screen field (FIELD+OBJ - FIELD)'; 2, 1, 'third harmonic of direction (OBJ3 - OBJ)'; ...
       3, 2, 'location-free shape terms (OBJ+SHAPE - OBJ3)'; 4, 3, 'location at fixed direction and shape (OBJ+SHAPE+LOC - OBJ+SHAPE)'; ...
       9, 1, 'THINGS-RF field vs relative direction (RF - OBJ)'; 10, 9, 'relative direction beyond the RF field (RF+OBJ - RF)'; ...
       10, 1, 'RF field beyond relative direction (RF+OBJ - OBJ)'; 5, 9, 'free screen field vs THINGS-RF field (FIELD - RF)'};
for j = 1:size(cmp, 1)
    a = cmp{j, 1};  b = cmp{j, 2};  sel = ternary(a >= iRF || b >= iRF, hasRF, true(nU, 1));
    dv = R2(sel, a) - R2(sel, b);  ci = popCI(dv, ternary(a >= iRF || b >= iRF, WbRF, Wb));
    pr('   %-58s %+.3f [%+.3f, %+.3f]; %d / %d units improve; sign test p = %.2g\n', cmp{j, 3}, mean(dv), ci, nnz(dv > 0), numel(dv), signtest(dv));
end
pr('   Junction (depth-order) control: screen-fixed junction x direction model CV R2 %.3f [%.3f, %.3f]; arm field + junction %.3f\n', ...
   mean(R2j(:, 1)), popCI(R2j(:, 1), Wb), mean(R2j(:, 2)));
dv = R2(:, 5) - R2j(:, 1);  ci = popCI(dv, Wb);
pr('      arm field vs junction model: %+.3f [%+.3f, %+.3f]; %d / %d units; sign test p = %.2g\n', mean(dv), ci, nnz(dv > 0), nU, signtest(dv));
dv = R2j(:, 2) - R2j(:, 1);  ci = popCI(dv, Wb);
pr('      arm field beyond the junction model: %+.3f [%+.3f, %+.3f]; %d / %d units; sign test p = %.2g\n', mean(dv), ci, nnz(dv > 0), nU, signtest(dv));
pr('   visual window (40-100 ms) sanity check: CV R2 OBJ %.3f, FIELD %.3f (target effect should be absent)\n', mean(R2vis));
for m = 1:2
    s = mk == m;
    pr('   monkey %s: OBJ %.3f  OBJ3 %.3f  OBJ+SHAPE %.3f  OBJ+SHAPE+LOC %.3f  FIELD %.3f  FIELD+OBJ %.3f  OBJFIELD-c %.3f  OBJFIELD-v %.3f\n', ...
       mkS(m), mean(R2(s, 1:8)));
    pr('      screen field beats object-centred field (centre / vertex) in %d / %d and %d / %d units; sign test p = %.2g / %.2g\n', ...
       nnz(R2(s, 5) > R2(s, 7)), nnz(s), nnz(R2(s, 5) > R2(s, 8)), nnz(s), signtest(R2(s, 5) - R2(s, 7)), signtest(R2(s, 5) - R2(s, 8)));
end
pr('\n   Thought experiment (target within 45 deg of preferred; effect / relative-direction prediction, 1 = location does not matter):\n');
pr('   position bin centres (deg):        %s\n', sprintf('%6.2f', binE(1:end - 1) + 0.625));
pr('   vs fixation, mean:                 %s\n', sprintf('%6.2f', mean(TEfix, 'omitnan')));
pr('   vs fixation, n units:              %s\n', sprintf('%6d', sum(isfinite(TEfix))));
pr('   vs THINGS RF centre, mean:         %s\n', sprintf('%6.2f', mean(TErf, 'omitnan')));
pr('   vs THINGS RF centre, n units:      %s\n', sprintf('%6d', sum(isfinite(TErf))));
pr('\nB. SHARED PART (late) vs stimulus drive (visual window) and attentional field\n');
pr('   CV R2: visual only %.3f; visual + field term (fitted on d) %.3f; field term alone %.3f\n', mean(R2s));
dv = R2s(:, 2) - R2s(:, 1);  ci = popCI(dv, Wb);
pr('   gain from the field term: %+.3f [%+.3f, %+.3f]; %d / %d units improve; sign test p = %.2g\n', mean(dv), ci, nnz(dv > 0), nU, signtest(dv));
pr('   field coefficient in shared part h vs in swap effect g: median h %+.3f, median g %+.3f; Spearman(h, g) = %+.2f\n', ...
   median(hCoef), median(gCoef), corr(hCoef, gCoef, 'Type', 'Spearman'));
pr('   shared gradient along preferred axis (z/deg): visual %+.3f, late %+.3f (medians); r(visual, late) = %+.2f\n', median(gradV), median(gradL), corr(gradV, gradL, 'Type', 'Spearman'));
pr('      AFA object: visual %+.3f late %+.3f | AFA field: visual %+.3f late %+.3f\n', median(gradV(isO)), median(gradL(isO)), median(gradV(~isO)), median(gradL(~isO)));
pr('      class difference: visual p = %.3g, late p = %.3g (rank-sum)\n', ranksum(gradV(isO), gradV(~isO)), ranksum(gradL(isO), gradL(~isO)));
pr('      gradient vs THINGS RF along preferred axis: visual rho = %+.2f, late rho = %+.2f\n', corr(gradV(hasRF), rfAlong(hasRF), 'Type', 'Spearman'), corr(gradL(hasRF), rfAlong(hasRF), 'Type', 'Spearman'));
pr('   AFA-style shared slope (the quantity behind the AFA labels; +/-30 deg layouts, arm positions):\n');
pr('      visual: AFA object %+.3f, AFA field %+.3f z/deg (p = %.2g); late: %+.3f vs %+.3f (p = %.2g); r(visual, late) = %+.2f\n', ...
   median(afaV(isO)), median(afaV(~isO)), ranksum(afaV(isO), afaV(~isO)), median(afaL(isO)), median(afaL(~isO)), ranksum(afaL(isO), afaL(~isO)), corr(afaV, afaL, 'Type', 'Spearman'));
pr('      vs THINGS RF along preferred axis: visual rho = %+.2f, late rho = %+.2f\n', corr(afaV(hasRF), rfAlong(hasRF), 'Type', 'Spearman'), corr(afaL(hasRF), rfAlong(hasRF), 'Type', 'Spearman'));
pr('\nC. FIELD CENTRE vs THINGS RF (%d units)\n', nnz(hasRF));
pr('   median distance fitted centre - own RF %.2f deg; shuffled RFs %.2f deg; p = %.4f\n', dObs, median(dNull), mean(dNull <= dObs));
pr('   Spearman x: %+.2f, y: %+.2f; along preferred axis: field centre median %+.2f deg, RF %+.2f deg, rho = %+.2f\n', ...
   corr(cHat(k, 1), rfAll(k, 1), 'Type', 'Spearman'), corr(cHat(k, 2), rfAll(k, 2), 'Type', 'Spearman'), median(cAlong), median(rfAlong(k)), corr(cAlong(k), rfAlong(k), 'Type', 'Spearman'));
pr('   fitted field width: %s units at %s deg\n', mat2str(arrayfun(@(w) nnz(abs(wHat - w) < 1e-9), WID)), mat2str(WID));
pr('\nD. RELATION TO THE AFA LABELS (object %d, field %d)\n', nnz(isO), nnz(~isO));
idx = {R2(:, 5) - R2(:, 1), 'FIELD - OBJ'; R2(:, 4) - R2(:, 3), 'LOC gain'; R2(:, 6) - R2(:, 5), 'FIELD+OBJ - FIELD'};
for j = 1:3
    v = idx{j, 1};
    pr('   %-18s AFA object median %+.3f, AFA field %+.3f, p = %.3f; Spearman with objFrac %+.2f\n', idx{j, 2}, median(v(isO)), median(v(~isO)), ...
       ranksum(v(isO), v(~isO)), corr(v, [U.objFrac].', 'Type', 'Spearman'));
end
fclose(fid);
save(fullfile(outDir, 'object_vs_field.mat'), 'U', 'GEO', 'mNames', 'R2', 'R2vis', 'R2s', 'cHat', 'wHat', 'hCoef', 'gCoef', 'gradV', 'gradL', ...
     'dNull', 'dObs', 'cAlong', 'rfAlong', 'TEfix', 'TErf', 'binE', 'mk', 'isO', 'hasRF', 'CAND', 'WID', 'winVis', 'winLate', 'objAmp', 'folds', 'iRF', 'tcT', 'TCswap', 'TCgrad', 'onset', 'afaV', 'afaL', 'R2j');

%% =====================================================================================
function o = ternary(c, a, b), if c, o = a; else, o = b; end, end

function [d, s] = swap_shared(act, sr)
R1 = (act(sr) + act(sr + 4)) / 2;  R2 = (act(sr + 1) + act(sr + 5)) / 2;
d = R1 - R2;  s = (R1 + R2) / 2;
end

function r2 = cv_lin(y, X, f, nFold, centred)
if nargin < 5, centred = false; end
ok = isfinite(y);  sse = 0;  sst = 0;
for k = 1:nFold
    tr = ok & f ~= k;  te = ok & f == k;  if ~any(te), continue; end
    b = X(tr, :) \ y(tr);  sse = sse + sum((y(te) - X(te, :) * b).^2);
    if centred, sst = sst + sum((y(te) - mean(y(tr))).^2); else, sst = sst + sum(y(te).^2); end
end
r2 = 1 - sse / sst;
end

function [kb, sse] = best_cand(y, DF, tr, Xextra)
% best Gaussian-field candidate on the training rows (least squares, optional extra regressors)
nC = size(DF, 2);  sse = inf(1, nC);  yt = y(tr);
for c = 1:nC
    X = [DF(tr, c), Xextra];  b = X \ yt;  sse(c) = sum((yt - X * b).^2);
end
[~, kb] = min(sse);
end

function r2 = cv_junc(y, GV, th, DF, f, nFold, withField)
% Depth-order (junction) control: a direction-tuned response located at the junction and
% weighted by a screen-fixed Gaussian (same grid), optionally on top of the arm-based field
ok = isfinite(y);  sse = 0;  sst = 0;  C2 = [cosd(th), sind(th)];
for k = 1:nFold
    tr = ok & f ~= k;  te = ok & f == k;  if ~any(te), continue; end
    Xf = [];  if withField, kf = best_cand(y, DF, tr, []); Xf = DF(:, kf); end
    best = inf;  kj = 1;
    for c = 1:size(GV, 2)
        if nnz(GV(tr, c) > 0.1) < 0.2 * nnz(tr), continue; end      % the field must reach the junction in >= 20% of layouts
        X = [Xf, GV(:, c) .* C2];  b = X(tr, :) \ y(tr);  e = sum((y(tr) - X(tr, :) * b).^2);
        if e < best, best = e; kj = c; end
    end
    X = [Xf, GV(:, kj) .* C2];  b = X(tr, :) \ y(tr);
    sse = sse + sum((y(te) - X(te, :) * b).^2);  sst = sst + sum(y(te).^2);
end
r2 = 1 - sse / sst;
end

function r2 = cv_field(y, DF, Xobj, f, nFold)
ok = isfinite(y);  sse = 0;  sst = 0;
for k = 1:nFold
    tr = ok & f ~= k;  te = ok & f == k;  if ~any(te), continue; end
    Xe = [];  if ~isempty(Xobj), Xe = Xobj(tr, :); end
    kb = best_cand(y, DF, tr, Xe);
    X = [DF(:, kb), Xobj];  b = X(tr, :) \ y(tr);
    sse = sse + sum((y(te) - X(te, :) * b).^2);  sst = sst + sum(y(te).^2);
end
r2 = 1 - sse / sst;
end

function [r2vf, r2f] = cv_shared_field(s, sv, d, F1, F2, f, nFold)
% shared part: visual + field term (field chosen from d on the training folds), and field alone
ok = isfinite(s) & isfinite(sv);  [sse1, sse2, sst] = deal(0);
for k = 1:nFold
    tr = ok & f ~= k;  te = ok & f == k;  if ~any(te), continue; end
    kb = best_cand(d, F1 - F2, tr & isfinite(d), []);
    fs = (F1(:, kb) + F2(:, kb)) / 2;
    X = [ones(size(s)), sv, fs];  b = X(tr, :) \ s(tr);  sse1 = sse1 + sum((s(te) - X(te, :) * b).^2);
    X = [ones(size(s)), fs];      b = X(tr, :) \ s(tr);  sse2 = sse2 + sum((s(te) - X(te, :) * b).^2);
    sst = sst + sum((s(te) - mean(s(tr))).^2);
end
r2vf = 1 - sse1 / sst;  r2f = 1 - sse2 / sst;
end

function [c, w] = cand_xy(kb, CAND, WID)
nP = size(CAND, 1);  iw = ceil(kb / nP);  ic = kb - (iw - 1) * nP;  c = CAND(ic, :);  w = WID(iw);
end

function W = rf_weights(G, rf, sz)
nQ = numel(G.P1);  W = nan(nQ, 2);
for q = 1:nQ
    W(q, 1) = mean(exp(-sum((G.P1{q} - rf).^2, 2) / (2 * sz^2))) * G.L(q, 1);
    W(q, 2) = mean(exp(-sum((G.P2{q} - rf).^2, 2) / (2 * sz^2))) * G.L(q, 2);
end
end

function v = bin_mean(x, y, e)
v = nan(1, numel(e) - 1);
for b = 1:numel(e) - 1, s = x >= e(b) & x < e(b + 1); if nnz(s) >= 2, v(b) = mean(y(s)); end, end
end

function W = boot_w(mkS, B)
n = numel(mkS);  W = zeros(n, B);
for m = unique(mkS(:)).'
    k = find(mkS == m);
    for b = 1:B, W(:, b) = W(:, b) + accumarray(k(randi(numel(k), numel(k), 1)), 1, [n 1]); end
end
end
