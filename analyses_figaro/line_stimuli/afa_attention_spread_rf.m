%% afa_attention_spread_rf.m
% RF-aware test of how far attention spreads beyond the target object (IT, lines
% dataset, the 141 direction-tuned units of afa_pub_figure.m; the 100 with a THINGS RF).
%
% Data   attentional component only: for each image, d = response(target = arm 1)
%        - response(target = arm 2) (stimulus k and its target-swapped partner k+1;
%        visual drive cancels). Late window, z-scored to spontaneous activity.
% Model  attention covers the target arm and spills over to the distractor arm with a
%        Gaussian fall-off of width sigma_att (distance to the target-arm centreline):
%            A(p) = 1 on the target arm, exp(-dist(p, target)^2 / (2 sigma_att^2)) on the distractor
%        gain(target) = sum over both arms of RF(p) * A(p) (Gaussian RF at the THINGS
%        centre, sigma = THINGS size, arm length weighted);  d_pred = g * [gain(arm 1) - gain(arm 2)].
%        sigma_att = 0: attention confined to the target object. Large sigma_att: attention
%        covers both objects, the target swap changes nothing (d_pred -> 0).
% Fit    g per unit and sigma_att; 10-fold cross-validation over stimulus geometries
%        (colour-swapped copies kept in the same fold); CV R2 = 1 - SSE / sum(d^2).
% Tests  population CV R2 vs sigma_att (unit bootstrap within monkey); best sigma_att per
%        unit; RF shuffle within monkey (keeps the RF distribution, breaks unit-RF
%        pairing); RF size fixed at 2 and 4 deg; relation to the AFA object/field labels.
% Output <resultsDir>/attentional_field/pub/attention_spread/

SIG = [0 0.25 0.5 1 2 4 8 16];  nSig = numel(SIG);
nFold = 10;  nShuf = 1000;  nBoot = 10000;  timeBin = 3;
PPD = struct('F', 22.85, 'N', 25.86);
cfg0 = config();
outDir = fullfile(cfg0.resultsDir, 'attentional_field', 'pub', 'attention_spread');
if ~exist(outDir, 'dir'), mkdir(outDir); end
Uafa = load(fullfile(cfg0.resultsDir, 'attentional_field', 'pub', 'AFA_units.mat')).Units;

U = struct('monkey', {}, 'chan', {}, 'objFrac', {}, 'd', {}, 'grp', {}, 'rf', {}, 'rfSize', {});
GEO = cell(2, 1);                                % per monkey: arm points of every image (odd stimuli)
for iMonkey = 1:2
    if iMonkey == 1, mkS = 'F'; cfg = config_figaro(); else, mkS = 'N'; cfg = config(); end
    ppd = PPD.(mkS);
    BASE = load(fullfile(cfg.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', mkS)), 'OUT').OUT;
    RFrange = BASE.RFrange(:);  nSites = numel(RFrange);
    tallFile = fullfile(cfg.matDir, sprintf('Tall_IT_lines_%s.mat', mkS));
    AC = load(tallFile, 'ALLCOORDS').ALLCOORDS;  nStim = numel(fieldnames(AC));
    odd = (1:2:nStim).';  nImg = numel(odd);
    t = linspace(0, 1, 60).';  P1 = cell(nImg, 1);  P2 = P1;  L = nan(nImg, 2);
    for i = 1:nImg
        g1 = AC.(sprintf('stim_%d', odd(i)));  g2 = AC.(sprintf('stim_%d', odd(i) + 1));
        assert(norm(double(g1.t_fig(:)) - double(g2.t_back(:))) < 1e-6, 'stimuli %d/%d are not a target swap', odd(i), odd(i) + 1);
        s = double(g1.s(:)') / ppd;  a1 = double(g1.t_fig(:)') / ppd;  a2 = double(g1.t_back(:)') / ppd;
        P1{i} = s + t .* (a1 - s);  P2{i} = s + t .* (a2 - s);  L(i, :) = [norm(a1 - s), norm(a2 - s)];
        % distance of each point on one arm to the other arm's centreline (segment)
        D12{i} = seg_dist(P1{i}, s, a2);  D21{i} = seg_dist(P2{i}, s, a1); %#ok<SAGROW>
    end
    % unique-layout id: colour copies and repeated presentations of the same layout share it
    % (monkey F shows each of its 18 layouts 3 times), so CV folds never split a layout
    geo = cell2mat(cellfun(@(a, b) [a(1, :), a(end, :), b(end, :)], P1, P2, 'UniformOutput', false));
    [~, ~, grp] = unique(round(geo * 4) / 4, 'rows');
    GEO{iMonkey} = struct('P1', {P1}, 'P2', {P2}, 'D12', {D12}, 'D21', {D21}, 'L', L, 'grp', grp, 'odd', odd);
    clear D12 D21
    R3_full = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, sprintf('SNR_capsules_%s_d12.mat', mkS)), mkS, 'cfg', cfg);
    R3.meanAct = R3_full.meanAct(RFrange, :, :);  R3.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
    if isvector(R3_full.nTrials), R3.nTrials = R3_full.nTrials(:);
    elseif ismatrix(R3_full.nTrials) && size(R3_full.nTrials, 1) >= max(RFrange), R3.nTrials = R3_full.nTrials(RFrange, :);
    else, R3.nTrials = R3_full.nTrials;
    end
    SNR = compute_snr_per_color_sites(R3, load(tallFile, 'Tall_IT').Tall_IT, (1:nSites).', 'Verbose', false);
    RF = load(fullfile(cfg0.matDir, sprintf('THINGS_RF1s_%s.mat', mkS)), 'all_centrex', 'all_centrey', 'all_szx');
    for r = find(Uafa.monkey == iMonkey).'
        ch = Uafa.chan(r);  iS = find(RFrange == ch);
        rf = [RF.all_centrex(ch), RF.all_centrey(ch)] / ppd;  sz = RF.all_szx(ch) / ppd;
        if ~(all(isfinite(rf)) && isfinite(sz) && sz > 0), continue; end
        act = (double(squeeze(R3.meanAct(iS, :, timeBin))).' - SNR.muSpont(iS)) / SNR.sdSpont(iS);
        U(end + 1) = struct('monkey', iMonkey, 'chan', ch, 'objFrac', Uafa.objFrac(r), 'd', act(odd) - act(odd + 1), ...
                            'grp', grp, 'rf', rf, 'rfSize', sz); %#ok<SAGROW>
    end
end
nU = numel(U);  mk = [U.monkey].';  isO = [U.objFrac].' > 0.5;
fprintf('%d units with an RF (F %d, N %d)\n', nU, nnz(mk == 1), nnz(mk == 2));

%% Predictions for every RF (own and, for the shuffle, every other unit's of the same monkey)
% PRED{u}{v} = nImg x nSig prediction of unit u's stimulus set with unit v's RF (same monkey)
rfSizeMode = {'THINGS', 2, 4};
PRED = cell(numel(rfSizeMode), 1);
for m = 1:numel(rfSizeMode)
    PRED{m} = cell(nU, 1);
    for u = 1:nU
        same = find(mk == mk(u)).';
        PRED{m}{u} = cell(nU, 1);
        for v = same
            if m > 1 && v ~= u, continue; end                     % shuffle only for the main RF size
            sz = U(v).rfSize;  if m > 1, sz = rfSizeMode{m}; end
            PRED{m}{u}{v} = predict_d(GEO{mk(u)}, U(v).rf, sz, SIG);
        end
    end
end

%% Cross-validated R2
folds = cell(nU, 1);
rng(3, 'twister');
for u = 1:nU
    ug = unique(U(u).grp);  fa = mod(randperm(numel(ug)), nFold) + 1;
    folds{u} = fa(arrayfun(@(g) find(ug == g), U(u).grp)).';
end
R2 = nan(nU, nSig, numel(rfSizeMode));  gHat = nan(nU, nSig);
for m = 1:numel(rfSizeMode)
    for u = 1:nU
        [R2(u, :, m), gg] = cv_r2(U(u).d, PRED{m}{u}{u}, folds{u}, nFold);
        if m == 1, gHat(u, :) = gg; end
    end
end
% RF shuffle within monkey
R2shuf = nan(nShuf, nSig);  bestShuf = nan(nShuf, 1);
for p = 1:nShuf
    perm = 1:nU;
    for m = 1:2, k = find(mk == m); perm(k) = k(randperm(numel(k))); end
    r = nan(nU, nSig);
    for u = 1:nU, r(u, :) = cv_r2(U(u).d, PRED{1}{u}{perm(u)}, folds{u}, nFold); end
    R2shuf(p, :) = mean(r, 1);  [~, bestShuf(p)] = max(mean(r, 1));
end

%% Statistics
[~, best] = max(R2(:, :, 1), [], 2);  bestSig = SIG(best).';
W = boot_w(mk, nBoot);
popR2 = mean(R2(:, :, 1));  bootR2 = (W.' * R2(:, :, 1)) / nU;  ciR2 = prctile(bootR2, [2.5 97.5]);
dR2 = R2(:, :, 1) - R2(:, 1, 1);  bootD = (W.' * dR2) / nU;  ciD = prctile(bootD, [2.5 97.5]);
[~, bBest] = max(bootR2, [], 2);  pBestSig = accumarray(bBest, 1, [nSig 1]).' / nBoot;
fid = fopen(fullfile(outDir, 'AFA_attention_spread_stats.txt'), 'w');
pr = @(varargin) cellfun(@(f) fprintf(f, varargin{:}), {1, fid}, 'UniformOutput', false);
pr('Attention spread beyond the target object, RF-aware model (attentional component only, late window)\n');
pr('Units: %d with a THINGS RF (F %d, N %d); AFA object-oriented %d, field %d\n', nU, nnz(mk == 1), nnz(mk == 2), nnz(isO), nnz(~isO));
pr('Images per unit: F %d, N %d; %d-fold CV over stimulus geometries; RF shuffle %d; bootstrap %d (units within monkey)\n\n', ...
   numel(GEO{1}.odd), numel(GEO{2}.odd), nFold, nShuf, nBoot);
pr('sigma_att (deg):              %s\n', sprintf('%7.2f', SIG));
pr('population CV R2:             %s\n', sprintf('%+7.3f', popR2));
pr('   95%% CI low:                %s\n', sprintf('%+7.3f', ciR2(1, :)));
pr('   95%% CI high:               %s\n', sprintf('%+7.3f', ciR2(2, :)));
pr('delta CV R2 vs sigma_att = 0: %s\n', sprintf('%+7.3f', mean(dR2)));
pr('   95%% CI low:                %s\n', sprintf('%+7.3f', ciD(1, :)));
pr('   95%% CI high:               %s\n', sprintf('%+7.3f', ciD(2, :)));
pr('bootstrap P(best sigma):      %s\n', sprintf('%7.2f', pBestSig));
pr('RF shuffle CV R2 (mean):      %s\n', sprintf('%+7.3f', mean(R2shuf)));
pr('   P(shuffle >= observed) at the best sigma: %.4f\n', mean(R2shuf(:, best_pop(popR2)) >= popR2(best_pop(popR2))));
pr('RF size 2 deg CV R2:          %s\n', sprintf('%+7.3f', mean(R2(:, :, 2))));
pr('RF size 4 deg CV R2:          %s\n', sprintf('%+7.3f', mean(R2(:, :, 3))));
pr('units best sigma_att counts:  %s\n', sprintf('%7d', accumarray(best, 1, [nSig 1])));
pr('   object-oriented:           %s\n', sprintf('%7d', accumarray(best(isO), 1, [nSig 1])));
pr('   attentional field:         %s\n', sprintf('%7d', accumarray(best(~isO), 1, [nSig 1])));
pr('best sigma_att object vs field: median %.2f vs %.2f deg, rank-sum p = %.3f; Spearman(objFrac, best sigma) rho = %+.2f, p = %.3f\n', ...
   median(bestSig(isO)), median(bestSig(~isO)), ranksum(bestSig(isO), bestSig(~isO)), ...
   corr([U.objFrac].', bestSig, 'Type', 'Spearman'), corr_p([U.objFrac].', bestSig));
for c = 1:2
    sel = ternary(c == 1, isO, ~isO);
    pr('%-18s CV R2 by sigma:  %s\n', ternary(c == 1, 'object-oriented', 'attentional field'), sprintf('%+7.3f', mean(R2(sel, :, 1))));
end
for m = 1:2
    pr('monkey %s (n = %d) CV R2:      %s\n', ternary(m == 1, 'F', 'N'), nnz(mk == m), sprintf('%+7.3f', mean(R2(mk == m, :, 1))));
end
pr('units with CV R2 > 0 at best sigma: %d / %d\n', nnz(max(R2(:, :, 1), [], 2) > 0), nU);

% Parameter recovery: every unit simulated with a known sigma_att (its own RF, gain and
% residual noise level from the sigma_att = 0 fit), then analysed exactly as the data.
sigTrue = [0 1 2 4];  nSim = 50;  rng(9, 'twister');
recR2 = nan(numel(sigTrue), nSig, nSim);  recBest = nan(numel(sigTrue), nSim);
for a = 1:numel(sigTrue)
    kT = find(SIG == sigTrue(a));
    for s = 1:nSim
        r = nan(nU, nSig);
        for u = 1:nU
            X = PRED{1}{u}{u};  ok = isfinite(U(u).d);
            g0 = (X(ok, 1).' * U(u).d(ok)) / (X(ok, 1).' * X(ok, 1));
            sdRes = std(U(u).d(ok) - g0 * X(ok, 1));
            gT = g0 * norm(X(ok, 1)) / max(norm(X(ok, kT)), eps);      % same signal power as the fitted unit
            dSim = gT * X(:, kT) + sdRes * randn(size(X, 1), 1);
            r(u, :) = cv_r2(dSim, X, folds{u}, nFold);
        end
        recR2(a, :, s) = mean(r, 1);  [~, recBest(a, s)] = max(mean(r, 1));
    end
    pr('recovery, true sigma_att = %g: population best sigma = %s (fraction of %d simulations); mean delta CV R2 vs 0: %s\n', sigTrue(a), ...
       sprintf('%.2f ', accumarray(recBest(a, :).', 1, [nSig 1]).' / nSim), nSim, sprintf('%+.3f ', mean(recR2(a, :, :) - recR2(a, 1, :), 3)));
end
fclose(fid);
save(fullfile(outDir, 'AFA_attention_spread.mat'), 'U', 'SIG', 'R2', 'gHat', 'R2shuf', 'bestShuf', 'best', 'bestSig', ...
     'popR2', 'ciR2', 'dR2', 'ciD', 'pBestSig', 'mk', 'isO', 'GEO', 'rfSizeMode', 'sigTrue', 'recR2', 'recBest', 'bootD');

%% =====================================================================================
function o = ternary(c, a, b), if c, o = a; else, o = b; end, end

function k = best_pop(r), [~, k] = max(r); end

function p = corr_p(x, y), [~, p] = corr(x, y, 'Type', 'Spearman'); end

function d = seg_dist(P, a, b)
ab = b - a;  tt = max(0, min(1, ((P - a) * ab.') / (ab * ab.')));
d = sqrt(sum((P - (a + tt .* ab)).^2, 2));
end

function Y = predict_d(G, rf, sz, SIG)
% predicted target-swap difference (arm 1 target minus arm 2 target) for every image and sigma_att
nImg = numel(G.P1);  Y = nan(nImg, numel(SIG));
for i = 1:nImg
    r1 = exp(-sum((G.P1{i} - rf).^2, 2) / (2 * sz^2));  r2 = exp(-sum((G.P2{i} - rf).^2, 2) / (2 * sz^2));
    for k = 1:numel(SIG)
        if SIG(k) == 0, a12 = zeros(size(r1)); a21 = zeros(size(r2));
        else, a12 = exp(-G.D12{i}.^2 / (2 * SIG(k)^2));  a21 = exp(-G.D21{i}.^2 / (2 * SIG(k)^2));
        end
        g1 = mean(r1) * G.L(i, 1) + mean(r2 .* a21) * G.L(i, 2);   % target = arm 1 (arm 2 gets spill-over)
        g2 = mean(r2) * G.L(i, 2) + mean(r1 .* a12) * G.L(i, 1);   % target = arm 2
        Y(i, k) = g1 - g2;
    end
end
end

function [r2, g] = cv_r2(d, X, fold, nFold)
nS = size(X, 2);  r2 = nan(1, nS);  g = nan(1, nS);  ok = isfinite(d);
for k = 1:nS
    x = X(:, k);  sse = 0;  sst = 0;
    for f = 1:nFold
        tr = ok & fold ~= f;  te = ok & fold == f;
        if ~any(te), continue; end
        gg = (x(tr).' * d(tr)) / max(x(tr).' * x(tr), eps);
        sse = sse + sum((d(te) - gg * x(te)).^2);  sst = sst + sum(d(te).^2);
    end
    r2(k) = 1 - sse / sst;  g(k) = (x(ok).' * d(ok)) / max(x(ok).' * x(ok), eps);
end
end

function W = boot_w(mkS, B)
n = numel(mkS);  W = zeros(n, B);
for m = unique(mkS(:)).'
    k = find(mkS == m);
    for b = 1:B, W(:, b) = W(:, b) + accumarray(k(randi(numel(k), numel(k), 1)), 1, [n 1]); end
end
end
