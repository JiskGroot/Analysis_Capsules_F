%% afa_attention_spread_junction_control.m
% Control for afa_attention_spread_rf.m. The target is always the arm on top, so the two
% stimuli of a target swap are not identical: with colours fixed they differ only in the
% junction, where the arms overlap (5-6% of stimulus pixels, ~1.5-3 deg around the vertex;
% checked on the BMPs). A unit's target-swap difference can therefore contain a visual
% depth-order (junction) response besides attention, and that response sits exactly where
% attention spill-over would show (the vertex).
%
% Models (no intercept; per unit; 10-fold CV over geometries with the same folds as the
% main analysis):
%   base      d = g * att(sigma)
%   +junction d = g * att(sigma) + RF(vertex) * (h1 cos theta + h2 sin theta + h3 cos 2theta + h4 sin 2theta)
%             a junction response of any direction / axis preference, weighted by how much
%             of the RF covers the vertex (theta = target direction)
%   +direction d = g * att(sigma) + h1 cos theta + h2 sin theta
%             generic direction tuning, unweighted (strong control: absorbs any
%             position-independent direction preference)
% Output: <resultsDir>/attentional_field/pub/attention_spread/AFA_spread_junction_control.txt/.mat

cfg = config();
inDir = fullfile(cfg.resultsDir, 'attentional_field', 'pub', 'attention_spread');
S = load(fullfile(inDir, 'AFA_attention_spread.mat'));
SIG = S.SIG;  nSig = numel(SIG);  U = S.U;  nU = numel(U);  mk = S.mk;  nFold = 10;  nBoot = 10000;

rng(3, 'twister');                                   % same folds as afa_attention_spread_rf.m
folds = cell(nU, 1);
for u = 1:nU
    ug = unique(U(u).grp);  fa = mod(randperm(numel(ug)), nFold) + 1;
    folds{u} = fa(arrayfun(@(g) find(ug == g), U(u).grp)).';
end

R2 = nan(nU, nSig, 3);  jR2 = nan(nU, 2);
for u = 1:nU
    G = S.GEO{mk(u)};  nImg = numel(G.P1);
    att = predict_d(G, U(u).rf, U(u).rfSize, SIG);
    v = cell2mat(cellfun(@(p) p(1, :), G.P1, 'UniformOutput', false));          % vertex (junction) per image
    e1 = cell2mat(cellfun(@(p) p(end, :), G.P1, 'UniformOutput', false));
    e2 = cell2mat(cellfun(@(p) p(end, :), G.P2, 'UniformOutput', false));
    th = atan2d(e1(:, 2) - e2(:, 2), e1(:, 1) - e2(:, 1));                       % target direction
    rv = exp(-sum((v - U(u).rf).^2, 2) / (2 * U(u).rfSize^2));
    J = rv .* [cosd(th), sind(th), cosd(2 * th), sind(2 * th)];
    Dd = [cosd(th), sind(th)];
    for k = 1:nSig
        R2(u, k, 1) = cv_r2(U(u).d, att(:, k), folds{u}, nFold);
        R2(u, k, 2) = cv_r2(U(u).d, [att(:, k), J], folds{u}, nFold);
        R2(u, k, 3) = cv_r2(U(u).d, [att(:, k), Dd], folds{u}, nFold);
    end
    jR2(u, :) = [cv_r2(U(u).d, J, folds{u}, nFold), cv_r2(U(u).d, Dd, folds{u}, nFold)];
end

names = {'base (attention only)', '+ junction term (RF at vertex x direction/axis)', '+ direction tuning (unweighted)'};
W = boot_w(mk, nBoot);
fid = fopen(fullfile(inDir, 'AFA_spread_junction_control.txt'), 'w');
pr = @(varargin) cellfun(@(f) fprintf(f, varargin{:}), {1, fid}, 'UniformOutput', false);
pr('Attention-spread analysis with controls for the depth-order (junction) difference between target-swapped stimuli\n');
pr('Units %d; same CV folds as the main analysis; bootstrap %d (units within monkey)\n\n', nU, nBoot);
pr('sigma_att (deg):                     %s\n', sprintf('%7.2f', SIG));
for m = 1:3
    r = R2(:, :, m);  d = r - r(:, 1);  bD = (W.' * d) / nU;  ci = prctile(bD, [2.5 97.5]);
    [~, bb] = max((W.' * r) / nU, [], 2);  pBest = accumarray(bb, 1, [nSig 1]).' / nBoot;
    pr('%s\n', names{m});
    pr('   population CV R2:                 %s\n', sprintf('%+7.3f', mean(r)));
    pr('   change vs sigma = 0:              %s\n', sprintf('%+7.3f', mean(d)));
    pr('      95%% CI high:                   %s\n', sprintf('%+7.3f', ci(2, :)));
    pr('   bootstrap P(best sigma):          %s\n', sprintf('%7.2f', pBest));
end
pr('\nNuisance terms alone: junction term CV R2 %+.3f; unweighted direction tuning CV R2 %+.3f (attention model at sigma = 0: %+.3f)\n', ...
   mean(jR2(:, 1)), mean(jR2(:, 2)), mean(R2(:, 1, 1)));
pr('Gain from adding the junction term to the sigma = 0 attention model: %+.3f CV R2 (units improved: %d / %d)\n', ...
   mean(R2(:, 1, 2) - R2(:, 1, 1)), nnz(R2(:, 1, 2) > R2(:, 1, 1)), nU);
fclose(fid);
save(fullfile(inDir, 'AFA_spread_junction_control.mat'), 'R2', 'jR2', 'SIG', 'names');

%% =====================================================================================
function r2 = cv_r2(d, X, fold, nFold)
ok = isfinite(d);  sse = 0;  sst = 0;
for f = 1:nFold
    tr = ok & fold ~= f;  te = ok & fold == f;
    if ~any(te), continue; end
    b = X(tr, :) \ d(tr);
    sse = sse + sum((d(te) - X(te, :) * b).^2);  sst = sst + sum(d(te).^2);
end
r2 = 1 - sse / sst;
end

function Y = predict_d(G, rf, sz, SIG)
nImg = numel(G.P1);  Y = nan(nImg, numel(SIG));
for i = 1:nImg
    r1 = exp(-sum((G.P1{i} - rf).^2, 2) / (2 * sz^2));  r2 = exp(-sum((G.P2{i} - rf).^2, 2) / (2 * sz^2));
    for k = 1:numel(SIG)
        if SIG(k) == 0, a12 = zeros(size(r1)); a21 = zeros(size(r2));
        else, a12 = exp(-G.D12{i}.^2 / (2 * SIG(k)^2));  a21 = exp(-G.D21{i}.^2 / (2 * SIG(k)^2));
        end
        Y(i, k) = (mean(r1) * G.L(i, 1) + mean(r2 .* a21) * G.L(i, 2)) - (mean(r2) * G.L(i, 2) + mean(r1 .* a12) * G.L(i, 1));
    end
end
end

function W = boot_w(mkS, B)
n = numel(mkS);  W = zeros(n, B);
for m = unique(mkS(:)).'
    k = find(mkS == m);
    for b = 1:B, W(:, b) = W(:, b) + accumarray(k(randi(numel(k), numel(k), 1)), 1, [n 1]); end
end
end
