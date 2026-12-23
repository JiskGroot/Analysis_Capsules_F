function A = sameobj_att_sites(D, SETS, M, half)
% Attention-modulated sites of a same-object pool: the 'significant' rule of
% the lines analyses (attention_modulation_V1_3bin.m, pTD < 0.05 with >= 20
% matched trials) applied to the shapes data.
%   Per channel, over all pictures of the pool with its RF on one animal
%   (D.obs of sameobj_pool.m): two-sided Welch t-test over trials, animal in
%   the RF = target vs = distractor, normMUA 200-500 ms (lines: 300-500 ms;
%   the shapes trial cache holds 200-500). Trials are matched within each
%   picture: both conditions get the weight min(nT, nD) (lines: matched
%   within colour). No SNR requirement. Two-sided: sites with a negative
%   effect are included too.
% CIRCULAR for the size of the effect: sites are chosen on the difference
% that is then averaged. sameobj_att_heldout.m gives the held-out estimate.
%
% D    : cell of Dk structs, or the cache folder (then SETS, M are used)
% half : optional cell (one logical per dataset, trials) = trials to use
% A    : table ch, p, d (T - D), dprime, n (matched trials), sig
if ischar(D) || isstring(D)
    CACHE = char(D); D = cell(1, numel(SETS));
    for k = 1:numel(SETS), L = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, SETS{k})), 'Dk'); D{k} = L.Dk; end
end
P_TH = 0.05; N_MIN = 20;
S = zeros(1024, 5);                                % sum w, w*T, w*T2, w*D, w*D2 per channel
for k = 1:numel(D)
    Dk = D{k}; ob = Dk.obs; ts = Dk.ts(:); use = true(numel(ts), 1);
    if nargin >= 4 && ~isempty(half), use = half{k}(:); end
    cnt = accumarray(ts(use), 1, [Dk.nS 1]);
    G = sparse(ts(use), find(use), 1 ./ cnt(ts(use)), Dk.nS, numel(ts))';
    W = double(Dk.Wl); X1 = W * G; X2 = (W .^ 2) * G;
    gT = ob.g2; gD = ob.g1; f = ob.sg < 0; gT(f) = ob.g1(f); gD(f) = ob.g2(f);
    w = min(cnt(gT), cnt(gD)); r = find(w > 0); w = w(r);
    rw = Dk.site.row(ob.site(r)); ch = Dk.site.ch(ob.site(r));
    iT = sub2ind(size(X1), rw, gT(r)); iD = sub2ind(size(X1), rw, gD(r));
    V = [ones(numel(r), 1) X1(iT) X2(iT) X1(iD) X2(iD)] .* w;
    ok = all(isfinite(V), 2);
    for c = 1:5, S(:, c) = S(:, c) + accumarray(ch(ok), V(ok, c), [1024 1]); end
end
n = S(:, 1); mT = S(:, 2) ./ n; mD = S(:, 4) ./ n;
vT = max(S(:, 3) ./ n - mT .^ 2, 0); vD = max(S(:, 5) ./ n - mD .^ 2, 0);
se2 = max((vT + vD) ./ n, 1e-12); t = (mT - mD) ./ sqrt(se2);
dof = se2 .^ 2 ./ ((vT .^ 2 + vD .^ 2) ./ (n .^ 2 .* max(n - 1, 1)));
p = nan(1024, 1); q = n > 1 & isfinite(t) & dof > 0; p(q) = 2 * tcdf(-abs(t(q)), dof(q));
nMin = N_MIN; if nargin >= 4 && ~isempty(half), nMin = N_MIN / 2; end
A = table((1:1024)', p, mT - mD, (mT - mD) ./ sqrt((vT + vD) / 2), n, p < P_TH & n >= nMin, ...
    'VariableNames', {'ch', 'p', 'd', 'dprime', 'n', 'sig'});
end
