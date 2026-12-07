function Q = en_tdqbal_N(area, monkey)
%EN_TDQBAL_N Stimulus-balanced T - D per decoder site x quartet x 10-ms bin,
% plus its standard error (2026-12-02).
%   en_tdq_N averages all target trials minus all distractor trials of a quartet,
%   so any imbalance in trial counts between the two colours leaks colour
%   tuning into T - D at visual onset. Here every stimulus of the quartet is
%   averaged first, then T - D = mean over the site's target stimuli - mean over
%   its distractor stimuli (each colour once on each side).
%   Q.td(s, q, k)  : balanced T - D (NaN if any stimulus has < 2 trials)
%   Q.se(s, q, k)  : its standard error from the trial variance per stimulus
%   Q.tdu(s, q, k) : the unbalanced T - D of en_tdq_N, for comparison
%   Q.along(s, q)  : distance from the junction (stimulus widths), as en_tdq_N
%   Cached as tdqbal_<M>_<area>.mat next to the en_tdq_N cache.

if nargin < 2, monkey = 'N'; end
PP = en_paths(monkey);
cacheFile = fullfile(PP.outDir, sprintf('tdqbal_%s_%s.mat', monkey, area));
if isfile(cacheFile)
    S = load(cacheFile, 'Q');
    Q = S.Q;
    return;
end
Qu = en_tdq_N(area, monkey);

B = load(PP.baseFile, 'OUT');
D = B.OUT.(area);
C = load(PP.cacheFile, 'binned', 'trialsAll', 'binWin');
rowOf = zeros(max(C.trialsAll), 1);
rowOf(C.trialsAll) = 1:numel(C.trialsAll);
loc = D.siteIndexLocal(:);
assert(isequal(loc, Qu.siteIndexLocal), 'Site order differs from en_tdq_N.');
nS = numel(loc);
nQ = size(Qu.td, 2);
nBins = size(C.binWin, 1);
rows = rowOf(D.trialIndex);
base = double(D.baseline(loc))';
scl = double(D.responseScale(loc))';
Rn = (permute(double(C.binned(D.siteIndexGlobal(:), rows, :)), [2 1 3]) - base) ./ scl;
role = D.canonicalSign .* D.classLabel;   % +1 target, -1 distractor, 0 unavailable

td = nan(nS, nQ, nBins);
se = nan(nS, nQ, nBins);
for q = unique(D.quartet(:))'
    tr = find(D.quartet == q);
    stims = unique(D.stimulus(tr));
    if numel(stims) < 2, continue; end
    nSt = numel(stims);
    mu = nan(nS, nSt, nBins); va = nan(nS, nSt, nBins); nn = zeros(nS, nSt); rl = zeros(nS, nSt);
    for j = 1:nSt
        tj = tr(D.stimulus(tr) == stims(j));
        X = Rn(tj, :, :);                       % trials x sites x bins
        r = role(tj, :);
        ok = r ~= 0;
        n = sum(ok, 1)';
        X(repmat(~ok, 1, 1, nBins)) = NaN;
        mu(:, j, :) = reshape(mean(X, 1, 'omitnan'), nS, 1, nBins);
        va(:, j, :) = reshape(var(X, 0, 1, 'omitnan'), nS, 1, nBins);
        nn(:, j) = n;
        % role of each site for this stimulus (constant across its trials)
        rr = zeros(nS, 1);
        for s = 1:nS
            v = r(ok(:, s), s);
            if ~isempty(v), rr(s) = mode(v); end
        end
        rl(:, j) = rr;
    end
    for s = 1:nS
        iT = find(rl(s, :) == 1 & nn(s, :) >= 2);
        iD = find(rl(s, :) == -1 & nn(s, :) >= 2);
        if isempty(iT) || isempty(iD), continue; end
        if numel(iT) ~= numel(iD), continue; end    % keep colour balance exact
        mT = squeeze(mean(mu(s, iT, :), 2));
        mD = squeeze(mean(mu(s, iD, :), 2));
        vT = squeeze(sum(va(s, iT, :) ./ reshape(nn(s, iT), 1, [], 1), 2)) / numel(iT)^2;
        vD = squeeze(sum(va(s, iD, :) ./ reshape(nn(s, iD), 1, [], 1), 2)) / numel(iD)^2;
        td(s, q, :) = mT - mD;
        se(s, q, :) = sqrt(vT + vD);
    end
end

Q = struct('area', area, 'siteIndexLocal', loc, 'td', td, 'se', se, 'tdu', Qu.td, ...
    'along', Qu.along, 'binWin', C.binWin);
save(cacheFile, 'Q', '-v7.3');
fprintf('Saved %s\n', cacheFile);
end
