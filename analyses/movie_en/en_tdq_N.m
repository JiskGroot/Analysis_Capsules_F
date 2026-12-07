function Q = en_tdq_N(area, monkey)
%EN_TDQ_N T - D per decoder site x quartet x 10-ms bin, and distance from the junction.
%   Q.td(s, q, k)  : mean normalised response on target trials minus distractor
%                    trials of site s in quartet q, bin k (NaN if < 3 trials each)
%   Q.along(s, q)  : distance from the junction along the curve (stimulus widths)
%   Sites follow the decoder order (BASE.(area).siteIndexLocal). Cached.

if nargin < 2, monkey = 'N'; end
PP = en_paths(monkey);
outDir = PP.outDir;
cacheFile = fullfile(outDir, sprintf('tdq_%s_%s.mat', monkey, area));
if isfile(cacheFile)
    S = load(cacheFile, 'Q');
    Q = S.Q;
    return;
end

B = load(PP.baseFile, 'OUT');
D = B.OUT.(area);
C = load(PP.cacheFile, 'binned', 'trialsAll', 'binWin');
rowOf = zeros(max(C.trialsAll), 1);
rowOf(C.trialsAll) = 1:numel(C.trialsAll);
GG = en_geometry(monkey, area);
Tall = GG.Tall;

loc = D.siteIndexLocal(:);
nS = numel(loc);
nQ = 2 * floor(numel(Tall) / 8);
nBins = size(C.binWin, 1);
rows = rowOf(D.trialIndex);
base = double(D.baseline(loc))';
scl = double(D.responseScale(loc))';
Rn = (permute(double(C.binned(D.siteIndexGlobal(:), rows, :)), [2 1 3]) - base) ./ scl;
role = D.canonicalSign .* D.classLabel;   % +1 target, -1 distractor, 0 unavailable

td = nan(nS, nQ, nBins);
along = nan(nS, nQ);
for q = unique(D.quartet(:))'
    tr = D.quartet == q;
    block = floor((q - 1) / 2);
    if mod(q, 2) == 1
        members = 8 * block + [1 2 5 6];
    else
        members = 8 * block + [3 4 7 8];
    end
    aQ = nan(nS, numel(members));
    for m = 1:numel(members)
        Tq = Tall(members(m)).T;
        asg = string(Tq.assignment(loc));
        ok = (asg == "target" | asg == "distractor") & Tq.overlap(loc) == 0;
        a = double(Tq.along_GC(loc));
        a(~ok) = NaN;
        aQ(:, m) = a;
    end
    rq = role(tr, :);
    isT = rq == 1;
    isD = rq == -1;
    use = sum(isT, 1)' >= 3 & sum(isD, 1)' >= 3;
    Xq = Rn(tr, :, :);
    d = squeeze(sum(Xq .* isT, 1) ./ sum(isT, 1) - sum(Xq .* isD, 1) ./ sum(isD, 1));
    d(~use, :) = NaN;
    td(:, q, :) = reshape(d, nS, 1, nBins);
    al = mean(aQ, 2, 'omitnan');
    al(~use) = NaN;
    along(:, q) = al;
end

Q = struct('area', area, 'siteIndexLocal', loc, 'td', td, 'along', along, ...
    'binWin', C.binWin);
save(cacheFile, 'Q', '-v7.3');
fprintf('Saved %s\n', cacheFile);
end
