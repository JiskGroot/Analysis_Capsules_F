function sameobj_tc_cache(M, DS, STEM, BKS)
% Time-resolved geometry means (10-ms bins, -100..500 ms, normMUA) for the
% trials of one background, for datasets whose response cache mixes
% backgrounds (comp_back100, comp_half: jungle = 1, city = 2, ALLMAT col 8).
% BKS may list several backgrounds; they are built from one read of normMUA.
% Geometry rows are those of resp_<M>_<DS>.mat (pool_resp_cache.m), so the
% observation indices of sameobj_pool.m apply unchanged.
% Output: results/dataset_pooling/sameobj/cache/tc_<M>_<DS>_bk<BK>.mat
%   stimMean [1024 x nStim x nBin] single (rows = channels 1-1024), tbin, nTr
OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
CACHE = fullfile(OUT, 'sameobj', 'cache');
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
BIN_MS = 10; T_WIN = [-100 500];
G = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, DS)), 'T');
R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, DS)), 'trialStim', 'stim', 'tbin');
mt = matfile([B 'monkey' M filesep 'ObjAtt_' STEM '_MUA_trials.mat']);
mn = matfile([B 'monkey' M filesep 'ObjAtt_' STEM '_normMUA.mat']);
AM = mt.ALLMAT; bk = AM(G.T.trial, 8);
nS = height(R.stim); nBK = numel(BKS);
tr = G.T.trial; ts = R.trialStim;
Avg = cell(1, nBK); nTr = cell(1, nBK);
for q = 1:nBK
    kt = bk == BKS(q); nk = sum(kt);
    nTr{q} = accumarray(ts(kt), 1, [nS 1]);
    Avg{q} = sparse(ts(kt), find(kt), 1 ./ nTr{q}(ts(kt)), nS, numel(ts));   % columns = all cov trials
end
tb = double(mt.tb); tb = tb(:)'; sz = size(mn, 'normMUA'); tb = tb(1:sz(3));
it = find(tb >= T_WIN(1) & tb < T_WIN(2));
nB = floor(numel(it) / BIN_MS); it = it(1:nB * BIN_MS);
tbin = mean(reshape(tb(it), BIN_MS, nB), 1);
assert(max(abs(tbin - double(R.tbin))) < 1e-6, 'bins differ from the response cache');
SMs = cell(1, nBK); for q = 1:nBK, SMs{q} = zeros(1024, nS, nB, 'single'); end
nAll = numel(tr);
t0 = tic;
for a = 1:16
    ch = 64 * (a - 1) + (1:64);
    X = mn.normMUA(ch(1):ch(end), :, it(1):it(end));
    X = double(X(:, tr, :));
    Xb = squeeze(mean(reshape(X, 64, nAll, BIN_MS, nB), 3));
    for q = 1:nBK
        for b = 1:nB, SMs{q}(ch, :, b) = single((Avg{q} * Xb(:, :, b)')'); end
    end
    fprintf('  %s %s bk %s array %d read (%.0f s)\n', M, DS, mat2str(BKS), a, toc(t0));
end
for q = 1:nBK
    stimMean = SMs{q}; nTr_ = nTr{q}; %#ok<NASGU>
    S = struct('stimMean', stimMean, 'tbin', tbin, 'nTr', nTr_); %#ok<NASGU>
    save(fullfile(CACHE, sprintf('tc_%s_%s_bk%d.mat', M, DS, BKS(q))), '-struct', 'S', '-v7.3');
    fprintf('saved tc_%s_%s_bk%d: %d trials, %.0f s\n', M, DS, BKS(q), sum(nTr{q}), toc(t0));
end
end
