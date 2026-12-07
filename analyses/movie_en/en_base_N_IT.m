function OUT = en_base_N_IT(varargin)
%EN_BASE_N_IT Nilson lines input for the decoder movies with IT added.
% Pieter's sparse-linear script covers V1 and V4 only. This builds IT
% (channels 769:1024) with the same rules and stores it next to his V1/V4
% output in results/movie_en_N/en_base_N.mat (V1/V4 copied unchanged):
%   trials : days 1-2 (ALLMAT col 11), correct (col 9), stimuli 1:384
%   sites  : best colour/window visual SNR > 0.7, valid attention d-prime and
%            response scale (as Attention_decoding_V4_proof)
%   roles  : +1 target / -1 distractor / 0 background or overlap, kept only
%            where the four quartet members have reversed roles
%   feature: (normMUA - spont) / (top - spont) at 300-500 ms, quartet-centred,
%            x site polarity of the +1 (odd) stimulus pair
%   fit    : elastic net alpha 0.5, 60 lambdas, maximum in-sample accuracy
% IT has far fewer sites than V1/V4, so Pieter's 20-sites-per-quartet rule is
% replaced by MinSitesPerQuartet (default 1, as Figaro IT).
% Also extends the 10-ms binned single-trial cache to all 1024 channels.

p = inputParser;
p.addParameter('SNRThreshold', 0.7, @isnumeric);
p.addParameter('MinSitesPerQuartet', 1, @isnumeric);
p.addParameter('Alpha', 0.5, @isnumeric);
p.addParameter('NumLambda', 60, @isnumeric);
p.addParameter('LambdaRatio', 1e-4, @isnumeric);
p.addParameter('ChunkTrials', 100, @isnumeric);
p.parse(varargin{:});
opt = p.Results;

cfg = config();
P = en_paths('N');
PB = load(P.pieterFile, 'OUT');
OUT = PB.OUT;

m1 = matfile(fullfile(P.dataDir, 'ObjAtt_lines_normMUA.mat'));
m2 = matfile(fullfile(P.dataDir, 'ObjAtt_lines_MUA_trials.mat'));
ALLMAT = double(m2.ALLMAT);
tb = double(m2.tb); tb = tb(:)';
stimulus = ALLMAT(:, 1);
includeTrial = ismember(ALLMAT(:, 11), [1 2]) & ALLMAT(:, 9) == 1 & ...
    isfinite(stimulus) & stimulus >= 1 & stimulus <= 384 & stimulus == floor(stimulus);

%% binned single-trial cache: all 1024 channels, V1/V4 trials + IT trials
needTrials = union(find(includeTrial), union(OUT.V1.trialIndex(:), OUT.V4.trialIndex(:)));
rebuild = true;
if isfile(P.cacheFile)
    C = matfile(P.cacheFile);
    rebuild = size(C, 'binned', 1) < 1024 || ~all(ismember(needTrials, C.trialsAll));
end
if rebuild
    edges = -200:10:500;
    nBins = numel(edges) - 1;
    binWin = [edges(1:end-1)' edges(2:end)'];
    trialsAll = needTrials(:);
    nT = numel(trialsAll);
    binned = zeros(1024, nT, nBins, 'single');
    t0 = tic;
    for first = 1:opt.ChunkTrials:nT
        rows = first:min(nT, first + opt.ChunkTrials - 1);
        gTr = trialsAll(rows);
        raw = m1.normMUA(1:1024, gTr(1):gTr(end), :);
        raw = raw(:, gTr - gTr(1) + 1, :);
        for k = 1:nBins
            binned(:, rows, k) = single(mean(raw(:, :, tb >= edges(k) & tb < edges(k + 1)), 3, 'omitnan'));
        end
        fprintf('  read trials %d-%d of %d (%.0f s)\n', rows(1), rows(end), nT, toc(t0));
    end
    save(P.cacheFile, 'binned', 'trialsAll', 'binWin', '-v7.3');
    fprintf('Saved %s\n', P.cacheFile);
else
    C = load(P.cacheFile, 'binned', 'trialsAll', 'binWin');
    binned = C.binned; trialsAll = C.trialsAll; binWin = C.binWin;
end
rowOf = zeros(numel(stimulus), 1);
rowOf(trialsAll) = 1:numel(trialsAll);
late = binWin(:, 1) >= 300 & binWin(:, 2) <= 500;

%% IT sites (as Attention_decoding_V4_proof, channels 769:1024)
G = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), 'Tall_IT', 'RFrange');
Tall = G.Tall_IT;
gs = double(G.RFrange(:));
assert(isequal(gs, (769:1024)') && numel(Tall) == 384, 'Unexpected IT geometry.');
nSites = numel(gs);
S = load(fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), 'R');
R3 = S.R;
timeIdx = find(all(abs(double(R3.timeWindows) - [300 500]) < 1e-9, 2), 1);
SNR = compute_snr_per_color_region(R3, Tall, gs);
R3IT = R3;
R3IT.meanAct = R3.meanAct(gs, :, :);
R3IT.meanSqAct = R3.meanSqAct(gs, :, :);
if ismatrix(R3.nTrials) && size(R3.nTrials, 1) >= max(gs)
    R3IT.nTrials = R3.nTrials(gs, :);
end
att = attention_modulation_V1_3bin(R3IT, Tall, SNR, struct('v1Sites', 1:nSites, ...
    'timeIdx', timeIdx, 'excludeOverlap', true, 'verbose', false));
bestSNR = max([SNR.yellowEarly(:), SNR.yellowLate(:), SNR.purpleEarly(:), ...
    SNR.purpleLate(:)], [], 2, 'omitnan');
baseline = double(SNR.muSpont(:));
topResponse = max([SNR.muYellowEarly(:), SNR.muYellowLate(:), ...
    SNR.muPurpleEarly(:), SNR.muPurpleLate(:)], [], 2);
responseScale = topResponse - baseline;
responseScale(~isfinite(responseScale) | responseScale <= 0) = NaN;
dprime = double(att.dprime(:));
eligible = isfinite(bestSNR) & bestSNR > opt.SNRThreshold & att.validSite(:) & ...
    isfinite(dprime) & isfinite(responseScale);

role = zeros(nSites, 384);
for stim = 1:384
    T = Tall(stim).T;
    asg = string(T.assignment);
    r = double(asg == "target") - double(asg == "distractor");
    r(logical(T.overlap)) = 0;
    role(:, stim) = r;
end
nDropped = 0;
for q = 1:96
    mem = quartetMembers(q);
    r = role(:, mem);
    valid = r(:, 1) ~= 0 & r(:, 1) == -r(:, 2) & r(:, 1) == r(:, 3) & r(:, 2) == r(:, 4);
    nDropped = nDropped + nnz(eligible & any(r ~= 0, 2) & ~valid);
    r(~valid, :) = 0;
    role(:, mem) = r;
end
qSites = arrayfun(@(q) nnz(eligible & any(role(:, quartetMembers(q)) ~= 0, 2)), 1:96)';
fprintf('IT: %d eligible sites; sites per quartet median %g (range %d-%d); %d site x quartet entries without reversed roles dropped\n', ...
    nnz(eligible), median(qSites), min(qSites), max(qSites), nDropped);

%% features (300-500 ms from the binned cache, so the per-bin refits match)
loc = find(eligible);
trials = find(includeTrial);
stim = stimulus(trials);
quartet = stimulusToQuartet(stim);
keep = qSites(quartet) >= opt.MinSitesPerQuartet;
trials = trials(keep); quartet = quartet(keep); stim = stim(keep);
classLabel = ones(numel(trials), 1);
classLabel(mod(stim, 2) == 0) = -1;
roleTr = role(loc, stim)';
Rlate = mean(double(binned(gs(loc), rowOf(trials), late)), 3)';
normalized = (Rlate - baseline(loc)') ./ responseScale(loc)';
availability = roleTr ~= 0 & isfinite(normalized);
hasSite = any(availability, 2);
trials = trials(hasSite); quartet = quartet(hasSite); stim = stim(hasSite);
classLabel = classLabel(hasSite); roleTr = roleTr(hasSite, :);
normalized = normalized(hasSite, :); availability = availability(hasSite, :);
canonicalSign = classLabel .* roleTr;
canonicalSign(~availability) = 0;

qm = nan(96, numel(loc));
for q = unique(quartet)'
    qm(q, :) = mean(normalized(quartet == q, :), 1, 'omitnan');
end
X = (normalized - qm(quartet, :)) .* canonicalSign;
X(~availability | ~isfinite(X)) = 0;
variable = any(availability, 1) & std(X, 0, 1) > 0;
X = X(:, variable); loc = loc(variable);
availability = availability(:, variable); normalized = normalized(:, variable);
canonicalSign = canonicalSign(:, variable);

n = numel(classLabel);
w = zeros(n, 1);
w(classLabel == 1) = n / (2 * nnz(classLabel == 1));
w(classLabel == -1) = n / (2 * nnz(classLabel == -1));
[B, st] = lassoglm(X, classLabel == 1, 'binomial', 'Alpha', opt.Alpha, ...
    'NumLambda', opt.NumLambda, 'LambdaRatio', opt.LambdaRatio, ...
    'Standardize', true, 'Weights', w, 'CV', 'resubstitution');
score = X * B + st.Intercept;
pred = ones(size(score)); pred(score < 0) = -1;
acc = mean(pred == classLabel, 1);
nnzPath = sum(abs(B) > 1e-8 .* max(max(abs(B), [], 1), 1), 1);
best = chooseBestModel(acc, nnzPath, st.Lambda);

D = struct();
D.region = 'IT';
D.trialIndex = trials;
D.stimulus = stim;
D.quartet = quartet;
D.classLabel = classLabel;
D.siteIndexLocal = loc;
D.siteIndexGlobal = gs(loc);
D.featureMatrix = X;
D.availability = availability;
D.normalizedResponse = normalized;
D.canonicalSign = canonicalSign;
D.baseline = baseline;
D.responseScale = responseScale;
D.bestSNR = bestSNR;
D.attentionDprime = dprime;
D.minSitesPerQuartet = opt.MinSitesPerQuartet;
D.elasticNetLogistic = struct('alpha', opt.Alpha, 'lambda', st.Lambda(best), ...
    'coefficient', B(:, best), 'intercept', st.Intercept(best), ...
    'accuracy', acc(best), 'nNonzero', nnzPath(best), 'lambdaPath', st.Lambda, ...
    'accuracyPath', acc, 'nNonzeroPath', nnzPath);
OUT.IT = D;
OUT.note_IT = ['IT added by en_base_N_IT (not in Pieter''s script): same rules, ' ...
    sprintf('min %d site(s) per quartet.', opt.MinSitesPerQuartet)];
fprintf('Nilson IT: %d eligible sites (%d with variance), %d trials, %d quartets; EN alpha %.2g lambda %.3g: in-sample %.1f%%, %d nonzero\n', ...
    nnz(eligible), numel(loc), numel(trials), numel(unique(quartet)), ...
    opt.Alpha, st.Lambda(best), 100 * acc(best), nnzPath(best));
save(P.baseFile, 'OUT', '-v7.3');
fprintf('Saved %s\n', P.baseFile);
end

function q = stimulusToQuartet(stimulus)
block = floor((stimulus - 1) / 8);
position = mod(stimulus - 1, 8) + 1;
q = 2 * block + 1 + ismember(position, [3 4 7 8]);
end

function members = quartetMembers(q)
block = floor((q - 1) / 2);
if mod(q, 2) == 1
    members = 8 * block + [1 2 5 6];
else
    members = 8 * block + [3 4 7 8];
end
end

function bestIndex = chooseBestModel(accuracy, nNonzero, lambda)
% as in Attention_decoding_sparse_linear_V1_V4
valid = isfinite(accuracy) & nNonzero > 0;
bestAccuracy = max(accuracy(valid));
candidate = find(valid & abs(accuracy - bestAccuracy) < 1e-12);
fewestSites = min(nNonzero(candidate));
candidate = candidate(nNonzero(candidate) == fewestSites);
[~, largestLambda] = max(lambda(candidate));
bestIndex = candidate(largestLambda);
end
