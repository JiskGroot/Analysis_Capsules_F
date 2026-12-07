function OUT = en_base_F(varargin)
%EN_BASE_F Figaro lines input for the decoder movies: Pieter's in-sample
% elastic net (as in Attention_decoding_sparse_linear_V1_V4, alpha 0.5,
% lambda with maximum in-sample accuracy on 300-500 ms), on features built
% with the trial/site/role rules of Attention_decoding_Figaro_capsules:
%   trials : ALLMAT(:, 9) == 1 (correct), stimuli 1:216, 54 quartets
%   sites  : best colour/window visual SNR > SNRThreshold, valid attention
%            d-prime and response scale
%   roles  : +1 target / -1 distractor / 0 background or overlap, kept only
%            where the four quartet members have reversed roles
%   feature: (normMUA - spont) / (top - spont), quartet-centred, x class x role
% Pieter's own Figaro script is not used directly because it is a fixed
% d-prime template (not an elastic net), and with config() it would pick the
% 384-stimulus Tall_*_lines_F files in data/data_mat instead of the 216-stimulus
% ones in results/. Also writes the 10-ms binned single-trial cache.

p = inputParser;
p.addParameter('SNRThreshold', 0.5, @isnumeric);
p.addParameter('MinSitesPerQuartet', 1, @isnumeric);
p.addParameter('Alpha', 0.5, @isnumeric);
p.addParameter('NumLambda', 60, @isnumeric);
p.addParameter('LambdaRatio', 1e-4, @isnumeric);
p.addParameter('ChunkTrials', 100, @isnumeric);
p.parse(varargin{:});
opt = p.Results;

cfg = config();
P = en_paths('F');
m1 = matfile(fullfile(P.dataDir, 'ObjAtt_lines_normMUA.mat'));
m2 = matfile(fullfile(P.dataDir, 'ObjAtt_lines_MUA_trials.mat'));
ALLMAT = double(m2.ALLMAT);
tb = double(m2.tb); tb = tb(:)';
stimulus = ALLMAT(:, 1);
includeTrial = ALLMAT(:, 9) == 1 & isfinite(stimulus) & stimulus >= 1 & ...
    stimulus <= 216 & stimulus == floor(stimulus);
S = load(fullfile(cfg.resultsDir, 'SNR_capsules_F_d12.mat'), 'R');
R = S.R;
assert(isequal(accumarray(stimulus(includeTrial), 1, [216 1]), double(R.nTrials(:))), ...
    'Response summaries do not match the included trials.');
timeIdx = find(all(double(R.timeWindows) == [300 500], 2), 1);

%% binned single-trial cache (all included trials, all sites)
if isfile(P.cacheFile)
    C = load(P.cacheFile, 'binned', 'trialsAll', 'binWin');
    binned = C.binned; trialsAll = C.trialsAll; binWin = C.binWin;
else
    edges = -200:10:500;
    nBins = numel(edges) - 1;
    binWin = [edges(1:end-1)' edges(2:end)'];
    trialsAll = find(includeTrial);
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
end
rowOf = zeros(numel(stimulus), 1);
rowOf(trialsAll) = 1:numel(trialsAll);
late = binWin(:, 1) >= 300 & binWin(:, 2) <= 500;

OUT = struct('monkey', 'Figaro', 'opt', opt, 'responseWindow', [300 500]);
for a = 1:numel(P.areas)
    area = P.areas{a};
    GG = en_geometry('F', area);
    Tall = GG.Tall;
    gs = GG.globalRows;
    nSites = numel(gs);
    localR = GG.R3;
    SNR = compute_snr_per_color_sites(localR, Tall, (1:nSites)', 'Verbose', false);
    bestSNR = max([SNR.yellowEarly(:), SNR.yellowLate(:), SNR.purpleEarly(:), ...
        SNR.purpleLate(:)], [], 2, 'omitnan');
    baseline = double(SNR.muSpont(:));
    topResponse = max([SNR.muYellowEarly(:), SNR.muYellowLate(:), ...
        SNR.muPurpleEarly(:), SNR.muPurpleLate(:)], [], 2, 'omitnan');
    responseScale = topResponse - baseline;
    responseScale(~isfinite(responseScale) | responseScale <= 0) = NaN;
    att = attention_modulation_V1_3bin(localR, Tall, SNR, struct('v1Sites', 1:nSites, ...
        'timeIdx', timeIdx, 'excludeOverlap', true, 'verbose', false));
    dprime = double(att.dprime(:));
    eligible = bestSNR > opt.SNRThreshold & att.validSite(:) & isfinite(dprime) & ...
        isfinite(responseScale);

    role = zeros(nSites, 216);
    for stim = 1:216
        T = Tall(stim).T;
        asg = string(T.assignment);
        r = double(asg == "target") - double(asg == "distractor");
        r(logical(T.overlap)) = 0;
        role(:, stim) = r;
    end
    for q = 1:54
        mem = quartetMembers(q);
        r = role(:, mem);
        valid = r(:, 1) ~= 0 & r(:, 1) == -r(:, 2) & r(:, 1) == r(:, 3) & r(:, 2) == r(:, 4);
        r(~valid, :) = 0;
        role(:, mem) = r;
    end
    qSites = arrayfun(@(q) nnz(eligible & role(:, quartetMembers(q)) ~= 0), 1:54)';

    loc = find(eligible);
    trials = find(includeTrial);
    quartet = stimulusToQuartet(stimulus(trials));
    stim = stimulus(trials);
    keep = qSites(quartet) >= opt.MinSitesPerQuartet;
    trials = trials(keep); quartet = quartet(keep); stim = stim(keep);
    classLabel = ones(numel(trials), 1);
    classLabel(mod(stim, 2) == 0) = -1;
    roleTr = role(loc, stim)';                       % trial x site
    Rlate = mean(double(binned(gs(loc), rowOf(trials), late)), 3)';
    normalized = (Rlate - baseline(loc)') ./ responseScale(loc)';
    availability = roleTr ~= 0 & isfinite(normalized);
    hasSite = any(availability, 2);
    trials = trials(hasSite); quartet = quartet(hasSite); stim = stim(hasSite);
    classLabel = classLabel(hasSite); roleTr = roleTr(hasSite, :);
    normalized = normalized(hasSite, :); availability = availability(hasSite, :);
    canonicalSign = classLabel .* roleTr;
    canonicalSign(~availability) = 0;

    qm = nan(54, numel(loc));
    for q = unique(quartet)'
        qm(q, :) = mean(normalized(quartet == q, :), 1, 'omitnan');
    end
    X = (normalized - qm(quartet, :)) .* canonicalSign;
    X(~availability | ~isfinite(X)) = 0;
    variable = any(availability, 1) & std(X, 0, 1) > 0;
    X = X(:, variable); loc = loc(variable);
    availability = availability(:, variable); normalized = normalized(:, variable);
    canonicalSign = canonicalSign(:, variable);

    w = zeros(numel(classLabel), 1);
    n = numel(classLabel);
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
    D.region = area;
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
    D.elasticNetLogistic = struct('alpha', opt.Alpha, 'lambda', st.Lambda(best), ...
        'coefficient', B(:, best), 'intercept', st.Intercept(best), ...
        'accuracy', acc(best), 'nNonzero', nnzPath(best), 'lambdaPath', st.Lambda, ...
        'accuracyPath', acc, 'nNonzeroPath', nnzPath);
    OUT.(area) = D;
    fprintf('Figaro %s: %d eligible sites (%d with variance), %d trials, %d quartets; EN alpha %.2g lambda %.3g: in-sample %.1f%%, %d nonzero\n', ...
        area, nnz(eligible), numel(loc), numel(trials), numel(unique(quartet)), ...
        opt.Alpha, st.Lambda(best), 100 * acc(best), nnzPath(best));
end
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
