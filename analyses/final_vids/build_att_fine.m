% BUILD_ATT_FINE  Attention point caches (post_affine_delta_points_allbins_*) with the 10-ms windows
% stepped every StepMs ms (2026-12-18, user: attention movies with the same time resolution / frames /
% frame rate as the activity movies).
% The per-point value of the existing caches is compute_deltaQ_quartet: the trial-weighted mean of
% the site's normalised response on target-assigned minus distractor-assigned stimuli of the quartet
% (layout group), normalisation (x - spont) / scale per site. That is linear in the response with a
% fixed 1/scale per site, so here, with the same sites, quartets, positions and exclusions:
%   1. the unnormalised T - D is computed from the 10-ms responses, and each site's scale is
%      recovered from the existing cache (least squares over all its points and bins); the fit
%      must reproduce the cache (relative error printed, must be ~0)
%   2. the same T - D from the 5-ms responses (build_resp_fine.m) times that scale gives the values
%      for every 5-ms step; points, positions, sites, quartets and streams are copied from the cache.
% Workspace: Monkeys (default {'N','F'}), Areas (default {'V1','V4','IT'}), StepMs (default 5).
% Saves <cache>_<StepMs>ms.mat next to each cache (OUT, same layout).
repo = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
res = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results';
addpath(repo); addpath(genpath(fullfile(repo, 'core'))); addpath(genpath(fullfile(repo, 'utils')));
if ~exist('Monkeys', 'var'), Monkeys = {'N', 'F'}; end
if ~exist('Areas', 'var'), Areas = {'V1', 'V4', 'IT'}; end
if ~exist('StepMs', 'var'), StepMs = 5; end
tag = sprintf('_%dms', StepMs);
C = fullfile(res, 'movie_v2_cache_daycorr');
cache = struct('N', struct('V1', fullfile(res, 'post_affine_delta_points_allbins_stim38_d12_r1203_allvis_snr0p70_wdprime.mat'), ...
                           'V4', fullfile(res, 'post_affine_delta_points_allbins_V4_N_stim038_d12_allvis_snr0p70_wdprime.mat'), ...
                           'IT', fullfile(res, 'post_affine_delta_points_allbins_IT_N_stim038_d12_pTD0p050_top5_0p70_allresp_r1203.mat')), ...
               'F', struct('V1', fullfile(C, 'post_affine_delta_points_allbins_V1_F_stim037_d12_allvis_snr0p50_wdprime.mat'), ...
                           'V4', fullfile(C, 'post_affine_delta_points_allbins_V4_F_stim037_d12_allvis_snr0p50_wdprime.mat'), ...
                           'IT', fullfile(C, 'post_affine_delta_points_allbins_IT_F_stim037_d12_pTD0p100_top5_0p50_allresp_mask0p50.mat')));
for mk = Monkeys
    if mk{1} == 'N'
        cfg = config();
        R10f = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, 'Resp_capsules_N_d12.mat'), "N", 'cfg', cfg);
        R5f = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, sprintf('Resp_capsules_N_d12%s.mat', tag)), "N", 'cfg', cfg);
        tallP = struct('V1', fullfile(cfg.matDir, 'Tall_V1_lines_N.mat'), 'V4', fullfile(cfg.matDir, 'Tall_V4_lines_N.mat'), ...
            'IT', fullfile(res, 'Tall_IT_lines_N.mat'));
    else
        cfg = config_figaro();
        R10f = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, 'Resp_capsules_F_d12_daycorr.mat'), "F", 'cfg', cfg);
        R5f = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, sprintf('Resp_capsules_F_d12%s_daycorr.mat', tag)), "F", 'cfg', cfg);
        tallP = struct('V1', fullfile(cfg.matDir, 'Tall_V1_lines_F.mat'), 'V4', fullfile(cfg.matDir, 'Tall_V4_lines_F.mat'), ...
            'IT', fullfile(cfg.matDir, 'Tall_IT_lines_F.mat'));
    end
    for a = Areas
        ar = a{1};
        S = load(cache.(mk{1}).(ar)); OUT = S.OUT; meta = OUT.meta;
        St = load(tallP.(ar)); fn = sprintf('Tall_%s', ar); Tall = St.(fn);
        if isfield(Tall, 'stimNum'), [~, o] = sort(arrayfun(@(x) x.stimNum, Tall(:))); Tall = Tall(o); end
        if strcmp(ar, 'V1'), RFrange = (1:512)'; else, RFrange = St.RFrange(:); end
        siteRange = double(meta.siteRange(:)');
        if max(siteRange) <= numel(RFrange), R10 = subR(R10f, RFrange); R5 = subR(R5f, RFrange);   % area-local site numbers
        else, R10 = R10f; R5 = R5f; end
        assert(isequal(R10.nTrials, R5.nTrials), '%s %s: trial counts differ between 10-ms and 5-ms files', mk{1}, ar);
        if isfield(meta, 'quartetMembers'), Q = reshape(double(meta.quartetMembers), meta.nQuartets, []);
        else, Q = defaultQuartets(numel(Tall)); end
        one = ones(max(siteRange), 1);
        SNRn = struct('muSpont', 0 * one, 'muYellowEarly', one, 'muYellowLate', one, 'muPurpleEarly', one, 'muPurpleLate', one);
        b1 = OUT.bins(1);
        for tb = 2:numel(OUT.bins)
            assert(isequal(OUT.bins(tb).siteIdx, b1.siteIdx) && isequal(OUT.bins(tb).quartetIdx, b1.quartetIdx), ...
                '%s %s: point list changes over bins', mk{1}, ar);
        end
        [~, loc] = ismember(double(b1.siteIdx), siteRange);
        ix = sub2ind([numel(siteRange), size(Q, 1)], loc, double(b1.quartetIdx));
        nT10 = numel(OUT.bins); raw = nan(numel(ix), nT10); orig = raw;
        for tb = 1:nT10
            dq = compute_deltaQ_quartet(tb, R10, Tall, SNRn, siteRange, Q, meta.excludeOverlap);
            raw(:, tb) = dq(ix); orig(:, tb) = double(OUT.bins(tb).delta);
        end
        % per-site scale (1 / (muTop - spont)) recovered from the cache
        sites = unique(loc); k = nan(numel(siteRange), 1);
        for s = sites(:)'
            m = loc == s; r = raw(m, :); d = orig(m, :); ok = isfinite(r) & isfinite(d);
            k(s) = sum(r(ok) .* d(ok)) / sum(r(ok) .^ 2);
        end
        fit = raw .* k(loc); ok = isfinite(fit) & isfinite(orig);
        relErr = norm(fit(ok) - orig(ok)) / norm(orig(ok));
        fprintf('ATTFINE %s %s: %d points x %d bins, %d sites, refit of the 10-ms cache: rel. error %.2g, finite %d/%d\n', ...
            mk{1}, ar, numel(ix), nT10, numel(sites), relErr, nnz(ok), numel(orig));
        assert(relErr < 1e-3, '%s %s: 10-ms cache not reproduced (rel. error %.3g)', mk{1}, ar, relErr);
        % 5-ms values
        nT5 = size(R5.timeWindows, 1); bins = repmat(b1, nT5, 1);
        for tb = 1:nT5
            dq = compute_deltaQ_quartet(tb, R5, Tall, SNRn, siteRange, Q, meta.excludeOverlap);
            v = dq(ix) .* k(loc); g = isfinite(v);
            B = b1; f = fieldnames(B);
            for i = 1:numel(f), x = B.(f{i}); if size(x, 1) == numel(ix), B.(f{i}) = x(g, :); end, end
            B.delta = single(v(g)); B.timeBin = tb; B.timeWindow = double(R5.timeWindows(tb, :));
            bins(tb) = B;
        end
        OUT.bins = bins; OUT.meta.timeWindows = double(R5.timeWindows); OUT.meta.nFrames = nT5;
        OUT.meta.stepMs = StepMs; OUT.meta.fineFrom = cache.(mk{1}).(ar); OUT.meta.created = datestr(now, 'yyyymmddTHHMMSS');
        of = strrep(cache.(mk{1}).(ar), '.mat', [tag '.mat']);
        save(of, 'OUT', '-v7.3');
        fprintf('ATTFINE saved %s (%d bins)\n', of, nT5);
    end
end

function R = subR(R, rows)
R.meanAct = R.meanAct(rows, :, :);
if isfield(R, 'meanSqAct'), R.meanSqAct = R.meanSqAct(rows, :, :); end
if ~isvector(R.nTrials) && size(R.nTrials, 1) >= max(rows), R.nTrials = R.nTrials(rows, :); end
end

function Q = defaultQuartets(nStim)
% as compute_projected_delta_points_allbins: [1 2 5 6] and [3 4 7 8] of every block of 8
nB = floor(nStim / 8); Q = zeros(2 * nB, 4);
for b = 0:nB - 1, Q(2 * b + 1, :) = 8 * b + [1 2 5 6]; Q(2 * b + 2, :) = 8 * b + [3 4 7 8]; end
end
