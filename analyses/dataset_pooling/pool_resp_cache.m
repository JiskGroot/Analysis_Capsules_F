%% pool_resp_cache.m
% V1 response cache for the pooled analyses: per V1 channel (1-512) and
% stimulus geometry, trial-averaged normMUA in 10-ms bins from -100 to
% +500 ms, for the trials kept by cov_build.m (correct, intact, matched to
% their geometry). Also stores per-trial window means for trial-level
% resampling.
%
% A stimulus geometry = targeted array x attention condition x the exact
% poses of both objects (rows of cov T with equal arr, fg, aP, bP, aS, bS,
% refl). Stimulus numbers z are NOT used to group trials: in some sets the
% stimuli were regenerated per session under the same z.
%
% Inputs (workspace): M ('N'/'F'), DS (dataset name), STEM (data file stem),
%   CH_BLOCK ('V1' = channels 1-512, default; 'HI' = 513-1024, V4 + IT)
% Output: results/dataset_pooling/resp_<M>_<DS>.mat (V1) or resp_<M>_<DS>_hi.mat (HI);
%   row j of every channel array is channel chans(j)
%   stim     table, one row per geometry: arr fg cls cc cones aP bP aS bS refl nTr
%   stimMean [512 x nStim x nBin] single
%   trialStim [nTrial x 1] geometry index of every kept trial (cov T order)
%   Wlate, Wearly, Wbase [512 x nTrial] single: 200-500, 40-100, -100-0 ms means
%   tbin, SNR_day [512 x 1], BIN_MS

OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
BIN_MS = 10; T_WIN = [-100 500];
if ~exist('CH_BLOCK', 'var'), CH_BLOCK = 'V1'; end
if strcmp(CH_BLOCK, 'HI'), chans = 513:1024; sfx = '_hi'; else, chans = 1:512; sfx = ''; end
G = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, DS)), 'T');
T = G.T;
assert(ismember('trial', T.Properties.VariableNames), 'rerun cov_build.m (needs the trial column)');
mt = matfile([B 'monkey' M filesep 'ObjAtt_' STEM '_MUA_trials.mat']);
mn = matfile([B 'monkey' M filesep 'ObjAtt_' STEM '_normMUA.mat']);
tb = double(mt.tb); tb = tb(:)';
sz = size(mn, 'normMUA');
tb = tb(1:sz(3));
it = find(tb >= T_WIN(1) & tb < T_WIN(2));
nB = floor(numel(it) / BIN_MS); it = it(1:nB * BIN_MS);
tbin = mean(reshape(tb(it), BIN_MS, nB), 1);
tt = tb(it);
iLate = tt >= 200 & tt <= 500; iEarly = tt >= 40 & tt <= 100; iBase = tt < 0;

% geometries
key = [T.arr, T.fg, round([real(T.aP) imag(T.aP) real(T.bP) imag(T.bP) real(T.aS) imag(T.aS) real(T.bS) imag(T.bS)] * 1e3), T.refl];
[~, first, trialStim] = unique(key, 'rows', 'stable');
nS = numel(first); nTrial = height(T);
stim = T(first, {'arr', 'fg', 'cls', 'cc', 'cones', 'aP', 'bP', 'aS', 'bS', 'refl'});
stim.nTr = accumarray(trialStim, 1, [nS 1]);
Avg = spdiags(1 ./ stim.nTr, 0, nS, nS) * sparse(trialStim, 1:nTrial, 1, nS, nTrial);

stimMean = zeros(512, nS, nB, 'single');
Wlate = zeros(512, nTrial, 'single'); Wearly = Wlate; Wbase = Wlate;
tr = T.trial;
t0 = tic;
for a = 1:8
    ch = 64 * (a - 1) + (1:64);                                % rows in the output
    X = mn.normMUA(chans(ch(1)):chans(ch(end)), :, it(1):it(end));   % 64 x allTrials x t
    X = double(X(:, tr, :));
    Wlate(ch, :) = single(mean(X(:, :, iLate), 3));
    Wearly(ch, :) = single(mean(X(:, :, iEarly), 3));
    Wbase(ch, :) = single(mean(X(:, :, iBase), 3));
    Xb = squeeze(mean(reshape(X, 64, nTrial, BIN_MS, nB), 3));  % 64 x trials x nB
    for b = 1:nB, stimMean(ch, :, b) = single((Avg * Xb(:, :, b)')'); end
    fprintf('  %s %s array %d read (%.0f s)\n', M, DS, a, toc(t0));
end
try
    SNR = mn.SNR; SNR_day = min(SNR(chans, :), [], 2);
catch
    SNR_day = nan(numel(chans), 1); fprintf('  no SNR in the normMUA file\n');
end
save(fullfile(OUT, sprintf('resp_%s_%s%s.mat', M, DS, sfx)), 'stim', 'stimMean', 'trialStim', 'Wlate', 'Wearly', ...
    'Wbase', 'tbin', 'SNR_day', 'BIN_MS', 'chans', '-v7.3');
fprintf('saved resp_%s_%s%s: %d geometries, %d trials, %.0f s\n', M, DS, sfx, nS, nTrial, toc(t0));
