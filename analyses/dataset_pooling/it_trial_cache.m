%% it_trial_cache.m
% Per-trial, time-resolved V4 + IT cache for the IT target-identity decoder
% (it_target_decode.m). Same trials, bins and SNR as pool_resp_cache.m
% (CH_BLOCK 'HI'), but keeps every trial's 10-ms bins instead of only the
% per-geometry means and window means.
%
% Channels 513-1024; only channels with SNR_day >= SNR_KEEP (default 1) are
% stored, to keep the files small (the decoder uses SNR >= 2).
%
% Inputs (workspace): M ('N'/'F'), DS (dataset name), STEM (data file stem)
% Output: results/dataset_pooling/it_decode/cache/trials_<M>_<DS>.mat
%   X      [nCh x nTrial x nBin] single, normMUA bin means (-100..500 ms, 10 ms)
%   chans  [nCh x 1] channel numbers, SNR [nCh x 1] SNR_day (min over days)
%   T      cov table (one row per kept trial; T.trial = ALLMAT row)
%   AM     ALLMAT rows of the kept trials (col 6 angle, col 8 colour / rr / bk)
%   tbin

OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
CDIR = fullfile(OUT, 'it_decode', 'cache'); if ~isfolder(CDIR), mkdir(CDIR); end
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
BIN_MS = 10; T_WIN = [-100 500];
if ~exist('SNR_KEEP', 'var'), SNR_KEEP = 1; end
G = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, DS)), 'T');
T = G.T;
mt = matfile([B 'monkey' M filesep 'ObjAtt_' STEM '_MUA_trials.mat']);
mn = matfile([B 'monkey' M filesep 'ObjAtt_' STEM '_normMUA.mat']);
tb = double(mt.tb); tb = tb(:)';
sz = size(mn, 'normMUA');
tb = tb(1:sz(3));
it = find(tb >= T_WIN(1) & tb < T_WIN(2));
nB = floor(numel(it) / BIN_MS); it = it(1:nB * BIN_MS);
tbin = mean(reshape(tb(it), BIN_MS, nB), 1);
AMall = mt.ALLMAT; AM = AMall(T.trial, :);
SNR = mn.SNR; SNRall = min(SNR(513:1024, :), [], 2);
chans = find(SNRall >= SNR_KEEP) + 512; SNR = SNRall(chans - 512);
nTrial = height(T); tr = T.trial;
X = zeros(numel(chans), nTrial, nB, 'single');
t0 = tic;
for a = 9:16
    ch = 64 * (a - 1) + (1:64);
    keep = find(ismember(chans, ch)); if isempty(keep), continue; end
    Y = mn.normMUA(ch(1):ch(end), :, it(1):it(end));   % 64 x allTrials x t
    Y = Y(chans(keep) - ch(1) + 1, tr, :);
    X(keep, :, :) = single(squeeze(mean(reshape(double(Y), numel(keep), nTrial, BIN_MS, nB), 3)));
    fprintf('  %s %s array %d read (%.0f s)\n', M, DS, a, toc(t0));
end
save(fullfile(CDIR, sprintf('trials_%s_%s.mat', M, DS)), 'X', 'chans', 'SNR', 'T', 'AM', 'tbin', 'BIN_MS', '-v7.3');
fprintf('saved trials_%s_%s: %d channels, %d trials, %.0f s\n', M, DS, numel(chans), nTrial, toc(t0));
