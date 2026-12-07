%% rf_resp_cache.m
% Early-response cache for the RF frame check (rf_frame_check.m) on datasets
% other than nat_9pos4: per V1 channel and stimulus z, trial-averaged normMUA
% in 10-ms bins from -100 to +150 ms, correct intact trials only. Only that
% time slab is read from the normMUA file.
% Output: results/dataset_pooling/rf_resp_<M>_<dataset>.mat with the same fields
% as fig4_proj_cache (stimMean, nTr, z, tbin, SNR_day).
%
% Inputs (workspace): M ('N'/'F'), DS (dataset name as in cov_build.m), STEM (data file stem)

OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
BIN_MS = 10;
G = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, DS)), 'T');
mt = matfile([B 'monkey' M filesep 'ObjAtt_' STEM '_MUA_trials.mat']);
mn = matfile([B 'monkey' M filesep 'ObjAtt_' STEM '_normMUA.mat']);
AM = mt.ALLMAT; tb = double(mt.tb); tb = tb(:)';
sz = size(mn, 'normMUA');
it = find(tb >= -100 & tb < 150); it = it(it <= sz(3));
nB = floor(numel(it) / BIN_MS); it = it(1:nB * BIN_MS);
tbin = mean(reshape(tb(it), BIN_MS, nB), 1);
% trials kept by cov_build: correct (and intact); identify them by z + attributes
key = @(A) [A(:, 1:5), round(A(:, 6) * 100)];
Tk = [G.T.z, G.T.arr, G.T.cones, G.T.fg, G.T.cls];
corrCol = 9; if size(AM, 2) >= 11 && all(ismember(AM(:, 9), [0 1])) && any(AM(:, 10) == 1), corrCol = 10; end
ok = find(AM(:, corrCol) == 1);
[f, ~] = ismember(AM(ok, 1:5), Tk, 'rows'); ok = ok(f);
[z, ~, gi] = unique(AM(ok, 1));
nS = numel(z); nTr = accumarray(gi, 1, [nS 1]);
Avg = spdiags(1 ./ nTr, 0, nS, nS) * sparse(gi, 1:numel(gi), 1, nS, numel(gi));
tic
X = mn.normMUA(1:512, :, it(1):it(end));            % 512 x trials x time
fprintf('read %s %s slab in %.0f s\n', M, DS, toc);
X = X(:, ok, :);
X = squeeze(mean(reshape(double(X), 512, numel(ok), BIN_MS, nB), 3));
stimMean = zeros(512, nS, nB, 'single');
for b = 1:nB, stimMean(:, :, b) = single((Avg * X(:, :, b)')'); end
SNR = mn.SNR; SNR_day = min(SNR(1:512, :), [], 2);
save(fullfile(OUT, sprintf('rf_resp_%s_%s.mat', M, DS)), 'stimMean', 'nTr', 'z', 'tbin', 'SNR_day', 'BIN_MS');
fprintf('saved %d stimuli, %d trials\n', nS, numel(ok));
