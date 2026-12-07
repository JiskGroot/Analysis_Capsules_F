%% fig4_proj_cache.m
% V1 activity per stimulus image for the 9-position task (nat_9pos4), for
% the projection onto an example stimulus (fig4_projection.m). Unlike the
% panel-a caches, every V1 channel is kept for every stimulus: each array's
% RF lands somewhere on the image, whichever array the stimulus was
% positioned for.
%
% Output: <OUT_DIR>/fig4_proj_cache_<M>.mat with
%   stimMean [512 x nStim x nBin] single, trial-averaged normMUA per stimulus
%            number z (correct trials), BIN_MS bins
%   nTr      [nStim x 1] correct trials per stimulus
%   z        stimulus numbers (rows of stimMean), matched to the stimulus
%            table by (array, fg, rotation, position)
%   tbin, SNR_day (512 x 1, min over days)
%
% Inputs (workspace, optional): MONKEYS, BIN_MS, OUT_DIR

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('BIN_MS', 'var'),  BIN_MS = 10; end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
DATA_ROOT = '\\vs03\vs03-vandc-2\Object_attention\Shapes\';

for M = MONKEYS
    out = fullfile(OUT_DIR, sprintf('fig4_proj_cache_%s.mat', M));
    if isfile(out), fprintf('[proj cache] %s exists, skipping\n', out); continue; end
    if M == 'N', task = 'Shapes_nat_9pos4'; else, task = 'nat_9pos4'; end
    base = [DATA_ROOT 'monkey' M '\ObjAtt_' task];
    m_trials = matfile([base '_MUA_trials.mat']);
    ALLMAT = m_trials.ALLMAT;                  % [trial array cones fg class angle cc pos correct day]
    m_norm = matfile([base '_normMUA.mat']);
    SNR = m_norm.SNR;
    SNR_day = min(SNR(1:512, :), [], 2);
    sz = size(m_norm, 'normMUA');
    tb = m_trials.tb; tb = double(tb(1:sz(3)));
    nB = floor(numel(tb) / BIN_MS);
    tbin = mean(reshape(tb(1:nB * BIN_MS), BIN_MS, nB), 1);

    % stimulus identity of each trial from the stimulus table
    G = load(fullfile(OUT_DIR, sprintf('fig4_proj_geom_%s.mat', M)));
    G = G.G;
    ok = find(ALLMAT(:, 9) == 1);
    [found, gi] = ismember([ALLMAT(ok, 2), ALLMAT(ok, 4), round(ALLMAT(ok, 6) * 100), ALLMAT(ok, 8)], ...
        [G.array, G.fg, round(G.angle * 100), G.pos], 'rows');
    fprintf('monkey %s: %d correct trials, %d matched to a stimulus\n', M, numel(ok), sum(found));
    ok = ok(found); gi = gi(found);
    z = G.z;
    nS = numel(z);
    nTr = accumarray(gi, 1, [nS 1]);
    Avg = sparse(gi, 1:numel(gi), 1, nS, numel(gi));
    Avg = spdiags(1 ./ max(nTr, 1), 0, nS, nS) * Avg;

    stimMean = nan(512, nS, nB, 'single');
    for c0 = 1:64:512
        tic
        X = m_norm.normMUA(c0:c0 + 63, :, 1:nB * BIN_MS);
        X = X(:, ok, :);
        X = squeeze(mean(reshape(double(X), 64, numel(ok), BIN_MS, nB), 3));      % 64 x trials x nB
        for b = 1:nB
            stimMean(c0:c0 + 63, :, b) = single((Avg * X(:, :, b)')');
        end
        stimMean(c0:c0 + 63, nTr == 0, :) = NaN;
        fprintf('  monkey %s chans %d-%d: %.0f s\n', M, c0, c0 + 63, toc);
        clear X
    end
    save(out, 'stimMean', 'nTr', 'z', 'tbin', 'SNR_day', 'BIN_MS', '-v7.3');
    fprintf('[proj cache] saved %s\n', out);
end
