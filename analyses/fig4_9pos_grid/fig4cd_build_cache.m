%% fig4cd_build_cache.m
% Reads the raw normalised MUA of the complex-stimulus experiment (Fig. 3,
% dataset comp_back100) for all V4 and IT channels and stores, per channel,
% the trial-averaged trace for every (targeted array, attended/distractor)
% condition. fig4cd_v4_it.m runs on this cache.
%
% Paolo's code: growth_cones_MUA_half_pre_V4.m / _pre_IT.m (identical
% scripts that only differ in the monkey; both select rois==3, i.e. IT, so the
% V4 panels need rois==2).
%
% ALLMAT columns (comp_back100)
%   N : [trial array cones fg class angle dir color correct block day]
%   F : [trial array cones fg class angle dir color correct day]  (correct only)
%   array : array whose RF the stimulus was positioned on (N also 9/10 = V4, 101)
%   fg    : 1 = targeted RF on the distractor, 2 = on the attended object
%
% Channel ranges (from Paolo's scripts)
%   N : V4 513-768 (arrays 9-12), IT 769-1024 (arrays 13-16)
%   F : IT 513-832 (arrays 9-13), V4 833-1024 (arrays 14-16)
%
% Output: <OUT_DIR>/fig4_cache_<monkey>_comp.mat with
%   chanMean [nChan x nTarget x 2 x nT] single, trial-averaged normMUA
%   nTrials  [nTarget x 2], targets, chanIdx, chanArea ('V4'/'IT'), SNR_day, tb

if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
DATA_ROOT = '\\vs03\vs03-vandc-2\Object_attention\Shapes\';
if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end

for monkey = MONKEYS
    out_file = fullfile(OUT_DIR, sprintf('fig4_cache_%s_comp.mat', monkey));
    if isfile(out_file)
        fprintf('[cache] %s exists, skipping\n', out_file);
        continue
    end
    if monkey == 'N'
        task = 'Shapes_comp_back100';
        chanIdx = (513:1024)';
        chanArea = repmat({'V4'}, 512, 1); chanArea(chanIdx >= 769) = {'IT'};
    else
        task = 'comp_back100';
        chanIdx = (513:1024)';
        chanArea = repmat({'IT'}, 512, 1); chanArea(chanIdx >= 833) = {'V4'};
    end
    base = [DATA_ROOT 'monkey' monkey '\ObjAtt_' task];
    fprintf('\n[cache] %s comp (%s)\n', monkey, task);

    m_trials = matfile([base '_MUA_trials.mat']);
    ALLMAT = m_trials.ALLMAT;
    tb = m_trials.tb;
    m_norm = matfile([base '_normMUA.mat']);
    SNR_day = min(m_norm.SNR, [], 2);
    SNR_day = SNR_day(chanIdx);
    sz = size(m_norm, 'normMUA');
    nT = sz(3);
    tb = tb(1:nT);

    sel = ALLMAT(:, 9) == 1;                     % correct trials
    targets = unique(ALLMAT(sel, 2))';
    nTrials = zeros(numel(targets), 2);
    for ti = 1:numel(targets)
        for fg = 1:2
            nTrials(ti, fg) = sum(sel & ALLMAT(:, 2) == targets(ti) & ALLMAT(:, 4) == fg);
        end
    end

    chanMean = nan(numel(chanIdx), numel(targets), 2, nT, 'single');
    for c0 = 1:64:numel(chanIdx)
        rows = c0:(c0 + 63);
        tic
        X = m_norm.normMUA(chanIdx(rows(1)):chanIdx(rows(end)), :, :);
        for ti = 1:numel(targets)
            for fg = 1:2
                f = sel & ALLMAT(:, 2) == targets(ti) & ALLMAT(:, 4) == fg;
                if any(f)
                    chanMean(rows, ti, fg, :) = reshape(mean(X(:, f, :), 2, 'omitnan'), 64, 1, 1, nT);
                end
            end
        end
        fprintf('  chans %d-%d: read+avg %.0f s\n', chanIdx(rows(1)), chanIdx(rows(end)), toc);
        clear X
    end

    save(out_file, 'chanMean', 'nTrials', 'targets', 'chanIdx', 'chanArea', 'SNR_day', ...
        'tb', 'monkey', 'task', '-v7.3');
    fprintf('[cache] saved %s\n', out_file);
end
