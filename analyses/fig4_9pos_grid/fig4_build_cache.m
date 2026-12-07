%% fig4_build_cache.m
% Reads the raw normalised MUA for the two Fig. 4 datasets and stores, per
% channel, the trial-averaged trace for every (position, attended/distractor)
% condition. Everything downstream (fig4a_surface.m, fig4b_grid_map.m) runs
% on these small caches, so the 12-26 GB files are only read once.
%
% Datasets (Paolo Papale, see project memory "Fig. 4a/b provenance"):
%   9pos : ObjAtt_[Shapes_]nat_9pos4    9 positions along the attended->distractor path
%   grid : ObjAtt_back_grid_half_NEW1   60 RF positions on an 11x11 checkerboard grid
%
% ALLMAT columns
%   9pos : [trial array cones fg class angle cc pos correct day]
%   grid : [trial array cones fg class angle cc pos half correct day]
%   fg   : 1 = RF object is the distractor, 2 = RF object is attended
%   half : 0 = full objects, 1 = half-object variant (not used in Fig. 4)
%
% Output: <OUT_DIR>/fig4_cache_<monkey>_<set>.mat with
%   chanMean [nChan x nPos x 2 x nT] single, trial-averaged normMUA
%   nTrials  [nArray x nPos x 2]
%   chanArray, SNR_day (min over days), arrays, positions, tb

if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
if ~exist('SETS', 'var')
    SETS = {'N', '9pos'; 'F', '9pos'; 'F', 'grid'; 'N', 'grid'};
end
DATA_ROOT = '\\vs03\vs03-vandc-2\Object_attention\Shapes\';
if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end

for s = 1:size(SETS, 1)
    monkey = SETS{s, 1};
    set_ = SETS{s, 2};
    out_file = fullfile(OUT_DIR, sprintf('fig4_cache_%s_%s.mat', monkey, set_));
    if isfile(out_file)
        fprintf('[cache] %s exists, skipping\n', out_file);
        continue
    end

    switch set_
        case '9pos'
            if monkey == 'N', task = 'Shapes_nat_9pos4'; else, task = 'nat_9pos4'; end
            col_pos = 8; col_corr = 9; keep = @(A) true(size(A, 1), 1);
        case 'grid'
            task = 'back_grid_half_NEW1';
            col_pos = 8; col_corr = 10; keep = @(A) A(:, 5) == 2 & A(:, 9) == 0;
    end
    base = [DATA_ROOT 'monkey' monkey '\ObjAtt_' task];
    fprintf('\n[cache] %s %s (%s)\n', monkey, set_, task);

    m_trials = matfile([base '_MUA_trials.mat']);
    ALLMAT = m_trials.ALLMAT;
    tb = m_trials.tb;
    m_norm = matfile([base '_normMUA.mat']);
    SNR = m_norm.SNR;
    SNR_day = min(SNR, [], 2);
    sz = size(m_norm, 'normMUA');
    nT = sz(3);
    tb = tb(1:nT);

    sel = keep(ALLMAT) & ALLMAT(:, col_corr) == 1;
    arrays = unique(ALLMAT(sel, 2))';
    arrays = arrays(arrays <= 8);               % V1 arrays only
    positions = unique(ALLMAT(sel, col_pos))';

    chanMean = nan(64 * numel(arrays), numel(positions), 2, nT, 'single');
    nTrials = zeros(numel(arrays), numel(positions), 2);
    chanArray = zeros(64 * numel(arrays), 1);
    chanIdx = zeros(64 * numel(arrays), 1);
    for ai = 1:numel(arrays)
        a = arrays(ai);
        chans = (64 * (a - 1) + 1):(64 * a);
        rows = (64 * (ai - 1) + 1):(64 * ai);
        chanArray(rows) = a;
        chanIdx(rows) = chans;
        tic
        X = m_norm.normMUA(chans(1):chans(end), :, :);
        for pi_ = 1:numel(positions)
            for fg = 1:2
                f = sel & ALLMAT(:, 2) == a & ALLMAT(:, col_pos) == positions(pi_) & ALLMAT(:, 4) == fg;
                nTrials(ai, pi_, fg) = sum(f);
                if any(f)
                    chanMean(rows, pi_, fg, :) = reshape(mean(X(:, f, :), 2, 'omitnan'), 64, 1, 1, nT);
                end
            end
        end
        fprintf('  array %d: %d trials, read+avg %.0f s\n', a, sum(sel & ALLMAT(:, 2) == a), toc);
        clear X
    end
    SNR_day = SNR_day(chanIdx);

    save(out_file, 'chanMean', 'nTrials', 'chanArray', 'chanIdx', 'SNR_day', ...
        'arrays', 'positions', 'tb', 'monkey', 'set_', 'task', '-v7.3');
    fprintf('[cache] saved %s\n', out_file);
end
