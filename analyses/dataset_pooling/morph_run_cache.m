%% morph_run_cache.m
% Morph series (Jisk, 2026-12-14): does attention spread differently as the
% shapes become recognisable animals? Complexity levels 2-4 of the same
% generator (makle_randatab_shapes_compl.m): comp2, comp3 (contour morphs)
% and comp4 (animal silhouettes); flat yellow / purple surfaces, RF on GC 2/4/6.
% Builds the geometry caches (cov_build.m, templates class<c>_complexity<p>)
% and the V1 + V4/IT response caches (pool_resp_cache.m). comp4 caches
% already exist from group A and are not rebuilt unless REBUILD4 = true.
% Input (workspace, optional): MONKEYS ('N' default), REBUILD4 (false)
if ~exist('MONKEYS', 'var'), MONKEYS = 'N'; end
if ~exist('REBUILD4', 'var'), REBUILD4 = false; end
cd(fileparts(mfilename('fullpath')));
OUTD = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
MSETS = {'comp2', 'comp3', 'comp4'};
MSTEMS.N = {'Shapes_comp2', 'Shapes_comp3', 'Shapes_comp4'};
MSTEMS.F = {'comp2', 'comp3', 'comp4'};
todo = MSETS(1:2); if REBUILD4, todo = MSETS; end
for M_ = MONKEYS
    MONKEYS_SAVE = MONKEYS; MONKEYS = M_; DATASETS = todo; HALF = 0;
    cov_build;
    MONKEYS = MONKEYS_SAVE; clear DATASETS HALF
    for k_ = 1:numel(MSETS)
        for blk = {'V1', 'HI'}
            M = M_; DS = MSETS{k_}; STEM = MSTEMS.(M_){k_}; CH_BLOCK = blk{1};
            f_ = fullfile(OUTD, sprintf('resp_%s_%s%s.mat', M, DS, repmat('_hi', 1, strcmp(CH_BLOCK, 'HI'))));
            if isfile(f_) && (k_ == 3 && ~REBUILD4), fprintf('%s exists, kept\n', f_); continue; end
            try
                pool_resp_cache;
            catch err
                fprintf('FAILED %s %s %s: %s\n', M, DS, CH_BLOCK, err.message);
            end
        end
    end
end
fprintf('ALL DONE\n');
