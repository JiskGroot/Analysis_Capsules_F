%% chim_run_cache.m
% Chimera trials of comp_half and back_grid_half_NEW1 (interleaved 50/50 with
% the intact animals): geometry caches (cov_build.m, HALF = 1) and response
% caches (pool_resp_cache.m), V1 and V4/IT channel blocks.
% Input (workspace): MONKEYS ('N', 'F' or 'NF')
if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
cd(fileparts(mfilename('fullpath')));
CH_SETS = {'comp_half', 'back_grid_half_NEW1'};
CH_STEMS.N = {'Shapes_comp_half', 'back_grid_half_NEW1'};
CH_STEMS.F = {'comp_half', 'back_grid_half_NEW1'};
DATASETS = CH_SETS; HALF = 1;
cov_build;
clear HALF
for M = MONKEYS
    for k = 1:numel(CH_SETS)
        for blk = {'V1', 'HI'}
            DS = [CH_SETS{k} '_chim']; STEM = CH_STEMS.(M){k}; CH_BLOCK = blk{1};
            try
                pool_resp_cache;
            catch err
                fprintf('FAILED %s %s %s: %s\n', M, DS, CH_BLOCK, err.message);
            end
        end
    end
end
fprintf('ALL DONE\n');
