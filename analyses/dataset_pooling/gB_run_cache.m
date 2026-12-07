%% gB_run_cache.m
% Group B (nat_9pos4, nat_grid4 (N only), back_grid4, back_grid_half_NEW1 intact):
% geometry caches with trial indices, then V1 and V4/IT response caches.
GB.N = {'nat_9pos4', 'nat_grid4', 'back_grid4', 'back_grid_half_NEW1'};
GB.F = {'nat_9pos4', 'back_grid4', 'back_grid_half_NEW1'};
STEMS.N = {'Shapes_nat_9pos4', 'comp2', 'back_grid4', 'back_grid_half_NEW1'};
STEMS.F = {'nat_9pos4', 'back_grid4', 'back_grid_half_NEW1'};
cd(fileparts(mfilename('fullpath')));
for M = 'NF'
    MONKEYS = M; DATASETS = GB.(M);
    cov_build;
end
for blk = {'V1', 'HI'}
    CH_BLOCK = blk{1};
    for M = 'NF'
        for k = 1:numel(GB.(M))
            DS = GB.(M){k}; STEM = STEMS.(M){k};
            try, pool_resp_cache; catch err, fprintf('FAILED %s %s %s: %s\n', M, DS, CH_BLOCK, err.message); end
        end
    end
end
fprintf('ALL DONE\n');
