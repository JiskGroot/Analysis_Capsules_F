%% gA_run_cache.m
% Group A (comp4, comp_nat, comp_text, comp_back100, comp_half intact):
% rebuild the geometry caches with trial indices, then the response caches.
GA = {'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half'};
STEMS.N = {'Shapes_comp4', 'Shapes_comp_nat', 'Shapes_comp_text', 'Shapes_comp_back100', 'Shapes_comp_half'};
STEMS.F = {'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half'};
cd(fileparts(mfilename('fullpath')));
DATASETS = GA; MONKEYS = 'NF';
cov_build;
for M = 'NF'
    for k = 1:numel(GA)
        DS = GA{k}; STEM = STEMS.(M){k};
        try
            pool_resp_cache;
        catch err
            fprintf('FAILED %s %s: %s\n', M, DS, err.message);
        end
    end
end
fprintf('ALL DONE\n');
