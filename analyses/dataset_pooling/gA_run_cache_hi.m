%% gA_run_cache_hi.m
% Group A: V4 + IT response caches (channels 513-1024), both monkeys.
GA = {'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half'};
STEMS.N = {'Shapes_comp4', 'Shapes_comp_nat', 'Shapes_comp_text', 'Shapes_comp_back100', 'Shapes_comp_half'};
STEMS.F = {'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half'};
cd(fileparts(mfilename('fullpath')));
CH_BLOCK = 'HI';
for M = 'NF'
    for k = 1:numel(GA)
        DS = GA{k}; STEM = STEMS.(M){k};
        try, pool_resp_cache; catch err, fprintf('FAILED %s %s: %s\n', M, DS, err.message); end
    end
end
fprintf('ALL DONE\n');
