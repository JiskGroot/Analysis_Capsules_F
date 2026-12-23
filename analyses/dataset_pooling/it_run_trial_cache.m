%% it_run_trial_cache.m
% Builds the per-trial V4 + IT caches (it_trial_cache.m) for pool A, N then F.
GA = {'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half'};
STEMS.N = {'Shapes_comp4', 'Shapes_comp_nat', 'Shapes_comp_text', 'Shapes_comp_back100', 'Shapes_comp_half'};
STEMS.F = {'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half'};
cd(fileparts(mfilename('fullpath')));
if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
for M = MONKEYS
    for k = 1:numel(GA)
        DS = GA{k}; STEM = STEMS.(M){k};
        f = fullfile('C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling\it_decode\cache', sprintf('trials_%s_%s.mat', M, DS));
        if isfile(f), fprintf('%s exists, skipped\n', f); continue; end
        try, it_trial_cache; catch err, fprintf('FAILED %s %s: %s\n', M, DS, err.message); end
    end
end
fprintf('ALL DONE\n');
