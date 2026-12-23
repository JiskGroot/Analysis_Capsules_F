%% morph_run_analysis.m
% Morph series: observations (gA_attention.m GROUP 'C', V1 and V4) and the
% spread figures (morph_spread.m). Needs the caches of morph_run_cache.m.
% Input (workspace, optional): MONKEYS ('NF')
if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
cd(fileparts(mfilename('fullpath')));
MONK_ALL = MONKEYS;
for AREA_ = {'V1', 'V4'}
    MONKEYS = MONK_ALL; GROUP = 'C'; AREA = AREA_{1};
    gA_attention;
end
MONKEYS = MONK_ALL;
morph_spread;
fprintf('ALL DONE\n');
