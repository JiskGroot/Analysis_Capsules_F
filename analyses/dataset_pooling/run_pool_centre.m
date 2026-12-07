%% run_pool_centre.m - pooled data sets, RF-centre rule, both monkeys (2026-11-24)
% grey = comp_nat + nat_9pos4; natural scene = comp_back100 + back_grid4
P_ = {{'comp_nat', 'nat_9pos4'}, {'comp_back100', 'back_grid4'}};
SNR_TH = struct('N', -inf, 'F', -inf); TAG = '_allF'; MONKEYS = 'F'; DSL = {'nat_9pos4', 'back_grid4'}; run('bg_extent.m');
for M_ = 'NF'
    for R_ = [true false]
        clearvars -except P_ M_ R_
        MONK = M_; RAW = R_; CENTRE = true; POOL = P_; run('nat_xsection.m');
        clearvars -except P_ M_ R_
        MONK = M_; RAW = R_; CENTRE = true; POOL = P_; run('xs_box.m');
    end
end
% restore the comp-only Nilson raw outputs (default rule)
clearvars; MONK = 'N'; RAW = true; CENTRE = false; run('nat_xsection.m');
clearvars; MONK = 'N'; RAW = true; CENTRE = false; run('xs_box.m');
