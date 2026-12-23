%% run_gap_day5.m - pooled attention-spread figure with SNR_day >= 5 units (2026-12-23)
% grey = comp_nat + nat_9pos4; scene = comp_back100 + comp_half + back_grid4 + back_grid_half_NEW1
% Chain: bg_extent caches (_all<M>, unfiltered) -> nat_xsection -> animals_gap -> gap_paper_figure
% MT_ = 0: main; MT_ = 5: same, only pictures with >= 5 trials per condition (check)
P_ = {{'comp_nat', 'nat_9pos4'}, {'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}};
for MT_ = [0 5]
    for M_ = 'NF'
        clearvars -except P_ MT_ M_
        MONK = M_; RAW = true; POOL = P_; SEL = 'day5'; MIN_TR = MT_; run('nat_xsection.m');
    end
    clearvars -except P_ MT_
    SEL = 'day5'; MIN_TR = MT_; run('animals_gap.m');
    clearvars -except P_ MT_
    SEL = 'day5'; MIN_TR = MT_; run('gap_paper_figure.m');
end
