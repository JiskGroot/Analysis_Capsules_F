% make_day_resp_F.m
% Per-day stimulus means for monkey F thick2 (for cross-day site selection checks):
% <matDir>/Resp_capsules_F_thick_day<d>.mat, same format as Resp_capsules_F_thick.mat.
cfg = config_thick_F();
S0 = load(fullfile(cfg.matDir, 'Resp_capsules_F_thick.mat'), 'R');  win = S0.R.timeWindows;
m1 = matfile(fullfile(cfg.monkeyDir, cfg.normMUAFile));  m2 = matfile(fullfile(cfg.monkeyDir, cfg.trialsFile));
A = m2.ALLMAT;  nS = max(A(:, 1));
for d = unique(A(:, cfg.dayCol))'
    [ma, msq, nt] = avg_byStim(m1, m2, win, 'days', d, 'dayCol', cfg.dayCol, 'expectedMaxStim', nS, 'verbose', false);
    R = S0.R;  R.meanAct = ma;  R.meanSqAct = msq;  R.nTrials = nt(:);  R.day = d;
    save(fullfile(cfg.matDir, sprintf('Resp_capsules_F_thick_day%d.mat', d)), 'R', '-v7.3');
    fprintf('saved day %d (%d stimuli with trials)\n', d, nnz(nt));
end
