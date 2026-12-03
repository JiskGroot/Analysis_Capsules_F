% make_daybal_resp.m
% Day-balanced version of Resp_capsules_<M>_thick.mat: per-stimulus means are
% computed per recording day and then averaged with equal weight per day (a
% stimulus shown on fewer days uses the days it was shown on). Needed because
% in both monkeys the thin-width attended / distractor trials are unevenly
% spread over days. Output: <matDir>/Resp_capsules_<M>_thick_daybal.mat
% Set MONKEY = 'N' or 'F' before running.

if ~exist('MONKEY', 'var'), MONKEY = 'N'; end
MONKEY = upper(MONKEY);
if MONKEY == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
S0 = load(fullfile(cfg.matDir, sprintf('Resp_capsules_%s_thick.mat', MONKEY)), 'R');
win = S0.R.timeWindows;
m1 = matfile(fullfile(cfg.monkeyDir, cfg.normMUAFile));
m2 = matfile(fullfile(cfg.monkeyDir, cfg.trialsFile));
A  = m2.ALLMAT;
nS = max(A(:, 1));
days = unique(A(:, cfg.dayCol))';
MA = zeros(1024, nS, size(win, 1));  MS = MA;  ND = zeros(1, nS);  NT = zeros(nS, 1);
for d = days
    fprintf('[%s] day %d\n', MONKEY, d);
    [ma, msq, nt] = avg_byStim(m1, m2, win, 'days', d, 'dayCol', cfg.dayCol, ...
        'expectedMaxStim', nS, 'verbose', false);
    has = nt(:)' > 0;
    MA(:, has, :) = MA(:, has, :) + ma(:, has, :);
    MS(:, has, :) = MS(:, has, :) + msq(:, has, :);
    ND(has) = ND(has) + 1;  NT = NT + nt(:);
end
R = S0.R;
R.meanAct   = MA ./ reshape(ND, 1, nS, 1);
R.meanSqAct = MS ./ reshape(ND, 1, nS, 1);
R.nTrials   = NT;
R.dayBalanced = true;
R.daysPerStim = ND;
save(fullfile(cfg.matDir, sprintf('Resp_capsules_%s_thick_daybal.mat', MONKEY)), 'R', '-v7.3');
fprintf('[%s] saved day-balanced responses (%d days)\n', MONKEY, numel(days));
