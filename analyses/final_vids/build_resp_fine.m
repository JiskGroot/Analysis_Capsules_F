% BUILD_RESP_FINE  Response summaries with the same 10-ms windows as the movies but stepped every
% StepMs ms instead of every 10 ms (2026-12-18, user: "use this time smoothing window, but just make
% more points of which the data is taken in time so we get increased fp/s"). Real data at every
% step (overlapping 10-ms windows from the 1-ms normMUA), nothing interpolated.
%   Nilson: as Analyse_Line_Stimuli.m (correct trials, days 1-2) -> data_mat/Resp_capsules_N_d12_<s>ms.mat
%   Figaro: as build_resp_daycorr_F.m (days 1-3, per-day offset over common stimuli removed)
%           -> results/Resp_capsules_F_d12_<s>ms_daycorr.mat (+ _byDay cache)
% Workspace: Monkeys (default {'N','F'}), StepMs (default 5).
repo = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
addpath(genpath(fullfile(repo, 'core'))); addpath(genpath(fullfile(repo, 'utils'))); addpath(repo);
if ~exist('Monkeys', 'var'), Monkeys = {'N', 'F'}; end
if ~exist('StepMs', 'var'), StepMs = 5; end
t0 = (-200:StepMs:490)'; win = [t0, t0 + 10];
tag = sprintf('%dms', StepMs);
for mk = Monkeys
    if mk{1} == 'N'
        cfg = config();
        m1 = matfile(fullfile(cfg.dataRoot, 'Nilson', 'ObjAtt_lines_normMUA.mat'));
        m2 = matfile(fullfile(cfg.dataRoot, 'Nilson', 'ObjAtt_lines_MUA_trials.mat'));
        S0 = load(fullfile(cfg.matDir, 'Resp_capsules_N_d12.mat'), 'R'); R = S0.R;
        tic; [ma, msq, nt, sl] = avg_byStim(m1, m2, win, 'days', [1 2]);
        R.meanAct = ma; R.meanSqAct = msq; R.nTrials = nt; R.stimList = sl; R.timeWindows = win;
        R.stepMs = StepMs; R.file_m1 = m1; R.file_m2 = m2;
        % check: the windows shared with the 10-ms file must give the same numbers
        [tf, loc] = ismember(S0.R.timeWindows, win, 'rows');
        d = max(abs(S0.R.meanAct(:, :, tf) - ma(:, :, loc(tf))), [], 'all');
        fprintf('FINE N: %d windows in %.0f s; max |diff| vs 10-ms file on %d shared windows = %.3g\n', size(win, 1), toc, nnz(tf), d);
        save(fullfile(cfg.matDir, sprintf('Resp_capsules_N_d12_%s.mat', tag)), 'R', '-v7.3');
    else
        cfg = config_figaro(); dayCol = 10;
        m1 = matfile(fullfile(cfg.dataRoot, 'Figaro', 'ObjAtt_lines_normMUA.mat'));
        m2 = matfile(fullfile(cfg.dataRoot, 'Figaro', 'ObjAtt_lines_MUA_trials.mat'));
        A = m2.ALLMAT; days = unique(A(:, dayCol))'; nDay = numel(days); nS = max(A(:, 1));
        S0 = load(fullfile(cfg.matDir, 'Resp_capsules_F_d12_daycorr.mat'), 'R'); R0 = S0.R;
        Mr = zeros(1024, nS, size(win, 1), nDay, 'single'); SQ = Mr; nt = zeros(nS, nDay);
        tic;
        for di = 1:nDay
            [ma, msq, n] = avg_byStim(m1, m2, win, 'days', days(di), 'dayCol', dayCol, 'expectedMaxStim', nS, 'verbose', false);
            Mr(:, :, :, di) = ma; SQ(:, :, :, di) = msq; nt(:, di) = n(:);
        end
        save(fullfile(cfg.matDir, sprintf('Resp_capsules_F_d12_%s_byDay.mat', tag)), 'Mr', 'SQ', 'nt', 'days', 'win', '-v7.3');
        common = all(nt > 0, 2);
        R = day_correct_fine(R0, Mr, SQ, nt, common);
        R.timeWindows = win; R.stepMs = StepMs;
        R.dayCorrection = 'per-day offset over common stimuli removed (build_resp_fine.m, as build_resp_daycorr_F.m)';
        [tf, loc] = ismember(R0.timeWindows, win, 'rows');
        d = max(abs(R0.meanAct(:, :, tf) - R.meanAct(:, :, loc(tf))), [], 'all');
        fprintf('FINE F: %d windows in %.0f s; max |diff| vs 10-ms daycorr file on %d shared windows = %.3g\n', size(win, 1), toc, nnz(tf), d);
        save(fullfile(cfg.matDir, sprintf('Resp_capsules_F_d12_%s_daycorr.mat', tag)), 'R', '-v7.3');
    end
end

function Rc = day_correct_fine(Rref, M, SQ, nt, common)
% copy of day_correct in analyses_figaro/movie_v2/build_resp_daycorr_F.m
nDay = size(M, 4);  M = double(M);  SQ = double(SQ);
off = zeros(size(M, 1), 1, size(M, 3), nDay);
for d = 1:nDay, off(:, 1, :, d) = mean(M(:, common, :, d), 2, 'omitnan'); end
ref = mean(off, 4);
num = 0;  numSq = 0;  den = zeros(1, size(M, 2));
for d = 1:nDay
    w = reshape(nt(:, d), 1, [], 1);
    Md = M(:, :, :, d) - off(:, :, :, d) + ref;
    c = off(:, :, :, d) - ref;
    SQd = SQ(:, :, :, d) - 2 * c .* M(:, :, :, d) + c.^2;
    Md(isnan(Md)) = 0;  SQd(isnan(SQd)) = 0;
    num = num + Md .* w;  numSq = numSq + SQd .* w;  den = den + nt(:, d)';
end
Rc = Rref;
Rc.meanAct = num ./ max(den, 1);  Rc.meanSqAct = numSq ./ max(den, 1);
Rc.meanAct(:, den == 0, :) = NaN;  Rc.meanSqAct(:, den == 0, :) = NaN;
Rc.nTrials = den(:);
end
